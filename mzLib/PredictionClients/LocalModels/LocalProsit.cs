using System.ComponentModel;
using System.Globalization;
using System.Text.RegularExpressions;
using PredictionClients.Koina.AbstractClasses;
using PredictionClients.Koina.SupportedModels;
using PredictionClients.Koina.SupportedModels.FragmentIntensityModels;
using static TorchSharp.torch;

namespace PredictionClients.LocalModels;

/// <summary>
/// Prosit 2025 40PTM on this computer, with no call to Koina: tuned weights, and peptides up to 50 residues. It is used as
/// <see cref="Prosit2025Intensity40PTM"/> is, but a prediction's FragmentMZs are null: library spectra have their own.
/// </summary>
public class LocalProsit : Prosit2025Intensity40PTM
{
    private const int BatchSize = 64;
    private const string Residues = "ACDEFGHIKLMNPQRSTVWY"; // tokens 1 to 20
    private const int NTerminus = 21, CTerminus = 22;

    private readonly Lazy<PrositNetwork> _network;

    /// <param name="weightsPath">The network's weights, which mzLib does not include. They are read on the first prediction.</param>
    public LocalProsit(string weightsPath = "Prosit_TorchSharp.dat") => _network = new(() =>
    {
        var network = new PrositNetwork();
        network.load(weightsPath);
        network.eval();
        return network;
    });

    public override int MaxPeptideLength => PrositNetwork.MaxLength;
    public override int NumberOfPredictedFragmentIons => (MaxPeptideLength - 1) * PrositNetwork.IonsPerFragment;

    /// <remarks>
    /// Each batch has one thread, and as many run at once as Torch has threads: the network is too small to share one batch out well.
    /// </remarks>
    protected override Task<(List<PeptideFragmentIntensityPrediction> Predictions, IReadOnlyDictionary<int, WarningException> RefusedInputs)> RequestPredictionsAsync(
        List<FragmentIntensityPredictionInput> validInputs, bool[] validInputsMask,
        Func<IReadOnlyList<string>, List<FragmentIntensityPredictionInput>, List<PeptideFragmentIntensityPrediction>> responseToPredictions)
    {
        var network = _network.Value; // loaded here, or the first batch's dispose scope would take its weights
        var predictions = new PeptideFragmentIntensityPrediction[validInputs.Count];
        // Peptides padded alike, as the network needs, and in that one peptide's charges together, since it is encoded once
        var batches = Enumerable.Range(0, validInputs.Count).GroupBy(i => validInputs[i].ValidatedFullSequence!)
            .Select(g => (Peptide: new Peptide(g.Key), Indexes: g)).GroupBy(p => p.Peptide.Tokens.Length)
            .SelectMany(g => g.SelectMany(p => p.Indexes, (p, i) => (p.Peptide, Index: i)).Chunk(BatchSize)).ToList();
        int threads = get_num_threads();
        Parallel.ForEach(batches, new ParallelOptions { MaxDegreeOfParallelism = threads }, batch =>
        {
            set_num_threads(1); // for this thread, so each must be put back
            try
            {
                var values = Predict(network, batch.Select(b => (b.Peptide, validInputs[b.Index])).ToList());
                for (int b = 0; b < batch.Length; b++)
                    predictions[batch[b].Index] = ToPrediction(validInputs[batch[b].Index], batch[b].Peptide.Length, values.AsSpan(values.Length / batch.Length * b));
            }
            finally { set_num_threads(threads); }
        });
        return Task.FromResult((predictions.ToList(), (IReadOnlyDictionary<int, WarningException>)new Dictionary<int, WarningException>()));
    }

    private static float[] Predict(PrositNetwork network, List<(Peptide Peptide, FragmentIntensityPredictionInput Input)> batch)
    {
        using var noGrad = no_grad();
        using var scope = NewDisposeScope();
        var peptides = batch.Select(b => b.Peptide).Distinct().ToList();
        int positions = peptides[0].Tokens.Length;
        var encoded = network.Encode(tensor(peptides.SelectMany(p => p.Tokens).ToArray(), [peptides.Count, positions]),
            tensor(peptides.SelectMany(p => p.Atoms).ToArray(), [peptides.Count, positions, PrositNetwork.AtomsPerPosition]));
        return network.Decode(encoded.index_select(0, tensor(batch.Select(b => (long)peptides.IndexOf(b.Peptide)).ToArray())),
            tensor(batch.SelectMany(b => Metadata(b.Input)).ToArray(), [batch.Count, PrositNetwork.MetadataSize]), positions - 3).data<float>().ToArray();
    }

    private static float[] Metadata(FragmentIntensityPredictionInput input) =>
        [input.CollisionEnergy!.Value / 100f, .. Enumerable.Range(1, 6).Select(z => z == input.PrecursorCharge ? 1f : 0f), input.FragmentationType == "CID" ? 1 : 2];

    private static PeptideFragmentIntensityPrediction ToPrediction(FragmentIntensityPredictionInput input, int length, ReadOnlySpan<float> predicted)
    {
        var annotations = new List<string>();
        var intensities = new List<double>();
        for (int i = 0; i < (length - 1) * PrositNetwork.IonsPerFragment; i++)
        {
            int charge = i % 3 + 1;
            if (charge > input.PrecursorCharge) continue;
            annotations.Add($"{(i % PrositNetwork.IonsPerFragment < 3 ? 'y' : 'b')}{i / PrositNetwork.IonsPerFragment + 1}+{charge}");
            intensities.Add(Math.Max(0, predicted[i]));
        }
        double strongest = intensities.DefaultIfEmpty(0).Max();
        return new PeptideFragmentIntensityPrediction(input.FullSequence, input.ValidatedFullSequence!, input.PrecursorCharge, annotations, null,
            strongest > 0 ? intensities.ConvertAll(v => v / strongest) : intensities, input.SequenceWarning) { CleanedFullSequence = input.CleanedFullSequence };
    }

    /// <summary>A peptide as the network reads it, padded to 30 residues or the next ten.</summary>
    private sealed class Peptide
    {
        public readonly long[] Tokens;
        public readonly float[] Atoms;
        public readonly int Length;

        /// <param name="sequence">In Koina's notation, "[UNIMOD:737]-PEPS[UNIMOD:21]TIDEK".</param>
        public Peptide(string sequence)
        {
            var parts = Regex.Match(sequence, @"^(?:\[UNIMOD:(\d+)\]-)?(.+?)(?:-\[UNIMOD:(\d+)\])?$").Groups;
            var positions = Regex.Matches(parts[2].Value, @"([A-Z])(?:\[UNIMOD:(\d+)\])?").Select(m => (Residue: m.Groups[1].Value, Unimod: m.Groups[2]))
                .Prepend((Residue: "", Unimod: parts[1])).Append((Residue: "", Unimod: parts[3])).ToList();
            Length = positions.Count - 2;
            int padded = Math.Max(30, (Length + 9) / 10 * 10) + 2;
            Tokens = new long[padded];
            Atoms = new float[padded * PrositNetwork.AtomsPerPosition];
            for (int i = 0; i < positions.Count; i++)
            {
                var (residue, unimod) = positions[i];
                Tokens[i] = i == 0 ? NTerminus : i > Length ? CTerminus : Residues.IndexOf(residue, StringComparison.Ordinal) + 1;
                if (unimod.Success)
                    Prosit2025ModificationRules.AtomCounts(residue, int.Parse(unimod.Value, CultureInfo.InvariantCulture)).CopyTo(Atoms, i * PrositNetwork.AtomsPerPosition);
            }
        }
    }
}
