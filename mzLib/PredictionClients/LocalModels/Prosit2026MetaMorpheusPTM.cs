using System.ComponentModel;
using System.Globalization;
using System.Text.RegularExpressions;
using Omics.SequenceConversion;
using PredictionClients.Koina.AbstractClasses;
using PredictionClients.Koina.SupportedModels;
using PredictionClients.Koina.SupportedModels.FragmentIntensityModels;
using static TorchSharp.torch;

namespace PredictionClients.LocalModels;

/// <summary>
/// Prosit 2025 40PTM, fine-tuned for modified and labelled peptides, on this computer with no call to Koina, and for peptides up to 50
/// residues. It is used as <see cref="Prosit2025Intensity40PTM"/> is, but a prediction's FragmentMZs are null: library spectra have
/// their own.
/// </summary>
/// <remarks>
/// <para>
/// The network is Prosit 2025 40PTM's, ported from DLOmix (https://github.com/wilhelm-lab/dlomix, MIT, Copyright (c) 2021 Wilhelm-lab).
/// Its weights are adapted from Prosit 2025 40PTM's (W. Gabriel, https://doi.org/10.5281/zenodo.17641485, CC BY 4.0). They were
/// fine-tuned on public spectra by the Smith lab, are published separately under CC BY 4.0 (https://doi.org/10.5281/zenodo.25064622),
/// and are not part of mzLib.
/// The Prosit authors have not reviewed or endorsed this adaptation. See THIRD-PARTY-NOTICES.md.
/// </para>
/// <para>
/// Work that uses it should cite Prosit: Gessulat, S. et al. Prosit: proteome-wide prediction of peptide tandem mass spectra by deep
/// learning. Nat Methods 16, 509–518 (2019), https://doi.org/10.1038/s41592-019-0426-7; and Gabriel, W. et al. Learning the Unseen:
/// Data-Augmented Deep Learning for PTM Discovery with Prosit-PTM. bioRxiv (2025), https://doi.org/10.1101/2025.11.07.687302.
/// </para>
/// </remarks>
public class Prosit2026MetaMorpheusPTM : Prosit2025Intensity40PTM
{
    private const int BatchSize = 256;
    private const string Residues = "ACDEFGHIKLMNPQRSTVWY"; // tokens 1 to 20
    private const int NTerminus = 21, CTerminus = 22;

    /// <summary>
    /// TMT or TMTpro added after digestion labels the ubiquitin remnant's free amine too: one modification in mzLib, and two in Koina's
    /// notation, the label and then GG.
    /// </summary>
    private const string Gg = "[UNIMOD:121]";
    private static readonly (string Remnant, string Label)[] LabelledRemnants =
    [
        ("[Trypsin Digested:TMT18-GG (Ubiquitination Site) on K]", "[Multiplex Label:TMT18 on K]"),
        ("[Trypsin Digested:TMT10-GG (Ubiquitination Site) on K]", "[Multiplex Label:TMT10 on K]"),
    ];

    private readonly Lazy<PrositNetwork> _network;

    /// <param name="weightsPath">
    /// The network's weights, which mzLib does not include: https://doi.org/10.5281/zenodo.25064622. They are read on the first prediction.
    /// </param>
    public Prosit2026MetaMorpheusPTM(string weightsPath = "Prosit2026MetaMorpheusPTM.dat") => _network = new(() =>
    {
        var network = new PrositNetwork();
        network.load(weightsPath);
        network.eval();
        return network;
    });

    public override string ModelName => "Prosit2026MetaMorpheusPTM";
    public override int MaxPeptideLength => PrositNetwork.MaxLength;
    public override int NumberOfPredictedFragmentIons => (MaxPeptideLength - 1) * PrositNetwork.IonsPerFragment;

    /// <summary>The base cleaning, for which a labelled ubiquitin remnant is its label; then its GG goes back into both sequences.</summary>
    protected override string? TryCleanSequence(string sequence, ISequenceParser? sourceParser, out string? apiSequence, out WarningException? warning)
    {
        var remnants = PerResidue(sequence).ConvertAll(r => Array.Find(LabelledRemnants, l => r.Contains(l.Remnant, StringComparison.Ordinal)));
        foreach (var (remnant, label) in LabelledRemnants)
            sequence = sequence.Replace(remnant, label, StringComparison.Ordinal);
        string? cleaned = base.TryCleanSequence(sequence, sourceParser, out apiSequence, out warning);
        if (cleaned is null || apiSequence is null || remnants.All(r => r.Remnant is null) || ModHandlingMode == SequenceConversionHandlingMode.UsePrimarySequence)
            return cleaned;

        var mzLib = PerResidue(cleaned);
        var api = PerResidue(apiSequence);
        // A remnant whose label the cleaning dropped would be reported as an unmodified lysine, so refuse it, as the base refuses a
        // modification it cannot place.
        int lost = Enumerable.Range(0, remnants.Count).FirstOrDefault(i => remnants[i].Remnant != null
            && (!mzLib[i].Contains(remnants[i].Label, StringComparison.Ordinal) || !api[i].EndsWith(']')), -1);
        if (lost >= 0)
        {
            string message = $"{ModelName} cannot place {remnants[lost].Remnant} on residue {lost}: its label was not kept.";
            HandleFailure(ModHandlingMode, message);
            warning = new WarningException(warning is null ? message : $"{message} {warning.Message}");
            apiSequence = null;
            return null;
        }

        apiSequence = string.Concat(api.Select((r, i) => remnants[i].Remnant is null ? r : r + Gg));
        return string.Concat(mzLib.Select((r, i) => remnants[i].Remnant is null ? r : r.Replace(remnants[i].Label, remnants[i].Remnant, StringComparison.Ordinal)));
    }

    /// <summary>What comes before the first residue, then each residue with what follows it. A modification's name can hold brackets and capitals.</summary>
    private static List<string> PerResidue(string sequence)
    {
        var starts = new List<int> { 0 };
        for (int i = 0, depth = 0; i < sequence.Length; i++)
        {
            if (depth == 0 && char.IsUpper(sequence[i])) starts.Add(i);
            depth += sequence[i] switch { '[' => 1, ']' => -1, _ => 0 };
        }
        return starts.Select((start, k) => sequence[start..(k + 1 < starts.Count ? starts[k + 1] : sequence.Length)]).ToList();
    }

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
            .AsParallel().AsOrdered().Select(g => (Peptide: new Peptide(g.Key), Indexes: g)).AsSequential().GroupBy(p => p.Peptide.Tokens.Length)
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

        /// <param name="sequence">In Koina's notation, "[UNIMOD:737]-PEPS[UNIMOD:21]TIDEK"; a residue may have two modifications.</param>
        public Peptide(string sequence)
        {
            var parts = Regex.Match(sequence, @"^(?:\[UNIMOD:(\d+)\]-)?(.+?)(?:-\[UNIMOD:(\d+)\])?$").Groups;
            var positions = Regex.Matches(parts[2].Value, @"([A-Z])(?:\[UNIMOD:(\d+)\])*").Select(m => (Residue: m.Groups[1].Value, Unimod: m.Groups[2]))
                .Prepend((Residue: "", Unimod: parts[1])).Append((Residue: "", Unimod: parts[3])).ToList();
            Length = positions.Count - 2;
            int padded = Math.Max(30, (Length + 9) / 10 * 10) + 2;
            Tokens = new long[padded];
            Atoms = new float[padded * PrositNetwork.AtomsPerPosition];
            for (int i = 0; i < positions.Count; i++)
            {
                var (residue, unimod) = positions[i];
                Tokens[i] = i == 0 ? NTerminus : i > Length ? CTerminus : Residues.IndexOf(residue, StringComparison.Ordinal) + 1;
                for (int m = 0; m < unimod.Captures.Count; m++)
                {
                    var counts = Prosit2025ModificationRules.AtomCounts(residue, int.Parse(unimod.Captures[m].Value, CultureInfo.InvariantCulture));
                    int elements = counts.Length / 2; // gained, then lost
                    for (int e = 0; e < elements; e++)
                    {
                        Atoms[i * PrositNetwork.AtomsPerPosition + e] += counts[e] - (m > 0 ? counts[elements + e] : 0); // the residue's attachment group is lost once
                        if (m == 0) Atoms[i * PrositNetwork.AtomsPerPosition + elements + e] = counts[elements + e];
                    }
                }
            }
        }
    }
}
