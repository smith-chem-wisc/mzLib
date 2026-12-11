using System;
using System.Collections.Generic;
using System.Globalization;
using System.Linq;
using MathNet.Numerics.Statistics;
using StatisticalModels;

namespace Quantification.Differential;

/// <summary>
/// A stratum's proteins, summarized as MSstats and MSstatsTMT summarize them (Choi et al. 2014, Bioinformatics 30, 2524; Huang
/// et al. 2020, Mol. Cell. Proteomics 19, 1706; QuantProject GR-35, GR-36): one log2 value per protein group and sample (isobaric:
/// in its plex), from the median polish of the group's peptides (isobaric: ions). An isobaric stratum then has each sample's
/// median protein evened within its plex.
/// </summary>
/// <remarks>
/// <para>
/// <b>The polish</b> (<see cref="MedianPolish"/>) sets aside each peptide's own level, so the values of one protein in one plex
/// differ by sample only. Outlying peptides are dealt with here; nothing is down-weighted in the test that follows. Nothing is
/// imputed: a sample in which no peptide of the protein has a value has no value.
/// </para>
/// <para>
/// <b>Parts.</b> Where no chain of shared peptides links two sets of samples, the data hold no comparison of them, but a polish of
/// both together returns one. So each connected part is polished alone, and is a nuisance level of its own.
/// </para>
/// <para>
/// <b>Repeats.</b> Samples of one individual with the same design (isobaric: in one plex) are averaged, peptide by peptide, before the
/// polish, as technical replicates are: they say how well the individual was measured, not how individuals differ. A plex's
/// injections are polished together, so a sample has one value.
/// </para>
/// <para>
/// <b>Evening the proteins.</b> <see cref="IsobaricNormalization"/> evens each channel's median ion, so proteins with many ions
/// decide it. In each plex, over the proteins with a value in every sample that has any value there, each sample's median
/// of (value minus the protein's mean over those samples) is subtracted. A plex with fewer such proteins than the floor is left
/// as it is, with a warning.
/// </para>
/// </remarks>
internal sealed class ProteinSummary
{
    private ProteinSummary(IReadOnlyDictionary<string, FeatureObservations> features, RandomStructure structure,
        IReadOnlyDictionary<string, double> shifts, int referenceSetSize, IReadOnlyList<string> warnings, IReadOnlyCollection<string> inParts,
        IReadOnlyCollection<string> averaged)
    {
        InParts = inParts;
        Averaged = averaged;
        Features = features;
        Structure = structure;
        Shifts = shifts;
        ReferenceSetSize = referenceSetSize;
        Warnings = warnings;
    }

    /// <summary>Each group's values, one per sample, or per individual with repeats; the plex, or the part of it, is the nuisance level.</summary>
    public IReadOnlyDictionary<string, FeatureObservations> Features { get; }

    /// <summary>The stratum's random term: the individual, when one has several designs (in both groups, say) or plexes; else none.</summary>
    public RandomStructure Structure { get; }

    /// <summary>What was subtracted from the proteins of each sample (individual with repeats: of its first).</summary>
    public IReadOnlyDictionary<string, double> Shifts { get; }

    /// <summary>The fewest proteins a plex was evened on; 0 when none was.</summary>
    public int ReferenceSetSize { get; }

    /// <summary>The plexes that were not evened.</summary>
    public IReadOnlyList<string> Warnings { get; }

    /// <summary>The groups summarized in more than one part (of a plex).</summary>
    public IReadOnlyCollection<string> InParts { get; }

    /// <summary>The individuals with samples that were averaged.</summary>
    public IReadOnlyCollection<string> Averaged { get; }

    /// <summary>Summarizes a stratum's peptides or ions.</summary>
    /// <param name="ions">Each group's usable peptides or ions (<see cref="FeatureObservationBuilder"/>).</param>
    /// <param name="rowSet">The groups that get rows: the only ones summarized.</param>
    /// <param name="design">Each sample's design, by sample id: samples of one individual with the same design are repeats.</param>
    /// <param name="floor">The fewest proteins a plex is evened on.</param>
    /// <param name="even">Whether to even the proteins.</param>
    public static ProteinSummary Summarize(IReadOnlyDictionary<string, FeatureObservations> ions,
        IReadOnlyCollection<string> rowSet, IReadOnlyDictionary<string, string> design, int floor, bool even)
    {
        var groups = rowSet.Where(ions.ContainsKey).Order(StringComparer.Ordinal).Select(g => ions[g]).ToList();

        // A unit is one individual with one design in one plex, named by the first of its samples.
        var units = groups.SelectMany(g => g.Values).Select(v => (v.SampleId, Individual: v.Individual ?? v.SampleId, v.Plex)).Distinct()
            .GroupBy(s => (s.Individual, Design: design[s.SampleId], s.Plex), s => s.SampleId).ToList();
        var unitOf = units.SelectMany(u => u.Select(s => (Sample: s, Unit: (Name: u.Min(StringComparer.Ordinal)!, u.Key.Individual))))
            .ToDictionary(u => u.Sample, u => u.Unit, StringComparer.Ordinal);

        // plex -> group -> unit -> its value and its part's name ("" for the plex of a label-free table)
        var plexes = new SortedDictionary<string, Dictionary<string, Dictionary<string, (double Value, string Part)>>>(StringComparer.Ordinal);
        var inParts = new SortedSet<string>(StringComparer.Ordinal);
        foreach (var group in groups)
            foreach (var plex in group.Values.GroupBy(v => v.Plex ?? "", StringComparer.Ordinal))
            {
                if (!plexes.TryGetValue(plex.Key, out var proteins))
                    plexes[plex.Key] = proteins = new Dictionary<string, Dictionary<string, (double, string)>>(StringComparer.Ordinal);
                var parts = Parts(plex.GroupBy(v => (unitOf[v.SampleId].Name, v.Nuisance))
                    .Select(v => v.First() with { SampleId = v.Key.Name, Log2 = v.Average(x => x.Log2) }).ToList());
                if (parts.Count > 1) inParts.Add(group.Group);
                proteins[group.Group] = parts.SelectMany((part, i) => Polish(part).Select(u => (u.Key, u.Value,
                        Part: parts.Count == 1 ? plex.Key : string.Create(CultureInfo.InvariantCulture, $"{plex.Key}.part{i + 1}"))))
                    .ToDictionary(u => u.Key, u => (u.Value, u.Part), StringComparer.Ordinal);
            }

        var shifts = new Dictionary<string, double>(StringComparer.Ordinal);
        var warnings = new List<string>();
        int smallest = 0;
        if (even)
            foreach (var (plex, proteins) in plexes)
            {
                var names = proteins.Values.SelectMany(p => p.Keys).Distinct(StringComparer.Ordinal).Order(StringComparer.Ordinal).ToList();
                var complete = proteins.Values.Where(p => p.Count == names.Count && p.Values.All(v => v.Part == plex)).ToList();
                if (complete.Count < floor)
                {
                    warnings.Add(string.Create(CultureInfo.InvariantCulture,
                        $"{plex}: {complete.Count} protein(s) have a value in every sample, fewer than {floor}, so its samples' proteins were not evened"));
                    continue;
                }
                smallest = smallest == 0 ? complete.Count : Math.Min(smallest, complete.Count);
                var means = complete.Select(p => p.Values.Average(v => v.Value)).ToArray();
                foreach (string unit in names)
                    shifts[unit] = complete.Select((p, i) => p[unit].Value - means[i]).Median();
            }

        var features = groups.ToDictionary(g => g.Group, g => new FeatureObservations(g.Group, plexes.Where(p => p.Value.ContainsKey(g.Group))
                .SelectMany(p => p.Value[g.Group].OrderBy(u => u.Key, StringComparer.Ordinal).Select(u => new FeatureValue(
                    u.Value.Value - shifts.GetValueOrDefault(u.Key), u.Value.Part, g.Group, u.Key, unitOf[u.Key].Individual, false, p.Key))).ToArray(),
            g.UniqueLevels, g.UsableLevels, g.PeptideCount, g.MbrCount, g.Values.Count, g.SampleIds), StringComparer.Ordinal);
        return new ProteinSummary(features,
            units.GroupBy(u => u.Key.Individual, StringComparer.Ordinal).Any(i => i.Skip(1).Any()) ? RandomStructure.Individual : RandomStructure.None,
            shifts, smallest, warnings, inParts, new SortedSet<string>(units.Where(u => u.Skip(1).Any()).Select(u => u.Key.Individual), StringComparer.Ordinal));
    }

    /// <summary>
    /// One protein's values (in one plex) by connected part: two samples are in one part when a chain of shared peptides
    /// links them. In the order of each part's first sample.
    /// </summary>
    private static List<List<FeatureValue>> Parts(IReadOnlyList<FeatureValue> values)
    {
        var ofSample = values.ToLookup(v => v.SampleId, StringComparer.Ordinal);
        var ofPeptide = values.ToLookup(v => v.Nuisance, StringComparer.Ordinal);
        var samples = new HashSet<string>(StringComparer.Ordinal);
        var peptides = new HashSet<string>(StringComparer.Ordinal);
        var parts = new List<List<FeatureValue>>();
        foreach (string first in ofSample.Select(g => g.Key).Order(StringComparer.Ordinal))
        {
            if (!samples.Add(first)) continue;
            var part = new List<FeatureValue>();
            var queue = new Queue<string>(new[] { first });
            while (queue.TryDequeue(out string? sample))
                foreach (var v in ofSample[sample])
                {
                    part.Add(v);
                    if (!peptides.Add(v.Nuisance)) continue;
                    foreach (var w in ofPeptide[v.Nuisance])
                        if (samples.Add(w.SampleId)) queue.Enqueue(w.SampleId);
                }
            parts.Add(part);
        }
        return parts;
    }

    /// <summary>One connected part of a protein: its peptides by its samples, polished to a value per sample.</summary>
    private static Dictionary<string, double> Polish(IReadOnlyList<FeatureValue> values)
    {
        var samples = values.Select(v => v.SampleId).Distinct(StringComparer.Ordinal).Order(StringComparer.Ordinal).ToArray();
        var column = samples.Select((s, i) => (s, i)).ToDictionary(t => t.s, t => t.i, StringComparer.Ordinal);
        var rows = values.GroupBy(v => v.Nuisance, StringComparer.Ordinal).OrderBy(g => g.Key, StringComparer.Ordinal).Select(g =>
        {
            var row = Enumerable.Repeat(double.NaN, samples.Length).ToArray();
            foreach (var v in g) row[column[v.SampleId]] = v.Log2;
            return row;
        }).ToArray();
        double[] polished = MedianPolish(rows);
        return samples.Select((s, i) => (s, i)).ToDictionary(t => t.s, t => polished[t.i], StringComparer.Ordinal);
    }

    /// <summary>
    /// Tukey's median polish, as R's <c>medpolish(x, eps = 0.01, maxiter = 10, na.rm = TRUE)</c>: the overall effect plus each
    /// column's. (<see cref="Quantification.Strategies.MedianPolishRollUp.MedianPolish"/> is a weighted mean polish.)
    /// </summary>
    /// <param name="table">Rows of equal length; NaN is missing. Every row and column has a value.</param>
    internal static double[] MedianPolish(IReadOnlyList<double[]> table)
    {
        var z = table.Select(r => (double[])r.Clone()).ToArray();
        var rows = new double[z.Length];
        var columns = new double[z[0].Length];
        double overall = 0, previous = 0;
        for (int round = 0; round < 10; round++)
        {
            for (int r = 0; r < z.Length; r++)
            {
                double median = z[r].Where(v => !double.IsNaN(v)).Median();
                rows[r] += median;
                for (int c = 0; c < columns.Length; c++) z[r][c] -= median;
            }
            overall += Centre(columns);
            for (int c = 0; c < columns.Length; c++)
            {
                double median = z.Select(r => r[c]).Where(v => !double.IsNaN(v)).Median();
                columns[c] += median;
                foreach (double[] r in z) r[c] -= median;
            }
            overall += Centre(rows);
            double left = z.Sum(r => r.Where(v => !double.IsNaN(v)).Sum(Math.Abs));
            if (left == 0 || Math.Abs(left - previous) < 0.01 * left) break;
            previous = left;
        }
        return columns.Select(c => overall + c).ToArray();
    }

    /// <summary>Moves the effects so that their median is 0, and returns what that median was.</summary>
    private static double Centre(double[] effects)
    {
        double median = effects.Median();
        for (int i = 0; i < effects.Length; i++) effects[i] -= median;
        return median;
    }
}
