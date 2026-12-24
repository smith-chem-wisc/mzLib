using MzLibUtil;

namespace Readers
{
    /// <summary>
    /// A Spectronaut candidates table: the differential-abundance results of an analysis that compares conditions, one
    /// row per group tested per comparison. Submitters put it under MassIVE's <c>quant_stats/</c>, named
    /// <c>&lt;analysis&gt;_candidates.tsv</c>, or <c>.xls</c> (tab text) from some versions.
    /// <para>
    /// Detected by its header, whatever its name: Comparison (group1/group2), AVG Log2 Ratio and Qvalue. Read with the
    /// delimiter its first line uses.
    /// </para>
    /// </summary>
    public class SpectronautCandidatesFile : ResultFile<SpectronautCandidate>
    {
        public override SupportedFileType FileType => SupportedFileType.SpectronautCandidates;
        public override Software Software { get; set; }

        public SpectronautCandidatesFile(string filePath) : base(filePath, Software.Spectronaut) { }

        /// <summary>
        /// Constructor used to initialize from the factory method
        /// </summary>
        public SpectronautCandidatesFile() : base()
        {
            Software = Software.Spectronaut;
        }

        /// <exception cref="FileNotFoundException">The file does not exist.</exception>
        /// <exception cref="MzLibException">
        /// The file is empty, is a Spectronaut report or another tool's file, lacks a core column, or holds a value that
        /// cannot be read; the message names the file.
        /// </exception>
        public override void LoadResults()
        {
            var pool = new SpectronautReports.StringPool();
            Results = SpectronautReports.Read<SpectronautCandidate>(FilePath, SpectronautGrain.Candidates, MissingCore,
                records => records.Select(record =>
                {
                    record.Comparison = pool.Get(record.Comparison)!;
                    record.ConditionNumerator = pool.Get(record.ConditionNumerator);
                    record.ConditionDenominator = pool.Get(record.ConditionDenominator);
                    return record;
                }).ToList(), out _);
        }

        // Comparison (group1/group2), AVG Log2 Ratio and Qvalue are already required by the grain
        private static string? MissingCore(IReadOnlySet<string> header)
        {
            var missing = new[] { "Group", "Pvalue" }.Where(column => !header.Contains(column)).ToList();
            return missing.Count == 0 ? null : string.Join(" and no ", missing);
        }

        /// <exception cref="NotSupportedException">Always.</exception>
        public override void WriteResults(string outputPath) =>
            throw new NotSupportedException("Writing a Spectronaut candidates table is not supported; SpectronautCandidatesFile only reads it.");
    }
}
