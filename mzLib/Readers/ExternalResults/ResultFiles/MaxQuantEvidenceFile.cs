using MzLibUtil;

namespace Readers
{
    /// <summary>
    /// MaxQuant's evidence.txt: every peptide feature of a search, one per raw file and charge, with its intensity.
    /// Detected by its header, whatever its name: Raw file, Modified sequence, MS/MS IDs and Leading razor protein, and no
    /// Scan number.
    /// </summary>
    /// <remarks>
    /// <para>
    /// Read from MaxQuant 1.2 to 2.6: columns are matched by name, case-insensitively, and the renames take both names
    /// (<c>Contaminant</c> became <c>Potential contaminant</c> at 1.5.1.2). A decoy is a row whose Reverse is <c>+</c>.
    /// </para>
    /// <para>
    /// For FlashLFQ, <see cref="GetQuantifiableResults"/> gives the rows identified from MS/MS, decoys among them with
    /// their flag. MaxQuant's own match-between-runs rows are left out: no spectrum identified them, and FlashLFQ does its
    /// own matching. evidence.txt reports no q-value, so FlashLFQ is given the PEP in its place: a q-value derived from
    /// PEPs is never above the PEP at its rank, so the stand-in errs on the strict side.
    /// </para>
    /// </remarks>
    public class MaxQuantEvidenceFile : ResultFile<MaxQuantEvidence>, IQuantifiableResultFile
    {
        private static readonly string[] Core = ["raw file", "sequence", "modified sequence", "charge", "retention time", "mass"];

        public override SupportedFileType FileType => SupportedFileType.MaxQuantEvidence;
        public override Software Software { get; set; }

        public MaxQuantEvidenceFile(string filePath) : base(filePath, Software.MaxQuant) { }

        /// <summary>
        /// Constructor used to initialize from the factory method
        /// </summary>
        public MaxQuantEvidenceFile() : base()
        {
            Software = Software.MaxQuant;
        }

        /// <exception cref="FileNotFoundException">The file does not exist.</exception>
        /// <exception cref="MzLibException">
        /// The file is empty, is another table, lacks a core column, or holds a value that cannot be read; the message
        /// names the file.
        /// </exception>
        public override void LoadResults()
        {
            var pool = new Dictionary<string, string>(StringComparer.Ordinal);
            string Pooled(string text) => pool.TryGetValue(text, out var shared) ? shared : pool[text] = text;
            Results = EnumerateRecords().Select(record =>
            {
                record.RawFile = Pooled(record.RawFile);
                record.Type = record.Type is null ? null : Pooled(record.Type);
                record.Experiment = record.Experiment is null ? null : Pooled(record.Experiment);
                return record;
            }).ToList();
        }

        /// <summary>The rows, read one at a time as they are enumerated; nothing is kept.</summary>
        /// <exception cref="FileNotFoundException">The file does not exist.</exception>
        /// <exception cref="MzLibException">As <see cref="LoadResults"/>, thrown while enumerating.</exception>
        public IEnumerable<MaxQuantEvidence> EnumerateRecords() =>
            MaxQuantTables.Enumerate<MaxQuantEvidence>(FilePath, MaxQuantTable.Evidence, Core);

        /// <summary>The rows identified from MS/MS, decoys included with their flag; not MaxQuant's match-between-runs rows.</summary>
        /// <exception cref="FileNotFoundException">The file does not exist.</exception>
        public IEnumerable<IQuantifiableRecord> GetQuantifiableResults() =>
            Loaded().Where(record => !record.IsMatchBetweenRuns && record.MsmsIdList.Count > 0);

        /// <summary>Pairs each raw file name (no extension) with one of <paramref name="fullFilePath"/>.</summary>
        public Dictionary<string, string> FileNameToFilePath(List<string> fullFilePath) =>
            RunFileMatcher.Match(Loaded().Select(record => record.FileName), fullFilePath);

        /// <exception cref="NotSupportedException">Always.</exception>
        public override void WriteResults(string outputPath) =>
            throw new NotSupportedException("Writing MaxQuant's evidence.txt is not supported; MaxQuantEvidenceFile only reads it.");

        /// <summary>The records, loading them when none are held and there is a path, so a wrong path is not silently empty.</summary>
        private List<MaxQuantEvidence> Loaded()
        {
            if (Results.Count == 0 && !string.IsNullOrEmpty(FilePath))
                LoadResults();
            return Results;
        }
    }
}
