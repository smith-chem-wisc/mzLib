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
    /// own matching. evidence.txt reports no q-value, so FlashLFQ is given the one the table's PEPs imply
    /// (<see cref="MaxQuantEvidence.PepQValue"/>). A labeled search is refused, because MaxQuant writes its masses
    /// without the label.
    /// </para>
    /// </remarks>
    public class MaxQuantEvidenceFile : ResultFile<MaxQuantEvidence>, IQuantifiableResultFile
    {
        private static readonly string[] Core = ["raw file", "sequence", "modified sequence", "charge", "retention time", "mass"];

        // Columns only a labeled search has: isobaric (TMT, iTRAQ), and MS1 labels (SILAC, mTRAQ, dimethyl)
        private static readonly string[] LabelColumns = ["reporter intensity", "ratio h/l", "ratio m/l"];

        private string? _loadedPath;
        private string? _labelColumn;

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
            var records = EnumerateRecords().Select(record =>
            {
                record.RawFile = Pooled(record.RawFile);
                record.Type = record.Type is null ? null : Pooled(record.Type);
                record.Experiment = record.Experiment is null ? null : Pooled(record.Experiment);
                return record;
            }).ToList();
            SetPepQValues(records.Where(record => record.IsIdentifiedByMsms));
            _labelColumn = MaxQuantTables.ReadHeader(FilePath)
                .FirstOrDefault(column => LabelColumns.Any(label => column.StartsWith(label, StringComparison.Ordinal)));
            _loadedPath = FilePath;
            Results = records;
        }

        /// <summary>Gives each row the mean PEP of the targets at or below its PEP. Rows with one PEP share one value.</summary>
        private static void SetPepQValues(IEnumerable<MaxQuantEvidence> identified)
        {
            double sum = 0;
            int targets = 0;
            foreach (var tied in identified.Where(record => record.Pep is not null).GroupBy(record => record.Pep!.Value).OrderBy(group => group.Key))
            {
                int tiedTargets = tied.Count(record => !record.IsDecoy);
                sum += tied.Key * tiedTargets;
                targets += tiedTargets;
                foreach (var record in tied)
                    record.PepQValue = targets == 0 ? tied.Key : sum / targets; // a decoy above every target keeps its PEP
            }
        }

        /// <summary>The rows, read one at a time as they are enumerated; nothing is kept.</summary>
        /// <exception cref="FileNotFoundException">The file does not exist.</exception>
        /// <exception cref="MzLibException">As <see cref="LoadResults"/>, thrown while enumerating.</exception>
        public IEnumerable<MaxQuantEvidence> EnumerateRecords() =>
            MaxQuantTables.Enumerate<MaxQuantEvidence>(FilePath, MaxQuantTable.Evidence, Core);

        /// <summary>
        /// The rows identified from MS/MS, decoys included with their flag; not MaxQuant's match-between-runs rows. Records
        /// set in memory have no header to check for labels, and are filtered the same way.
        /// </summary>
        /// <exception cref="FileNotFoundException">The file does not exist.</exception>
        /// <exception cref="MzLibException">
        /// The file cannot be read, as <see cref="LoadResults"/>; or it is from a labeled search (it has Reporter intensity,
        /// Ratio H/L or Ratio M/L columns), whose masses lack the label, so FlashLFQ would look for the wrong ions.
        /// </exception>
        public IEnumerable<IQuantifiableRecord> GetQuantifiableResults()
        {
            var records = Loaded();
            if (_labelColumn is not null)
                throw new MzLibException($"MaxQuant evidence.txt '{FilePath}' cannot be quantified by FlashLFQ: it is from a labeled search " +
                    $"(it has a '{_labelColumn}' column), and MaxQuant writes the masses of labeled peptides without the label.");
            return records.Where(record => record.IsIdentifiedByMsms);
        }

        /// <summary>Pairs each raw file name (no extension) with one of <paramref name="fullFilePath"/>.</summary>
        /// <exception cref="FileNotFoundException">The file does not exist.</exception>
        /// <exception cref="MzLibException">The file cannot be read, as <see cref="LoadResults"/>.</exception>
        public Dictionary<string, string> FileNameToFilePath(List<string> fullFilePath) =>
            RunFileMatcher.Match(Loaded().Select(record => record.FileName), fullFilePath);

        /// <exception cref="NotSupportedException">Always.</exception>
        public override void WriteResults(string outputPath) =>
            throw new NotSupportedException("Writing MaxQuant's evidence.txt is not supported; MaxQuantEvidenceFile only reads it.");

        /// <summary>
        /// The records, loading them when none are held and the path has not been read, so a wrong path is not silently empty
        /// and a table with no rows is not taken for one not yet loaded.
        /// </summary>
        private List<MaxQuantEvidence> Loaded()
        {
            var records = Results;
            if (records.Count > 0 || string.IsNullOrEmpty(FilePath) || _loadedPath == FilePath)
                return records;
            LoadResults();
            return Results;
        }
    }
}
