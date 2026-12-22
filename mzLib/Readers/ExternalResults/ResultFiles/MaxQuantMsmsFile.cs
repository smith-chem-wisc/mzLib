using MzLibUtil;

namespace Readers
{
    /// <summary>
    /// MaxQuant's msms.txt: every peptide-spectrum match of a search, decoys included, one per row. Detected by its header,
    /// whatever its name (authors rename tables in deposits): Raw file, Modified sequence, Scan number and Evidence ID.
    /// </summary>
    /// <remarks>
    /// <para>
    /// Read from MaxQuant 1.2 to 2.6: columns are matched by name, case-insensitively, and the renames take both names.
    /// A decoy is a row whose Reverse is <c>+</c>; from MaxQuant 1.5.3.30 its Proteins is empty.
    /// </para>
    /// <para>
    /// msms.txt can be several GB. <see cref="ResultFile{TResult}.Results"/> holds every row, without the fragment lists;
    /// <see cref="EnumerateRecords"/> reads the rows one at a time and holds none.
    /// </para>
    /// </remarks>
    public class MaxQuantMsmsFile : ResultFile<MaxQuantMsms>
    {
        private static readonly string[] Core = ["raw file", "scan number", "sequence", "modified sequence", "charge", "score", "evidence id"];

        public override SupportedFileType FileType => SupportedFileType.MaxQuantMsms;
        public override Software Software { get; set; }

        public MaxQuantMsmsFile(string filePath) : base(filePath, Software.MaxQuant) { }

        /// <summary>
        /// Constructor used to initialize from the factory method
        /// </summary>
        public MaxQuantMsmsFile() : base()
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
                return record;
            }).ToList();
        }

        /// <summary>The rows, read one at a time as they are enumerated; nothing is kept.</summary>
        /// <exception cref="FileNotFoundException">The file does not exist.</exception>
        /// <exception cref="MzLibException">As <see cref="LoadResults"/>, thrown while enumerating.</exception>
        public IEnumerable<MaxQuantMsms> EnumerateRecords() =>
            MaxQuantTables.Enumerate<MaxQuantMsms>(FilePath, MaxQuantTable.Msms, Core);

        /// <exception cref="NotSupportedException">Always.</exception>
        public override void WriteResults(string outputPath) =>
            throw new NotSupportedException("Writing MaxQuant's msms.txt is not supported; MaxQuantMsmsFile only reads it.");
    }
}
