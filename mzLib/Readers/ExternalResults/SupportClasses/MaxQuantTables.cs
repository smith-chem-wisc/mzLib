using System.Globalization;
using CsvHelper;
using CsvHelper.Configuration;
using CsvHelper.TypeConversion;
using MzLibUtil;

namespace Readers
{
    /// <summary>The MaxQuant tables mzLib reads, told apart by their headers.</summary>
    internal enum MaxQuantTable
    {
        None,
        Msms,
        Evidence,
    }

    /// <summary>
    /// What the MaxQuant table readers share: the CsvHelper configuration, the header sniff, the failure contract and the
    /// cell converters.
    /// </summary>
    /// <remarks>
    /// <para>
    /// MaxQuant writes tab-separated text with CRLF and never quotes a cell. Its column names change case between
    /// versions (<c>Raw File</c> in 1.2.2.5, <c>Raw file</c> later; <c>Mass Error [ppm]</c> to 1.5.7, <c>Mass error
    /// [ppm]</c> after) and differ between tables of one version (<c>Gene Names</c> in msms.txt, <c>Gene names</c> in
    /// evidence.txt). So columns are matched by name, case-insensitively, wherever they stand; the true renames take
    /// both names. MaxQuant 2.4.2.0 starts its tables with a byte-order mark.
    /// </para>
    /// <para>
    /// Measured on 33 msms.txt and 34 evidence.txt headers of 27 MaxQuant versions, 1.2.2.5 to 2.6.5.0, from PRIDE.
    /// </para>
    /// </remarks>
    internal static class MaxQuantTables
    {
        internal static CsvConfiguration Configuration => new(CultureInfo.InvariantCulture)
        {
            Delimiter = "\t",
            HasHeaderRecord = true,
            IgnoreBlankLines = true,
            Mode = CsvMode.NoEscape,
            BadDataFound = null,
            PrepareHeaderForMatch = args => Normalize(args.Header),
        };

        /// <summary>A column name as it is matched: trimmed, without a byte-order mark, lower case.</summary>
        internal static string Normalize(string name) => name.Trim().TrimStart('\uFEFF').ToLowerInvariant();

        /// <summary>The first line's column names, normalized. Empty for an empty file.</summary>
        internal static HashSet<string> ReadHeader(string filePath)
        {
            using var stream = new FileStream(filePath, FileMode.Open, FileAccess.Read, FileShare.ReadWrite);
            using var reader = new StreamReader(stream);
            string line = reader.ReadLine() ?? "";
            return line.Length == 0 ? [] : line.Split('\t').Select(Normalize).ToHashSet(StringComparer.Ordinal);
        }

        /// <summary>
        /// The table a header belongs to. msms.txt names the evidence row it belongs to and the spectrum's scan number;
        /// evidence.txt names its MS/MS spectra and its razor protein, and has no scan number of its own.
        /// </summary>
        internal static MaxQuantTable Sniff(IReadOnlySet<string> header)
        {
            if (header.Contains("raw file") && header.Contains("modified sequence") && header.Contains("scan number")
                && header.Contains("evidence id"))
                return MaxQuantTable.Msms;
            if (header.Contains("raw file") && header.Contains("modified sequence") && header.Contains("ms/ms ids")
                && header.Contains("leading razor protein") && !header.Contains("scan number"))
                return MaxQuantTable.Evidence;
            return MaxQuantTable.None;
        }

        internal static string Describe(MaxQuantTable table) => table switch
        {
            MaxQuantTable.Msms => "MaxQuant msms.txt",
            MaxQuantTable.Evidence => "MaxQuant evidence.txt",
            _ => "file no MaxQuant reader recognizes",
        };

        /// <summary>
        /// The records of a MaxQuant table, one at a time. A missing file throws <see cref="FileNotFoundException"/>. An
        /// empty file, another table, a missing core column or a cell that cannot be read throws
        /// <see cref="MzLibException"/> naming the file. The file is read as it is enumerated.
        /// </summary>
        /// <param name="core">The normalized names of the columns the record cannot do without.</param>
        internal static IEnumerable<T> Enumerate<T>(string filePath, MaxQuantTable expected, IReadOnlyList<string> core)
        {
            string what = Describe(expected);
            if (!File.Exists(filePath))
                throw new FileNotFoundException($"{what} not found: '{filePath}'", filePath);

            return Records();

            IEnumerable<T> Records()
            {
                StreamReader reader;
                try
                {
                    var header = ReadHeader(filePath);
                    if (header.Count == 0)
                        throw new MzLibException($"{what} '{filePath}' is empty.");
                    var table = Sniff(header);
                    if (table != expected)
                        throw new MzLibException($"'{filePath}' is not a {what}: its header is that of a {Describe(table)}.");
                    var missing = core.Where(column => !header.Contains(column)).ToList();
                    if (missing.Count > 0)
                        throw new MzLibException($"{what} '{filePath}' has no {string.Join(", ", missing)} column.");

                    reader = new StreamReader(new FileStream(filePath, FileMode.Open, FileAccess.Read, FileShare.ReadWrite));
                }
                catch (Exception e) when (e is not MzLibException)
                {
                    throw new MzLibException($"Could not read {what} '{filePath}': {e.Message}", e);
                }

                using (reader)
                {
                    using var csv = new CsvReader(reader, Configuration);
                    using var records = csv.GetRecords<T>().GetEnumerator();
                    while (true)
                    {
                        try
                        {
                            if (!records.MoveNext())
                                yield break;
                        }
                        catch (Exception e) when (e is not MzLibException)
                        {
                            throw new MzLibException($"Could not read {what} '{filePath}': {e.Message}", e);
                        }

                        yield return records.Current;
                    }
                }
            }
        }

        /// <summary>
        /// True when a numeric cell holds no number: blank, or text with no digit. MaxQuant writes NaN in its machine's
        /// culture, so a French machine writes <c>Non numérique</c> (PXD005035, 18,098 cells); 1.2 and 1.3 write
        /// <c>Infinity</c> in ratio columns. A cell with a digit that does not parse is an error, not a missing value.
        /// </summary>
        internal static bool HoldsNoNumber(string? text) => string.IsNullOrWhiteSpace(text) || !text.Any(char.IsAsciiDigit);

        /// <summary>A <c>;</c>-list cell's entries, trimmed, empty ones dropped.</summary>
        internal static IReadOnlyList<string> SplitList(string? cell) =>
            string.IsNullOrWhiteSpace(cell) ? [] : cell.Split(';', StringSplitOptions.RemoveEmptyEntries | StringSplitOptions.TrimEntries);
    }

    /// <summary>A MaxQuant number in invariant culture; null when the cell holds none (blank, NaN in any culture).</summary>
    internal class MaxQuantDoubleConverter : DefaultTypeConverter
    {
        public override object? ConvertFromString(string? text, IReaderRow row, MemberMapData memberMapData)
        {
            if (MaxQuantTables.HoldsNoNumber(text)) return null;
            return double.TryParse(text, NumberStyles.Float, CultureInfo.InvariantCulture, out double value)
                ? value
                : base.ConvertFromString(text, row, memberMapData);
        }
    }

    /// <summary>A MaxQuant whole number; null when the cell holds none.</summary>
    internal class MaxQuantIntConverter : DefaultTypeConverter
    {
        public override object? ConvertFromString(string? text, IReaderRow row, MemberMapData memberMapData)
        {
            if (MaxQuantTables.HoldsNoNumber(text)) return null;
            return int.TryParse(text, NumberStyles.Integer, CultureInfo.InvariantCulture, out int value)
                ? value
                : base.ConvertFromString(text, row, memberMapData);
        }
    }

    /// <summary>
    /// A <c>;</c>-list of ids, kept as written; null when the cell holds none. An entry that is not a whole number fails the
    /// read, so the list can be parsed later without a bare FormatException.
    /// </summary>
    internal class MaxQuantIdListConverter : DefaultTypeConverter
    {
        public override object? ConvertFromString(string? text, IReaderRow row, MemberMapData memberMapData)
        {
            if (MaxQuantTables.HoldsNoNumber(text)) return null;
            foreach (string id in MaxQuantTables.SplitList(text))
                if (!int.TryParse(id, NumberStyles.Integer, CultureInfo.InvariantCulture, out _))
                    throw new FormatException($"'{id}' in {memberMapData.Names.FirstOrDefault()} is not an id");
            return text;
        }
    }

    /// <summary>A MaxQuant flag column (Reverse, Potential contaminant): <c>+</c> is true, blank is false.</summary>
    internal class MaxQuantFlagConverter : DefaultTypeConverter
    {
        public override object? ConvertFromString(string? text, IReaderRow row, MemberMapData memberMapData) =>
            string.IsNullOrWhiteSpace(text) ? false
            : text.Trim() == "+" ? true
            : base.ConvertFromString(text, row, memberMapData);
    }
}
