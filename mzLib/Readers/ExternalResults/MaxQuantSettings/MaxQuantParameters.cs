using MzLibUtil;

namespace Readers
{
    /// <summary>
    /// MaxQuant's parameters.txt: its settings as Parameter / Value rows, the version among them.
    /// </summary>
    /// <remarks>
    /// <para>
    /// Keys repeat (<c>Include contaminants</c> twice in every one of 85 files read, <c>Special AAs</c> and <c>Decoy mode</c>
    /// in many), so the file is a list of pairs, not a dictionary. parameters.txt holds no protease and no variable
    /// modifications in any version; those are in summary.txt and mqpar.xml (<see cref="MaxQuantSummary"/>,
    /// <see cref="MaxQuantRunConfiguration"/>). Fixed modifications are here up to MaxQuant 1.5 and in some 1.6 files.
    /// </para>
    /// <para>
    /// From MaxQuant 1.5 the file names its user and machine, and Fasta file is a local path: take care before
    /// publishing one.
    /// </para>
    /// </remarks>
    public sealed class MaxQuantParameters
    {
        private MaxQuantParameters(string filePath, IReadOnlyList<(string Parameter, string Value)> entries)
        {
            FilePath = filePath;
            Entries = entries;
        }

        public string FilePath { get; }

        /// <summary>Every row, in file order, repeats included.</summary>
        public IReadOnlyList<(string Parameter, string Value)> Entries { get; }

        /// <summary>The first value of <paramref name="parameter"/> (matched case-insensitively), or null when absent.</summary>
        public string? this[string parameter] => All(parameter).FirstOrDefault();

        /// <summary>Every value of <paramref name="parameter"/>, in file order.</summary>
        public IReadOnlyList<string> All(string parameter) =>
            Entries.Where(e => e.Parameter.Equals(parameter.Trim(), StringComparison.OrdinalIgnoreCase)).Select(e => e.Value).ToList();

        /// <summary>The MaxQuant version that wrote the file.</summary>
        public string? Version => this["Version"];

        /// <summary>The fixed modifications, when the file lists them (up to MaxQuant 1.5, and some 1.6).</summary>
        public IReadOnlyList<string> FixedModifications =>
            this["Fixed modifications"] is { } cell
                ? cell.Split(';', StringSplitOptions.RemoveEmptyEntries | StringSplitOptions.TrimEntries)
                : [];

        /// <exception cref="FileNotFoundException">The file does not exist.</exception>
        /// <exception cref="MzLibException">The file is empty, is not a Parameter / Value table, or cannot be read; the message names it.</exception>
        public static MaxQuantParameters Read(string filePath)
        {
            var (header, rows) = MaxQuantSettingsText.ReadTable(filePath, "MaxQuant parameters.txt");
            if (header.Count < 2 || MaxQuantSettingsText.Normalize(header[0]) != "parameter" || MaxQuantSettingsText.Normalize(header[1]) != "value")
                throw new MzLibException($"MaxQuant parameters.txt '{filePath}' does not start with a Parameter / Value header.");

            // A value is everything after the first tab
            return new MaxQuantParameters(filePath,
                rows.Select(cells => (cells[0].Trim(), cells.Length > 1 ? string.Join('\t', cells.Skip(1)) : "")).ToList());
        }
    }

    /// <summary>The text reading MaxQuant's settings tables share: tab-separated, CRLF, a byte-order mark in some versions.</summary>
    internal static class MaxQuantSettingsText
    {
        internal static string Normalize(string name) => name.Trim().TrimStart('\uFEFF').ToLowerInvariant();

        internal static IReadOnlyDictionary<string, int> Index(IReadOnlyList<string> header)
        {
            var index = new Dictionary<string, int>(StringComparer.Ordinal);
            for (int i = 0; i < header.Count; i++)
                index.TryAdd(Normalize(header[i]), i);
            return index;
        }

        /// <summary>The header and the data rows of a tab-separated table, blank lines skipped.</summary>
        internal static (IReadOnlyList<string> Header, List<string[]> Rows) ReadTable(string filePath, string what)
        {
            if (!File.Exists(filePath))
                throw new FileNotFoundException($"{what} not found: '{filePath}'", filePath);

            string[] lines;
            try
            {
                lines = File.ReadAllLines(filePath);
            }
            catch (Exception e) when (e is IOException or UnauthorizedAccessException)
            {
                throw new MzLibException($"Could not read {what} '{filePath}': {e.Message}", e);
            }

            var nonBlank = lines.Where(line => line.Length > 0).ToList();
            if (nonBlank.Count == 0)
                throw new MzLibException($"{what} '{filePath}' is empty.");

            var header = nonBlank[0].TrimStart('\uFEFF').Split('\t').Select(name => name.Trim()).ToArray();
            return (header, nonBlank.Skip(1).Select(line => line.Split('\t')).ToList());
        }
    }
}
