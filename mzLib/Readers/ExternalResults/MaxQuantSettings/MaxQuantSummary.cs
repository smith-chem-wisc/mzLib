using System.Globalization;
using MzLibUtil;

namespace Readers
{
    /// <summary>
    /// MaxQuant's summary.txt: one row per raw file, then, when experiments were set, one row per experiment, then a Total
    /// row. Each raw-file row carries its search settings: the enzyme (Protease before MaxQuant 1.4), the variable
    /// modifications, the fixed modifications (from 1.6.17), the multiplicity and the labels.
    /// </summary>
    /// <remarks>
    /// <para>
    /// MaxQuant writes the column Experiment only when experiments were set. An experiment row repeats the experiment's
    /// name in Raw file and leaves Experiment blank, so <see cref="Read"/> tells the kinds apart: a row whose Raw file is
    /// an experiment some earlier row names, with Experiment blank, is an experiment row. Column names are matched
    /// case-insensitively. Measured on 13 summary.txt files, MaxQuant 1.2.2.5 to 2.6.5.0.
    /// </para>
    /// <para>
    /// The settings are given as MaxQuant writes them, without interpretation: a design (which run is which sample) is
    /// for the callers, such as <c>SampleEvidenceExtractor</c>, to decide.
    /// </para>
    /// </remarks>
    public sealed class MaxQuantSummary
    {
        private MaxQuantSummary(string filePath, IReadOnlyList<string> columns, List<MaxQuantSummaryRow> rawFiles,
            List<MaxQuantSummaryRow> experiments, MaxQuantSummaryRow? total)
        {
            FilePath = filePath;
            Columns = columns;
            RawFiles = rawFiles;
            Experiments = experiments;
            Total = total;
        }

        public string FilePath { get; }

        /// <summary>The header, as written.</summary>
        public IReadOnlyList<string> Columns { get; }

        /// <summary>True when the file has an Experiment column: MaxQuant leaves it out when no experiment was set.</summary>
        public bool HasExperimentColumn => Columns.Contains("Experiment", StringComparer.OrdinalIgnoreCase);

        /// <summary>One row per raw file, in file order.</summary>
        public IReadOnlyList<MaxQuantSummaryRow> RawFiles { get; }

        /// <summary>One row per experiment, in file order; empty when no experiment was set.</summary>
        public IReadOnlyList<MaxQuantSummaryRow> Experiments { get; }

        /// <summary>The Total row, or null when the file has none.</summary>
        public MaxQuantSummaryRow? Total { get; }

        /// <exception cref="FileNotFoundException">The file does not exist.</exception>
        /// <exception cref="MzLibException">The file is empty, has no Raw file column, or cannot be read; the message names it.</exception>
        public static MaxQuantSummary Read(string filePath)
        {
            var (header, rows) = MaxQuantSettingsText.ReadTable(filePath, "MaxQuant summary.txt");
            var index = MaxQuantSettingsText.Index(header);
            if (!index.ContainsKey("raw file"))
                throw new MzLibException($"MaxQuant summary.txt '{filePath}' has no Raw file column.");

            var all = rows.Select(cells => new MaxQuantSummaryRow(cells, index)).ToList();
            var named = new HashSet<string>(StringComparer.Ordinal);
            var rawFiles = new List<MaxQuantSummaryRow>();
            var experiments = new List<MaxQuantSummaryRow>();
            MaxQuantSummaryRow? total = null;
            foreach (var row in all)
            {
                if (row.Name.Equals("Total", StringComparison.OrdinalIgnoreCase))
                    total = row;
                else if (row.Experiment == "" && named.Contains(row.Name))
                    experiments.Add(row);
                else
                {
                    rawFiles.Add(row);
                    if (!string.IsNullOrEmpty(row.Experiment))
                        named.Add(row.Experiment);
                }
            }

            return new MaxQuantSummary(filePath, header, rawFiles, experiments, total);
        }
    }

    /// <summary>A row of summary.txt: a raw file, an experiment, or the Total.</summary>
    public sealed class MaxQuantSummaryRow
    {
        private readonly string[] _cells;
        private readonly IReadOnlyDictionary<string, int> _index;

        internal MaxQuantSummaryRow(string[] cells, IReadOnlyDictionary<string, int> index)
        {
            _cells = cells;
            _index = index;
        }

        /// <summary>
        /// The cell of <paramref name="column"/>, matched case-insensitively: null when the file has no such column,
        /// empty when the cell is blank.
        /// </summary>
        public string? this[string column] =>
            _index.TryGetValue(MaxQuantSettingsText.Normalize(column), out int i) ? (i < _cells.Length ? _cells[i] : "") : null;

        /// <summary>The Raw file cell: the raw file's name without extension, an experiment's name, or Total.</summary>
        public string Name => this["Raw file"] ?? "";

        /// <summary>The experiment: null when the file has no Experiment column, empty when the cell is blank.</summary>
        public string? Experiment => this["Experiment"];

        /// <summary>The fraction as written (32767, MaxQuant's "no fraction", included); null when absent or blank.</summary>
        public int? Fraction => Integer(this["Fraction"]);

        /// <summary>The enzyme, from Enzyme (MaxQuant 1.4 on) or Protease (1.2, 1.3).</summary>
        public string? Enzyme => Stated(this["Enzyme"] ?? this["Protease"]);

        /// <summary>Specific, Semispecific, Unspecific, ...; from MaxQuant 1.4.</summary>
        public string? EnzymeMode => Stated(this["Enzyme mode"]);

        /// <summary>The variable modifications, by MaxQuant name (<c>Oxidation (M)</c>).</summary>
        public IReadOnlyList<string> VariableModifications => List(this["Variable modifications"]);

        /// <summary>The fixed modifications: written from MaxQuant 1.6.17, blank in 1.2 and 1.3, absent between.</summary>
        public IReadOnlyList<string> FixedModifications => List(this["Fixed modifications"]);

        public int? Multiplicity => Integer(this["Multiplicity"]);

        public int? MaxMissedCleavages => Integer(this["Max. missed cleavages"]);

        /// <summary>
        /// The label set of each channel, Labels0, Labels1, ...: one <c>;</c>-list of label names each
        /// (<c>DimethLys4;DimethNter4</c>), empty for an unlabelled channel.
        /// </summary>
        public IReadOnlyList<IReadOnlyList<string>> Labels
        {
            get
            {
                var labels = new List<IReadOnlyList<string>>();
                for (int channel = 0; this[$"Labels{channel}"] is { } cell; channel++)
                    labels.Add(List(cell));
                return labels;
            }
        }

        private static string? Stated(string? cell) => string.IsNullOrWhiteSpace(cell) ? null : cell.Trim();

        private static int? Integer(string? cell) =>
            int.TryParse(cell, NumberStyles.Integer, CultureInfo.InvariantCulture, out int value) ? value : null;

        private static IReadOnlyList<string> List(string? cell) =>
            string.IsNullOrWhiteSpace(cell) ? [] : cell.Split(';', StringSplitOptions.RemoveEmptyEntries | StringSplitOptions.TrimEntries);
    }
}
