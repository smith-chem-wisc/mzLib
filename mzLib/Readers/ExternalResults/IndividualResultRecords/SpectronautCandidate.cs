using CsvHelper.Configuration.Attributes;

namespace Readers
{
    /// <summary>
    /// One row of a Spectronaut candidates table (<c>&lt;analysis&gt;_candidates.tsv</c>, or tab text named <c>.xls</c>):
    /// the differential-abundance test of one group in one comparison of two conditions. Spectronaut writes it beside
    /// its reports when an analysis compares conditions.
    /// <para>
    /// The ratio is the numerator condition over the denominator one: in comparison <c>RF / Old</c>, a positive
    /// <see cref="AvgLog2Ratio"/> means more in RF. The q-value is Spectronaut's, by default corrected over
    /// all the table's comparisons together, not within one (see <see cref="QValue"/>).
    /// </para>
    /// <para>
    /// No threshold is applied here. The table may still not hold every group tested: Spectronaut can export its
    /// candidates grid filtered by q-value and log2 ratio.
    /// </para>
    /// <para>
    /// Spectronaut's own columns, un-prefixed, with spaces, <c>#</c> and <c>%</c>. Every column but the core (the
    /// comparison, the group, the average log2 ratio, the p-value and the q-value) is optional.
    /// </para>
    /// </summary>
    public class SpectronautCandidate
    {
        /// <summary>The comparison as written, numerator first: <c>RF / Old</c>.</summary>
        [Name("Comparison (group1/group2)")] public string Comparison { get; set; } = "";

        /// <summary>
        /// The entity tested, as written: a protein group (<c>P0C0S6;Q3THW5</c>), or a precursor or PTM site when the
        /// analysis groups by those. It usually equals <see cref="ProteinGroups"/>, but can repeat an id the protein
        /// groups list once (<c>P05784;P05784</c> in MSV000096226).
        /// </summary>
        [Name("Group")] public string Group { get; set; } = "";

        /// <summary>The group's protein ids, <c>;</c>-separated.</summary>
        [Name("ProteinGroups")] [Optional] public string? ProteinGroups { get; set; }

        /// <summary>
        /// The modification tested (<c>Phospho (STY)</c>), as written, when the analysis groups by PTM site; null otherwise.
        /// <see cref="Group"/> does not name it: its last number is only an index within the analysis.
        /// </summary>
        [Name("PTM.ModificationTitle")] [Optional] public string? ModificationTitle { get; set; }

        /// <summary>The mean log2 ratio, numerator over denominator.</summary>
        [Name("AVG Log2 Ratio")] [TypeConverter(typeof(SpectronautNullableDoubleConverter))]
        public double? AvgLog2Ratio { get; set; }

        [Name("Absolute AVG Log2 Ratio")] [Optional] [TypeConverter(typeof(SpectronautNullableDoubleConverter))]
        public double? AbsoluteAvgLog2Ratio { get; set; }

        [Name("Pvalue")] [TypeConverter(typeof(SpectronautNullableDoubleConverter))]
        public double? PValue { get; set; }

        /// <summary>
        /// The p-value corrected for multiple testing, as Spectronaut wrote it. By default Spectronaut corrects over all
        /// comparisons together, so the rows of one comparison below 0.05 are not at a 5% FDR for that comparison. With its
        /// Group-Wise Testing Correction setting on, it corrects within each comparison; the table does not say which.
        /// </summary>
        [Name("Qvalue")] [TypeConverter(typeof(SpectronautNullableDoubleConverter))]
        public double? QValue { get; set; }

        /// <summary>How many ratios the average was taken over.</summary>
        [Name("# of Ratios")] [Optional] [TypeConverter(typeof(SpectronautNullableIntConverter))]
        public int? NumberOfRatios { get; set; }

        [Name("UniProtIds")] [Optional] public string? UniProtIds { get; set; }
        [Name("Genes")] [Optional] public string? Genes { get; set; }
        [Name("ProteinDescriptions")] [Optional] public string? ProteinDescriptions { get; set; }
        [Name("ProteinNames")] [Optional] public string? ProteinNames { get; set; }

        [Name("# Unique Total Peptides")] [Optional] [TypeConverter(typeof(SpectronautNullableIntConverter))]
        public int? UniqueTotalPeptides { get; set; }

        /// <summary>The change as a percentage of the denominator: (<see cref="Ratio"/> - 1) x 100.</summary>
        [Name("% Change")] [Optional] [TypeConverter(typeof(SpectronautNullableDoubleConverter))]
        public double? PercentChange { get; set; }

        /// <summary>The ratio, numerator over denominator: 2 to the <see cref="AvgLog2Ratio"/>.</summary>
        [Name("Ratio")] [Optional] [TypeConverter(typeof(SpectronautNullableDoubleConverter))]
        public double? Ratio { get; set; }

        /// <summary>The numerator condition: <c>RF</c> in <c>RF / Old</c>.</summary>
        [Name("Condition Numerator")] [Optional] public string? ConditionNumerator { get; set; }

        /// <summary>The denominator condition, the one the ratio is relative to: <c>Old</c> in <c>RF / Old</c>.</summary>
        [Name("Condition Denominator")] [Optional] public string? ConditionDenominator { get; set; }

        /// <summary>
        /// GO terms as written, joined with commas. Kept whole: some GO term names hold a comma of their own
        /// ("transferase activity, transferring acyl groups"), so the cell cannot be split safely.
        /// </summary>
        [Name("GO Cellular Component")] [Optional] public string? GoCellularComponent { get; set; }

        [Name("GO Molecular Function")] [Optional] public string? GoMolecularFunction { get; set; }
        [Name("GO Biological Process")] [Optional] public string? GoBiologicalProcess { get; set; }

        /// <summary>
        /// The group's distinct proteins, in order, from ProteinGroups (or Group when that is absent, blank or <c>NaN</c>).
        /// </summary>
        [Ignore] public IReadOnlyList<string> Members => _members ??= SpectronautReports.Members(SpectronautReports.Stated(ProteinGroups) ?? Group);
        [Ignore] private IReadOnlyList<string>? _members;

        /// <summary>
        /// One value per member of <see cref="Members"/> from one of this row's <c>;</c>-list columns (for example
        /// <see cref="Genes"/>), or null when the cell is blank or <c>NaN</c>, or the list cannot be attributed.
        /// </summary>
        public IReadOnlyList<string?>? PerMember(string? list) =>
            SpectronautReports.PerMember(SpectronautReports.Stated(list), Members.Count);
    }
}
