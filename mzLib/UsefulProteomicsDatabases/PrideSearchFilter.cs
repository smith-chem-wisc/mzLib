using System;
using System.Collections.Generic;
using System.Linq;
using System.Text.RegularExpressions;

namespace UsefulProteomicsDatabases
{
    /// <summary>
    /// A field PRIDE's project search filters on. Each was measured to filter exactly to its facet's count (2026-12-22).
    /// PRIDE's <c>updatedDate</c> is left out because it is a facet that does not filter: it matches nothing.
    /// </summary>
    public enum PrideSearchField
    {
        /// <summary>The analysis software, e.g. "MaxQuant".</summary>
        Software,
        /// <summary>A submitter keyword, e.g. "Proteomics". The free-text search is the keyword argument, not this.</summary>
        Keyword,
        /// <summary>The experiment type, e.g. "Shotgun proteomics". DIA is spread over several: "Data-independent acquisition", "SWATH MS", "diaPASEF" and others.</summary>
        ExperimentType,
        /// <summary>A PRIDE project tag, e.g. "Biological".</summary>
        ProjectTag,
        /// <summary>The disease, e.g. "Alzheimer's disease".</summary>
        Disease,
        /// <summary>The year of submission, e.g. "2025".</summary>
        SubmissionYear,
        /// <summary>The submission type: "COMPLETE", "PARTIAL" or "PRIDE".</summary>
        SubmissionType,
        /// <summary>The instrument model, e.g. "Q Exactive". A project's instruments are not necessarily each of its files'.</summary>
        Instrument,
        /// <summary>Another resource the project links to, e.g. "GWAS_Catalog".</summary>
        OtherOmicsLink,
        /// <summary>The quantification method, e.g. "TMT".</summary>
        QuantificationMethod,
        /// <summary>The organism, with its common name where PRIDE gives one, e.g. "Homo sapiens (human)".</summary>
        Organism,
        /// <summary>The organism part, e.g. "Liver".</summary>
        OrganismPart,
        /// <summary>The year of publication in PRIDE, e.g. "2025".</summary>
        PublicationYear,
        /// <summary>
        /// The acquisition method PRIDE's run QC found in the data, e.g. "Data-independent acquisition" or "Not determined". Only projects PRIDE
        /// has run its QC on have one (10,555 of about 43,400 on 2026-12-22), so filtering on it leaves the others out.
        /// </summary>
        QcAcquisitionMethod,
        /// <summary>The MS2 resolution PRIDE's run QC found: "High resolution", "Low resolution" or "Not determined". Only for projects with run QC, as <see cref="QcAcquisitionMethod"/>.</summary>
        QcMs2Resolution,
        /// <summary>Whether PRIDE has run its QC on the project: "Run QC available".</summary>
        QcAvailability,
    }

    /// <summary>
    /// Filters for <see cref="PrideArchiveClient.SearchProjectsAsync(string, PrideSearchFilter, int, System.Threading.CancellationToken)"/>.
    /// Immutable: each method returns a new filter.
    /// <code>
    /// var filter = new PrideSearchFilter()
    ///     .Where(PrideSearchField.Organism, "Homo sapiens (human)")
    ///     .WhereAny(PrideSearchField.ExperimentType, "SWATH MS", "diaPASEF");
    /// </code>
    /// </summary>
    /// <remarks>
    /// A project must satisfy every condition. Values are PRIDE's own labels, in any case; they are checked against PRIDE
    /// when the filter is used, because PRIDE itself reports no mistake. Find them with
    /// <see cref="PrideArchiveClient.GetProjectFacetsAsync"/>.
    /// </remarks>
    public sealed class PrideSearchFilter
    {
        /// <summary>PRIDE's names for the fields, used both in <c>filter=</c> and as the facets' keys.</summary>
        internal static readonly IReadOnlyDictionary<PrideSearchField, string> WireNames = new Dictionary<PrideSearchField, string>
        {
            [PrideSearchField.Software] = "softwares",
            [PrideSearchField.Keyword] = "keywords",
            [PrideSearchField.ExperimentType] = "experimentTypes",
            [PrideSearchField.ProjectTag] = "projectTags",
            [PrideSearchField.Disease] = "diseases",
            [PrideSearchField.SubmissionYear] = "submissionDate",
            [PrideSearchField.SubmissionType] = "submissionType",
            [PrideSearchField.Instrument] = "instruments",
            [PrideSearchField.OtherOmicsLink] = "otherOmicsLinks",
            [PrideSearchField.QuantificationMethod] = "quantificationMethods",
            [PrideSearchField.Organism] = "organisms",
            [PrideSearchField.OrganismPart] = "organismsPart",
            [PrideSearchField.PublicationYear] = "publicationDate",
            [PrideSearchField.QcAcquisitionMethod] = "qcAcquisitionMethods",
            [PrideSearchField.QcMs2Resolution] = "qcMs2Resolutions",
            [PrideSearchField.QcAvailability] = "qcAvailable",
        };

        /// <summary>The longest value sent, for the reason <see cref="PrideArchiveClient.MaxKeywordLength"/> gives.</summary>
        private const int MaxValueLength = PrideArchiveClient.MaxKeywordLength;

        // What PRIDE does not take literally in a value (measured 2026-12-22): a comma ends the clause, a plus is dropped,
        // "==" makes it ignore the whole filter and return every project, and * and ? are wildcards.
        private static readonly Regex NotLiteral = new(@"[,+*?]|==", RegexOptions.CultureInvariant);

        private readonly IReadOnlyList<(PrideSearchField Field, string Value)> _all;
        private readonly PrideSearchField _anyField;
        private readonly IReadOnlyList<string> _any;

        /// <summary>A filter with no conditions.</summary>
        public PrideSearchFilter() : this(Array.Empty<(PrideSearchField, string)>(), default, Array.Empty<string>()) { }

        private PrideSearchFilter(IReadOnlyList<(PrideSearchField, string)> all, PrideSearchField anyField, IReadOnlyList<string> any)
        {
            _all = all;
            _anyField = anyField;
            _any = any;
        }

        /// <summary>
        /// Adds a condition: the project has <paramref name="value"/> in <paramref name="field"/>. Two on the same field mean
        /// both values (a project with both instruments).
        /// </summary>
        /// <exception cref="ArgumentException">The value is null, blank or longer than PRIDE takes.</exception>
        /// <exception cref="ArgumentOutOfRangeException"><paramref name="field"/> is not a <see cref="PrideSearchField"/>.</exception>
        public PrideSearchFilter Where(PrideSearchField field, string value) =>
            new(_all.Append((field, Checked(field, value))).ToList(), _anyField, _any);

        /// <summary>
        /// Adds a condition: the project has at least one of <paramref name="values"/> in <paramref name="field"/>. PRIDE has
        /// no OR, so the search is run once per value and the results are merged; only one such condition is allowed.
        /// </summary>
        /// <exception cref="ArgumentException">No value is given, one is null, blank or longer than PRIDE takes, or the filter already has such a condition.</exception>
        /// <exception cref="ArgumentOutOfRangeException"><paramref name="field"/> is not a <see cref="PrideSearchField"/>.</exception>
        public PrideSearchFilter WhereAny(PrideSearchField field, params string[] values)
        {
            if (values == null || values.Length == 0)
                throw new ArgumentException("At least one value is required.", nameof(values));
            if (_any.Count > 0)
                throw new ArgumentException($"The filter already accepts any of several values for {_anyField}; only one field can.", nameof(field));
            return new PrideSearchFilter(_all, field,
                values.Select(v => Checked(field, v)).Distinct(StringComparer.OrdinalIgnoreCase).ToList());
        }

        /// <summary>True when the filter has no conditions.</summary>
        internal bool IsEmpty => _all.Count == 0 && _any.Count == 0;

        /// <summary>True when the filter takes several searches (<see cref="WhereAny"/> with more than one value).</summary>
        internal bool NeedsSeveralSearches => _any.Count > 1;

        /// <summary>Every distinct condition, for checking against PRIDE.</summary>
        internal IEnumerable<(PrideSearchField Field, string Value)> Conditions => _all.Concat(_any.Select(v => (_anyField, v)));

        /// <summary>The <c>filter=</c> value of each search to run, escaped: one, or one per <see cref="WhereAny"/> value.</summary>
        internal IReadOnlyList<string> Queries() => _any.Count == 0
            ? new[] { Join(_all) }
            : _any.Select(v => Join(_all.Append((_anyField, v)))).ToList();

        private static string Join(IEnumerable<(PrideSearchField Field, string Value)> conditions) =>
            string.Join(",", conditions.Select(c => Clause(c.Field, c.Value)));

        /// <summary>One <c>field==value</c> clause, escaped, with <c>?</c> for whatever PRIDE would not take literally.</summary>
        internal static string Clause(PrideSearchField field, string value) =>
            $"{WireNames[field]}=={Uri.EscapeDataString(AsSent(value))}";

        /// <summary>
        /// The value as it is sent. PRIDE's one-character wildcard stands in for each character it would not take literally,
        /// which is the only way to ask for "MS-GF+" or a label with a comma. The facets then show which labels it matched.
        /// </summary>
        internal static string AsSent(string value) => NotLiteral.Replace(value, m => new string('?', m.Length));

        /// <summary>Whether a label is one that <paramref name="value"/>, as sent, matches: PRIDE ignores case, and <c>?</c> is any one character.</summary>
        internal static bool Matches(string value, string label) =>
            Regex.IsMatch(label, "^" + Regex.Escape(AsSent(value)).Replace(@"\?", ".") + @"\z",
                RegexOptions.IgnoreCase | RegexOptions.CultureInvariant | RegexOptions.Singleline);

        private static string Checked(PrideSearchField field, string value)
        {
            if (!WireNames.ContainsKey(field))
                throw new ArgumentOutOfRangeException(nameof(field), field, "Not a PRIDE search field.");
            if (string.IsNullOrWhiteSpace(value))
                throw new ArgumentException($"The value for {field} is blank.", nameof(value));
            if (value.Length > MaxValueLength)
                throw new ArgumentException($"The value for {field} is {value.Length} characters; at most {MaxValueLength} are sent.", nameof(value));
            return value.Trim(); // PRIDE matches the spaces too, and no label starts or ends with one
        }
    }
}
