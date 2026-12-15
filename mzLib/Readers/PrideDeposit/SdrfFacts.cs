namespace Readers
{
    /// <summary>
    /// What a deposit's SDRF says that PRIDE's portal asks for again (species, tissue, cell type, disease, instrument,
    /// modifications, quantification), and what in it a deposit should not carry as it is (<c>not available</c> sample
    /// cells, a development build's version). Read from the SDRF's own cells: a term cell gives its name, a free-text
    /// cell its text.
    /// </summary>
    internal sealed class SdrfFacts
    {
        public const string DataFileColumn = "comment[data file]";
        private const string NotAvailable = "not available";

        public string FileName { get; private init; } = "";
        public IReadOnlyList<string> Organisms { get; private init; } = Array.Empty<string>();
        public IReadOnlyList<string> OrganismParts { get; private init; } = Array.Empty<string>();
        public IReadOnlyList<string> CellTypes { get; private init; } = Array.Empty<string>();
        public IReadOnlyList<string> Diseases { get; private init; } = Array.Empty<string>();
        public IReadOnlyList<string> Instruments { get; private init; } = Array.Empty<string>();
        public IReadOnlyList<string> AcquisitionMethods { get; private init; } = Array.Empty<string>();
        public IReadOnlyList<string> Labels { get; private init; } = Array.Empty<string>();

        /// <summary>Each modification, as the SDRF names it: (name, accession), in first-seen order.</summary>
        public IReadOnlyList<(string Name, string Accession)> Modifications { get; private init; } = Array.Empty<(string, string)>();

        /// <summary>The software that wrote the SDRF, its name and version (<c>VV</c>), from <c>comment[software]</c>.</summary>
        public string? Software { get; private init; }
        public string? SoftwareVersion { get; private init; }

        public IReadOnlyList<string> DataFiles { get; private init; } = Array.Empty<string>();

        /// <summary>Each <c>characteristics[...]</c> column with <c>not available</c> cells, and how many.</summary>
        public IReadOnlyList<(string Column, int Count)> NotAvailableCells { get; private init; } = Array.Empty<(string, int)>();

        /// <summary>The facts of the SDRF named <paramref name="fileName"/> in <paramref name="folder"/>, or null for none.</summary>
        public static SdrfFacts? Read(string folder, string? fileName)
        {
            if (fileName == null) return null;
            var document = new SdrfDocument(Path.Combine(folder, fileName));
            document.LoadResults();
            var rows = document.Results;
            var header = document.Header;

            List<string> Values(string column) => rows.SelectMany(r => r.All(column)).Select(Text)
                .Where(v => v.Length > 0).Distinct(StringComparer.OrdinalIgnoreCase).ToList();

            var modifications = new List<(string, string)>();
            foreach (string cell in rows.SelectMany(r => r.All("comment[modification parameters]")))
            {
                if (!SdrfCell.TryParseTerm(cell, out var term)) continue;
                var mod = (term.Name, term.Accession);
                if (!modifications.Contains(mod)) modifications.Add(mod);
            }

            string? software = null, version = null;
            foreach (string cell in rows.SelectMany(r => r.All("comment[software]")))
            {
                var pairs = SdrfCell.ParseKeyValues(cell);
                if (pairs.TryGetValue("NT", out var name)) software ??= name;
                if (pairs.TryGetValue("VV", out var vv)) version ??= vv;
            }

            var notAvailable = header.Where(c => c.StartsWith("characteristics[", StringComparison.OrdinalIgnoreCase)).Distinct()
                .Select(c => (Column: c, Count: rows.Sum(r => r.All(c).Count(v => v.Trim().Equals(NotAvailable, StringComparison.OrdinalIgnoreCase)))))
                .Where(p => p.Count > 0)
                .ToList();

            return new SdrfFacts
            {
                FileName = fileName,
                Organisms = Values("characteristics[organism]"),
                OrganismParts = Values("characteristics[organism part]"),
                CellTypes = Values("characteristics[cell type]"),
                Diseases = Values("characteristics[disease]"),
                Instruments = Values("comment[instrument]"),
                AcquisitionMethods = Values("comment[proteomics data acquisition method]"),
                Labels = Values("comment[label]"),
                Modifications = modifications,
                Software = software,
                SoftwareVersion = version,
                DataFiles = Values(DataFileColumn),
                NotAvailableCells = notAvailable,
            };
        }

        /// <summary>A cell as text: a term's name (else its accession), or the free text, trimmed.</summary>
        private static string Text(string cell)
        {
            if (SdrfCell.TryParseTerm(cell, out var term))
                return string.IsNullOrEmpty(term.Name) ? term.Accession : term.Name;
            return (cell ?? "").Trim();
        }
    }
}
