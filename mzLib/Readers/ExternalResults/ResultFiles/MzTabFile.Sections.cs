using System.Text.RegularExpressions;
using MzLibUtil;
using Omics;
using Omics.SequenceConversion;
using Readers.ExternalResults.IndividualResultRecords;

namespace Readers.ExternalResults.ResultFiles;

/// <summary>The protein (PRT) and peptide (PEP) sections of an mzTab 1.0 file.</summary>
public partial class MzTabFile
{
    private static readonly Regex BestScoreColumn = Indexed(@"best_search_engine_score\[(\d+)\]");
    private static readonly Regex RunScoreColumn = Indexed(@"search_engine_score\[(\d+)\]_ms_run\[(\d+)\]");
    private static readonly Regex PsmCountColumn = Indexed(@"num_psms_ms_run\[(\d+)\]");
    private static readonly Regex DistinctPeptideCountColumn = Indexed(@"num_peptides_distinct_ms_run\[(\d+)\]");
    private static readonly Regex UniquePeptideCountColumn = Indexed(@"num_peptides_unique_ms_run\[(\d+)\]");
    private static readonly Regex AssayAbundanceColumn = Indexed(@"(?:protein|peptide)_abundance_assay\[(\d+)\]");
    private static readonly Regex StudyVariableAbundanceColumn = Indexed(@"(?:protein|peptide)_abundance_study_variable\[(\d+)\]");
    private static readonly Regex StudyVariableStdevColumn = Indexed(@"(?:protein|peptide)_abundance_stdev_study_variable\[(\d+)\]");
    private static readonly Regex StudyVariableStdErrorColumn = Indexed(@"(?:protein|peptide)_abundance_std_error_study_variable\[(\d+)\]");

    private SectionRows<MzTabProtein>? _proteins;
    private SectionRows<MzTabPeptide>? _peptides;

    /// <summary>
    /// The protein section (PRT), one record per row, in file order. Only the proteins are built: reading ends where the
    /// peptide or PSM section begins, which the spec places after the proteins (all 44 surveyed files follow that order).
    /// Peptides written before the proteins are passed over; proteins written after the PSM header are not read.
    /// </summary>
    /// <exception cref="FileNotFoundException">The file does not exist.</exception>
    /// <exception cref="MzLibException">The file is mzTab-M or pre-1.0 mzTab, a row comes before its header, or the file
    /// could not be read.</exception>
    public IReadOnlyList<MzTabProtein> Proteins
    {
        get
        {
            var proteins = _proteins;
            if (proteins == null || proteins.Path != FilePath)
            {
                _proteins = proteins = new SectionRows<MzTabProtein>(FilePath, ReadSection(FilePath, "PRT", BuildProtein).Rows);
            }

            return proteins.Rows;
        }
    }

    /// <summary>
    /// The peptide section (PEP), one record per row, in file order. Only the peptides are built, and reading ends at the
    /// PSM header, as for <see cref="Proteins"/>.
    /// </summary>
    /// <exception cref="FileNotFoundException">The file does not exist.</exception>
    /// <exception cref="MzLibException">The file is mzTab-M or pre-1.0 mzTab, a row comes before its header, or the file
    /// could not be read.</exception>
    public IReadOnlyList<MzTabPeptide> Peptides
    {
        get
        {
            var peptides = _peptides;
            if (peptides == null || peptides.Path != FilePath)
            {
                var (rows, metadata) = ReadSection(FilePath, "PEP", BuildPeptide);
                PlaceModifications(rows, metadata);
                _peptides = peptides = new SectionRows<MzTabPeptide>(FilePath, rows);
            }

            return peptides.Rows;
        }
    }

    /// <summary>A section's rows and the path they were read from, in one object so that they are replaced together.</summary>
    private sealed record SectionRows<T>(string Path, IReadOnlyList<T> Rows);

    /// <summary>The rows of the PRT or PEP section, and the metadata. The other section's rows are not split or built.</summary>
    private static (List<T> Rows, MzTabMetadata Metadata) ReadSection<T>(string path, string wanted,
        Func<string[], SectionColumns, T> build)
    {
        using var reader = Open(path);
        var entries = new List<(string, string)>();
        var rows = new List<T>();
        MzTabMetadata? metadata = null;
        SectionColumns? columns = null;
        var headersSeen = new HashSet<string>();
        int lineNumber = 0;

        string? line;
        while ((line = ReadLine(reader, path)) != null)
        {
            lineNumber++;
            if (metadata == null)
            {
                if (MzTabMetadata.TryReadMetadataLine(line, entries, out bool endOfBlock) || !endOfBlock)
                {
                    continue;
                }

                metadata = Validated(new MzTabMetadata(entries), path);
            }

            int tab = line.IndexOf('\t');
            string prefix = (tab < 0 ? line : line[..tab]).Trim();
            switch (prefix)
            {
                case "PRH":
                case "PEH":
                    string section = prefix == "PRH" ? "PRT" : "PEP";
                    headersSeen.Add(section);
                    if (section == wanted)
                    {
                        columns = new SectionColumns(line.Split('\t'));
                    }
                    else if (columns != null)
                    {
                        return (rows, metadata);
                    }

                    break;
                case "PRT":
                case "PEP":
                    if (!headersSeen.Contains(prefix))
                    {
                        throw RowBeforeHeader(path, lineNumber, prefix, prefix == "PRT" ? "PRH" : "PEH");
                    }

                    if (prefix == wanted)
                    {
                        rows.Add(build(line.Split('\t'), columns!));
                    }

                    break;
                case "PSH":
                case "SMH":
                    return (rows, metadata);
            }
        }

        // A file that is all metadata is still checked as one
        return (rows, metadata ?? Validated(new MzTabMetadata(entries), path));
    }

    private static MzLibException RowBeforeHeader(string path, int lineNumber, string row, string header) =>
        new($"mzTab file '{path}', line {lineNumber}: a {row} row comes before the {header} header");

    private static MzTabProtein BuildProtein(string[] row, SectionColumns columns)
    {
        string accession = columns.Value(row, "accession") ?? "";
        var protein = new MzTabProtein
        {
            Accession = accession,
            Description = columns.Value(row, "description"),
            Taxid = Integer(columns.Value(row, "taxid")),
            Species = columns.Value(row, "species"),
            // OpenMS, quantms and MaxQuant list the protein itself too, and quantms's DIA converter joins the group with ';'
            AmbiguityMembers = SplitList(columns.Value(row, "ambiguity_members")).Where(member => member != accession).ToList(),
            NumberOfPsmsByRun = columns.Integers(row, PsmCountColumn),
            NumberOfDistinctPeptidesByRun = columns.Integers(row, DistinctPeptideCountColumn),
            NumberOfUniquePeptidesByRun = columns.Integers(row, UniquePeptideCountColumn),
            GoTerms = Split(columns.Value(row, "go_terms"), '|'),
            ProteinCoverage = Number(columns.Value(row, "protein_coverage")),
            IsDecoy = columns.DecoyColumn != null && columns.Value(row, columns.DecoyColumn) is { } decoy
                ? decoy == "1" || decoy.Equals("true", StringComparison.OrdinalIgnoreCase)
                : MzTabPsm.DecoyPrefixes.Any(prefix => accession.StartsWith(prefix, StringComparison.OrdinalIgnoreCase)),
        };
        FillShared(protein, row, columns);
        return protein;
    }

    /// <summary>The row's peptide, its modifications not placed yet: that takes every row (<see cref="PlaceModifications"/>).</summary>
    private static MzTabPeptide BuildPeptide(string[] row, SectionColumns columns)
    {
        string? retentionTime = columns.Value(row, "retention_time");
        var peptide = new MzTabPeptide
        {
            BaseSequence = columns.Value(row, "sequence") ?? "",
            Accession = columns.Value(row, "accession"),
            Unique = columns.Value(row, "unique") switch { "1" => true, "0" => false, _ => null },
            RetentionTimeText = retentionTime,
            RetentionTime = FirstRetentionTime(retentionTime),
            RetentionTimeWindow = columns.Value(row, "retention_time_window"),
            Charge = Integer(columns.Value(row, "charge")),
            MassToCharge = Number(columns.Value(row, "mass_to_charge")),
            SpectraRef = columns.Value(row, "spectra_ref"),
        };
        FillShared(peptide, row, columns);

        return peptide;
    }

    /// <summary>
    /// Places the peptides' modifications. The declared fixed modifications are added when no row of the file writes one,
    /// as the spec asks of PEP rows. When a row does, as OpenMS's and quantms's do, every row is taken as written: a
    /// fixed modification it does not list is not there.
    /// </summary>
    private static void PlaceModifications(List<MzTabPeptide> peptides, MzTabMetadata metadata)
    {
        var lookup = new UnimodModificationLookup();
        var placed = new Dictionary<(string, string), MzTabModifications.Placed>();
        bool addFixedModifications = metadata.FixedModifications.Count > 0;
        foreach (var peptide in peptides.Where(p => p.BaseSequence.Length > 0))
        {
            var key = (peptide.BaseSequence, peptide.Modifications ?? "");
            if (!placed.ContainsKey(key))
            {
                var asWritten = MzTabModifications.Place(peptide.Modifications, peptide.BaseSequence, metadata, lookup,
                    addFixedModifications: false);
                placed.Add(key, asWritten);
                addFixedModifications = addFixedModifications
                    && !MzTabModifications.HoldsAFixedModification(asWritten.Mods, peptide.BaseSequence, metadata, lookup);
            }
        }

        if (addFixedModifications)
        {
            foreach (var (sequence, modifications) in placed.Keys.ToList())
            {
                placed[(sequence, modifications)] = MzTabModifications.Place(modifications, sequence, metadata, lookup,
                    addFixedModifications: true);
            }
        }

        foreach (var peptide in peptides)
        {
            if (peptide.BaseSequence.Length == 0)
            {
                peptide.UnresolvedModifications =
                    [new MzTabUnresolvedModification(peptide.Modifications ?? "", "the row has no sequence")];
                continue;
            }

            var (mods, unresolved) = placed[(peptide.BaseSequence, peptide.Modifications ?? "")];
            peptide.AllModsOneIsNterminus = new Dictionary<int, Omics.Modifications.Modification>(mods);
            peptide.UnresolvedModifications = unresolved;
            peptide.FullSequence = unresolved.Count == 0
                ? IBioPolymerWithSetMods.DetermineFullSequence(peptide.BaseSequence, peptide.AllModsOneIsNterminus)
                : "";
        }
    }

    private static void FillShared(MzTabSectionRecord record, string[] row, SectionColumns columns)
    {
        record.Database = columns.Value(row, "database");
        record.DatabaseVersion = columns.Value(row, "database_version");
        record.SearchEngines = MzTabCvParam.ParseList(columns.Value(row, "search_engine"));
        record.BestSearchEngineScores = columns.Numbers(row, BestScoreColumn);
        record.SearchEngineScoresByRun = columns.RunScores(row, RunScoreColumn);
        record.Reliability = Integer(columns.Value(row, "reliability"));
        record.Modifications = columns.Value(row, "modifications");
        record.Uri = columns.Value(row, "uri");
        record.AbundanceByAssay = columns.Numbers(row, AssayAbundanceColumn);
        record.AbundanceByStudyVariable = columns.Numbers(row, StudyVariableAbundanceColumn);
        record.AbundanceStdevByStudyVariable = columns.Numbers(row, StudyVariableStdevColumn);
        record.AbundanceStdErrorByStudyVariable = columns.Numbers(row, StudyVariableStdErrorColumn);
        record.OptionalColumns = columns.Optional.ToDictionary(c => c, c => columns.Value(row, c));
    }

    private static IReadOnlyList<string> Split(string? cell, char separator) =>
        cell == null ? [] : cell.Split(separator).Select(s => s.Trim()).Where(s => s.Length > 0).ToList();

    private static Regex Indexed(string pattern) => new($"^{pattern}$", RegexOptions.IgnoreCase | RegexOptions.Compiled);

    /// <summary>
    /// A PRH or PEH header: each column by its trimmed name, and the indexed columns sorted by pattern once, so a row
    /// is read without matching its header again.
    /// </summary>
    private sealed class SectionColumns
    {
        private readonly Dictionary<string, int> _index = new(StringComparer.OrdinalIgnoreCase);
        private readonly Dictionary<Regex, List<(int First, int Second, string Column)>> _indexed = [];

        public List<string> Optional { get; } = [];

        /// <summary>
        /// The decoy column, when present: opt_global_cv_PRIDE:0000303_decoy_hit (OpenMS), ..._Decoy_hit (PRIDE's
        /// converter), or MaxQuant's opt_global_cv_MS:1002217_decoy_peptide, which it writes on proteins too.
        /// </summary>
        public string? DecoyColumn { get; }

        public SectionColumns(string[] header)
        {
            for (int i = 1; i < header.Length; i++)
            {
                string name = header[i].Trim();
                if (name.Length == 0 || !_index.TryAdd(name, i))
                {
                    continue;
                }

                if (name.StartsWith("opt_", StringComparison.OrdinalIgnoreCase))
                {
                    Optional.Add(name);
                    if (DecoyColumn == null && (name.EndsWith("decoy_hit", StringComparison.OrdinalIgnoreCase)
                                                || name.EndsWith("decoy_peptide", StringComparison.OrdinalIgnoreCase)))
                    {
                        DecoyColumn = name;
                    }
                }
            }
        }

        /// <summary>The cell, trimmed; null when the column is missing, the row is short, or the cell is empty or null.</summary>
        public string? Value(string[] row, string column)
        {
            if (!_index.TryGetValue(column, out int i) || i >= row.Length)
            {
                return null;
            }

            string cell = row[i].Trim();
            return cell.Length == 0 || cell.Equals("null", StringComparison.OrdinalIgnoreCase) ? null : cell;
        }

        public Dictionary<int, double?> Numbers(string[] row, Regex pattern)
        {
            var values = new Dictionary<int, double?>();
            foreach (var (first, _, column) in Columns(pattern))
            {
                values.TryAdd(first, Number(Value(row, column)));
            }

            return values;
        }

        public Dictionary<int, int?> Integers(string[] row, Regex pattern)
        {
            var values = new Dictionary<int, int?>();
            foreach (var (first, _, column) in Columns(pattern))
            {
                values.TryAdd(first, Integer(Value(row, column)));
            }

            return values;
        }

        public Dictionary<(int, int), double?> RunScores(string[] row, Regex pattern)
        {
            var values = new Dictionary<(int, int), double?>();
            foreach (var (first, second, column) in Columns(pattern))
            {
                values.TryAdd((first, second), Number(Value(row, column)));
            }

            return values;
        }

        /// <summary>
        /// The header's columns that match <paramref name="pattern"/>, in header order, with their indices. A column whose
        /// index is not an int is left out; of two that give the same index ("[1]", "[01]"), the first is kept.
        /// </summary>
        private List<(int First, int Second, string Column)> Columns(Regex pattern)
        {
            if (!_indexed.TryGetValue(pattern, out var columns))
            {
                columns = [];
                foreach (var (name, _) in _index.OrderBy(c => c.Value))
                {
                    var match = pattern.Match(name);
                    if (match.Success && Index(match, 1) is int first && (match.Groups.Count < 3 || Index(match, 2) is not null))
                    {
                        columns.Add((first, match.Groups.Count < 3 ? 0 : Index(match, 2)!.Value, name));
                    }
                }

                _indexed[pattern] = columns;
            }

            return columns;
        }

        private static int? Index(Match match, int group) =>
            int.TryParse(match.Groups[group].Value, System.Globalization.NumberStyles.None,
                System.Globalization.CultureInfo.InvariantCulture, out int index)
                ? index
                : null;
    }
}
