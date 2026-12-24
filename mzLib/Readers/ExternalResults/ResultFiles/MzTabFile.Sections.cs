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

    private Sections? _sections;
    private string? _sectionsFrom;

    /// <summary>
    /// The protein section (PRT), one record per row, in file order. Reading it reads the file up to the PSM section,
    /// not the PSMs, which the spec places after the proteins and peptides (all 44 surveyed files follow that order).
    /// </summary>
    /// <exception cref="FileNotFoundException">The file does not exist.</exception>
    /// <exception cref="MzLibException">The file is mzTab-M or pre-1.0 mzTab, a row comes before its header, or the file
    /// could not be read.</exception>
    public IReadOnlyList<MzTabProtein> Proteins => ReadSectionsOnce().Proteins;

    /// <summary>
    /// The peptide section (PEP), one record per row, in file order, read as <see cref="Proteins"/> is.
    /// </summary>
    /// <exception cref="FileNotFoundException">The file does not exist.</exception>
    /// <exception cref="MzLibException">The file is mzTab-M or pre-1.0 mzTab, a row comes before its header, or the file
    /// could not be read.</exception>
    public IReadOnlyList<MzTabPeptide> Peptides => ReadSectionsOnce().Peptides;

    private sealed record Sections(List<MzTabProtein> Proteins, List<MzTabPeptide> Peptides);

    private Sections ReadSectionsOnce()
    {
        if (_sections == null || _sectionsFrom != FilePath)
        {
            _sections = ReadSections(FilePath);
            _sectionsFrom = FilePath;
        }

        return _sections;
    }

    private static Sections ReadSections(string path)
    {
        using var reader = Open(path);
        var entries = new List<(string, string)>();
        var sections = new Sections([], []);
        MzTabMetadata? metadata = null;
        SectionColumns? proteinColumns = null;
        SectionColumns? peptideColumns = null;
        var lookup = new UnimodModificationLookup();
        var placedBySequence = new Dictionary<(string, string), MzTabModifications.Placed>();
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

            var fields = line.Split('\t');
            switch (fields[0].Trim())
            {
                case "PRH":
                    proteinColumns = new SectionColumns(fields);
                    break;
                case "PEH":
                    peptideColumns = new SectionColumns(fields);
                    break;
                case "PRT":
                    sections.Proteins.Add(BuildProtein(fields, proteinColumns ?? throw RowBeforeHeader(path, lineNumber, "PRT", "PRH")));
                    break;
                case "PEP":
                    sections.Peptides.Add(BuildPeptide(fields, peptideColumns ?? throw RowBeforeHeader(path, lineNumber, "PEP", "PEH"),
                        metadata, lookup, placedBySequence));
                    break;
                case "PSH":
                case "SMH":
                    return sections;
            }
        }

        // A file that is all metadata is still checked as one
        _ = metadata ?? Validated(new MzTabMetadata(entries), path);
        return sections;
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
            AmbiguityMembers = Split(columns.Value(row, "ambiguity_members"), ','),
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

    private static MzTabPeptide BuildPeptide(string[] row, SectionColumns columns, MzTabMetadata metadata,
        UnimodModificationLookup lookup, Dictionary<(string, string), MzTabModifications.Placed> placedBySequence)
    {
        string? sequence = columns.Value(row, "sequence");
        string? modifications = columns.Value(row, "modifications");
        string? retentionTime = columns.Value(row, "retention_time");
        var peptide = new MzTabPeptide
        {
            BaseSequence = sequence ?? "",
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

        if (sequence == null)
        {
            peptide.UnresolvedModifications = [new MzTabUnresolvedModification(modifications ?? "", "the row has no sequence")];
            return peptide;
        }

        if (!placedBySequence.TryGetValue((sequence, modifications ?? ""), out var placed))
        {
            placed = MzTabModifications.Place(modifications, sequence, metadata, lookup);
            placedBySequence.Add((sequence, modifications ?? ""), placed);
        }

        peptide.AllModsOneIsNterminus = new Dictionary<int, Omics.Modifications.Modification>(placed.Mods);
        peptide.UnresolvedModifications = placed.Unresolved;
        peptide.FullSequence = placed.Unresolved.Count == 0
            ? IBioPolymerWithSetMods.DetermineFullSequence(sequence, peptide.AllModsOneIsNterminus)
            : "";
        return peptide;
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
