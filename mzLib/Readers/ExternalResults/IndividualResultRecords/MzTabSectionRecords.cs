using MzLibUtil;
using Omics.Modifications;

namespace Readers.ExternalResults.IndividualResultRecords;

/// <summary>
/// What a row of an mzTab 1.0 protein (PRT) or peptide (PEP) section shares: the identification columns, the scores, and
/// the abundances by assay and by study variable. Read by <see cref="ResultFiles.MzTabFile"/>.
/// </summary>
/// <remarks>
/// Every indexed column is a dictionary keyed by its index: <c>protein_abundance_assay[3]</c> is
/// <see cref="AbundanceByAssay"/>[3], and <c>search_engine_score[1]_ms_run[2]</c> is
/// <see cref="SearchEngineScoresByRun"/>[(1, 2)]. The metadata names each index (<c>assay[3]</c>, <c>study_variable[2]</c>,
/// <c>ms_run[2]</c>). A null cell is a null value, and a <c>NaN</c> cell is NaN, as the producer wrote it.
/// </remarks>
public abstract class MzTabSectionRecord
{
    public string? Database { get; internal set; }

    public string? DatabaseVersion { get; internal set; }

    /// <summary>The search_engine params, in order.</summary>
    public IReadOnlyList<CvParam> SearchEngines { get; internal set; } = [];

    /// <summary>best_search_engine_score[n] by n.</summary>
    public IReadOnlyDictionary<int, double?> BestSearchEngineScores { get; internal set; } = new Dictionary<int, double?>();

    /// <summary>search_engine_score[n]_ms_run[m] by (n, m).</summary>
    public IReadOnlyDictionary<(int Score, int MsRun), double?> SearchEngineScoresByRun { get; internal set; } =
        new Dictionary<(int, int), double?>();

    /// <summary>reliability (1 high, 2 medium, 3 poor), when given.</summary>
    public int? Reliability { get; internal set; }

    /// <summary>The modifications cell as written, or null.</summary>
    public string? Modifications { get; internal set; }

    public string? Uri { get; internal set; }

    /// <summary>{protein|peptide}_abundance_assay[n] by n.</summary>
    public IReadOnlyDictionary<int, double?> AbundanceByAssay { get; internal set; } = new Dictionary<int, double?>();

    /// <summary>{protein|peptide}_abundance_study_variable[n] by n.</summary>
    public IReadOnlyDictionary<int, double?> AbundanceByStudyVariable { get; internal set; } = new Dictionary<int, double?>();

    /// <summary>{protein|peptide}_abundance_stdev_study_variable[n] by n.</summary>
    public IReadOnlyDictionary<int, double?> AbundanceStdevByStudyVariable { get; internal set; } = new Dictionary<int, double?>();

    /// <summary>{protein|peptide}_abundance_std_error_study_variable[n] by n.</summary>
    public IReadOnlyDictionary<int, double?> AbundanceStdErrorByStudyVariable { get; internal set; } = new Dictionary<int, double?>();

    /// <summary>Every opt_ column of the row, by header name, as written (null for null).</summary>
    public IReadOnlyDictionary<string, string?> OptionalColumns { get; internal set; } = new Dictionary<string, string?>();
}

/// <summary>
/// One row of the protein section (PRT) of an mzTab 1.0 file: a protein, or the representative of an ambiguity group,
/// with its scores, counts per run and abundances.
/// </summary>
public class MzTabProtein : MzTabSectionRecord
{
    public string Accession { get; internal set; } = string.Empty;

    public string? Description { get; internal set; }

    /// <summary>The NCBI taxonomy id, when given as a number.</summary>
    public int? Taxid { get; internal set; }

    public string? Species { get; internal set; }

    /// <summary>
    /// The other accessions of the protein's ambiguity group, in order; empty when none. OpenMS, quantms and MaxQuant
    /// write the protein's own accession in the cell too, which is left out here.
    /// </summary>
    public IReadOnlyList<string> AmbiguityMembers { get; internal set; } = [];

    /// <summary>num_psms_ms_run[n] by n.</summary>
    public IReadOnlyDictionary<int, int?> NumberOfPsmsByRun { get; internal set; } = new Dictionary<int, int?>();

    /// <summary>num_peptides_distinct_ms_run[n] by n.</summary>
    public IReadOnlyDictionary<int, int?> NumberOfDistinctPeptidesByRun { get; internal set; } = new Dictionary<int, int?>();

    /// <summary>num_peptides_unique_ms_run[n] by n.</summary>
    public IReadOnlyDictionary<int, int?> NumberOfUniquePeptidesByRun { get; internal set; } = new Dictionary<int, int?>();

    /// <summary>The go_terms cell split on '|'; empty when none.</summary>
    public IReadOnlyList<string> GoTerms { get; internal set; } = [];

    /// <summary>protein_coverage, a fraction from 0 to 1 by the spec.</summary>
    public double? ProteinCoverage { get; internal set; }

    /// <summary>
    /// True when the opt_ decoy column (<c>opt_global_cv_PRIDE:0000303_decoy_hit</c> in any case, or MaxQuant's
    /// <c>opt_global_cv_MS:1002217_decoy_peptide</c>) says 1 or true. Without that column, or where it is null, true
    /// when the accession carries a decoy prefix (REV__, XXX_, DECOY_, dec_).
    /// </summary>
    public bool IsDecoy { get; internal set; }
}

/// <summary>
/// One row of the peptide section (PEP) of an mzTab 1.0 file: a peptidoform summarized across the PSMs that identify
/// it, with its scores per run and abundances.
/// </summary>
/// <remarks>
/// The modifications are placed as <see cref="MzTabPsm"/>'s are. The spec says PEP rows SHOULD leave fixed modifications
/// out, so the declared ones are added, unless a row of the file writes one. OpenMS and quantms do write them (all 178 Cys
/// peptides of OpenMS's MzTabExporter_1_output carry Carbamidomethyl), and then every row is taken as written.
/// <para>
/// A PEP row does not say where the peptide lies in its protein. So when fixed modifications are added, one declared at a
/// protein terminus leaves every peptide unresolved, though the same declaration can resolve on the file's PSMs, which
/// have pre, post and start.
/// </para>
/// </remarks>
public class MzTabPeptide : MzTabSectionRecord
{
    /// <summary>The peptide sequence, as written.</summary>
    public string BaseSequence { get; internal set; } = string.Empty;

    /// <summary>
    /// The peptidoform in mzLib's notation, built from <see cref="AllModsOneIsNterminus"/>. Empty when
    /// <see cref="ModificationsResolved"/> is false.
    /// </summary>
    public string FullSequence { get; internal set; } = string.Empty;

    /// <summary>The modifications that resolved, keyed the mzLib way, as <see cref="MzTabPsm.AllModsOneIsNterminus"/>.</summary>
    public Dictionary<int, Modification> AllModsOneIsNterminus { get; internal set; } = [];

    /// <summary>False when an entry of the modifications cell could not be placed, or the row has no sequence.</summary>
    public bool ModificationsResolved => UnresolvedModifications.Count == 0;

    /// <summary>The entries that did not resolve, with reasons.</summary>
    public IReadOnlyList<MzTabUnresolvedModification> UnresolvedModifications { get; internal set; } = [];

    /// <summary>The accession cell as written, null when not given. The spec allows one; quantms's DIA converter can write a
    /// group, joined with ';'.</summary>
    public string? Accession { get; internal set; }

    /// <summary>unique: true for 1, false for 0, null when not given.</summary>
    public bool? Unique { get; internal set; }

    /// <summary>The retention_time cell as written, possibly several '|'-separated values.</summary>
    public string? RetentionTimeText { get; internal set; }

    /// <summary>The first value of <see cref="RetentionTimeText"/>, in the producer's unit (the spec says seconds).</summary>
    public double? RetentionTime { get; internal set; }

    /// <summary>The retention_time_window cell as written: '|'-separated bounds.</summary>
    public string? RetentionTimeWindow { get; internal set; }

    public int? Charge { get; internal set; }

    public double? MassToCharge { get; internal set; }

    /// <summary>spectra_ref as written, possibly several '|'-separated references.</summary>
    public string? SpectraRef { get; internal set; }
}
