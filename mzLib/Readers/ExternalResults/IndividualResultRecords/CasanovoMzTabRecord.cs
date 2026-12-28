using CsvHelper.Configuration.Attributes;
using Omics;
using Omics.Modifications;

namespace Readers.ExternalResults.IndividualResultRecords;

public class CasanovoMzTabRecord : ISpectralMatch
{
    [Name("PSM_ID")]
    public int Id { get; set; }

    /// <summary>
    /// The sequence column as Casanovo wrote it. Up to Casanovo 5.1 it carries the modifications
    /// (<c>M[Oxidation]</c>); from 5.2 it is the bare sequence, and the peptidoform is in <see cref="ProFormaSequence"/>.
    /// </summary>
    [Name("sequence")]
    public string ModifiedSequence { get; set; }

    /// <summary>
    /// The peptidoform in ProForma notation (<c>[Acetyl]-PEPTIDE</c>, <c>C[Carbamidomethyl]</c>), which Casanovo writes
    /// from 5.2 on; null in older files. When present, the base sequence, full sequence and modifications are read
    /// from it.
    /// </summary>
    [Name("opt_global_cv_MS:1003169_proforma_peptidoform_sequence")]
    [Optional]
    [NullValues("null")]
    public string? ProFormaSequence { get; set; }

    [Name("accession")]
    [NullValues("null")]
    public string? Accession { get; set; }

    [Name("unique")]
    [NullValues("null")]
    public string? Unique { get; set; }
    
    [Name("database")]
    [NullValues("null")]
    public string? Database { get; set; }

    [Name("database_version")]
    [NullValues("null")]
    public string? DatabaseVersion { get; set; }

    [Name("search_engine")]
    public string SearchEngine { get; set; }

    [Name("search_engine_score[1]")]
    public double Score { get; set; }

    [Name("modifications")]
    [NullValues("null")]
    public string? Modifications { get; set; }

    [Name("retention_time")]
    [NullValues("null")]
    public double? RetentionTime { get; set; }

    [Name("charge")]
    public int Charge { get; set; }

    [Name("exp_mass_to_charge")]
    public double ExperimentalMassToCharge { get; set; }

    [Name("calc_mass_to_charge")]
    public double CalculatedMassToCharge { get; set; }

    [Name("spectra_ref")]
    public string SpectraRef { get; set; }

    [Name("pre")]
    [NullValues("null")]
    public string? Pre { get; set; }

    [Name("post")]
    [NullValues("null")]
    public string? Post { get; set; }

    [Name("start")]
    [NullValues("null")]
    public int? Start { get; set; }

    [Name("end")]
    [NullValues("null")]
    public int? End { get; set; }

    // Casanovo 5.2 renamed opt_ms_run[1]_aa_scores to opt_global_aa_scores. Either is read; the first is written.
    [Name("opt_ms_run[1]_aa_scores", "opt_global_aa_scores")]
    [TypeConverter(typeof(CommaDelimitedToDoubleArrayTypeConverter))]
    public required double[] AminoAcidScores { get; set; }


    #region Interpreted Fields - Set during reading

    /// <summary>
    /// One Based Scan Number. CAREFUL: With MGF files, casanovo uses the index of the spectrum in the file, not the actual scan number.
    /// For an mzML, Casanovo 5.2 writes the spectrum's id, and a "scan=N" id gives N. An id with neither leaves 0.
    /// </summary>
    [Ignore] public int OneBasedScanNumber { get; set; }
    [Ignore] public bool IsDecoy { get; set; } = false;
    [Ignore] public string BaseSequence { get; internal set; } = string.Empty;
    [Ignore] public Dictionary<int, Modification> AllModsOneIsNterminus { get; internal set; } = [];
    [Ignore] public string FullSequence { get; internal set; } = string.Empty;
    [Ignore] public string FileNameWithoutExtension { get; internal set; } = string.Empty;

    /// <summary>
    /// False when a modification of the peptidoform could not be resolved, such as Casanovo's unnamed N-terminal
    /// <c>[+25.980265]-</c>, which no single Unimod modification matches. The PSM is kept, with
    /// <see cref="AllModsOneIsNterminus"/> empty, <see cref="FullSequence"/> empty and the reason in
    /// <see cref="UnresolvedModificationReason"/>, so a partial peptidoform never passes for a whole one.
    /// </summary>
    [Ignore] public bool ModificationsResolved { get; internal set; } = true;

    /// <summary>Why the peptidoform's modifications could not be resolved; null when they were.</summary>
    [Ignore] public string? UnresolvedModificationReason { get; internal set; }

    #endregion
}
