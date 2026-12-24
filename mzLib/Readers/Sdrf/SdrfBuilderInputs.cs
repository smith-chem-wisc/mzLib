using MassSpectrometry;
using MzLibUtil;
using Omics.Digestion;
using Omics.Modifications;
using Proteomics.ProteolyticDigestion;

namespace Readers
{
    /// <summary>
    /// The sample facts for one row — the half of an SDRF that no search can know.
    ///
    /// Nothing in a search knows what tissue was taken or from what condition, so these values come
    /// from a human: an SDRF sitting beside the spectra, or whatever the caller collected. That is
    /// why SDRF output is opt-in — opting in is the caller asserting it has these.
    ///
    /// <see cref="Characteristics"/> deliberately takes already-resolved <see cref="CvParam"/>s
    /// rather than free text. Resolving "liver" to an accession needs UBERON, which mzLib does not
    /// embed and should not; whoever supplies the sample metadata supplies the terms with it.
    /// </summary>
    public sealed record SdrfSample
    {
        /// <summary>The sample identifier. One source name may appear on several rows (one per label).</summary>
        public required string SourceName { get; init; }

        /// <summary>
        /// The organism, from the search database rather than from an ontology lookup: a UniProt
        /// database states it, and mzLib retains it as <c>Protein.NcbiTaxonomyId</c> plus
        /// <c>Protein.Organism</c>. Null only when the database supplied neither.
        /// </summary>
        public CvParam? Organism { get; init; }

        /// <summary>
        /// Sample characteristics keyed by SDRF column name, e.g. "characteristics[organism part]".
        /// Values are terms, not free text (D13).
        /// Not <c>characteristics[organism]</c> or <c>characteristics[biological replicate]</c>:
        /// those are written from <see cref="Organism"/> and <see cref="BiologicalReplicate"/>, and a
        /// key naming either throws rather than writing the column twice.
        /// </summary>
        public IReadOnlyDictionary<string, CvParam> Characteristics { get; init; }
            = new Dictionary<string, CvParam>();

        /// <summary>
        /// 1-based, as SDRF writes them. Note mzLib's SpectraFileInfo stores these 0-based. <c>null</c> when nobody
        /// established it (no experimental design), never a guessed 1. One null in a document leaves the whole column
        /// out, the known numbers and any <c>pooled</c> with it: specification v2.0.0 allows neither <c>not available</c>
        /// nor a blank there. Under <see cref="SdrfBuilderOptions.RequireSampleMetadata"/> a null throws.
        /// </summary>
        public int? BiologicalReplicate { get; init; } = 1;

        /// <summary>
        /// The sample is a pool of several biological samples (a QC pool, a reference channel). Its biological
        /// replicate is written <c>pooled</c>, the specification's reserved word, so leave
        /// <see cref="BiologicalReplicate"/> at its default or null: any other number throws, since a pool has none.
        /// </summary>
        public bool Pooled { get; init; }

        /// <summary>The label for this row: "label free sample", or a TMT channel.</summary>
        public CvParam? Label { get; init; }

        /// <summary>
        /// Sample characteristics whose values are FREE TEXT, keyed by the same SDRF column names as
        /// <see cref="Characteristics"/>.
        ///
        /// D13 says a writer prefers a CV term to free text, and that is still true of facts this
        /// stack KNOWS. These are facts it does not: cells lifted out of somebody else's SDRF by
        /// <see cref="SdrfSampleBlock"/> and carried through unchanged (REQ-2). Coercing them would
        /// mean either resolving a term nobody asserted or dropping the cell, and the deposited
        /// wording is the only evidence of what the depositor meant.
        ///
        /// Values are written verbatim, reserved words included -- a config-built SDRF's
        /// <c>not available</c> (D27) is a statement, not an absence. A value cannot contain a tab or
        /// a newline, because it came out of a tab-separated file.
        ///
        /// A column that is a term on one row and free text on another -- whether the same row puts
        /// it in both dictionaries or two rows each put it in a different one -- is a caller error
        /// and throws: the two dictionaries share one column space, and silently preferring one is
        /// how a column comes to mean two different things in one document.
        ///
        /// <para><b>Not the two columns the builder writes itself.</b> A deposited
        /// <c>characteristics[organism]</c> or <c>characteristics[biological replicate]</c> goes in
        /// <see cref="Organism"/> or <see cref="BiologicalReplicate"/>; a key naming either throws,
        /// as it does in <see cref="Characteristics"/>. <see cref="SdrfSampleBlock.CharacteristicColumns"/>
        /// includes both, so a caller copying a block in skips them.</para>
        ///
        /// <para><b>One value per column, so a REPEATED column cannot be carried.</b> SDRF lets a
        /// column repeat, and nine corpus files repeat <c>characteristics[organism part]</c>;
        /// <see cref="SdrfSampleBlock.All"/> keeps every value, but this dictionary holds one and the
        /// builder writes one column per name. A caller copying a block in with its indexer carries
        /// the FIRST value only. That is a deliberate scope boundary, not an oversight: writing
        /// repeats needs a list-valued input and a header that repeats the column, and nine files in
        /// 1,236 do not yet justify that. A caller that must not lose the others can check
        /// <c>block.All(column).Count &gt; 1</c> and decide, or carry the whole row with
        /// <see cref="CopiedFrom"/>, which keeps repeats.</para>
        /// </summary>
        public IReadOnlyDictionary<string, string> RawCharacteristics { get; init; }
            = new Dictionary<string, string>();

        /// <summary>Free-text factor value, or null. The experimental variable under study.</summary>
        /// <remarks>
        /// The one-factor shorthand for <see cref="FactorValues"/>. Setting both throws.
        /// </remarks>
        public string? FactorValue { get; init; }

        /// <summary>The SDRF column the factor value belongs under, e.g. "factor value[disease]".</summary>
        public string? FactorValueColumn { get; init; }

        /// <summary>
        /// Every factor value for this sample, keyed by column -- <c>factor value[disease]</c>,
        /// <c>factor value[treatment]</c>, and so on.
        ///
        /// Plural because the corpus is: 129 curated files carry <c>factor value[phenotype]</c>, 78
        /// <c>factor value[disease]</c>, 77 <c>factor value[organism part]</c>, and a study that
        /// varied two things says so in two columns. Carrying only the first would silently discard
        /// the second variable of a factorial design.
        ///
        /// <see cref="FactorValue"/> with <see cref="FactorValueColumn"/> is the one-entry shorthand.
        /// Setting both throws rather than merging them: two ways to state one row's factors that
        /// disagree is a caller error, and choosing between them here would hide it.
        ///
        /// One value per column, for the reason given on <see cref="RawCharacteristics"/>: a repeated
        /// factor column is carried as its first value.
        /// </summary>
        public IReadOnlyDictionary<string, string> FactorValues { get; init; }
            = new Dictionary<string, string>();

        /// <summary>
        /// Extension <c>comment[...]</c> columns for this row, keyed by column name, written verbatim in
        /// the comment block AFTER the assay columns and before the factor values.
        ///
        /// The first users are the provenance columns: <c>comment[characteristics source]</c>, the row's
        /// default source, and <c>comment[&lt;characteristic&gt; source]</c>, an override only where one
        /// cell's source differs (sdrf D29/D31). They cannot travel in <see cref="RawCharacteristics"/>:
        /// that would write them in the sample block, BEFORE <c>assay name</c>, and the reference
        /// validator rejects a comment column there.
        ///
        /// Every row's keys join one union. A row without a key writes <c>not applicable</c> -- for an
        /// override column, "no override here, the row default holds". A key must be a
        /// <c>comment[...]</c> column and must not be one the builder already writes; either throws.
        /// </summary>
        public IReadOnlyDictionary<string, string> Comments { get; init; }
            = new Dictionary<string, string>();

        /// <summary>
        /// An input SDRF row whose sample columns this row carries cell for cell, instead of building them from the
        /// fields above. Null (the default) builds the sample half from the fields, exactly as before.
        ///
        /// When set, the copy is the ONLY source of this row's sample columns: <see cref="SourceName"/> must equal
        /// the copied <c>source name</c>, and <see cref="Organism"/>, <see cref="Characteristics"/>,
        /// <see cref="RawCharacteristics"/>, <see cref="BiologicalReplicate"/> (other than its default of 1),
        /// <see cref="FactorValue"/>, <see cref="FactorValueColumn"/>, <see cref="FactorValues"/> and
        /// <see cref="Comments"/> must be left unset, or the build throws. <see cref="Label"/> is still used: it is
        /// written to <c>comment[label]</c>, an assay column.
        ///
        /// The copied cells are written as given: no trim, no case change, no term parsing, repeats repeated, in the
        /// input header's order. That is the one deliberate exception to <see cref="SdrfBuilder"/>'s "terms are
        /// resolved, never copied": these are somebody else's statements about their samples, which this search
        /// carries and does not make. A copied <c>not available</c> is that statement, so
        /// <see cref="SdrfBuilderOptions.RequireSampleMetadata"/> does not refuse it. A blank sample fact is refused,
        /// naming the column; a blank <c>comment[...]</c> is written blank.
        ///
        /// The builder's own columns are never copied. That includes <c>comment[proteomexchange accession number]</c>,
        /// which is written only from <see cref="SdrfBuilderOptions.ProteomeXchangeAccession"/>, so pass the input's
        /// accession there to keep it. <see cref="SdrfSampleCopy"/> says what else is not carried.
        ///
        /// Every row of one build carries a copy or none does, and every copy has the same columns in the same order:
        /// one input document gives one header.
        /// </summary>
        public SdrfSampleCopy? CopiedFrom { get; init; }
    }

    /// <summary>
    /// The assay facts for one data file — the half a search knows exactly.
    ///
    /// PER FILE, not per run, because MetaMorpheus supports per-file parameter overrides and using
    /// the task-level values would silently flatten real differences.
    /// </summary>
    public sealed record SdrfAssay
    {
        /// <summary>
        /// The ORIGINAL raw file name. Not a calibrated or averaged derivative: those are
        /// intermediates this experiment produced, and an SDRF describes the data as deposited.
        /// </summary>
        public required string DataFileName { get; init; }

        /// <summary>
        /// The file the search actually read, when that is not <see cref="DataFileName"/> -- a
        /// calibrated or averaged derivative such as <c>X-calib.mzML</c>. Written to
        /// <c>comment[searched data file]</c> beside <c>comment[data file]</c>, so a row names both
        /// the acquisition it describes and the transformation its results came from: the results
        /// cannot be regenerated from the raw file without re-running that step, and naming only the
        /// raw file would hide it.
        ///
        /// Not a specification term. The spec's <c>comment[associated data file]</c> means a sidecar
        /// needed to READ the primary file (a <c>.wiff.scan</c>), and <c>comment[processed data
        /// file]</c> exists only in the metabolomics template, so borrowing either would mislead.
        /// Null when the search read the acquired file; the column is then omitted unless another row
        /// sets it.
        ///
        /// <para><b>THE JOIN RULE, for anyone reading an SDRF back into an experimental design.</b>
        /// An experimental design is keyed on the file the SEARCH read, and this column is the only
        /// place that name appears -- <c>comment[data file]</c> is the acquisition. So: key on
        /// <c>comment[searched data file]</c> when the document has it, fall back to
        /// <c>comment[data file]</c> when it does not, and match on the STEM, case-insensitively,
        /// because a converted <c>.mzML</c> matches no <c>.raw</c> by full name.</para>
        ///
        /// <para>Keying on <c>comment[data file]</c> instead fails on every CALIBRATED run, which is
        /// most of them -- and it fails by producing a design with zero matched files, which reads
        /// like a bad fixture rather than a mapping bug. That is why the rule is written here, beside
        /// the thing that creates the mismatch, rather than left for each consumer to rediscover.</para>
        ///
        /// <para><b>And a caveat for anyone MINING these documents.</b> The column is gated
        /// document-wide: one row that names a derivative gives every row the column, so a row where
        /// searched equals acquired asserts "no transformation" in one document and says nothing at
        /// all in another. Never read the column's ABSENCE as "nothing was transformed anywhere" --
        /// it means only that no row in that document set it.</para>
        /// </summary>
        public string? SearchedDataFileName { get; init; }

        /// <summary>The run identifier. Unique per file within the document.</summary>
        public required string AssayName { get; init; }

        /// <summary>
        /// Where the instrument comes from. mzML carries it already accessioned; a Thermo RAW gives
        /// a name with an empty accession, which the builder resolves against PSI-MS.
        /// </summary>
        public CvParam? Instrument { get; init; }

        public Tolerance? PrecursorMassTolerance { get; init; }
        public Tolerance? ProductMassTolerance { get; init; }

        /// <summary>
        /// The cleavage agent. A <see cref="Protease"/> carries its own PSI-MS accession; any other
        /// <see cref="DigestionAgent"/> contributes a name with no accession, which the SDRF
        /// specification permits.
        /// </summary>
        public DigestionAgent? CleavageAgent { get; init; }

        public IReadOnlyList<Modification> FixedModifications { get; init; } = new List<Modification>();
        public IReadOnlyList<Modification> VariableModifications { get; init; } = new List<Modification>();

        public DissociationType DissociationType { get; init; } = DissociationType.Unknown;

        /// <summary>DDA/DIA/PRM/SRM, as a PRIDE CV term. The corpus uses PRIDE here, not PSI-MS.</summary>
        public CvParam? AcquisitionMethod { get; init; }

        /// <summary>1-based, as SDRF writes them. <c>null</c> when nobody established it: written <c>not available</c>.</summary>
        public int? TechnicalReplicate { get; init; } = 1;

        /// <summary>
        /// 1-based. 1 when the sample was KNOWN not to be fractionated; <c>null</c> when nobody established it (no
        /// experimental design): written <c>not available</c>, since 1 would claim the run is a whole sample.
        /// </summary>
        public int? Fraction { get; init; } = 1;
    }

    /// <summary>One row: a sample paired with the file it was acquired into.</summary>
    public sealed record SdrfRowInput(SdrfSample Sample, SdrfAssay Assay);

    /// <summary>
    /// Document-level facts and switches.
    /// </summary>
    public sealed record SdrfBuilderOptions
    {
        /// <summary>
        /// The accession of the dataset this experiment re-analysed, if any. Written to
        /// comment[proteomexchange accession number], and it is what ties our assay parameters back
        /// to somebody else's samples when the two halves come from different places.
        /// </summary>
        public string? ProteomeXchangeAccession { get; init; }

        /// <summary>
        /// The software that produced the file, e.g. MetaMorpheus. MS:1002826 is MetaMorpheus's own
        /// PSI-MS accession. Null omits the column.
        /// </summary>
        public CvParam? Software { get; init; }

        /// <summary>Version string of that software, recorded alongside it.</summary>
        public string? SoftwareVersion { get; init; }

        /// <summary>
        /// Stamped into comment[sdrf version]. Defaults to the specification version this builder
        /// targets.
        /// </summary>
        public string SdrfVersion { get; init; } = "2.0.0";

        /// <summary>
        /// Written to comment[sdrf template]: the template a validator checks the file against. Defaults to the
        /// specification's mass spectrometry backbone, the only template whose columns this builder writes for every
        /// document. Blank omits the column.
        ///
        /// Templates are versioned apart from the specification, so this is not derived from <see cref="SdrfVersion"/>.
        /// But a core template (<c>ms-proteomics</c>) has the specification's MAJOR version, so the build throws when the
        /// two differ, and when this is neither <c>NT=name;VV=vX.Y.Z</c> nor <c>name vX.Y.Z</c>.
        /// </summary>
        public string SdrfTemplate { get; init; } = "NT=ms-proteomics;VV=v2.0.0";

        /// <summary>
        /// When true (the default), a sample fact that cannot be written as a controlled-vocabulary
        /// term throws rather than being silently replaced with "not available".
        ///
        /// This is the whole point of the opt-in design. A corpus quietly padded with reserved words
        /// is uniformly consistent, passes every validator, produces no drift findings, and cannot
        /// answer a single question — see <see cref="SdrfCoverage"/>. Failing loudly at build time,
        /// before a search starts, is the alternative.
        /// </summary>
        public bool RequireSampleMetadata { get; init; } = true;

        /// <summary>
        /// How <c>comment[label]</c> is written: <see cref="SdrfLabelForm.Accessioned"/> (the default)
        /// as <c>NT=TMT127N;AC=PRIDE:0000519</c>, or <see cref="SdrfLabelForm.Bare"/> as the term's
        /// name alone, <c>TMT127N</c>.
        ///
        /// Bare is a deliberate exception to "terms are resolved and written as terms", and the only
        /// one. The accessioned form is more precise, but about six in seven published SDRFs write the
        /// label bare, and sdrf-pipelines 0.1.6 mishandles the accessioned form: its OpenMS converter
        /// crashes on the second channel of every TMT file (bigbio/sdrf-pipelines#344). A caller whose
        /// output feeds quantms needs Bare until that is fixed.
        ///
        /// The label is still RESOLVED either way; only its spelling changes. A label with no name to
        /// write bare keeps its accessioned form rather than losing the accession.
        /// </summary>
        public SdrfLabelForm LabelForm { get; init; } = SdrfLabelForm.Accessioned;
    }
}
