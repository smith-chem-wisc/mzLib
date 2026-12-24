using MassSpectrometry;
using MzLibUtil;
using Omics.Modifications;
using Proteomics.ProteolyticDigestion;
using System.Text.RegularExpressions;
using UsefulProteomicsDatabases;

namespace Readers
{
    /// <summary>
    /// Builds an SDRF-Proteomics document from mzLib-native inputs.
    ///
    /// Takes <see cref="Tolerance"/>, <see cref="Omics.Digestion.DigestionAgent"/>,
    /// <see cref="Modification"/>, <see cref="DissociationType"/> and <see cref="CvParam"/> —
    /// nothing application-specific — so a caller passes what it already holds rather than
    /// translating. That is what keeps the MetaMorpheus side of this a thin call rather than a
    /// second implementation.
    ///
    /// Two rules govern every value it writes:
    ///
    /// **Terms are resolved, never copied.** An accession comes from the pinned vocabulary
    /// (<see cref="ControlledVocabulary"/>), not from whatever an input document happened to say.
    /// The curated corpus is full of drift a copying builder would launder: bare "4" for UNIMOD:4
    /// in 39 documents, "Unimod:35" in 22, and two files that give one instrument a different
    /// accession on every row. Round-tripping someone else's file preserves their bytes; authoring
    /// a value is our decision.
    ///
    /// **Controlled vocabulary always, never free text.** Where a concept has a term, the term is
    /// written. Tolerating other people's free text is the pooling layer's job
    /// (<see cref="SdrfDriftLint"/>), not the writer's.
    ///
    /// **One deliberate exception: <see cref="SdrfSample.CopiedFrom"/>.** A search that re-analyses a
    /// curated SDRF carries that SDRF's sample columns cell for cell, never parsed. They are somebody
    /// else's statements about their samples, which this search does not make, so resolving them would
    /// be rewriting them. The assay half is still built here.
    ///
    /// What it will NOT do is invent a sample fact. If a caller cannot supply organism part or
    /// disease, the build fails rather than writing "not available" — see
    /// <see cref="SdrfBuilderOptions.RequireSampleMetadata"/>.
    /// </summary>
    public static class SdrfBuilder
    {
        // Column names, in the specification's block order: sample metadata, then data-file
        // metadata, then factor values.
        private const string SourceName = "source name";
        private const string Organism = "characteristics[organism]";
        private const string OrganismPart = "characteristics[organism part]";
        private const string BiologicalReplicate = "characteristics[biological replicate]";
        private const string AssayName = "assay name";
        private const string TechnologyType = "technology type";
        private const string AcquisitionMethod = "comment[proteomics data acquisition method]";
        private const string Label = "comment[label]";
        private const string Instrument = "comment[instrument]";
        private const string CleavageAgent = "comment[cleavage agent details]";
        private const string ModificationParameters = "comment[modification parameters]";
        private const string PrecursorTolerance = "comment[precursor mass tolerance]";
        private const string FragmentTolerance = "comment[fragment mass tolerance]";
        private const string DissociationMethod = "comment[dissociation method]";
        private const string FractionIdentifier = "comment[fraction identifier]";
        private const string TechnicalReplicate = "comment[technical replicate]";
        private const string DataFile = "comment[data file]";
        private const string SearchedDataFile = "comment[searched data file]";
        private const string PxAccession = "comment[proteomexchange accession number]";
        private const string SoftwareColumn = "comment[software]";
        private const string SdrfVersionColumn = "comment[sdrf version]";
        private const string SdrfTemplateColumn = "comment[sdrf template]";

        // The comment columns the builder writes itself; an extension comment may not reuse one, and
        // SdrfSampleCopy never copies one (the search writes its own).
        internal static readonly IReadOnlySet<string> BuiltInCommentColumns = new HashSet<string>(StringComparer.Ordinal)
        {
            AcquisitionMethod, Label, Instrument, CleavageAgent, ModificationParameters, PrecursorTolerance,
            FragmentTolerance, DissociationMethod, FractionIdentifier, TechnicalReplicate, DataFile,
            SearchedDataFile, PxAccession, SoftwareColumn, SdrfVersionColumn, SdrfTemplateColumn
        };

        /// <summary>The one value SDRF defines for this column in an MS experiment.</summary>
        private const string TechnologyTypeValue = "proteomic profiling by mass spectrometry";

        /// <summary>
        /// Characteristics columns SDRF requires of every document, and which are therefore emitted
        /// whether or not the caller supplied a value.
        ///
        /// Every other column this builder writes is unconditional, so a caller cannot omit one by
        /// accident. These are the exception, because they arrive through
        /// <see cref="SdrfSample.Characteristics"/> — an open dictionary — and a caller that simply
        /// does not populate it produces a document with the column MISSING rather than empty.
        ///
        /// That distinction is the whole reason for this list. A missing column is invisible to
        /// every instrument built to detect thin metadata: <see cref="SdrfCoverage"/> measures the
        /// fill rate of columns that EXIST, so an absent column has no fill rate to report at all.
        /// An empty column is visible, honest, and permitted — the specification marks organism part
        /// required but allows the reserved words, and a fifth of the curated corpus uses one.
        ///
        /// So the rule is: always emit the column; let <see cref="Missing"/> decide what goes in it.
        /// </summary>
        private static readonly string[] RequiredCharacteristics = { OrganismPart };

        /// <summary>
        /// Characteristics columns the builder writes from a dedicated <see cref="SdrfSample"/>
        /// property, and which therefore may not arrive through either dictionary as well.
        ///
        /// <see cref="BuildHeader"/> emits both unconditionally, so a key naming one would add a
        /// SECOND column of the same name, and <see cref="SdrfValidator"/> does not look for
        /// duplicate columns. They are exactly the columns <see cref="SdrfSampleBlock.CharacteristicColumns"/>
        /// harvests from a deposited SDRF, so copying a block in whole would hit this.
        /// </summary>
        private static readonly Dictionary<string, string> BuiltInCharacteristics = new(StringComparer.Ordinal)
        {
            [Organism] = nameof(SdrfSample.Organism),
            [BiologicalReplicate] = nameof(SdrfSample.BiologicalReplicate)
        };

        public static SdrfDocument Build(IEnumerable<SdrfRowInput> rows, SdrfBuilderOptions? options = null)
        {
            if (rows is null) throw new ArgumentNullException(nameof(rows));
            options ??= new SdrfBuilderOptions();
            RequireUsableTemplate(options);

            var inputs = rows.ToList();
            if (inputs.Count == 0)
                throw new ArgumentException("An SDRF document needs at least one row.", nameof(rows));

            // Build null-checks its argument, so the members it goes on to dereference are checked
            // here too. Without this, a null Assay or a null Characteristics dictionary surfaces as
            // a NullReferenceException thrown from inside a LINQ lambda, which tells the caller
            // neither which row was wrong nor what was missing -- and the entry point has already
            // established ArgumentException as the contract for a malformed input.
            for (int i = 0; i < inputs.Count; i++)
                RequireComplete(inputs[i], i);
            RequireOneKindPerColumn(inputs);
            bool copied = RequireOneSampleSource(inputs);

            // Multi-cardinality columns are as wide as the widest row needs, and every row pads to
            // that width. Sizing per row would produce a ragged document.
            int modificationSlots = Math.Max(1, inputs.Max(r =>
                r.Assay.FixedModifications.Count + r.Assay.VariableModifications.Count));

            // Written only when some row was searched from a file other than the one acquired, so a
            // caller that never sets it gets byte-for-byte the document it got before.
            // A replicate column is all or nothing. Specification v2.0.0 wants a value on every row of one that is
            // present, allows no `not available` in it, and says to leave it out when the structure is not known. So one
            // unknown row leaves out the whole column, known numbers included: no partial form is valid. Under
            // RequireSampleMetadata the column stays, and the unknown cell is refused as any missing fact is.
            var optional = new OptionalColumns(
                SearchedDataFile: inputs.Any(r => !string.IsNullOrWhiteSpace(r.Assay.SearchedDataFileName)),
                BiologicalReplicate: options.RequireSampleMetadata
                    || inputs.All(r => r.Sample.Pooled || r.Sample.BiologicalReplicate is not null),
                TechnicalReplicate: options.RequireSampleMetadata
                    || inputs.All(r => r.Assay.TechnicalReplicate is not null));

            if (copied)
            {
                // Every copy has the same column sequence (RequireOneSampleSource), so the first row's is the header's.
                var copyColumns = inputs[0].Sample.CopiedFrom!.Cells.Select(c => c.Key).ToList();
                var copyHeader = new SdrfHeader(BuildCopiedHeader(copyColumns, modificationSlots, optional, options));
                var copyRows = inputs
                    .Select(input => new SdrfRow(copyHeader, BuildCopiedCells(input, modificationSlots, optional, options)))
                    .ToList();
                return new SdrfDocument(copyHeader, copyRows);
            }

            // Union with the required set, so a caller who supplied no characteristics at all still
            // gets a spec-conformant header. See RequiredCharacteristics for why absent is worse
            // than empty.
            // BOTH dictionaries join one union. If the free-text keys did not, a row would carry a
            // cell the header never declared and the table would go ragged -- the defect class this
            // builder has already been fixed for twice.
            var characteristicColumns = inputs
                .SelectMany(r => r.Sample.Characteristics.Keys.Concat(r.Sample.RawCharacteristics.Keys))
                .Concat(RequiredCharacteristics)
                .Distinct(StringComparer.Ordinal)
                .OrderBy(c => c, StringComparer.Ordinal)
                .ToList();

            // Sorted ordinally rather than left in insertion order, so two rows that name their
            // columns in different orders still produce one deterministic header.
            var factorColumns = inputs
                .SelectMany(r => r.Sample.FactorValues.Keys.Append(r.Sample.FactorValueColumn))
                .Where(c => !string.IsNullOrWhiteSpace(c))
                .Select(c => c!)
                .Distinct(StringComparer.Ordinal)
                .OrderBy(c => c, StringComparer.Ordinal)
                .ToList();

            // Extension comments: one union, sorted, like every other multi-row column set. Empty for a
            // caller that sets none, so its document is unchanged.
            var commentColumns = inputs
                .SelectMany(r => r.Sample.Comments.Keys)
                .Distinct(StringComparer.Ordinal)
                .OrderBy(c => c, StringComparer.Ordinal)
                .ToList();

            var header = new SdrfHeader(BuildHeader(
                characteristicColumns, factorColumns, modificationSlots, optional, commentColumns, options));

            var built = inputs
                .Select(input => new SdrfRow(header,
                    BuildCells(input, characteristicColumns, factorColumns, modificationSlots, optional, commentColumns, options)))
                .ToList();

            return new SdrfDocument(header, built);
        }

        /// <summary>Columns a document has only when its rows call for them; decided once, for the header and every row.</summary>
        private readonly record struct OptionalColumns(bool SearchedDataFile, bool BiologicalReplicate, bool TechnicalReplicate);

        /// <summary>
        /// The two forms specification v2.0.0 allows for <c>comment[sdrf template]</c>: <c>NT=name;VV=vX.Y.Z</c> and
        /// <c>name vX.Y.Z</c>. The pattern is the base template's own.
        /// </summary>
        private static readonly Regex TemplateDeclaration = new(
            @"^(?:NT=(?<name>[\w-]+);VV=|(?<name>[\w-]+) )v(?<major>\d+)\.\d+\.\d+(?:-[\w.]+)?\z", RegexOptions.CultureInvariant);

        /// <summary>
        /// The templates whose MAJOR version is the specification's (VERSIONING.adoc, "Version Compatibility Matrix").
        /// Every other template has its own: <c>human v1.1.0</c> is right beside specification v2.0.0.
        /// </summary>
        private static readonly HashSet<string> CoreTemplates = new(StringComparer.Ordinal) { "base", "sample-metadata", "ms-proteomics" };

        /// <summary>
        /// Refuses a template no validator could read, and a core template of another major version than the
        /// specification the file declares. Either would go out silently: nothing downstream here reads the column.
        /// </summary>
        private static void RequireUsableTemplate(SdrfBuilderOptions options)
        {
            if (string.IsNullOrWhiteSpace(options.SdrfTemplate)) return;

            var declared = TemplateDeclaration.Match(options.SdrfTemplate);
            if (!declared.Success)
                throw new ArgumentException(
                    $"{nameof(SdrfBuilderOptions.SdrfTemplate)} is '{options.SdrfTemplate}'; the specification takes " +
                    "'NT=name;VV=vX.Y.Z' or 'name vX.Y.Z'.", nameof(options));

            if (string.IsNullOrWhiteSpace(options.SdrfVersion) || !CoreTemplates.Contains(declared.Groups["name"].Value)) return;
            if (options.SdrfVersion.TrimStart('v', 'V').Split('.')[0] != declared.Groups["major"].Value)
                throw new ArgumentException(
                    $"{nameof(SdrfBuilderOptions.SdrfVersion)} '{options.SdrfVersion}' and {nameof(SdrfBuilderOptions.SdrfTemplate)} " +
                    $"'{options.SdrfTemplate}' have different major versions, which the specification keeps equal for this " +
                    "template. Set both, or leave one blank.", nameof(options));
        }

        /// <summary>
        /// Checks the one row for the nulls <see cref="Build"/> would otherwise dereference. The
        /// collection properties default to empty, so reaching this with a null means the caller set
        /// one to null explicitly; an empty list or dictionary is what it wants instead.
        /// </summary>
        private static void RequireComplete(SdrfRowInput input, int index)
        {
            if (input is null)
                throw new ArgumentException($"Row {index} is null.", nameof(input));
            if (input.Sample is null)
                throw new ArgumentException($"Row {index} has no sample.", nameof(input));
            if (input.Assay is null)
                throw new ArgumentException($"Row {index} has no assay.", nameof(input));
            if (input.Sample.Characteristics is null)
                throw new ArgumentException(
                    $"Row {index} has a null {nameof(SdrfSample.Characteristics)}; pass an empty " +
                    "dictionary for a sample with no characteristics.", nameof(input));
            if (input.Assay.FixedModifications is null)
                throw new ArgumentException(
                    $"Row {index} has a null {nameof(SdrfAssay.FixedModifications)}; pass an empty " +
                    "list for a search with none.", nameof(input));
            if (input.Assay.VariableModifications is null)
                throw new ArgumentException(
                    $"Row {index} has a null {nameof(SdrfAssay.VariableModifications)}; pass an " +
                    "empty list for a search with none.", nameof(input));
            if (input.Sample.RawCharacteristics is null)
                throw new ArgumentException(
                    $"Row {index} has a null {nameof(SdrfSample.RawCharacteristics)}; pass an empty " +
                    "dictionary for a sample with no free-text characteristics.", nameof(input));
            if (input.Sample.FactorValues is null)
                throw new ArgumentException(
                    $"Row {index} has a null {nameof(SdrfSample.FactorValues)}; pass an empty " +
                    "dictionary for a sample with no factor values.", nameof(input));
            if (input.Sample.Comments is null)
                throw new ArgumentException(
                    $"Row {index} has a null {nameof(SdrfSample.Comments)}; pass an empty " +
                    "dictionary for a sample with no extension comments.", nameof(input));
            foreach (var key in input.Sample.Comments.Keys)
            {
                if (string.IsNullOrWhiteSpace(key)
                    || !key.StartsWith("comment[", StringComparison.Ordinal) || !key.EndsWith(']'))
                    throw new ArgumentException(
                        $"Row {index} has an extension comment keyed '{key}'; {nameof(SdrfSample.Comments)} " +
                        "takes comment[...] columns only. Characteristics go in Characteristics or " +
                        "RawCharacteristics, factors in FactorValues.", nameof(input));
                if (BuiltInCommentColumns.Contains(key))
                    throw new ArgumentException(
                        $"Row {index} has an extension comment '{key}', which the builder already writes " +
                        "from the assay; set it there instead, so one column is never written twice.", nameof(input));
            }

            // A blank key would become a column with no name. The factor union already drops one,
            // which loses its value silently; refusing all three alike tells the caller instead.
            if (input.Sample.Characteristics.Keys
                    .Concat(input.Sample.RawCharacteristics.Keys)
                    .Concat(input.Sample.FactorValues.Keys)
                    .Any(string.IsNullOrWhiteSpace))
                throw new ArgumentException(
                    $"Row {index} has a characteristic or factor value keyed by a blank column name.",
                    nameof(input));

            // Refused rather than skipped: skipping would drop the caller's value without a word,
            // and the value belongs in the property the builder writes the column from.
            var builtIn = input.Sample.Characteristics.Keys
                .Concat(input.Sample.RawCharacteristics.Keys)
                .Where(BuiltInCharacteristics.ContainsKey)
                .Distinct(StringComparer.Ordinal)
                .OrderBy(c => c, StringComparer.Ordinal)
                .ToList();
            if (builtIn.Count > 0)
                throw new ArgumentException(
                    $"Row {index} has a characteristic '{builtIn[0]}', which the builder already writes " +
                    $"from {nameof(SdrfSample)}.{BuiltInCharacteristics[builtIn[0]]}; set it there " +
                    "instead, so one column is never written twice.", nameof(input));

            // One column space, two dictionaries. Preferring either one silently is how a column
            // comes to mean a term on some rows and free text on others.
            var both = input.Sample.Characteristics.Keys
                .Intersect(input.Sample.RawCharacteristics.Keys, StringComparer.Ordinal)
                .OrderBy(c => c, StringComparer.Ordinal)
                .ToList();
            if (both.Count > 0)
                throw new ArgumentException(
                    $"Row {index} puts {string.Join(", ", both)} in both " +
                    $"{nameof(SdrfSample.Characteristics)} and {nameof(SdrfSample.RawCharacteristics)}. " +
                    "A column may be a term or free text, not both; decide in the caller.", nameof(input));

            // Same rule, one level up: FactorValue/FactorValueColumn is shorthand for a one-entry
            // FactorValues, and two statements of one row's factors that disagree is a caller error.
            if (input.Sample.FactorValues.Count > 0
                && !string.IsNullOrWhiteSpace(input.Sample.FactorValueColumn))
                throw new ArgumentException(
                    $"Row {index} sets both {nameof(SdrfSample.FactorValues)} and " +
                    $"{nameof(SdrfSample.FactorValueColumn)}. The pair is the one-factor shorthand " +
                    "for the dictionary; use one or the other.", nameof(input));

            if (input.Sample.CopiedFrom is not null)
                RequireCopyAlone(input.Sample, index);
        }

        /// <summary>
        /// A row carrying <see cref="SdrfSample.CopiedFrom"/> takes its sample columns from the copy and nowhere else:
        /// one source of truth per row. Each copied value must be writable as it stands.
        /// </summary>
        private static void RequireCopyAlone(SdrfSample sample, int index)
        {
            var copy = sample.CopiedFrom!;
            if (!string.Equals(sample.SourceName, copy.SourceName, StringComparison.Ordinal))
                throw new ArgumentException(
                    $"Row {index} sets {nameof(SdrfSample.SourceName)} '{sample.SourceName}' but copies source name " +
                    $"'{copy.SourceName}'. With {nameof(SdrfSample.CopiedFrom)}, set it to the copied source name.", "input");

            var alsoSet = new List<string>();
            if (sample.Organism is not null) alsoSet.Add(nameof(SdrfSample.Organism));
            if (sample.Characteristics.Count > 0) alsoSet.Add(nameof(SdrfSample.Characteristics));
            if (sample.RawCharacteristics.Count > 0) alsoSet.Add(nameof(SdrfSample.RawCharacteristics));
            // 1 is the property's default, so it cannot be told from "unset"; anything else, null included, was set.
            if (sample.BiologicalReplicate != 1) alsoSet.Add(nameof(SdrfSample.BiologicalReplicate));
            // A copied replicate cell already says `pooled` where the input did.
            if (sample.Pooled) alsoSet.Add(nameof(SdrfSample.Pooled));
            if (sample.FactorValue is not null) alsoSet.Add(nameof(SdrfSample.FactorValue));
            if (sample.FactorValueColumn is not null) alsoSet.Add(nameof(SdrfSample.FactorValueColumn));
            if (sample.FactorValues.Count > 0) alsoSet.Add(nameof(SdrfSample.FactorValues));
            if (sample.Comments.Count > 0) alsoSet.Add(nameof(SdrfSample.Comments));
            if (alsoSet.Count > 0)
                throw new ArgumentException(
                    $"Row {index} ('{copy.SourceName}') sets {nameof(SdrfSample.CopiedFrom)} and also " +
                    $"{string.Join(", ", alsoSet)}. The copy is the row's only source of sample columns; leave the others unset.",
                    "input");

            foreach (var cell in copy.Cells)
            {
                // A blank comment[...] is carried as it stands: it describes the file or the record, not the sample
                // (of the 357 curated SDRFs with a blank copied cell, 322 have blanks only in comment[file uri]),
                // SdrfDocument writes an empty cell unchanged, and SdrfValidator only warns (EmptyCell).
                if (string.IsNullOrWhiteSpace(cell.Value) && !IsComment(cell.Key))
                    throw new ArgumentException(
                        $"Row {index} ('{copy.SourceName}') copies a blank '{cell.Key}'. A blank sample fact is not a " +
                        "statement anybody made, and the copy does not invent one; fix the input SDRF.", "input");
                if (cell.Value.IndexOfAny(new[] { '\t', '\n', '\r' }) >= 0)
                    throw new ArgumentException(
                        $"Row {index} ('{copy.SourceName}') copies a '{cell.Key}' containing a tab or newline, which an " +
                        "SDRF cell cannot hold; the format defines no escape mechanism.", "input");
            }
        }

        /// <summary>
        /// Every row carries <see cref="SdrfSample.CopiedFrom"/> or none does, and every copy has the same columns in
        /// the same order: one input document gives one header, and anything else is a caller error. True when
        /// every row is a copy.
        /// </summary>
        private static bool RequireOneSampleSource(IReadOnlyList<SdrfRowInput> inputs)
        {
            int copies = inputs.Count(r => r.Sample.CopiedFrom is not null);
            if (copies == 0) return false;
            if (copies != inputs.Count)
                throw new ArgumentException(
                    $"{copies} of {inputs.Count} rows set {nameof(SdrfSample.CopiedFrom)}. Copy every row's sample " +
                    "columns from the input SDRF, or none.", nameof(inputs));

            var first = inputs[0].Sample.CopiedFrom!.Cells.Select(c => c.Key).ToList();
            for (int i = 1; i < inputs.Count; i++)
            {
                var columns = inputs[i].Sample.CopiedFrom!.Cells.Select(c => c.Key);
                if (!columns.SequenceEqual(first, StringComparer.Ordinal))
                    throw new ArgumentException(
                        $"Row {i} copies different sample columns from row 0. Every copy must come from one input " +
                        "SDRF, so that the document has one header.", nameof(inputs));
            }
            return true;
        }

        /// <summary>
        /// The same rule <see cref="RequireComplete"/> applies within a row, applied across rows: the
        /// header union merges every row's keys into ONE column, so a column that is a term on one row
        /// and free text on another would mean two different things in one document just as surely as
        /// a key in both dictionaries of a single row would.
        /// </summary>
        private static void RequireOneKindPerColumn(IReadOnlyList<SdrfRowInput> inputs)
        {
            var termColumns = inputs
                .SelectMany(r => r.Sample.Characteristics.Keys)
                .ToHashSet(StringComparer.Ordinal);
            var mixed = inputs
                .SelectMany(r => r.Sample.RawCharacteristics.Keys)
                .Where(termColumns.Contains)
                .Distinct(StringComparer.Ordinal)
                .OrderBy(c => c, StringComparer.Ordinal)
                .ToList();
            if (mixed.Count > 0)
                throw new ArgumentException(
                    $"{string.Join(", ", mixed)} is a term on some rows and free text on others. " +
                    "One column holds one kind of value in a document; decide in the caller.",
                    nameof(inputs));
        }

        private static List<string> BuildHeader(
            IReadOnlyList<string> characteristics, IReadOnlyList<string> factors,
            int modificationSlots, OptionalColumns optional, IReadOnlyList<string> comments, SdrfBuilderOptions options)
        {
            var names = new List<string> { SourceName, Organism };
            names.AddRange(characteristics);
            if (optional.BiologicalReplicate) names.Add(BiologicalReplicate);

            AddAssayColumns(names, modificationSlots, optional, options);

            names.AddRange(comments);
            names.AddRange(factors);
            return names;
        }

        /// <summary>
        /// The header when every row carries <see cref="SdrfSample.CopiedFrom"/>: <c>source name</c> first, the copied
        /// characteristics where characteristics go, then <c>material type</c> (the MAGE-TAB sample column that closes
        /// the sample section), the builder's assay block, the copied comments where extension comments go, and the
        /// copied factor values last. Within each group, the input's order, repeats kept.
        /// </summary>
        private static List<string> BuildCopiedHeader(
            IReadOnlyList<string> copied, int modificationSlots, OptionalColumns optional, SdrfBuilderOptions options)
        {
            var names = new List<string> { SourceName };
            names.AddRange(copied.Where(IsCharacteristic));
            names.AddRange(copied.Where(IsMaterialType));
            AddAssayColumns(names, modificationSlots, optional, options);
            names.AddRange(copied.Where(IsComment));
            names.AddRange(copied.Where(IsFactor));
            return names;
        }

        private static bool IsCharacteristic(string column) => column.StartsWith("characteristics[", StringComparison.Ordinal);
        private static bool IsMaterialType(string column) => string.Equals(column, SdrfSampleCopy.MaterialTypeColumn, StringComparison.Ordinal);
        private static bool IsComment(string column) => column.StartsWith("comment[", StringComparison.Ordinal);
        private static bool IsFactor(string column) => column.StartsWith("factor value[", StringComparison.Ordinal);

        /// <summary>The assay and document columns, from <c>assay name</c> to <c>comment[sdrf template]</c>.</summary>
        private static void AddAssayColumns(List<string> names, int modificationSlots, OptionalColumns optional, SdrfBuilderOptions options)
        {
            names.Add(AssayName);
            names.Add(TechnologyType);
            names.Add(AcquisitionMethod);
            names.Add(Label);
            names.Add(Instrument);
            names.Add(CleavageAgent);
            for (int i = 0; i < modificationSlots; i++) names.Add(ModificationParameters);
            names.Add(PrecursorTolerance);
            names.Add(FragmentTolerance);
            names.Add(DissociationMethod);
            names.Add(FractionIdentifier);
            if (optional.TechnicalReplicate) names.Add(TechnicalReplicate);
            names.Add(DataFile);
            if (optional.SearchedDataFile) names.Add(SearchedDataFile);

            if (!string.IsNullOrWhiteSpace(options.ProteomeXchangeAccession)) names.Add(PxAccession);
            if (options.Software is not null) names.Add(SoftwareColumn);
            if (!string.IsNullOrWhiteSpace(options.SdrfVersion)) names.Add(SdrfVersionColumn);
            if (!string.IsNullOrWhiteSpace(options.SdrfTemplate)) names.Add(SdrfTemplateColumn);
        }

        private static List<string> BuildCells(
            SdrfRowInput input, IReadOnlyList<string> characteristics, IReadOnlyList<string> factors,
            int modificationSlots, OptionalColumns optional, IReadOnlyList<string> comments, SdrfBuilderOptions options)
        {
            var sample = input.Sample;
            var cells = new List<string>
            {
                Required(sample.SourceName, SourceName, options),
                Term(sample.Organism, Organism, options)
            };

            foreach (var column in characteristics)
            {
                if (sample.Characteristics.TryGetValue(column, out var term))
                    cells.Add(Term(term, column, options));
                else if (sample.RawCharacteristics.TryGetValue(column, out var free))
                    // Verbatim, reserved words included: this cell is somebody else's statement and
                    // the builder is carrying it, not making it. Blank is the one case it will not
                    // pass on -- Required turns that into the same reserved word an absent cell
                    // gets, because a blank cell and a missing one make the same claim.
                    cells.Add(Required(free, column, options));
                else if (RequiredCharacteristics.Contains(column, StringComparer.Ordinal))
                    // D17 governs the columns the SPECIFICATION requires: opting in and then leaving
                    // one blank is what fills the corpus with reserved words, so it refuses.
                    cells.Add(Missing(column, options));
                else
                    // But a column that exists only because ANOTHER row carried it is a different
                    // case. One described sample must not fail the whole document, and "this sample
                    // has no age" is exactly what the reserved word is for -- the column is here
                    // because somewhere a real value was supplied, and this cell marks who lacks it.
                    cells.Add(SdrfReserved.NotAvailable);
            }

            // Built even when the column is left out, so a 0-based number is still refused.
            string biologicalReplicate = BiologicalReplicateCell(sample, options);
            if (optional.BiologicalReplicate) cells.Add(biologicalReplicate);

            AddAssayCells(cells, input, modificationSlots, optional, options);

            foreach (var column in comments)
                // A row without this key: for a provenance override column that means "no override,
                // the row default holds", which is not-applicable rather than not-available.
                cells.Add(sample.Comments.TryGetValue(column, out var comment) && !string.IsNullOrWhiteSpace(comment)
                    ? comment
                    : SdrfReserved.NotApplicable);

            foreach (var column in factors)
            {
                if (sample.FactorValues.TryGetValue(column, out var factor)
                    && !string.IsNullOrWhiteSpace(factor))
                    cells.Add(factor);
                else if (string.Equals(sample.FactorValueColumn, column, StringComparison.Ordinal)
                         && !string.IsNullOrWhiteSpace(sample.FactorValue))
                    cells.Add(sample.FactorValue);
                else
                    // A sample that has no value for a factor another row declares is not applicable
                    // to it -- which is a different claim from "not available", and the right one.
                    cells.Add(SdrfReserved.NotApplicable);
            }

            return cells;
        }

        /// <summary>
        /// The cells of a row carrying <see cref="SdrfSample.CopiedFrom"/>, in <see cref="BuildCopiedHeader"/>'s order.
        /// The copied values are written exactly as given; only the assay block is built.
        /// </summary>
        private static List<string> BuildCopiedCells(
            SdrfRowInput input, int modificationSlots, OptionalColumns optional, SdrfBuilderOptions options)
        {
            var copied = input.Sample.CopiedFrom!.Cells;
            var cells = new List<string> { input.Sample.CopiedFrom.SourceName };
            cells.AddRange(copied.Where(c => IsCharacteristic(c.Key)).Select(c => c.Value));
            cells.AddRange(copied.Where(c => IsMaterialType(c.Key)).Select(c => c.Value));
            AddAssayCells(cells, input, modificationSlots, optional, options);
            cells.AddRange(copied.Where(c => IsComment(c.Key)).Select(c => c.Value));
            cells.AddRange(copied.Where(c => IsFactor(c.Key)).Select(c => c.Value));
            return cells;
        }

        /// <summary>The cells under <see cref="AddAssayColumns"/>' columns, which every row builds the same way.</summary>
        private static void AddAssayCells(
            List<string> cells, SdrfRowInput input, int modificationSlots, OptionalColumns optional, SdrfBuilderOptions options)
        {
            var sample = input.Sample;
            var assay = input.Assay;
            cells.Add(Required(assay.AssayName, AssayName, options));
            cells.Add(TechnologyTypeValue);
            cells.Add(Term(assay.AcquisitionMethod, AcquisitionMethod, options));
            cells.Add(LabelCell(sample.Label, options));
            cells.Add(InstrumentCell(assay.Instrument, options));
            cells.Add(CleavageAgentCell(assay.CleavageAgent, options));

            var modifications = ModificationCells(assay, options).ToList();
            for (int i = 0; i < modificationSlots; i++)
                cells.Add(i < modifications.Count ? modifications[i] : SdrfReserved.NotApplicable);

            cells.Add(ToleranceCell(assay.PrecursorMassTolerance, PrecursorTolerance, options));
            cells.Add(ToleranceCell(assay.ProductMassTolerance, FragmentTolerance, options));
            cells.Add(DissociationCell(assay.DissociationType, options));
            cells.Add(Positive(assay.Fraction, FractionIdentifier, options));
            string technicalReplicate = Positive(assay.TechnicalReplicate, TechnicalReplicate, options);
            if (optional.TechnicalReplicate) cells.Add(technicalReplicate);
            cells.Add(Required(assay.DataFileName, DataFile, options));
            if (optional.SearchedDataFile)
                // A row whose search read the acquired file itself names that file again, so the
                // column says "no transformation" rather than leaving the reader to guess.
                // Through Required, like the comment[data file] cell one line above. Writing the
                // fallback raw meant that a row with a blank DataFileName produced "not available"
                // in one column and an EMPTY cell in the other -- two cells disagreeing about the
                // same absence, plus an EmptyCell warning from the lint.
                cells.Add(Required(
                    string.IsNullOrWhiteSpace(assay.SearchedDataFileName)
                        ? assay.DataFileName
                        : assay.SearchedDataFileName,
                    SearchedDataFile, options));

            if (!string.IsNullOrWhiteSpace(options.ProteomeXchangeAccession))
                cells.Add(options.ProteomeXchangeAccession);
            if (options.Software is not null)
                cells.Add(SoftwareCell(options));
            if (!string.IsNullOrWhiteSpace(options.SdrfVersion))
                // Either casing of the prefix is stripped before ours is added. Stripping only 'v'
                // turned a caller's "V1.1.0" into "vV1.1.0", and nothing downstream validates this
                // column, so the malformed value would have gone out silently. The specification
                // asks for vMAJOR.MINOR.PATCH.
                cells.Add("v" + options.SdrfVersion.TrimStart('v', 'V'));
            if (!string.IsNullOrWhiteSpace(options.SdrfTemplate))
                cells.Add(options.SdrfTemplate);
        }

        /// <summary>
        /// The instrument. mzML supplies it already accessioned; a Thermo RAW supplies a name with
        /// an empty accession, which is resolved here against PSI-MS's instrument models, since the
        /// raw reader must not carry an ontology. Only an instrument model counts: a bare name
        /// lookup turned a RAW file's device family "MS" into UO:0000028 "millisecond". The rule is
        /// <see cref="InstrumentModelCvTerms"/>, shared with the mzML writer.
        /// </summary>
        private static string InstrumentCell(CvParam? instrument, SdrfBuilderOptions options)
        {
            if (instrument is null) return Missing(Instrument, options);

            if (string.IsNullOrEmpty(instrument.Accession)
                && !string.IsNullOrEmpty(instrument.Name)
                && InstrumentModelCvTerms.TryGetByName(instrument.Name, out var resolved))
                instrument = resolved;

            // Neither a name nor an accession is not a term, and SdrfCell.ToCell rightly refuses
            // it. That refusal must not be how a lenient build ends: RequireSampleMetadata = false
            // exists precisely so a finished search is never thrown away, and an ArgumentException
            // raised from a formatting helper would defeat it. Route it through Missing, which is
            // the one place that decides what an absent value costs.
            if (string.IsNullOrEmpty(instrument.Accession) && string.IsNullOrEmpty(instrument.Name))
                return Missing(Instrument, options);

            return string.IsNullOrEmpty(instrument.Accession)
                // Named but unresolvable. The specification allows NT= with no AC=, and that is
                // honest: it says which instrument without claiming a term we could not find.
                ? SdrfCell.ToCell(new CvParam("", "", instrument.Name, ""))
                : SdrfCell.ToCell(instrument);
        }

        private static string CleavageAgentCell(Omics.Digestion.DigestionAgent? agent, SdrfBuilderOptions options)
        {
            if (agent is null) return Missing(CleavageAgent, options);

            // Protease carries its own PSI-MS accession, from the embedded proteases.tsv. Nine
            // MetaMorpheus proteases have none; the specification permits NT= alone, and inventing
            // an accession for them would be worse than omitting one.
            string accession = agent is Protease protease ? protease.PsiMsAccessionNumber : "";
            string name = agent is Protease named && !string.IsNullOrEmpty(named.PsiMsName)
                ? named.PsiMsName
                : agent.Name;

            // Same reason as InstrumentCell: an agent that names nothing cannot be written as a
            // term, and a lenient build must get a reserved word rather than an exception.
            if (string.IsNullOrEmpty(accession) && string.IsNullOrEmpty(name))
                return Missing(CleavageAgent, options);

            return SdrfCell.ToCell(new CvParam(
                string.IsNullOrEmpty(accession) ? "" : "MS", accession ?? "", name, ""));
        }

        /// <summary>
        /// One cell per modification, fixed first. The accession comes from the modification's own
        /// UNIMOD database reference — mzLib already resolves it when loading — and the target
        /// residues from its motif.
        /// </summary>
        private static IEnumerable<string> ModificationCells(SdrfAssay assay, SdrfBuilderOptions options)
        {
            foreach (var mod in assay.FixedModifications) yield return ModificationCell(mod, "Fixed", options);
            foreach (var mod in assay.VariableModifications) yield return ModificationCell(mod, "Variable", options);
        }

        /// <summary>
        /// NT= carries the BARE modification name and TA= carries the residue, which is what the
        /// specification's own examples show — "NT=Oxidation;AC=UNIMOD:35;TA=M;MT=Variable".
        ///
        /// So the name comes from <see cref="Modification.OriginalId"/>, not
        /// <see cref="Modification.IdWithMotif"/>. mzLib's Modification constructor sets
        /// IdWithMotif to "Oxidation on M" whenever a target is present (Modification.cs:78), so
        /// taking the name from there wrote the motif twice, and once in a field that is not for it.
        /// OriginalId is the same choice ProFormaConverter.cs:159 makes when it emits a modification
        /// name into an external format.
        ///
        /// When the modification is accessioned to a Unimod record the embedded Unimod holds, NT= is
        /// that record's name instead: the accession is the term, and its name is Unimod's. A search
        /// engine's own id is not: MetaMorpheus names UNIMOD:737 "TMT10" and UNIMOD:21
        /// "Phosphorylation", where the curated corpus writes TMT6plex and Phospho.
        ///
        /// A terminal modification says which terminus in PP=, and its TA= is left out when the motif
        /// is X ("any residue"), which names no residue. MetaMorpheus 1.1.13 wrote TMT's N-terminal
        /// label as "NT=TMT10;AC=UNIMOD:737;TA=X;MT=Fixed"; the corpus writes
        /// "NT=TMT6plex;AC=UNIMOD:737;PP=Any N-term;MT=Fixed".
        /// </summary>
        private static string ModificationCell(Modification mod, string modificationType, SdrfBuilderOptions options)
        {
            string accession = "";
            string? unimodId = null;
            if (mod.DatabaseReference is not null
                && mod.DatabaseReference.TryGetValue("Unimod", out var unimod)
                && unimod.Count > 0)
            {
                unimodId = unimod.First();
                accession = "UNIMOD:" + unimodId;
            }

            string? terminus = TerminusOf(mod.LocationRestriction);
            var extras = new List<(string, string)>();
            if (mod.Target is not null && !(terminus is not null && mod.Target.ToString() == "X"))
                extras.Add(("TA", mod.Target.ToString()));
            if (terminus is not null) extras.Add(("PP", terminus));
            extras.Add(("MT", modificationType));

            // IdWithMotif is only ever populated when OriginalId is, so this fallback order is the
            // safe one; the reverse could never reach OriginalId.
            string name = (unimodId is not null && UnimodNames.Value.TryGetValue(unimodId.Trim(), out var unimodName)
                    ? unimodName
                    : null)
                ?? mod.OriginalId ?? mod.IdWithMotif ?? "";

            // As in InstrumentCell: a modification naming nothing and accessioned to nothing cannot
            // be written as a term, and must not throw out of a lenient build.
            if (string.IsNullOrEmpty(name) && string.IsNullOrEmpty(accession))
                return Missing(ModificationParameters, options);

            return SdrfCell.ToCell(
                new CvParam(string.IsNullOrEmpty(accession) ? "" : "UNIMOD", accession, name, ""),
                extras.ToArray());
        }

        /// <summary>
        /// SDRF's PP= for an mzLib location restriction, or null when the modification is not terminal.
        /// mzLib's "N-terminal." / "C-terminal." are the intact protein's termini and "Peptide N-terminal." /
        /// "Peptide C-terminal." any peptide's (ModificationLocalization.ModFits), which are SDRF's
        /// "Protein N-term" and "Any N-term". The nucleic-acid restrictions have no SDRF-Proteomics term.
        /// </summary>
        private static string? TerminusOf(string? locationRestriction) => locationRestriction switch
        {
            "N-terminal." => "Protein N-term",
            "C-terminal." => "Protein C-term",
            "Peptide N-terminal." => "Any N-term",
            "Peptide C-terminal." => "Any C-term",
            _ => null
        };

        /// <summary>
        /// Unimod record id -> Unimod's name for it, from the Unimod embedded in Omics. Only Unimod's own entries
        /// (ModificationType "Unimod") are read: <see cref="Mods"/> appends its isobaric labels to the same list under
        /// their own names ("TMT10"), accessioned to the same records. Lazy, so a build that writes no modification
        /// never touches <see cref="Mods"/>.
        /// </summary>
        private static readonly Lazy<Dictionary<string, string>> UnimodNames = new(() =>
        {
            var names = new Dictionary<string, string>(StringComparer.Ordinal);
            foreach (var unimodMod in Mods.UnimodModifications)
            {
                if (unimodMod.ModificationType != "Unimod" || string.IsNullOrEmpty(unimodMod.OriginalId)
                    || unimodMod.DatabaseReference is null
                    || !unimodMod.DatabaseReference.TryGetValue("Unimod", out var ids))
                    continue;
                // Every specificity of a record repeats its name, so which entry is kept does not matter here;
                // the ModificationType test above is what keeps "TMT10" from replacing "TMT6plex".
                foreach (string id in ids)
                    names[id.Trim()] = unimodMod.OriginalId;
            }
            return names;
        });

        /// <summary>
        /// Tolerances are written as a value and a unit ("10 ppm", "0.02 Da"), which is what the
        /// corpus does and what the specification's examples show — not as the MS:1001412/1001413
        /// cvParam pair the mzIdentML writer uses.
        ///
        /// INVARIANT CULTURE, because this is a number in a file format, not a number shown to a
        /// person: on a de-DE machine the default would write "0,02 Da", which no consumer parses.
        /// PpmTolerance and AbsoluteTolerance already format their own values this way
        /// (PpmTolerance.cs:38, AbsoluteTolerance.cs:38), as does <see cref="Positive"/> below.
        /// Their ToString is not reused here only because it renders "±10.0000 PPM", which is not
        /// the grammar SDRF asks for.
        /// </summary>
        private static string ToleranceCell(Tolerance? tolerance, string column, SdrfBuilderOptions options)
        {
            if (tolerance is null) return Missing(column, options);
            string value = tolerance.Value.ToString(System.Globalization.CultureInfo.InvariantCulture);
            return tolerance is PpmTolerance ? value + " ppm" : value + " Da";
        }

        private static string DissociationCell(DissociationType dissociation, SdrfBuilderOptions options)
        {
            if (DissociationTypeCvTerms.TryGetTerm(dissociation, out var term))
                return SdrfCell.ToCell(term);

            // PSI-MS has no term for aEPD, and Custom/Autodetect/AnyActivationType do not name a
            // method at all. Writing a near neighbour would silently join this run to the wrong
            // population, so say nothing instead.
            return Missing(DissociationMethod, options);
        }

        private static string SoftwareCell(SdrfBuilderOptions options)
        {
            // Only reached when the header added the column, which happens only when Software is
            // set -- BuildHeader and BuildCells test the same option.
            CvParam software = options.Software!;
            return string.IsNullOrWhiteSpace(options.SoftwareVersion)
                ? SdrfCell.ToCell(software)
                : SdrfCell.ToCell(software, ("VV", options.SoftwareVersion));
        }

        private static string Term(CvParam? term, string column, SdrfBuilderOptions options) =>
            term is null ? Missing(column, options) : SdrfCell.ToCell(term);

        /// <summary>
        /// <c>comment[label]</c>, in the form <see cref="SdrfBuilderOptions.LabelForm"/> asks for. A
        /// missing label, or one with no name to write bare, goes through <see cref="Term"/> exactly
        /// as any other term does.
        /// </summary>
        private static string LabelCell(CvParam? label, SdrfBuilderOptions options)
        {
            if (options.LabelForm != SdrfLabelForm.Bare || string.IsNullOrWhiteSpace(label?.Name))
                return Term(label, Label, options);

            // The same refusal SdrfCell.ToCell makes: the format has no escape for a separator.
            if (label!.Name.IndexOfAny(new[] { '\t', '\n', '\r' }) >= 0)
                throw new ArgumentException(
                    "An SDRF cell cannot contain a tab or newline; the format defines no escape " +
                    $"mechanism. Offending label: '{label.Name}'.", nameof(label));

            return label.Name;
        }

        private static string Required(string? value, string column, SdrfBuilderOptions options) =>
            string.IsNullOrWhiteSpace(value) ? Missing(column, options) : value;

        /// <summary>
        /// A replicate or fraction number: 1-based, and validated. SDRF replicate and fraction identifiers start
        /// at 1; mzLib's SpectraFileInfo stores them 0-based, so a caller that forwards those directly would write
        /// a 0 that every consumer reads as an error.
        ///
        /// <c>null</c> is a number nobody established -- a search with no experimental design does not know it --
        /// and is treated like any missing value (<see cref="Missing"/>): refused under RequireSampleMetadata, and
        /// otherwise <c>not available</c> for a fraction. A replicate column is left out instead, because the
        /// specification does not allow the word there (<see cref="OptionalColumns"/>). Writing 1 instead would state that every run is its own unfractionated
        /// sample, a filled cell no coverage report can flag.
        /// </summary>
        private static string Positive(int? value, string column, SdrfBuilderOptions options) =>
            value is null ? Missing(column, options)
            : value >= 1
                ? value.Value.ToString(System.Globalization.CultureInfo.InvariantCulture)
                : throw new MzLibException(
                    $"'{column}' must be 1-based and at least 1, but was {value}. mzLib's " +
                    "SpectraFileInfo stores replicates and fractions 0-based; add 1 before passing them.");

        /// <summary>
        /// A pool is written <c>pooled</c>, the specification's reserved word ("For pooled samples, use pooled for
        /// biological replicate"), and QuantProject reads it as a reference role. It is a statement, so it is never
        /// refused as missing. A pool has no replicate number, so a number other than the default beside it throws.
        /// </summary>
        private static string BiologicalReplicateCell(SdrfSample sample, SdrfBuilderOptions options) =>
            !sample.Pooled ? Positive(sample.BiologicalReplicate, BiologicalReplicate, options)
            : sample.BiologicalReplicate is null or 1 ? SdrfReserved.Pooled
            : throw new MzLibException(
                $"Sample '{sample.SourceName}' is {SdrfReserved.Pooled}, so '{BiologicalReplicate}' is written " +
                $"'{SdrfReserved.Pooled}', but {nameof(SdrfSample.BiologicalReplicate)} is {sample.BiologicalReplicate}. " +
                $"A pool has no replicate number; leave it at its default or null.");

        /// <summary>
        /// What to do when a value is not available.
        ///
        /// Under the default (<see cref="SdrfBuilderOptions.RequireSampleMetadata"/>) this THROWS.
        /// Writing a reserved word would produce a document that passes every validator, generates
        /// no drift findings, and says nothing — the failure mode this whole design exists to
        /// prevent. A caller that genuinely wants a partial document opts out explicitly.
        ///
        /// NOTE that the switch is named for the columns it exists for, but it guards EVERY column
        /// routed through here — comment[label] and comment[dissociation method] among them. So the
        /// message names the column that has no value rather than asserting that sample metadata is
        /// what is missing, which for those two would be untrue. Splitting the switch in two would
        /// be a design change rather than a wording fix, and no caller needs the halves separately
        /// yet.
        /// </summary>
        private static string Missing(string column, SdrfBuilderOptions options) =>
            options.RequireSampleMetadata
                ? throw new MzLibException(
                    $"No value for '{column}'. An SDRF that writes a reserved word wherever it " +
                    "cannot state a fact is uniformly consistent, passes validation, and cannot be " +
                    "mined. Supply the value, or set RequireSampleMetadata = false to accept a " +
                    "document that says nothing here.")
                : SdrfReserved.NotAvailable;
    }

    /// <summary>
    /// The SDRF reserved words, which the specification requires lowercase.
    ///
    /// Internal, per D19: nothing outside this assembly calls it. The builder is the only thing that
    /// writes a reserved word, and a consumer reading one back compares against the literal text the
    /// specification fixes, not against a constant this library owns.
    /// </summary>
    internal static class SdrfReserved
    {
        public const string NotAvailable = "not available";
        public const string NotApplicable = "not applicable";
        public const string Anonymized = "anonymized";
        public const string Pooled = "pooled";
    }
}
