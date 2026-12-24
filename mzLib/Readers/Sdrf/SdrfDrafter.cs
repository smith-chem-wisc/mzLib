using System.Text.RegularExpressions;
using MzLibUtil;
using Omics.Modifications;
using UsefulProteomicsDatabases;

namespace Readers
{
    /// <summary>Where a drafted cell's value came from -- the provenance a drafted SDRF records (D31).</summary>
    internal enum SdrfDraftSource
    {
        /// <summary>Read off the file names and the record's text; the cell's evidence says how.</summary>
        Inferred,

        /// <summary>Taken from the PRIDE project record, where PRIDE lists exactly one value (D27).</summary>
        PrideProjectRecord,

        /// <summary>Nothing states it; written as <c>not available</c>.</summary>
        NotAvailable,

        /// <summary>
        /// Written only because an SDRF needs a value there -- fraction 1 when nothing marks a fraction,
        /// replicate 1 when nothing marks a replicate. Not a reading: it neither fills a gap in a deposited
        /// SDRF nor disputes one (found by improving the whole corpus, where defaults produced 44,000
        /// false fraction "disagreements").
        /// </summary>
        Default,

        /// <summary>
        /// Read from the deposit's paper or supplementary files (<see cref="SdrfEvidence"/>). Its
        /// <see cref="SdrfDraftCell.Reference"/> says where, and is written as <c>comment[&lt;column&gt; source
        /// reference]</c>.
        /// </summary>
        Publication,

        /// <summary>
        /// Taken from MassIVE's dataset record (its PROXI record), where it lists exactly one value: the rule of
        /// <see cref="PrideProjectRecord"/>, from another repository (sdrf MASSIVE-SDRF.md, MV1).
        /// </summary>
        MassiveDatasetRecord,

        /// <summary>
        /// Read from a file the deposit itself holds beside its runs: a search tool's design table (Spectronaut's
        /// condition setup, an MSstats annotation, MaxQuant's experimental design). Written <c>deposited</c>, with
        /// <c>comment[&lt;column&gt; source reference]</c> naming the file and cell (sdrf MASSIVE-SDRF.md, MV3).
        /// </summary>
        Deposit,

        /// <summary>
        /// Read from bigbio's SDRF as PRIDE lists it (<c>&lt;accession&gt;_community_annotated.sdrf.tsv</c>). Written
        /// <c>community sdrf</c>: neither a paper nor the submitter stated it, and most of these files are agent-assisted.
        /// </summary>
        Community
    }

    /// <summary>
    /// One drafted cell: its value, where the value came from, and why. <see cref="Term"/> is the
    /// controlled-vocabulary term when the value is one (organism, organism part, disease, instrument).
    /// <see cref="Reference"/> locates a <see cref="SdrfDraftSource.Publication"/> value in its source, and <see cref="Method"/>
    /// says how it was read: <c>rules</c>, <c>curator</c> or <c>model</c> (aging 038: a column test, not a parse of the locator).
    /// </summary>
    internal sealed record SdrfDraftCell(string Value, SdrfDraftSource Source, string Evidence, CvParam? Term = null, string? Reference = null,
        string? Method = null)
    {
        internal static SdrfDraftCell NotAvailable(string why) => new(SdrfReserved.NotAvailable, SdrfDraftSource.NotAvailable, why);
    }

    /// <summary>
    /// One drafted row: one raw file of the deposit, or for an isobaric deposit one raw file and channel.
    /// <see cref="Label"/> and <see cref="Plex"/> are null on a label-free row, which is written as before.
    /// </summary>
    internal sealed record SdrfDraftRow(
        string DataFile,
        SdrfDraftCell SourceName,
        SdrfDraftCell Organism,
        SdrfDraftCell OrganismPart,
        SdrfDraftCell Disease,
        SdrfDraftCell Instrument,
        SdrfDraftCell BiologicalReplicate,
        SdrfDraftCell TechnicalReplicate,
        SdrfDraftCell Fraction,
        IReadOnlyList<SdrfDraftCell> Factors,
        IReadOnlyDictionary<string, SdrfDraftCell>? Characteristics = null,
        SdrfDraftCell? Label = null,
        SdrfDraftCell? Plex = null)
    {
        /// <summary>Characteristics beyond the fixed cells, keyed by column (<c>characteristics[age]</c>); never null.</summary>
        public IReadOnlyDictionary<string, SdrfDraftCell> Characteristics { get; init; } =
            Characteristics ?? new Dictionary<string, SdrfDraftCell>(StringComparer.Ordinal);
    }

    /// <summary>
    /// A drafted SDRF: one row per raw file, every cell with its provenance and evidence, and the factor
    /// columns the rows' <see cref="SdrfDraftRow.Factors"/> fill, in order.
    /// </summary>
    internal sealed record SdrfDraft(IReadOnlyList<SdrfDraftRow> Rows, IReadOnlyList<string> FactorColumns)
    {
        /// <summary>Evidence claims the draft did not apply, and why. Empty when no evidence was given.</summary>
        public IReadOnlyList<SdrfEvidenceNote> EvidenceNotes { get; init; } = Array.Empty<SdrfEvidenceNote>();
    }

    /// <summary>
    /// Drafts an SDRF for a deposit from what its repository gives: the record (<see cref="SdrfDepositRecord"/>:
    /// PRIDE's project record or MassIVE's dataset record) and the raw-file names. It combines
    /// <see cref="SdrfFileNamePattern"/> (structure from how names vary), <see cref="SdrfRecordAnchors"/> (conditions
    /// the record's own text names) and <see cref="SdrfReplicateResolver"/> (replicates and what they count).
    ///
    /// <para><b>Every rule here was measured before it was written.</b> The sdrf project graded drafts blind
    /// against curated SDRFs for 240 deposits, two graders each, in rounds that each fixed what the last
    /// found (results/benchmark, 2026-09-23). The decisions it cites: D27 (a project fact only when the record
    /// lists one value), D34 (disease), D35 (a deposited SDRF comes first -- this type is for when there is
    /// none, or to fill one's gaps), D36 (the SDRF governs quantification).</para>
    ///
    /// <para><b>What it will not do.</b> It never invents a value nothing states: a cell with no source is
    /// <c>not available</c>, and every inferred cell carries the evidence it was read from, so a caller can
    /// write it with provenance <c>inferred</c> and a reviewer can check it. With no structure in the names,
    /// every file is its own sample and biological replicate 1 -- never a count across the deposit.</para>
    ///
    /// <para>Pure: an already-fetched record and file list in, a draft out. Internal (D19) until a
    /// cross-assembly caller is named.</para>
    /// </summary>
    internal static class SdrfDrafter
    {
        /// <summary>A factor level naming the non-diseased arm of a case/control study (D34). Deliberately not
        /// "control", "DMSO" or "vehicle": untreated cancer cells are still cancer.</summary>
        private static readonly Regex CaseControlArm = new(
            @"^(neg|negative|sham|healthy|hc|normal|nondiseased|non-diseased)$", RegexOptions.IgnoreCase | RegexOptions.Compiled);

        private static readonly Regex Parenthetical = new(@"\s*\(.*\)\s*$", RegexOptions.Compiled);

        // Ontologies whose terms are never the column's kind (G31). A deny list, not an allow list: PRIDE writes
        // symptoms (SYMP) and phenotypes (HP) as diseases and cell types (CL) as organism parts, and those stand.
        private static readonly HashSet<string> NotDisease = new(StringComparer.OrdinalIgnoreCase)
            { "UBERON", "BTO", "CL", "CLO", "GO", "CHEBI", "SO", "NEWT", "NCBITaxon", "MS", "PRIDE" };
        private static readonly HashSet<string> NotOrganismPart = new(StringComparer.OrdinalIgnoreCase)
            { "DOID", "MONDO", "GO", "CHEBI", "SO", "NEWT", "NCBITaxon", "MS", "PRIDE" };

        /// <summary>
        /// Drafts one row per raw file. Throws only on a null argument; an empty file list drafts no rows.
        ///
        /// <para>Optional: <paramref name="evidence"/>, claims read from the deposit's paper or supplementary files
        /// (<see cref="SdrfEvidence"/>). A claim fills a cell the draft left <c>not available</c> or defaulted, and adds
        /// characteristics the draft never writes (age, sex, individual, ...). It never overrides a reading: where it
        /// disagrees, it is reported in <see cref="SdrfDraft.EvidenceNotes"/>. A per-file claim beats a deposit-wide
        /// one; two claims that disagree fill nothing; a <see cref="SdrfEvidenceConfidence.Guess"/> is never applied.
        /// Every claim not applied is reported there too: a guess, a blank value, an unknown method, a file the
        /// deposit does not have, and a deposit-wide claim a per-file one overrode.</para>
        /// </summary>
        public static SdrfDraft Draft(PrideProject project, IEnumerable<string> rawFileNames, IEnumerable<SdrfEvidence>? evidence = null)
        {
            if (project == null) throw new ArgumentNullException(nameof(project));
            return Draft(SdrfDepositRecord.FromPride(project), rawFileNames, evidence);
        }

        /// <summary>
        /// Drafts one row per raw file from any repository's record (<see cref="SdrfDepositRecord"/>), as
        /// <see cref="Draft(PrideProject, IEnumerable{string}, IEnumerable{SdrfEvidence})"/> does from PRIDE's. A value
        /// taken from the record carries the record's provenance, and every reason names the record.
        /// </summary>
        public static SdrfDraft Draft(SdrfDepositRecord record, IEnumerable<string> rawFileNames, IEnumerable<SdrfEvidence>? evidence = null)
        {
            var draft = DraftFromRecord(record, rawFileNames);
            var claims = evidence?.ToList();
            draft = IsobaricChannels(draft, record, claims);
            return OneConditionColumnWhereColumnsLeaveBlanks(claims == null ? draft : ApplyEvidence(draft, claims));
        }

        private const string RunNotChannel = "read from the file name, which names a multiplexed run, not one channel's sample";

        /// <summary>A claim about a file's <c>comment[label]</c> that names no channel: the kit the file was labelled with
        /// (<c>TMT11plex</c>, read from its spectra or its paper).</summary>
        private static bool IsKitClaim(SdrfEvidence e) =>
            e.Label.Length == 0 && e.Column.Trim().Equals("comment[label]", StringComparison.OrdinalIgnoreCase);

        /// <summary>
        /// Drafts an isobaric (TMT, iTRAQ) deposit as what it is (sdrf PXR-F15 P1). Without this every deposit was drafted
        /// label free, one row per file, so every TMT draft was wrong in kind: PXReprise searched all 47 of theirs with each
        /// file its own plex.
        ///
        /// <para><b>The kit</b> comes from evidence, else from the record's own words, never from a guess. A claim about a
        /// file's <c>comment[label]</c> (a kit read from its spectra, or from its paper) beats a deposit-wide claim, which
        /// beats the record; two claims that name different kits state none. A kit read from the spectra is only the smallest
        /// kit holding the channels seen, so a record kit that holds it stands. The record states a kit only when it names one
        /// with its size (<see cref="SdrfIsobaricKit"/>): <c>TMT6plex</c> is also Unimod's name for the 6-, 10- and 11-plex
        /// reagent, so it says only that the runs are labelled. A file whose kit is known gets one row per channel, its
        /// label written as mzLib names it (<see cref="SdrfIsobaricLabels.GetSdrfLabel"/>). A labelled file with no kit known
        /// keeps one row, and its label is <c>not available</c>, not <c>label free</c>.</para>
        ///
        /// <para><b>Nothing a design needs is guessed</b> (PXReprise's rule: identity from evidence, never from numbering).
        /// The plex and the technical replicate are <c>not available</c>, and so is the fraction unless the record states
        /// how many fractions there are and a number in the names counts them (<see cref="FractionsTheRecordStates"/>):
        /// <c>F01</c> alone is a number, not a statement that the file is a fraction of the plex another file belongs to. Any
        /// other cell the drafter read from a file name is <c>not available</c> on its channels, because the name describes
        /// the run, not one channel's sample.
        /// A channel nothing names is <c>&lt;file stem&gt; &lt;label&gt;</c>, numbered as MetaMorpheus numbers a name another
        /// row already uses (<c>S1 TMT126 (2)</c>), and its biological replicate is 1 marked <c>default</c>, which
        /// QuantProject's reader refuses (their QP-S48). Exactly <c>not available</c> in <c>comment[plex]</c> is refused too.</para>
        ///
        /// <para>A deposit that names no isobaric labelling, and gets no kit claim it can use, keeps its rows. A kit claim set
        /// aside is still reported in <see cref="SdrfDraft.EvidenceNotes"/>, even for a deposit with no raw files.</para>
        /// </summary>
        private static SdrfDraft IsobaricChannels(SdrfDraft draft, SdrfDepositRecord record, IReadOnlyList<SdrfEvidence>? evidence)
        {
            var notes = new List<SdrfEvidenceNote>();
            var parts = new[] { record.Title, record.Description, record.SampleProcessingProtocol, record.DataProcessingProtocol }
                .Concat(record.Keywords).Concat(record.ProjectTags).ToList();
            var text = string.Join("\n", parts);
            var fromRecord = SdrfIsobaricKit.Read(text);

            var claims = new List<SdrfEvidence>();
            foreach (var e in evidence ?? (IReadOnlyList<SdrfEvidence>)Array.Empty<SdrfEvidence>())
            {
                if (e == null || !IsKitClaim(e)) continue;
                string about = e.DataFilePattern.Length > 0 ? e.DataFilePattern : e.DataFile;
                if (e.Confidence == SdrfEvidenceConfidence.Guess)
                    notes.Add(new(about, e.Column, "", e.Value, "a guess is kept for review, never applied"));
                else if (MethodWord(e.Method) == null)
                    notes.Add(new(about, e.Column, "", e.Value, $"the method '{e.Method}' is not one the drafter knows, so its source method cannot be written"));
                else if (!SdrfIsobaricKit.ReadClaim(e.Value).Labelled)
                    notes.Add(new(about, e.Column, "", e.Value, "only a TMT or iTRAQ kit is read from a claim about a file's label"));
                else claims.Add(e);
            }
            bool About(SdrfEvidence e, string file) => e.DataFilePattern.Length > 0
                ? SdrfEvidence.GlobMatches(e.DataFilePattern, file)
                : SdrfFileNamePattern.Stem(e.DataFile).Equals(SdrfFileNamePattern.Stem(file), StringComparison.OrdinalIgnoreCase);
            // ApplyEvidence leaves kit claims to this step, so a claim set aside above is reported here or nowhere (sdrf G92).
            if (claims.Count == 0 && !fromRecord.Labelled)
                return notes.Count == 0 ? draft : draft with { EvidenceNotes = draft.EvidenceNotes.Concat(notes).ToList() };
            SdrfDraftCell RecordKitCell() => new(fromRecord.Quote, record.Source, $"{record.TextName} names '{fromRecord.Quote}'");

            // ---- each file's kit: (kit or null, the label cell that cites it), or no entry when it is not labelled ----
            var kitOf = new Dictionary<string, (IsobaricMassTagType? Kit, SdrfDraftCell Cell)>(StringComparer.Ordinal);
            var wide = claims.Where(e => e.DataFile.Length == 0 && e.DataFilePattern.Length == 0).ToList();
            foreach (var file in draft.Rows.Select(r => r.DataFile).Distinct(StringComparer.Ordinal))
            {
                var own = claims.Where(e => (e.DataFile.Length > 0 || e.DataFilePattern.Length > 0) && About(e, file)).ToList();
                var use = own.Count > 0 ? own : wide;
                if (use.Count > 0)
                {
                    if (own.Count > 0)
                        foreach (var w in wide.Where(w => !own.Any(o => o.Value.Trim().Equals(w.Value.Trim(), StringComparison.OrdinalIgnoreCase))))
                            notes.Add(new(file, w.Column, "", w.Value, "a claim about this file overrides the deposit-wide claim"));
                    var readings = use.Select(e => (Claim: e, Reading: SdrfIsobaricKit.ReadClaim(e.Value))).ToList();
                    // A claim that names only the family (TMT) agrees with one that names the kit (TMT10plex).
                    var kits = readings.Where(x => x.Reading.Kit != null).Select(x => x.Reading.Kit).Distinct().ToList();
                    if (kits.Count > 1)
                    {
                        notes.Add(new(file, "comment[label]", "", string.Join(" | ", use.Select(e => e.Value.Trim()).Distinct(StringComparer.OrdinalIgnoreCase)),
                            "the claims disagree about the kit, so none is applied"));
                        kitOf[file] = (null, SdrfDraftCell.NotAvailable("the claims about this file's kit disagree"));
                        continue;
                    }
                    var naming = kits.Count == 1 ? readings.Where(x => x.Reading.Kit == kits[0]).Select(x => x.Claim).ToList() : use;
                    var first = naming.FirstOrDefault(c => c.Confidence == SdrfEvidenceConfidence.Certain) ?? naming[0];
                    if (kits.Count == 1 && kits[0] is { } claimed)
                    {
                        // A kit read from the spectra is the smallest holding every channel seen: it says which channels were
                        // used, not which kit was bought (PXReprise 044). PXD028531's record says TMT11 and its spectra show 9
                        // of TMT10's channels. So a record kit that holds every channel of it stands.
                        if (fromRecord.Kit is { } said && said != claimed
                            && naming.All(c => c.Method.Trim().Equals("spectra", StringComparison.OrdinalIgnoreCase))
                            && SdrfIsobaricKit.Holds(said, claimed))
                        {
                            notes.Add(new(file, "comment[label]", fromRecord.Quote, first.Value.Trim(),
                                $"a kit read from the spectra shows only the channels used, and {record.TextName} names '{fromRecord.Quote}', which holds every one of them"));
                            kitOf[file] = (said, RecordKitCell());
                            continue;
                        }
                        if (fromRecord.Kit is { } other && other != claimed)
                            notes.Add(new(file, "comment[label]", fromRecord.Quote, first.Value.Trim(),
                                $"a kit read from the {first.Source} outranks the words of {record.TextName}"));
                        kitOf[file] = (claimed, EvidenceCell(first, first.Value.Trim()));
                    }
                    else kitOf[file] = (null, SdrfDraftCell.NotAvailable($"the {first.Source} says '{first.Value.Trim()}', which names no kit with its size"));
                }
                else if (fromRecord.Labelled)
                    kitOf[file] = fromRecord.Kit is { } kit
                        ? (kit, RecordKitCell())
                        : (null, SdrfDraftCell.NotAvailable($"{record.TextName} names '{fromRecord.Quote}', which states no one kit, with its size, for every run, so no channel is drafted"));
            }
            if (kitOf.Count == 0) return notes.Count == 0 ? draft : draft with { EvidenceNotes = draft.EvidenceNotes.Concat(notes).ToList() };
            var fractionOf = FractionsTheRecordStates(draft, kitOf, parts, record);

            // ---- rows ----
            SdrfDraftCell Run(SdrfDraftCell c) => c.Source == SdrfDraftSource.Inferred ? SdrfDraftCell.NotAvailable(RunNotChannel) : c;
            var rows = new List<SdrfDraftRow>();
            var madeUp = new List<int>();
            foreach (var row in draft.Rows)
            {
                if (!kitOf.TryGetValue(row.DataFile, out var labelled)) { rows.Add(row); continue; }
                var run = row with
                {
                    Organism = Run(row.Organism),
                    OrganismPart = Run(row.OrganismPart),
                    Disease = Run(row.Disease),
                    BiologicalReplicate = new SdrfDraftCell("1", SdrfDraftSource.Default, "nothing names this channel's sample, so no replicate is claimed"),
                    TechnicalReplicate = SdrfDraftCell.NotAvailable("nothing states which runs repeat one injection of a plex"),
                    Fraction = fractionOf.TryGetValue(row.DataFile, out var fraction) ? fraction
                        : SdrfDraftCell.NotAvailable("nothing states which runs are fractions of one plex; a number in a file name is not a statement"),
                    Factors = row.Factors.Select(Run).ToList(),
                    Characteristics = row.Characteristics.ToDictionary(kv => kv.Key, kv => Run(kv.Value), StringComparer.Ordinal),
                    Plex = SdrfDraftCell.NotAvailable("nothing states which runs carry one set of labelled samples")
                };
                string stem = SdrfFileNamePattern.Stem(row.DataFile);
                if (labelled.Kit is not { } kit)
                {
                    madeUp.Add(rows.Count);
                    rows.Add(run with { Label = labelled.Cell, SourceName = new SdrfDraftCell(stem, SdrfDraftSource.Default, "nothing names the samples in this run") });
                    continue;
                }
                foreach (var channel in IsobaricMassTag.GetReporterIonLabels(kit))
                {
                    string label = SdrfIsobaricLabels.GetSdrfLabel(kit, channel);
                    madeUp.Add(rows.Count);
                    rows.Add(run with
                    {
                        Label = labelled.Cell with { Value = label },
                        SourceName = new SdrfDraftCell($"{stem} {label}", SdrfDraftSource.Default, $"nothing names the sample on channel {label}")
                    });
                }
            }

            // A made-up name another row already uses is numbered, as MetaMorpheus's IsobaricSourceNames numbers it: two rows
            // sharing a name are one sample to every reader.
            var made = new HashSet<int>(madeUp);
            var taken = new HashSet<string>(rows.Where((_, i) => !made.Contains(i)).Select(r => r.SourceName.Value), StringComparer.OrdinalIgnoreCase);
            foreach (int i in madeUp)
            {
                string name = rows[i].SourceName.Value;
                if (taken.Add(name)) continue;
                int n = 2;
                while (!taken.Add($"{name} ({n})")) n++;
                rows[i] = rows[i] with { SourceName = rows[i].SourceName with { Value = $"{name} ({n})" } };
            }
            return draft with { Rows = rows, EvidenceNotes = draft.EvidenceNotes.Concat(notes).ToList() };
        }

        /// <summary>
        /// The fraction of each labelled run, read from its name only where the record states that many fractions (sdrf
        /// PXR-F15 P2: a name pattern counts only where evidence states it). A fraction a word in the names marks
        /// (<c>F01</c>, <c>fr12</c>, <c>Fraction_3</c>) stands when the largest is a count the record states. Else one number
        /// that counts every group of runs exactly 1..n, n stated, is the fraction
        /// (<see cref="SdrfReplicateResolver.FractionRun"/>). A number is never renumbered into a fraction: runs counted in
        /// acquisition order are not fractions in that order. Nothing here says which runs are one plex: a group of
        /// fractions is one injection, and PXD004683's four groups are two plexes, each injected twice.
        /// </summary>
        private static Dictionary<string, SdrfDraftCell> FractionsTheRecordStates(SdrfDraft draft,
            IReadOnlyDictionary<string, (IsobaricMassTagType? Kit, SdrfDraftCell Cell)> labelled, IReadOnlyList<string> text, SdrfDepositRecord record)
        {
            var result = new Dictionary<string, SdrfDraftCell>(StringComparer.Ordinal);
            var stated = SdrfReplicateResolver.StatedFractions(text);
            if (stated.Count == 0) return result;
            static string Number(int n) => n.ToString(System.Globalization.CultureInfo.InvariantCulture);

            // Only a fraction a word marks, as both readers keep it, never a run the record's count made one: the label-free
            // reading numbers PXD005236's Fusion_160519_70..77 as fractions 1..8 in acquisition order, and its curated
            // fractions are 7, 1, 8 and so on. With no record text the resolver reads only what a name's own word says.
            var names = draft.Rows.Select(r => r.DataFile).Distinct(StringComparer.Ordinal).ToList();
            var pattern = SdrfFileNamePattern.Read(names).Files.Where(f => f.Fraction != null)
                .ToDictionary(f => f.FileName, f => f.Fraction!.Value, StringComparer.Ordinal);
            var worded = SdrfReplicateResolver.Read(names, Array.Empty<string>()).Files
                .Where(f => f.Kind == SdrfReplicateKind.Fraction && f.Number != null)
                .ToDictionary(f => f.FileName, f => f.Number!.Value, StringComparer.Ordinal);
            var marked = new Dictionary<string, int>(StringComparer.Ordinal);
            foreach (var name in names.Where(labelled.ContainsKey))
                if (pattern.TryGetValue(name, out int f) || worded.TryGetValue(name, out f))
                    marked[name] = f;
            if (marked.Count > 0 && stated.Contains(marked.Values.Max()))
            {
                int n = marked.Values.Max();
                foreach (var (file, f) in marked)
                    result[file] = new(Number(f), SdrfDraftSource.Inferred, $"{record.TextName} states {n} fractions, and the file names mark each run's fraction");
                return result;
            }

            if (SdrfReplicateResolver.FractionRun(names, stated) is { } run)
                foreach (var (file, f) in run.Fractions)
                    if (labelled.ContainsKey(file))
                        result[file] = new(Number(f), SdrfDraftSource.Inferred,
                            $"{record.TextName} states {run.Count} fractions, and one number in the file names counts every group of runs 1..{run.Count}");
            return result;
        }

        /// <summary>
        /// The last step of every draft, so that a design can be read from what it writes (sdrf D65;
        /// results/design-census-2026-11-07). Each family of names fills only its own factor columns, and a design table only
        /// the runs it names, so a file could have a level in one column and <c>not available</c> in another. A condition
        /// built from the columns was then unknown for every such file, and a design reader refused them all (PXD005123:
        /// <c>Diff_Neurons</c>, <c>Neural_P_Cells</c> and <c>Stem_Cells</c> were written as <c>condition</c> = Neurons / Cells /
        /// Cells and <c>condition 2</c> = not available / Neural / Stem). Such a draft writes one <c>factor value[condition]</c>
        /// instead: each file's own levels, joined by a space, citing every slot they came from. A file with no level stays
        /// <c>not available</c>, because nothing states its condition. Columns that every file fills are left as they are.
        ///
        /// <para>The one column groups the files exactly as the columns did, or it is not written. Two families can use one
        /// word for two conditions: PXD040292's <c>ID</c> is three spectral-library pools in one family and eighteen patients in
        /// another, and joined they would be one condition. Where two files the columns told apart would get one value, the
        /// columns stay as they were (measured 2026-11-07 on 1,147 cached deposits).</para>
        ///
        /// <para>A joined value is written with one source and one method, so the parts of every joined value must agree on
        /// both. A file whose genotype was read from its name and whose treatment came from a paper would otherwise be written
        /// as read from its name, while citing the paper. Where any file's parts disagree, the columns stay as they were.</para>
        ///
        /// <para>Biological replicates are deliberately not touched. Families number their samples apart, so two samples of
        /// one written condition can share a number, and a design reader refuses that. Numbering them apart was measured and
        /// rejected (2026-11-07, 1,147 cached deposits): a design reader takes every number as stated, and the names cannot
        /// tell new samples (PXD018315's <c>pd33</c>) from the same samples acquired again (PXD070189's <c>IAA-5-1</c> and
        /// <c>IAA-5-1-dda</c>) or from fractions of one sample (PXD001928). Refused is better than wrong.</para>
        /// </summary>
        internal static SdrfDraft OneConditionColumnWhereColumnsLeaveBlanks(SdrfDraft draft)
        {
            static bool Placed(SdrfDraftCell cell) => cell.Source != SdrfDraftSource.NotAvailable;
            if (draft.FactorColumns.Count < 2 || !draft.Rows.Any(r => r.Factors.Any(Placed) && !r.Factors.All(Placed)))
                return draft;
            if (draft.Rows.Any(r => r.Factors.Where(Placed).Select(c => (c.Source, c.Method)).Distinct().Count() > 1))
                return draft;
            var rows = draft.Rows.Select(r =>
            {
                var own = r.Factors.Where(Placed).ToList();
                var cell = own.Count switch
                {
                    0 => r.Factors[0],
                    1 => own[0],
                    _ => own[0] with
                    {
                        Value = string.Join(" ", own.Select(c => c.Value)),
                        Term = null,
                        Evidence = string.Join("; ", own.Select(c => c.Evidence).Where(e => e.Length > 0).Distinct(StringComparer.Ordinal)),
                        Reference = string.Join("; ", own.Select(c => c.Reference).Where(x => !string.IsNullOrEmpty(x)).Distinct(StringComparer.Ordinal)) is { Length: > 0 } refs ? refs : null
                    }
                };
                return r with { Factors = new[] { cell } };
            }).ToList();
            static string Tuple(SdrfDraftRow r) => string.Join("\u001f", r.Factors.Select(f => f.Value));
            bool samePartition = draft.Rows.Zip(rows).GroupBy(p => Tuple(p.Second), StringComparer.Ordinal)
                .All(g => g.Select(p => Tuple(p.First)).Distinct(StringComparer.Ordinal).Count() == 1);
            return samePartition ? draft with { Rows = rows, FactorColumns = new[] { "factor value[condition]" } } : draft;
        }

        private static SdrfDraft DraftFromRecord(SdrfDepositRecord record, IEnumerable<string> rawFileNames)
        {
            if (record == null) throw new ArgumentNullException(nameof(record));
            if (rawFileNames == null) throw new ArgumentNullException(nameof(rawFileNames));
            var all = rawFileNames.Distinct(StringComparer.OrdinalIgnoreCase).ToList();
            // A sidecar (X.wiff.scan beside X.wiff) is part of its run, not a run: no row of its own.
            var runs = new HashSet<string>(all.Where(n => !IsSidecar(n)).Select(SdrfFileNamePattern.Stem), StringComparer.OrdinalIgnoreCase);
            var names = all.Where(n => !IsSidecar(n) || !runs.Contains(SdrfFileNamePattern.Stem(n)))
                .OrderBy(n => n, StringComparer.Ordinal).ToList();
            if (names.Count == 0) return new SdrfDraft(Array.Empty<SdrfDraftRow>(), Array.Empty<string>());

            var text = new[] { record.Title, record.Description, record.SampleProcessingProtocol, record.DataProcessingProtocol }
                .Concat(record.Keywords).Concat(record.ProjectTags).ToList();
            var structure = SdrfFileNamePattern.Read(names);
            var anchors = SdrfRecordAnchors.Read(names, text, record.TextName);
            var replicates = SdrfReplicateResolver.Read(names, text);
            var byName = structure.Files.ToDictionary(f => f.FileName, StringComparer.Ordinal);
            var markerOf = replicates.Files.ToDictionary(r => r.FileName, StringComparer.Ordinal);

            // ---- conditions: anchored in the record first, else what the names alone showed ----
            bool anchored = anchors.Factors.Count > 0;
            // Without anchors, ONE COLUMN PER FACTOR SLOT: slots belong to families of names, a file fills
            // only its own family's columns, and every other column is not available for it. (Matching
            // slots across families by position put one family's genotype under another's treatment.)
            var allSlots = structure.Slots.Where(s => s.Role == SdrfFileNameRole.Factor).ToList();
            // A name part the resolver read as a replicate marker (CT10A..C) is not also a condition: left in,
            // every replicate would sit alone in its own condition.
            var markerSlots = MarkerSlots(allSlots, names, byName, markerOf);
            // With anchors, the names' own WORD factors that the anchors do not already cover are kept too
            // (WT/KO anchored beside an A/B the record never names); their NUMERIC categories are dropped,
            // which is what stops animal IDs becoming factors.
            var anchoredLevels = new HashSet<string>(anchors.Factors.SelectMany(f => f.Levels), StringComparer.OrdinalIgnoreCase);
            var factorSlots = (anchored
                ? allSlots.Where(s => s.Levels.All(l => !l.All(char.IsAsciiDigit)) && !s.Levels.Any(anchoredLevels.Contains))
                : allSlots).Where(s => !markerSlots.Any(m => ReferenceEquals(m, s))).ToList();
            IReadOnlyList<string> LevelsOf(string file)
            {
                var mine = byName[file];
                var ownSlots = allSlots.Where(s => s.Family == mine.Family).ToList();
                var fromNames = factorSlots.Select(s => s.Family == mine.Family && ownSlots.IndexOf(s) < mine.FactorLevels.Count
                    ? mine.FactorLevels[ownSlots.IndexOf(s)] : SdrfReserved.NotAvailable);
                return anchored
                    ? anchors.LevelsByFile[file].Select(l => l.Length == 0 ? SdrfReserved.NotAvailable : l).Concat(fromNames).ToList()
                    : fromNames.ToList();
            }
            var factorEvidence = (anchored ? anchors.Factors.Select(f => f.Evidence) : Enumerable.Empty<string>())
                .Concat(factorSlots.Select(s => s.Evidence)).ToList();
            int factorCount = factorEvidence.Count;
            var factorColumns = Enumerable.Range(0, factorCount)
                .Select(i => i == 0 ? "factor value[condition]" : $"factor value[condition {i + 1}]").ToList();
            bool conditionKnown = factorCount > 0;
            string ConditionOf(string file) => byName[file].Family + "\u001f" + string.Join("\u001f", LevelsOf(file));

            // ---- samples and replicates (measured order: marker, named count, one stated sample, rank, 1) ----
            // A count the names do not start at 1 in every condition was ranked, and its evidence says so (MAP-33).
            var rankedFamilies = structure.Slots
                .Where(s => s.Renumbered && s.Role is SdrfFileNameRole.BiologicalReplicate or SdrfFileNameRole.Replicate)
                .Select(s => s.Family).ToHashSet();
            var reading = names.ToDictionary(n => n, n => ReadReplicates(n, byName[n], markerOf[n], replicates, structure.Found,
                rankedFamilies.Contains(byName[n].Family)), StringComparer.Ordinal);

            // A re-injection the names mark (NEG1rep beside NEG1) is its twin's sample: same key, same count.
            if (structure.Found)
                foreach (var twins in names.GroupBy(n => byName[n].SampleKey).Where(g => g.Any(n => byName[n].TechnicalReplicate > 1)))
                {
                    var first = twins.OrderBy(n => byName[n].TechnicalReplicate ?? 1).ThenBy(n => n, StringComparer.Ordinal).First();
                    foreach (var n in twins)
                        reading[n] = reading[n] with { Key = reading[first].Key, Bio = reading[first].Bio ?? reading[n].Bio };
                }

            var samplesInCondition = names.GroupBy(ConditionOf).ToDictionary(g => g.Key, g => g.Select(n => reading[n].Key).Distinct().Count());
            var rank = names.GroupBy(ConditionOf)
                .SelectMany(g => g.Select(n => reading[n].Key).Distinct().Select((key, i) => (g.Key, key, i + 1)))
                .ToDictionary(x => (x.Item1, x.Item2), x => x.Item3);
            var sourceName = names.GroupBy(n => reading[n].Key)
                .ToDictionary(g => g.Key, g => SdrfFileNamePattern.Stem(g.OrderBy(n => n, StringComparer.Ordinal).First()));

            // ---- project facts (D27), disease (D34) ----
            var organism = One(record.Organisms, "organism", Organism, record);
            // Several organisms (G43): a row takes one of THEM from its own name, or stays not available.
            var organisms = record.Organisms.Select(Organism).GroupBy(t => t.Accession, StringComparer.OrdinalIgnoreCase)
                .Select(g => g.First()).ToList();
            var fromName = organisms.Count > 1
                ? names.Distinct().ToDictionary(n => n, n => OrganismFromName(n, organisms, record))
                : new Dictionary<string, SdrfDraftCell?>();
            // A record that describes mixed proteomes (a two-proteome benchmark, a spike-in) has runs whose names
            // give only one of them (PXD014415's human_yaeast, PXD005206's CSF_Ecoli). Its names are trusted only
            // when they tell two of its organisms apart.
            if (MixedProteomes.IsMatch($"{record.Title} {record.Description} {record.SampleProcessingProtocol}")
                && fromName.Values.OfType<SdrfDraftCell>().Select(c => c.Term!.Accession).Distinct(StringComparer.OrdinalIgnoreCase).Count() < 2)
                fromName.Clear();
            SdrfDraftCell OrganismOf(string file) => fromName.GetValueOrDefault(file) ?? organism;
            var part = OfKind(One(record.OrganismParts, "organism part", ByPrefix, record), "organism part", NotOrganismPart, record);
            var instrument = One(record.Instruments, "instrument", ByPrefix, record);
            var disease = OfKind(One(record.Diseases, "disease", ByPrefix, record), "disease", NotDisease, record);
            if (disease.Term != null && disease.Value.Equals("disease free", StringComparison.OrdinalIgnoreCase))
                disease = disease with { Value = "normal", Evidence = $"{record.Name} lists 'Disease free'" };
            bool split = names.Any(n => LevelsOf(n).Any(CaseControlArm.IsMatch)) && names.Any(n => !LevelsOf(n).Any(CaseControlArm.IsMatch));

            var rows = new List<SdrfDraftRow>(names.Count);
            foreach (var n in names)
            {
                var r = reading[n];
                string cond = ConditionOf(n);
                // A file none of whose levels is known has no condition to rank within: ranking it with
                // the other unknowns would count across the deposit, which a draft never does.
                bool hasCondition = conditionKnown && LevelsOf(n).Any(l => l != SdrfReserved.NotAvailable);
                (int bio, string bioWhy, SdrfDraftSource bioSource) = r.Bio is int b ? (b, r.BioWhy, SdrfDraftSource.Inferred)
                    : replicates.SingleBiologicalSample ? (1, replicates.SingleSampleEvidence, SdrfDraftSource.Inferred)
                    : hasCondition && samplesInCondition[cond] <= SdrfReplicateResolver.MaxReplicates
                        ? (rank[(cond, r.Key)], "the sample's rank within its condition", SdrfDraftSource.Inferred)
                        : (1, "no replicate structure found, so no count is claimed", SdrfDraftSource.Default);
                var levels = LevelsOf(n);
                var factors = levels.Select((l, i) => l == SdrfReserved.NotAvailable
                    ? SdrfDraftCell.NotAvailable("this file carries none of the condition's levels")
                    : new SdrfDraftCell(l, SdrfDraftSource.Inferred, factorEvidence[i])).ToList();
                // A file with no known level (a blank, a QC pool) is in neither arm: it keeps the project's cell.
                var rowDisease = split && disease.Term != null && hasCondition
                    ? levels.Any(CaseControlArm.IsMatch)
                        ? new SdrfDraftCell("normal", SdrfDraftSource.Inferred, "the control arm of a case/control split in the file names (D34)")
                        : disease with { Source = SdrfDraftSource.Inferred, Evidence = "a case arm of a case/control split; the project's disease (D34)" }
                    : disease;
                rows.Add(new SdrfDraftRow(
                    n,
                    new SdrfDraftCell(sourceName[r.Key], SdrfDraftSource.Inferred, r.KeyWhy),
                    OrganismOf(n), part, rowDisease, instrument,
                    new SdrfDraftCell(bio.ToString(System.Globalization.CultureInfo.InvariantCulture), bioSource, bioWhy),
                    new SdrfDraftCell((r.Tech ?? 1).ToString(System.Globalization.CultureInfo.InvariantCulture),
                        r.Tech == null ? SdrfDraftSource.Default : SdrfDraftSource.Inferred, r.TechWhy),
                    new SdrfDraftCell((r.Frac ?? 1).ToString(System.Globalization.CultureInfo.InvariantCulture),
                        r.Frac == null ? SdrfDraftSource.Default : SdrfDraftSource.Inferred, r.FracWhy),
                    factors));
            }
            return new SdrfDraft(rows, factorColumns);
        }

        /// <summary>
        /// Writes a draft as an SDRF through <see cref="SdrfBuilder"/>, with its provenance.
        ///
        /// <para><b>Provenance, option B (D31).</b> <c>comment[characteristics source]</c> is each row's
        /// default: the source most of its stated characteristics share. <c>comment[&lt;characteristic&gt;
        /// source]</c> is written only where one cell's source differs -- the control arm's inferred
        /// <c>normal</c> beside a project-record organism part. A cell nothing states is
        /// <c>not available</c> and has no source. The biological replicate never votes on the row default
        /// and gets <c>comment[biological replicate source]</c> wherever its source differs: <c>default</c>
        /// (D39) when nothing marked a replicate and 1 was written only because an SDRF needs a value.
        /// <c>comment[fraction identifier]</c> and <c>comment[technical replicate]</c> are not characteristics, so no
        /// row default covers them: <c>comment[fraction identifier source]</c> and <c>comment[technical replicate
        /// source]</c> are written on every row (dataRepo SDRF-DR10), <c>default</c> where 1 was written only
        /// because an SDRF needs a value.</para>
        ///
        /// <para><b>Conditions and sample names from evidence (G53).</b> A factor value or source name is never inferred
        /// from anything but the file names, so without evidence it carries no provenance. Once evidence (a design table, a
        /// paper) states one on any row, its column says where it came from on every row that states it:
        /// <c>comment[factor value &lt;factor&gt; source]</c> (<c>comment[factor value condition source]</c>; the
        /// <c>factor value</c> keeps it apart from a characteristic of the same name) and <c>comment[source name source]</c>,
        /// with <c>source reference</c> and <c>source method</c> beside an evidence cell.</para>
        ///
        /// <para>Assay facts a draft cannot know (cleavage agent, modifications, tolerances) are
        /// <c>not available</c>: the search that uses this SDRF knows them and writes them in the SDRF it
        /// emits (D37). <c>assay name</c> is <c>run &lt;file stem&gt;</c> (MAP-13).</para>
        /// </summary>
        public static SdrfDocument ToDocument(SdrfDraft draft, string? proteomeXchangeAccession = null)
        {
            if (draft == null) throw new ArgumentNullException(nameof(draft));
            if (draft.Rows.Count == 0) throw new ArgumentException("A draft with no rows has no SDRF.", nameof(draft));
            ControlledVocabulary.Pride.TryGetByAccession("MS:1002038", out var labelFree);
            // "Unique per file": one run listed twice (A.raw and A.mzXML) is one sample, so a shared stem would
            // give both rows one row key. The later file falls back to its full name, as SdrfImprover does.
            var usedAssays = new HashSet<string>(StringComparer.Ordinal);
            // One assay name per run: the channels of a multiplexed run share it (the specification's row key is source
            // name + assay name + label).
            var assayOf = new Dictionary<string, string>(StringComparer.Ordinal);
            foreach (var file in draft.Rows.Select(r => r.DataFile))
                if (!assayOf.ContainsKey(file))
                    assayOf[file] = usedAssays.Add("run " + SdrfFileNamePattern.Stem(file)) ? "run " + SdrfFileNamePattern.Stem(file) : "run " + file;
            // A draft that holds channels writes every label bare (D25), as MetaMorpheus writes TMT labels; one that does
            // not is written as before.
            bool channels = draft.Rows.Any(r => r.Label != null);
            CvParam? LabelOf(SdrfDraftRow r) => r.Label == null ? labelFree
                : r.Label.Source == SdrfDraftSource.NotAvailable ? null
                : ControlledVocabulary.Pride.TryGetByName(r.Label.Value, out var term) ? term : new CvParam("PRIDE", "", r.Label.Value, "");
            static int? Count(SdrfDraftCell c) => c.Source == SdrfDraftSource.NotAvailable ? null
                : int.Parse(c.Value, System.Globalization.CultureInfo.InvariantCulture);

            // A column that is a term on one row and free text on another makes the builder throw. Publication
            // evidence is free text, so a column any row states as free text is written as text on EVERY row,
            // a term as its NT=/AC= cell -- no accession is lost. Without evidence every column stays a term.
            bool FreeText(SdrfDraftCell c) => c.Source != SdrfDraftSource.NotAvailable && c.Term == null && c.Value != "normal";
            bool rawPart = draft.Rows.Any(r => FreeText(r.OrganismPart));
            bool rawDisease = draft.Rows.Any(r => FreeText(r.Disease));
            var factorsFromEvidence = Enumerable.Range(0, draft.FactorColumns.Count)
                .Where(k => draft.Rows.Any(r => FromEvidence(r.Factors[k].Source))).ToList();
            bool namesFromEvidence = draft.Rows.Any(r => FromEvidence(r.SourceName.Source));

            // The builder leaves the technical replicate column out when any row's is unknown, so its source goes too.
            bool technicalReplicates = draft.Rows.All(r => r.TechnicalReplicate.Source != SdrfDraftSource.NotAvailable);

            var rows = draft.Rows.Select(r =>
            {
                var stated = new List<(string Name, SdrfDraftCell Cell)>
                    { ("organism", r.Organism), ("organism part", r.OrganismPart), ("disease", r.Disease) }
                    .Concat(r.Characteristics.Select(kv => (Name: Inner(kv.Key), Cell: kv.Value)))
                    .Where(x => x.Cell.Source != SdrfDraftSource.NotAvailable).ToList();
                var comments = new Dictionary<string, string>(StringComparer.Ordinal);
                if (stated.Count > 0)
                {
                    var byRow = stated.GroupBy(x => x.Cell.Source)
                        .OrderByDescending(g => g.Count()).ThenBy(g => SdrfDepositRecord.IsRecord(g.Key) ? 0 : 1)
                        .First().Key;
                    comments["comment[characteristics source]"] = SourceWord(byRow);
                    foreach (var (name, cell) in stated.Where(x => x.Cell.Source != byRow))
                        comments[$"comment[{name} source]"] = SourceWord(cell.Source);
                }
                // The biological replicate is a characteristic too, so the row default would otherwise claim it.
                // It stays out of the vote (a count is never what the row's characteristics came from) and gets
                // its own word wherever that differs -- `default` when nothing marked it (D39).
                if (!comments.TryGetValue("comment[characteristics source]", out var rowWord) || rowWord != SourceWord(r.BiologicalReplicate.Source))
                    comments["comment[biological replicate source]"] = SourceWord(r.BiologicalReplicate.Source);
                // Where a publication stated it: the D31 grain's `source reference` beside the source word. The word
                // is written even when it equals the row default, or the builder fills it `not applicable` beside a
                // reference and a method, which reads as a contradiction (G42, dataRepo 024/025).
                foreach (var (name, cell) in stated.Append(("biological replicate", r.BiologicalReplicate)))
                    if (FromEvidence(cell.Source))
                    {
                        if (!string.IsNullOrEmpty(cell.Reference) || !string.IsNullOrEmpty(cell.Method))
                            comments[$"comment[{name} source]"] = SourceWord(cell.Source);
                        if (!string.IsNullOrEmpty(cell.Reference)) comments[$"comment[{name} source reference]"] = cell.Reference;
                        if (!string.IsNullOrEmpty(cell.Method)) comments[$"comment[{name} source method]"] = cell.Method;
                    }
                // Fraction and technical replicate decide which runs pool into one sample, and no row default covers a
                // comment[] column, so every row says where they came from (dataRepo SDRF-DR10).
                // A value nothing states has no source.
                if (r.Fraction.Source != SdrfDraftSource.NotAvailable) comments["comment[fraction identifier source]"] = SourceWord(r.Fraction.Source);
                if (technicalReplicates) comments["comment[technical replicate source]"] = SourceWord(r.TechnicalReplicate.Source);
                // QuantProject's plex column (their 114); exactly `not available` where nothing states it, which their reader refuses.
                if (r.Plex != null)
                {
                    comments["comment[plex]"] = r.Plex.Source == SdrfDraftSource.NotAvailable ? SdrfReserved.NotAvailable : r.Plex.Value;
                    WriteProvenance(comments, "plex", r.Plex);
                }
                if (r.Label != null) WriteProvenance(comments, "label", r.Label);
                foreach (var (name, cell) in new[] { ("fraction identifier", r.Fraction), ("technical replicate", r.TechnicalReplicate) })
                    if (FromEvidence(cell.Source) && (name != "technical replicate" || technicalReplicates))
                    {
                        if (!string.IsNullOrEmpty(cell.Reference)) comments[$"comment[{name} source reference]"] = cell.Reference;
                        if (!string.IsNullOrEmpty(cell.Method)) comments[$"comment[{name} source method]"] = cell.Method;
                    }
                foreach (int k in factorsFromEvidence)
                    WriteProvenance(comments, FactorProvenance(draft.FactorColumns[k]), r.Factors[k]);
                if (namesFromEvidence) WriteProvenance(comments, "source name", r.SourceName);

                var characteristics = new Dictionary<string, CvParam>(StringComparer.Ordinal);
                var raw = new Dictionary<string, string>(StringComparer.Ordinal);
                void Put(string column, SdrfDraftCell cell, CvParam? term, bool asText)
                {
                    if (cell.Source == SdrfDraftSource.NotAvailable) return;
                    if (asText) raw[column] = term != null ? SdrfCell.ToCell(term) : cell.Value;
                    else if (term != null) characteristics[column] = term;
                }
                Put("characteristics[organism part]", r.OrganismPart, r.OrganismPart.Term, rawPart);
                Put("characteristics[disease]", r.Disease, r.Disease.Value == "normal" ? Normal : r.Disease.Term, rawDisease);
                foreach (var (column, cell) in r.Characteristics)
                    if (cell.Source != SdrfDraftSource.NotAvailable) raw[column] = cell.Term != null ? SdrfCell.ToCell(cell.Term) : cell.Value;

                // Every factor column is written on every row. A cell the drafter could not place is UNKNOWN,
                // `not available`; left out, the builder would fill `not applicable`, which says the factor does
                // not apply to the sample (G37).
                var factors = draft.FactorColumns.Zip(r.Factors)
                    .ToDictionary(x => x.First, x => x.Second.Source == SdrfDraftSource.NotAvailable ? SdrfReserved.NotAvailable : x.Second.Value,
                        StringComparer.Ordinal);

                // Only evidence writes `pooled`, and only as the reserved word (G49).
                bool pooled = r.BiologicalReplicate.Value == SdrfReserved.Pooled;
                return new SdrfRowInput(
                    new SdrfSample
                    {
                        SourceName = r.SourceName.Value,
                        Organism = r.Organism.Term,
                        Characteristics = characteristics,
                        RawCharacteristics = raw,
                        BiologicalReplicate = pooled ? null : Count(r.BiologicalReplicate),
                        Pooled = pooled,
                        Label = LabelOf(r),
                        FactorValues = factors,
                        Comments = comments
                    },
                    new SdrfAssay
                    {
                        DataFileName = r.DataFile,
                        AssayName = assayOf[r.DataFile],
                        Instrument = r.Instrument.Term,
                        Fraction = Count(r.Fraction),
                        TechnicalReplicate = Count(r.TechnicalReplicate)
                    });
            }).ToList();

            // A draft states only what it read; everything else is "not available", never a refusal (D27's
            // exception to D17, carried over to drafted SDRFs by D30).
            return SdrfBuilder.Build(rows, new SdrfBuilderOptions
            {
                RequireSampleMetadata = false,
                ProteomeXchangeAccession = proteomeXchangeAccession,
                LabelForm = channels ? SdrfLabelForm.Bare : SdrfLabelForm.Accessioned
            });
        }

        // ---- publication evidence (sdrf SAMPLE-EVIDENCE.md, E1) ----

        private static SdrfDraft ApplyEvidence(SdrfDraft draft, IReadOnlyList<SdrfEvidence> evidence)
        {
            var notes = new List<SdrfEvidenceNote>();
            var usable = new List<SdrfEvidence>();
            foreach (var e in evidence)
            {
                if (e == null) continue;
                // A kit is read, and its claims reported, by IsobaricChannels.
                if (IsKitClaim(e)) continue;
                string about = e.DataFilePattern.Length > 0 ? e.DataFilePattern : e.DataFile;
                if (e.Confidence == SdrfEvidenceConfidence.Guess)
                {
                    notes.Add(new(about, e.Column, "", e.Value, "a guess is kept for review, never applied"));
                    continue;
                }
                if (e.Value.Trim().Length == 0)
                {
                    notes.Add(new(about, e.Column, "", e.Value, "the claim has no value"));
                    continue;
                }
                if (MethodWord(e.Method) == null)
                {
                    notes.Add(new(about, e.Column, "", e.Value, $"the method '{e.Method}' is not one the drafter knows, so its source method cannot be written"));
                    continue;
                }
                if (e.Label.Length > 0)
                {
                    notes.Add(new(e.DataFile, e.Column, "", e.Value, $"a claim about channel {e.Label} waits for per-channel rows"));
                    continue;
                }
                string column = e.Column.Trim().ToLowerInvariant();
                if (!Takes(column))
                {
                    notes.Add(new(e.DataFile, e.Column, "", e.Value,
                        "only characteristics, conditions, fractions, technical replicates, plexes and source names are taken from evidence"));
                    continue;
                }
                if (e.DataFilePattern.Length > 0)
                {
                    // A claim about a set of files is a claim about each file in it.
                    var matched = draft.Rows.Where(r => SdrfEvidence.GlobMatches(e.DataFilePattern, r.DataFile)).ToList();
                    if (matched.Count == 0)
                        notes.Add(new(e.DataFilePattern, e.Column, "", e.Value, "the file pattern matches none of the deposit's raw files"));
                    foreach (var r in matched)
                        usable.Add(e with { Column = column, DataFile = r.DataFile, DataFilePattern = "" });
                    continue;
                }
                usable.Add(e with { Column = column });
            }
            var conditions = usable.Where(e => e.Column.StartsWith("factor value[", StringComparison.Ordinal)).ToList();
            usable = usable.Except(conditions).ToList();
            var claimsOf = usable
                .GroupBy(e => (File: e.DataFile.Length == 0 ? "" : SdrfFileNamePattern.Stem(e.DataFile).ToLowerInvariant(), e.Column))
                .ToDictionary(g => g.Key, g => g.ToList());
            var columns = usable.Select(e => e.Column).Distinct(StringComparer.Ordinal).ToList();
            var stems = new HashSet<string>(draft.Rows.Select(r => SdrfFileNamePattern.Stem(r.DataFile).ToLowerInvariant()), StringComparer.Ordinal);
            var guarded = new HashSet<(string File, string Column)>();
            foreach (var e in usable.Concat(conditions).Where(e => e.DataFile.Length > 0 && !stems.Contains(SdrfFileNamePattern.Stem(e.DataFile).ToLowerInvariant())))
                notes.Add(new(e.DataFile, e.Column, "", e.Value, "the claim names a raw file the deposit does not have"));

            var rows = draft.Rows.Select(row =>
            {
                string stem = SdrfFileNamePattern.Stem(row.DataFile).ToLowerInvariant();
                var extra = new Dictionary<string, SdrfDraftCell>(row.Characteristics, StringComparer.Ordinal);
                var r = row;
                foreach (var column in columns)
                {
                    // A claim about this file beats a claim about the whole deposit.
                    if (claimsOf.TryGetValue((stem, column), out var claims))
                    {
                        var own = claims.Select(c => c.Value.Trim()).ToHashSet(StringComparer.OrdinalIgnoreCase);
                        if (claimsOf.TryGetValue(("", column), out var wide))
                            foreach (var value in wide.Select(c => c.Value.Trim()).Where(v => !own.Contains(v)).Distinct(StringComparer.OrdinalIgnoreCase))
                                notes.Add(new(row.DataFile, column, "", value, "a claim about this file overrides the deposit-wide claim"));
                    }
                    else if (!claimsOf.TryGetValue(("", column), out claims)) continue;
                    // A claim about a whole multiplexed run, or the whole deposit, cannot name one channel's sample: written
                    // on every channel, it would make them one sample, or one replicate.
                    if (row.Label != null && column is "source name" or "characteristics[biological replicate]")
                    {
                        if (guarded.Add((row.DataFile, column)))
                            notes.Add(new(row.DataFile, column, "", string.Join(" | ", claims.Select(c => c.Value.Trim()).Distinct(StringComparer.OrdinalIgnoreCase)),
                                "a claim about a whole multiplexed run names no one channel's sample"));
                        continue;
                    }
                    var values = claims.Select(c => c.Value.Trim()).Where(v => v.Length > 0).Distinct(StringComparer.OrdinalIgnoreCase).ToList();
                    if (values.Count != 1)
                    {
                        if (values.Count > 1)
                            notes.Add(new(row.DataFile, column, "", string.Join(" | ", values), "the claims disagree, so none is applied"));
                        continue;
                    }
                    var agreeing = claims.Where(c => c.Value.Trim().Equals(values[0], StringComparison.OrdinalIgnoreCase)).ToList();
                    var first = agreeing.FirstOrDefault(c => c.Confidence == SdrfEvidenceConfidence.Certain) ?? agreeing[0];
                    var cell = EvidenceCell(first, values[0]);

                    // Evidence fills what the draft does not know. Only a Certain claim (a design table or an SDRF that states
                    // it) replaces what the draft inferred from the names or took from the deposit-wide record: a per-file
                    // statement beats both, as it does in SdrfImprover. A Likely claim never overrides a reading.
                    SdrfDraftCell? Fill(SdrfDraftCell current)
                    {
                        if (current.Source is SdrfDraftSource.NotAvailable or SdrfDraftSource.Default) return cell;
                        bool same = current.Value.Equals(cell.Value, StringComparison.OrdinalIgnoreCase);
                        if (first.Confidence == SdrfEvidenceConfidence.Certain && (current.Source == SdrfDraftSource.Inferred || SdrfDepositRecord.IsRecord(current.Source)))
                        {
                            if (!same) notes.Add(new(row.DataFile, column, current.Value, cell.Value, $"{first.Method} evidence from the {first.Source} replaces the draft's reading"));
                            return cell;
                        }
                        if (!same)
                            notes.Add(new(row.DataFile, column, current.Value, cell.Value, "the draft read a different value, and only a Certain claim replaces a reading"));
                        return null;
                    }

                    switch (column)
                    {
                        case "characteristics[organism part]":
                            if (Fill(r.OrganismPart) is { } part) r = r with { OrganismPart = part };
                            break;
                        case "characteristics[disease]":
                            if (Fill(r.Disease) is { } disease) r = r with { Disease = disease };
                            break;
                        case "characteristics[biological replicate]":
                            // A pool is the spec's reserved word, lowercase; QuantProject reads it as a reference role (G49).
                            if (cell.Value.Equals(SdrfReserved.Pooled, StringComparison.OrdinalIgnoreCase))
                            {
                                if (Fill(r.BiologicalReplicate) is { } pool) r = r with { BiologicalReplicate = pool with { Value = SdrfReserved.Pooled } };
                            }
                            else if (!int.TryParse(cell.Value, System.Globalization.NumberStyles.None, System.Globalization.CultureInfo.InvariantCulture, out int n) || n < 1)
                                notes.Add(new(row.DataFile, column, r.BiologicalReplicate.Value, cell.Value, "a biological replicate is a whole number from 1, or pooled"));
                            else if (Fill(r.BiologicalReplicate) is { } bio)
                                r = r with { BiologicalReplicate = bio with { Value = n.ToString(System.Globalization.CultureInfo.InvariantCulture) } };
                            break;
                        case "comment[fraction identifier]":
                        case "comment[technical replicate]":
                            bool fraction = column == "comment[fraction identifier]";
                            var counted = fraction ? r.Fraction : r.TechnicalReplicate;
                            if (!int.TryParse(cell.Value, System.Globalization.NumberStyles.None, System.Globalization.CultureInfo.InvariantCulture, out int m) || m < 1)
                                notes.Add(new(row.DataFile, column, counted.Value, cell.Value, "a fraction or technical replicate is a whole number from 1"));
                            else if (Fill(counted) is { } filled)
                            {
                                filled = filled with { Value = m.ToString(System.Globalization.CultureInfo.InvariantCulture) };
                                r = fraction ? r with { Fraction = filled } : r with { TechnicalReplicate = filled };
                            }
                            break;
                        case "source name":
                            if (Fill(r.SourceName) is { } name) r = r with { SourceName = name };
                            break;
                        case "comment[plex]":
                            // A plex is the set of labelled samples one run carries (sdrf PXR-F15 P2), so only a labelled run
                            // takes one. Its fractions and injections carry the same samples, so a channel nothing names is
                            // named by its plex, as MetaMorpheus names one (Plex1 126).
                            if (row.Label == null || row.Plex == null)
                                notes.Add(new(row.DataFile, column, "", cell.Value, "only a labelled run has a plex"));
                            else if (Fill(row.Plex) is { } plex)
                            {
                                r = r with { Plex = plex };
                                if (r.SourceName.Source == SdrfDraftSource.Default && r.Label!.Source != SdrfDraftSource.NotAvailable)
                                    r = r with
                                    {
                                        SourceName = r.SourceName with
                                        {
                                            Value = $"{plex.Value} {r.Label.Value}",
                                            Evidence = $"nothing names the sample on channel {r.Label.Value} of plex {plex.Value}"
                                        }
                                    };
                            }
                            break;
                        case "characteristics[organism]":
                            notes.Add(new(row.DataFile, column, r.Organism.Value, cell.Value, "the organism is written as a term, so free text from evidence is not applied"));
                            break;
                        default:
                            extra.TryAdd(column, cell);
                            break;
                    }
                }
                return r with { Characteristics = extra };
            }).ToList();
            return ApplyConditions(draft with { Rows = rows }, conditions, stems, notes) with { EvidenceNotes = draft.EvidenceNotes.Concat(notes).ToList() };
        }

        /// <summary>The columns evidence may fill.</summary>
        private static bool Takes(string column) =>
            column.StartsWith("characteristics[", StringComparison.Ordinal) || column.StartsWith("factor value[", StringComparison.Ordinal)
            || column is "comment[fraction identifier]" or "comment[technical replicate]" or "comment[plex]" or "source name";

        private static SdrfDraftCell EvidenceCell(SdrfEvidence claim, string value) =>
            new(value, claim.Source switch
                {
                    "deposit" => SdrfDraftSource.Deposit,
                    SdrfEvidence.CommunitySdrfSource => SdrfDraftSource.Community,
                    _ => SdrfDraftSource.Publication
                },
                $"{claim.Method} evidence from the {claim.Source}", null, claim.Locator, MethodWord(claim.Method)!);

        /// <summary>Whether a cell came from evidence (a paper, a supplement, or a file the deposit holds), so it carries a
        /// source reference and method.</summary>
        internal static bool FromEvidence(SdrfDraftSource source) => source is SdrfDraftSource.Publication or SdrfDraftSource.Deposit or SdrfDraftSource.Community;

        /// <summary>How a factor column's provenance is named (<c>factor value[condition]</c> -> <c>factor value condition</c>,
        /// as in <c>comment[factor value condition source]</c>), apart from any characteristic's.</summary>
        internal static string FactorProvenance(string factorColumn) => "factor value " + Inner(factorColumn);

        /// <summary>A stated cell's source word, and its source reference and method when evidence stated it (G53). A cell
        /// nothing states has no source.</summary>
        internal static void WriteProvenance(IDictionary<string, string> comments, string name, SdrfDraftCell cell)
        {
            if (cell.Source == SdrfDraftSource.NotAvailable) return;
            comments[$"comment[{name} source]"] = SourceWord(cell.Source);
            if (!FromEvidence(cell.Source)) return;
            if (!string.IsNullOrEmpty(cell.Reference)) comments[$"comment[{name} source reference]"] = cell.Reference;
            if (!string.IsNullOrEmpty(cell.Method)) comments[$"comment[{name} source method]"] = cell.Method;
        }

        /// <summary>
        /// Conditions from evidence (sdrf MASSIVE-SDRF.md, MV3). Only a Certain claim about one run is a condition: a design
        /// table or an SDRF that names the run. A run such a table names takes its conditions from it, and none of the
        /// names' other factors, because the table is the submitter's whole design for that run. A run it does not name
        /// keeps what its name said: MSV000096226's setup names 10 of its 11 brain runs and none of the 48 runs of another
        /// study it also holds. The table's columns come first; a column the names also filled keeps their values for the
        /// runs the table does not name.
        /// </summary>
        private static SdrfDraft ApplyConditions(SdrfDraft draft, List<SdrfEvidence> conditions, HashSet<string> stems, List<SdrfEvidenceNote> notes)
        {
            var byRun = new Dictionary<string, Dictionary<string, SdrfEvidence>>(StringComparer.Ordinal);
            var order = new List<string>();
            foreach (var g in conditions.GroupBy(e => (Run: SdrfFileNamePattern.Stem(e.DataFile).ToLowerInvariant(), e.Column)))
            {
                if (g.Key.Run.Length == 0)
                {
                    foreach (var e in g) notes.Add(new("", e.Column, "", e.Value, "a condition the whole deposit shares is not a factor"));
                    continue;
                }
                if (!stems.Contains(g.Key.Run)) continue;
                foreach (var e in g.Where(e => e.Confidence != SdrfEvidenceConfidence.Certain))
                    notes.Add(new(e.DataFile, e.Column, "", e.Value, "a condition is taken only from a Certain claim: a design table or an SDRF that names the run"));
                var certain = g.Where(e => e.Confidence == SdrfEvidenceConfidence.Certain).ToList();
                var values = certain.Select(e => e.Value.Trim()).Distinct(StringComparer.OrdinalIgnoreCase).ToList();
                if (values.Count > 1) notes.Add(new(certain[0].DataFile, g.Key.Column, "", string.Join(" | ", values), "the claims disagree, so none is applied"));
                if (values.Count != 1) continue;
                (byRun.TryGetValue(g.Key.Run, out var mine) ? mine : byRun[g.Key.Run] = new(StringComparer.Ordinal))[g.Key.Column] = certain[0];
                if (!order.Contains(g.Key.Column)) order.Add(g.Key.Column);
            }
            if (byRun.Count == 0) return draft;

            var columns = order.Concat(draft.FactorColumns.Where(c => !order.Contains(c))).ToList();
            var noted = new HashSet<string>(StringComparer.Ordinal);
            var rows = draft.Rows.Select(row =>
            {
                bool named = byRun.TryGetValue(SdrfFileNamePattern.Stem(row.DataFile).ToLowerInvariant(), out var mine);
                // A multiplexed run holds several conditions: a table that gives the run one names no channel's.
                if (named && row.Label != null)
                {
                    if (noted.Add(row.DataFile))
                        notes.Add(new(row.DataFile, "factor value", "", string.Join(" | ", mine!.Values.Select(e => e.Value.Trim())),
                            "a condition given to a whole multiplexed run names no one channel's condition"));
                    named = false;
                }
                if (!named)
                    return row with
                    {
                        Factors = columns.Select(c => draft.FactorColumns.ToList().IndexOf(c) is int i and >= 0
                            ? row.Factors[i] : SdrfDraftCell.NotAvailable("no design table names this run")).ToList()
                    };
                if (row.Factors.Any(f => f.Source != SdrfDraftSource.NotAvailable))
                    notes.Add(new(row.DataFile, "factor value", string.Join(" | ", row.Factors.Select(f => f.Value)),
                        string.Join(" | ", mine!.Values.Select(e => e.Value.Trim())), "a design table that names this run replaces the conditions read from its name"));
                return row with
                {
                    Factors = columns.Select(c => mine!.TryGetValue(c, out var e)
                        ? EvidenceCell(e, e.Value.Trim())
                        : SdrfDraftCell.NotAvailable("a design table names this run, and no value for this condition")).ToList()
                };
            }).ToList();
            return draft with { Rows = rows, FactorColumns = columns };
        }

        /// <summary>How a claim was read, as <c>comment[&lt;column&gt; source method]</c> writes it: every rule is
        /// <c>rules</c>. Null for a method it does not know: a catch-all would write a model's value as <c>rules</c>.</summary>
        private static string? MethodWord(string method) => method.Trim().ToLowerInvariant() switch
        {
            "model" => "model",
            "curator" => "curator",
            "isa-tab" or "sdrf" or "design-table" or "file-key" or "channel-map" or "text" or "spectra" => "rules",
            _ => null
        };

        /// <summary><c>characteristics[age]</c> -> <c>age</c>.</summary>
        private static string Inner(string column)
        {
            int open = column.IndexOf('['), close = column.LastIndexOf(']');
            return open >= 0 && close > open ? column[(open + 1)..close] : column;
        }

        // PATO's "normal": the control arm's disease cell, and PRIDE's "Disease free", as a term, so the
        // disease column never mixes terms with free text.
        private static readonly CvParam Normal = new("PATO", "PATO:0000461", "normal", "");

        private static string SourceWord(SdrfDraftSource source) => source switch
        {
            SdrfDraftSource.PrideProjectRecord => "pride project record",
            SdrfDraftSource.MassiveDatasetRecord => "massive dataset record",
            SdrfDraftSource.Default => "default",
            SdrfDraftSource.Publication => "publication",
            SdrfDraftSource.Deposit => "deposited",
            SdrfDraftSource.Community => SdrfEvidence.CommunitySdrfSource,
            _ => "inferred"
        };

        private static bool IsSidecar(string name) => name.EndsWith(".wiff.scan", StringComparison.OrdinalIgnoreCase);

        private sealed record Replicates(string Key, string KeyWhy, int? Bio, string BioWhy, int? Tech, string TechWhy, int? Frac, string FracWhy);

        private static Replicates ReadReplicates(string file, SdrfFileNameReading t, SdrfReplicateReading m, SdrfReplicates all, bool found,
            bool ranked)
        {
            string key = found ? "T:" + t.SampleKey : "F:" + SdrfFileNamePattern.Stem(file);
            string keyWhy = found ? "files the names read as one sample" : "no structure in the names, so each file is its own sample";
            // No study has more than a dozen replicates of one condition (the resolver's own limit): a longer
            // count in the names is a run counter or a fraction index, and the rules below decide instead.
            int? bio = t.BiologicalReplicate ?? t.Replicate, tech = t.TechnicalReplicate, frac = t.Fraction;
            if (bio > SdrfReplicateResolver.MaxReplicates) bio = null;
            string bioWhy = bio == null ? ""
                : ranked ? "a replicate count in the file names, ranked from 1 within each condition because the names do not count from 1 in every condition"
                : "a replicate count in the file names";
            string techWhy = tech != null ? "a re-injection or technical count in the file names" : "no re-injection marked";
            string fracWhy = frac != null ? "a fraction index in the file names" : "no fraction marked";
            if (m.Number != null)
            {
                var kind = m.Kind;
                if (all.SingleBiologicalSample && kind is SdrfReplicateKind.Unstated or SdrfReplicateKind.Biological)
                    kind = SdrfReplicateKind.Technical;
                if (m.Outer != null) { bio = m.Outer; bioWhy = "the outer of two replicate markers in the names"; }
                // The names' unlabelled replicate count is this same marker: read as a re-injection or a fraction,
                // it is not also a biological replicate. One the names label biological (BR2_F1) stays.
                else if (kind is SdrfReplicateKind.Technical or SdrfReplicateKind.Fraction && t.BiologicalReplicate == null)
                    { bio = null; bioWhy = ""; }
                switch (kind)
                {
                    case SdrfReplicateKind.Technical:
                        tech = m.Number; techWhy = $"a replicate marker the record or the name says is technical ({all.MarkerEvidence})";
                        key = $"M:{m.Base}#{m.Outer}"; keyWhy = "re-injections of one base name";
                        break;
                    case SdrfReplicateKind.Fraction:
                        frac ??= m.Number; fracWhy = "a fraction marker in the names";
                        key = $"M:{m.Base}#{m.Outer}"; keyWhy = "fractions of one base name";
                        break;
                    default:
                        if (m.Outer != null) { tech = m.Number; techWhy = "the inner of two replicate markers in the names"; }
                        else { bio = m.Number; bioWhy = $"a replicate marker within its base name ({all.MarkerEvidence})"; }
                        key = $"M:{m.Base}#{m.Outer ?? m.Number}"; keyWhy = "a replicate of its base name";
                        break;
                }
            }
            return new Replicates(key, keyWhy, bio, bioWhy, tech, techWhy, frac, fracWhy);
        }

        /// <summary>
        /// The factor slots whose level, in every file of the slot's family carrying a single replicate marker,
        /// is that marker (the A of CT10A). Needs two such files; a file with no marker does not keep the slot.
        /// </summary>
        private static List<SdrfFileNameSlot> MarkerSlots(IReadOnlyList<SdrfFileNameSlot> slots, IReadOnlyList<string> names,
            IReadOnlyDictionary<string, SdrfFileNameReading> byName, IReadOnlyDictionary<string, SdrfReplicateReading> markerOf)
        {
            static string? MarkerText(string file, SdrfReplicateReading m)
            {
                string stem = SdrfFileNamePattern.Stem(file);
                return m.Number != null && m.Outer == null && stem.Length > m.Base.Length && stem.StartsWith(m.Base, StringComparison.OrdinalIgnoreCase)
                    ? stem[m.Base.Length..].Trim('_', '-', '.', ' ')
                    : null;
            }
            var result = new List<SdrfFileNameSlot>();
            foreach (var family in slots.GroupBy(s => s.Family))
            {
                var own = family.ToList();
                var marked = names.Where(n => byName[n].Family == family.Key)
                    .Select(n => (Levels: byName[n].FactorLevels, Marker: MarkerText(n, markerOf[n]))).Where(x => x.Marker != null).ToList();
                if (marked.Count < 2) continue;
                for (int i = 0; i < own.Count; i++)
                    if (marked.All(x => i < x.Levels.Count && string.Equals(x.Levels[i], x.Marker, StringComparison.OrdinalIgnoreCase)))
                        result.Add(own[i]);
            }
            return result;
        }

        /// <summary>A project fact, only when the deposit's record lists exactly one value for it (D27).</summary>
        private static SdrfDraftCell One(IReadOnlyList<CvParam> terms, string what, Func<CvParam, CvParam> normalise, SdrfDepositRecord record)
        {
            var distinct = terms.GroupBy(t => t.Accession, StringComparer.OrdinalIgnoreCase).Select(g => g.First()).ToList();
            if (distinct.Count != 1)
                return SdrfDraftCell.NotAvailable(distinct.Count == 0
                    ? $"{record.Name} lists no {what}"
                    : $"{record.Name} lists {distinct.Count} values for {what}, so none is written per sample");
            var term = normalise(distinct[0]);
            return new SdrfDraftCell(term.Name, record.Source, $"the one {what} {record.Name} lists", term);
        }

        /// <summary>
        /// Name parts that say which organism a run came from: the organism itself, or a cell line or strain that names
        /// it. Several taxa where PRIDE records a species under more than one (yeast as 4932 or S288C 559292).
        /// Measured on the 210 cached deposits whose record lists several organisms (G43, 2026-10-04): the rule names
        /// the organism of 1,801 rows in 27 of them, and changes no other cell. Of the 1,156 rows a curated SDRF also
        /// describes, 1,129 agree; the other 27 are one curated SDRF (PXD011189) that gives all its rows, HeLa and
        /// E. coli runs included, one organism. The spike-in and long-number refusals below removed 38 disagreements
        /// (PXD001587, PXD070151, PXD023693). The mixture refusals (review, 2026-10-06) stop 67 rows the records describe
        /// as mixtures (PXD005206, PXD014415, PXD063416), at the cost of 137 rows a curated SDRF agrees with: PXD049412's
        /// pure cell-line runs in a two-proteome record, and five <c>Human_mix</c>-style names in PXD028979 and PXD009265.
        /// </summary>
        private static readonly Dictionary<string, int[]> OrganismCues = new(StringComparer.OrdinalIgnoreCase)
        {
            ["human"] = [9606], ["hela"] = [9606], ["hek"] = [9606], ["hek293"] = [9606], ["hek293t"] = [9606], ["k562"] = [9606],
            ["a549"] = [9606], ["jurkat"] = [9606], ["mcf7"] = [9606], ["u2os"] = [9606], ["hepg2"] = [9606], ["hct116"] = [9606],
            ["thp1"] = [9606],
            ["rat"] = [10116], ["rats"] = [10116], ["rattus"] = [10116],
            ["mouse"] = [10090], ["mice"] = [10090], ["murine"] = [10090],
            ["yeast"] = [4932, 559292], ["ecoli"] = [562, 83333],
            ["arabidopsis"] = [3702], ["drosophila"] = [7227], ["zebrafish"] = [7955],
        };

        /// <summary>A spike-in standard (UPS1/UPS2) is another organism's proteins in the run: its name names a mixture.</summary>
        private static readonly HashSet<string> SpikeIn = new(StringComparer.OrdinalIgnoreCase) { "ups", "ups1", "ups2" };

        /// <summary>The words depositors use for a mixed run: mix, mixA, mixture, mixed, spike, spiked, spikein.</summary>
        private static readonly Regex MixtureWord = new(@"^(mix|spik)", RegexOptions.Compiled | RegexOptions.IgnoreCase);

        /// <summary>A record describing runs that mix organisms' proteomes on purpose. Not "multi-species" (PXD028979 is a
        /// resource of one species per run) and not "spiked" (PXD059754 spikes one recombinant protein).</summary>
        private static readonly Regex MixedProteomes = new(
            @"\b(?:two|three|hybrid|mixed)[- ](?:proteome|species|organism)", RegexOptions.Compiled | RegexOptions.IgnoreCase);

        private static readonly Regex NamePart = new(@"[A-Za-z0-9]+", RegexOptions.Compiled);
        private static readonly Regex TrailingNumber = new(@"^([A-Za-z]+)([0-9]+)$", RegexOptions.Compiled);

        /// <summary>
        /// One of the record's organisms, when the file's name names exactly one of them (<c>Rat1</c>, <c>HeLa</c>);
        /// null when it names none or several, when any cue names an organism the record does not list, and when it
        /// names a mixture or a spike-in standard. Never an organism the record does not list.
        /// </summary>
        private static SdrfDraftCell? OrganismFromName(string file, IReadOnlyList<CvParam> organisms, SdrfDepositRecord record)
        {
            var found = new Dictionary<string, (CvParam Term, string Part)>(StringComparer.OrdinalIgnoreCase);
            foreach (Match m in NamePart.Matches(SdrfFileNamePattern.Stem(file)))
            {
                string part = m.Value;
                if (SpikeIn.Contains(part) || MixtureWord.IsMatch(part)) return null;
                // A replicate number may follow the word (Rat1, Rat12); a cell line's own digits (HEK293) are looked up whole
                // first. A longer number is a strain or stock code (PXD023693's Ecoli268, a spike into B. subtilis), not a
                // count, so the name is refused.
                if (!OrganismCues.TryGetValue(part, out var taxa))
                {
                    if (TrailingNumber.Match(part) is not { Success: true } c || !OrganismCues.TryGetValue(c.Groups[1].Value, out taxa))
                        continue;
                    if (c.Groups[2].Length > 2) return null;
                }
                var listed = organisms.Where(t => taxa.Any(x => t.Accession.Equals($"NCBITaxon:{x}", StringComparison.OrdinalIgnoreCase))).ToList();
                if (listed.Count == 0) return null;
                foreach (var term in listed)
                    found.TryAdd(term.Accession, (term, part));
            }
            if (found.Count != 1) return null;
            var (organism, cue) = found.Values.Single();
            return new SdrfDraftCell(organism.Name, SdrfDraftSource.Inferred,
                $"the file name says '{cue}', one of the organisms {record.Name} lists", organism);
        }

        /// <summary>
        /// The ontology is the accession's prefix, not PRIDE's cvLabel: 17 of 692 PRIDE part and disease terms are
        /// mislabelled, <c>UBERON:0002048</c> as CL among them (pride 006, SDRF-P6).
        /// </summary>
        private static CvParam ByPrefix(CvParam t)
        {
            int colon = t.Accession.IndexOf(':');
            return colon > 0 ? t with { CvLabel = t.Accession[..colon] } : t;
        }

        /// <summary>A term from an ontology that is never this column's kind is not written; the reason says why.</summary>
        private static SdrfDraftCell OfKind(SdrfDraftCell cell, string what, HashSet<string> wrongKind, SdrfDepositRecord record) =>
            cell.Term is { } term && wrongKind.Contains(term.CvLabel)
                ? SdrfDraftCell.NotAvailable($"{record.Name} lists {term.Accession} '{term.Name}' as the {what}, but {term.CvLabel} is not a {what} ontology")
                : cell;

        /// <summary>
        /// PRIDE labels organisms NEWT with a bare taxon (<c>NEWT:9606</c>, "Homo sapiens (human)"); SDRF writes
        /// <c>NCBITaxon:9606</c> and the name alone, lower case.
        /// </summary>
        private static CvParam Organism(CvParam t)
        {
            string accession = t.Accession.StartsWith("NEWT:", StringComparison.OrdinalIgnoreCase)
                ? "NCBITaxon:" + t.Accession["NEWT:".Length..]
                : t.Accession;
            string name = Parenthetical.Replace(t.Name, "").Trim().ToLowerInvariant();
            return t with { CvLabel = "NCBITaxon", Accession = accession, Name = name };
        }
    }
}
