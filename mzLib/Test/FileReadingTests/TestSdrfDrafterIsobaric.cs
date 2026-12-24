using System;
using System.Collections.Generic;
using System.Diagnostics.CodeAnalysis;
using System.Linq;
using MzLibUtil;
using NUnit.Framework;
using Omics.Modifications;
using Readers;
using UsefulProteomicsDatabases;

namespace Test.FileReadingTests
{
    /// <summary>
    /// Drafting an isobaric (TMT, iTRAQ) deposit as what it is (sdrf PXR-F15 P1). Before this, every deposit was drafted as
    /// label free with one row per file, so every TMT draft was wrong in kind. A drafted isobaric SDRF states the kit only
    /// from evidence or the record's own words, one row per file and channel, and says <c>not available</c> for everything
    /// a design needs that nothing states: the plex, the fraction, the technical replicate, and each channel's sample.
    /// QuantProject's readers then refuse the design instead of guessing it (their QP-S48, 2026-11-16). A fraction is read
    /// from the file names only where the record states that many fractions (P2).
    /// </summary>
    [TestFixture]
    [ExcludeFromCodeCoverage]
    public class TestSdrfDrafterIsobaric
    {
        private static CvParam Term(string label, string accession, string name) => new(label, accession, name, "");

        private static PrideProject Project(string protocol) => new()
        {
            Accession = "PXD034564",
            Title = "Reduced polymerase pausing in the aging liver",
            ProjectDescription = "Liver proteomes of young and old mice.",
            SampleProcessingProtocol = protocol,
            Organisms = { Term("NEWT", "NEWT:10090", "Mus musculus (mouse)") },
            OrganismParts = { Term("BTO", "BTO:0000759", "liver") },
            Instruments = { Term("MS", "MS:1002416", "Orbitrap Fusion") },
        };

        private const string Tmt10 = "Peptides were labelled with TMT10plex reagents and fractionated by high-pH reversed phase.";

        private static readonly string[] Files = { "Plex1_F01.raw", "Plex1_F02.raw" };

        private static SdrfEvidence Kit(string file, string value) =>
            new(file, "", "comment[label]", value, "deposit", "02b_qc/qc_report.json", "spectra", SdrfEvidenceConfidence.Certain);

        private static IEnumerable<SdrfDraftRow> Of(SdrfDraft d, string file) => d.Rows.Where(r => r.DataFile == file);

        private static IEnumerable<SdrfRow> Written(SdrfDocument doc, string file) => doc.Results.Where(r => r["comment[data file]"] == file);

        [Test]
        public void ARecordThatNamesItsKitDraftsOneRowPerFileAndChannel()
        {
            var d = SdrfDrafter.Draft(Project(Tmt10), Files);

            var expected = new[] { "TMT126", "TMT127N", "TMT127C", "TMT128N", "TMT128C", "TMT129N", "TMT129C", "TMT130N", "TMT130C", "TMT131" };
            foreach (var file in Files)
                Assert.That(Of(d, file).Select(r => r.Label!.Value), Is.EqualTo(expected), file);
            Assert.That(d.Rows.All(r => r.Label!.Source == SdrfDraftSource.PrideProjectRecord));
            Assert.That(d.Rows[0].Label!.Evidence, Does.Contain("TMT10plex"), "the label cites the record's words");
        }

        /// <summary>The kit's channels come from mzLib's own table (IsobaricMassTag, SdrfIsobaricLabels), so a draft writes
        /// what MetaMorpheus writes: TMT10's tenth channel is TMT131, TMT11's are TMT131N and TMT131C, iTRAQ 8 has no 120.</summary>
        [TestCase("TMT11plex", 11, "TMT131N", "TMT131C")]
        [TestCase("TMTpro 18plex", 18, "TMT134C", "TMT135N")]
        [TestCase("TMTpro 16plex", 16, "TMT133C", "TMT134N")]
        [TestCase("iTRAQ 8-plex", 8, "ITRAQ119", "ITRAQ121")]
        [TestCase("iTRAQ 4-plex", 4, "ITRAQ116", "ITRAQ117")]
        public void EachKitDraftsItsOwnChannels(string kit, int channels, string secondLast, string last)
        {
            var d = SdrfDrafter.Draft(Project($"Labelled with {kit} reagents."), new[] { "S1.raw" });

            var labels = d.Rows.Select(r => r.Label!.Value).ToList();
            Assert.That(labels, Has.Count.EqualTo(channels));
            Assert.That(labels.Skip(channels - 2), Is.EqualTo(new[] { secondLast, last }));
            Assert.That(labels, Has.None.EqualTo("ITRAQ120"));
        }

        [Test]
        public void TheDocumentWritesBareLabelsAndOneAssayNamePerRun()
        {
            var doc = SdrfDrafter.ToDocument(SdrfDrafter.Draft(Project(Tmt10), Files), "PXD034564");

            var run = Written(doc, "Plex1_F01.raw").ToList();
            Assert.That(run, Has.Count.EqualTo(10));
            Assert.That(run[0]["comment[label]"], Is.EqualTo("TMT126"), "D25: a label is written bare");
            Assert.That(run.Select(r => r["assay name"]).Distinct(), Is.EqualTo(new[] { "run Plex1_F01" }),
                "the channels of one run share its assay name");
            var v = SdrfValidator.Validate(doc);
            Assert.That(v.Errors, Is.Empty, string.Join("\n", v.Errors.Select(e => e.ToString())));
        }

        /// <summary>PXR-F15: identity from evidence, never from numbering. <c>F01</c> in a name is a number, not a statement
        /// that the file is a fraction of the plex another file belongs to.</summary>
        [Test]
        public void APlexFractionAndTechnicalReplicateNothingStatesAreNotAvailable()
        {
            var d = SdrfDrafter.Draft(Project(Tmt10), Files);

            Assert.That(d.Rows.All(r => r.Plex!.Source == SdrfDraftSource.NotAvailable));
            Assert.That(d.Rows.All(r => r.Fraction.Source == SdrfDraftSource.NotAvailable), "read from F01/F02 in the names");
            Assert.That(d.Rows.All(r => r.TechnicalReplicate.Source == SdrfDraftSource.NotAvailable));

            var doc = SdrfDrafter.ToDocument(d);
            Assert.That(doc.Header, Has.None.StartsWith("comment[technical replicate"), "specification v2.0.0 leaves an unknown replicate out");
            foreach (var row in doc.Results)
            {
                Assert.That(row["comment[plex]"], Is.EqualTo("not available"), "QP-S48: exactly `not available`, which the reader refuses");
                Assert.That(row["comment[fraction identifier]"], Is.EqualTo("not available"));
                if (doc.Header.Contains("comment[fraction identifier source]"))
                    Assert.That(row["comment[fraction identifier source]"], Is.Not.EqualTo("inferred"), "a value nobody states has no source");
            }
        }

        /// <summary>Specification v2.0.0: a technical replicate evidence states for one run only leaves the column out, and
        /// with it the columns that say where the number came from. Stated for every run, both are written.</summary>
        [Test]
        public void ATechnicalReplicateStatedForSomeRunsOnlyIsLeftOutWithItsSource([Values] bool everyRun)
        {
            var claims = Files.Take(everyRun ? Files.Length : 1).Select(f =>
                new SdrfEvidence(f, "", "comment[technical replicate]", "2", "publication", "Table S1", "file-key", SdrfEvidenceConfidence.Certain)).ToList();

            var doc = SdrfDrafter.ToDocument(SdrfDrafter.Draft(Project(Tmt10), Files, claims));

            var written = doc.Header.Where(h => h.StartsWith("comment[technical replicate")).ToList();
            if (!everyRun) Assert.That(written, Is.Empty);
            else
            {
                Assert.That(written, Does.Contain("comment[technical replicate]").And.Contain("comment[technical replicate source]"));
                Assert.That(doc.Results.Select(r => r["comment[technical replicate]"]), Is.All.EqualTo("2"));
            }
        }

        /// <summary>PXR-F15 P2: a number in a file name is a fraction where the record states that many fractions. Every
        /// channel of the run carries it. The plex and the technical replicate stay not available: a group of fractions is
        /// one injection, and PXD004683's four groups are two plexes, each injected twice.</summary>
        [TestCase("Peptides were separated into 12 fractions.")]
        [TestCase("Twelve concatenated fractions were collected.")]
        public void AFractionTheRecordStatesIsWrittenOnEveryChannelOfTheRun(string stated)
        {
            var files = Enumerable.Range(1, 12).Select(i => $"Plex1_F{i:00}.raw").ToArray();
            var d = SdrfDrafter.Draft(Project("Peptides were labelled with TMT10plex reagents. " + stated), files);

            for (int i = 1; i <= 12; i++)
            {
                var run = Of(d, files[i - 1]).ToList();
                Assert.That(run, Has.Count.EqualTo(10));
                Assert.That(run.Select(r => r.Fraction.Value), Is.All.EqualTo(i.ToString()), files[i - 1]);
                Assert.That(run.All(r => r.Fraction.Source == SdrfDraftSource.Inferred));
            }
            Assert.That(d.Rows[0].Fraction.Evidence, Does.Contain("states 12 fractions"));
            Assert.That(d.Rows.All(r => r.Plex!.Source == SdrfDraftSource.NotAvailable), "a group of fractions is one injection, not a plex");
            Assert.That(d.Rows.All(r => r.TechnicalReplicate.Source == SdrfDraftSource.NotAvailable));

            var written = Written(SdrfDrafter.ToDocument(d), "Plex1_F03.raw").ToList();
            Assert.That(written.Select(r => r["comment[fraction identifier]"]), Is.All.EqualTo("3"));
            Assert.That(written.Select(r => r["comment[fraction identifier source]"]), Is.All.EqualTo("inferred"));
            Assert.That(written.Select(r => r["comment[plex]"]), Is.All.EqualTo("not available"));
        }

        /// <summary>The fraction need not follow a word or end the name. PXD004683's <c>TMT1-bRPLC01-2</c> is fraction 1 of
        /// plex 1, injection 2: leaving that one number out groups the files so that each group counts 1 to 12, the twelve
        /// fractions the record states.</summary>
        [Test]
        public void ANumberCountingEveryGroupToTheStatedFractionsIsTheFraction()
        {
            var files = (from plex in new[] { 1, 2 } from f in Enumerable.Range(1, 12) from inj in new[] { 1, 2 }
                         select $"Pilot-TMT{plex}-bRPLC{f:00}-{inj}.raw").ToArray();
            var d = SdrfDrafter.Draft(Project("Labelled with TMT10plex reagents. Twelve concatenated fractions were collected."), files);

            Assert.That(Of(d, "Pilot-TMT2-bRPLC07-1.raw").Select(r => r.Fraction.Value), Is.All.EqualTo("7"));
            Assert.That(Of(d, "Pilot-TMT1-bRPLC12-2.raw").Select(r => r.Fraction.Value), Is.All.EqualTo("12"));
            Assert.That(d.Rows[0].Fraction.Evidence, Does.Contain("one number in the file names"));
            Assert.That(d.Rows.All(r => r.Plex!.Source == SdrfDraftSource.NotAvailable));
            Assert.That(d.Rows.All(r => r.TechnicalReplicate.Source == SdrfDraftSource.NotAvailable), "the -1/-2 is not stated");
        }

        /// <summary>Without a stated count that a number in the names matches, nothing says the runs are fractions.</summary>
        [TestCase("Peptides were separated into 8 fractions.")]
        [TestCase("Peptides were fractionated by high-pH reversed phase.")]
        public void AFractionNumberTheRecordDoesNotCountStaysNotAvailable(string said)
        {
            var files = Enumerable.Range(1, 12).Select(i => $"Plex1_F{i:00}.raw").ToArray();
            var d = SdrfDrafter.Draft(Project("Peptides were labelled with TMT10plex reagents. " + said), files);

            Assert.That(d.Rows, Has.Count.EqualTo(120));
            Assert.That(d.Rows.All(r => r.Fraction.Source == SdrfDraftSource.NotAvailable));
        }

        /// <summary>A run counter is not a fraction, even when the record states as many fractions as there are runs.
        /// PXD005236's record says "Eight fractions were collected" and its runs are <c>Fusion_160519_70..77</c>; its curated
        /// fractions are 7, 1, 8 and so on, so numbering the runs 1..8 in acquisition order would be a guess.</summary>
        [Test]
        public void ARunCounterIsNotRenumberedIntoFractions()
        {
            var files = Enumerable.Range(70, 8).Select(i => $"Fusion_160519_{i}.raw").ToArray();
            var d = SdrfDrafter.Draft(Project("Labelled with TMT10plex reagents. Eight fractions were collected."), files);

            Assert.That(d.Rows, Has.Count.EqualTo(80));
            Assert.That(d.Rows.All(r => r.Fraction.Source == SdrfDraftSource.NotAvailable), d.Rows[0].Fraction.Evidence);
        }

        private static SdrfEvidence Plex(string file, string value, SdrfEvidenceConfidence confidence = SdrfEvidenceConfidence.Certain) =>
            new(file, "", "comment[plex]", value, "deposit", "txt/summary.txt Experiment", "design-table", confidence);

        private static readonly string[] TwoPlexes = { "Plex1_F01.raw", "Plex1_F02.raw", "Plex2_F01.raw", "Plex2_F02.raw" };

        /// <summary>PXR-F15 P2: a plex comes from evidence only, here MaxQuant's Experiment for each run (in a TMT search,
        /// the runs of one experiment are the fractions of one plex). Every channel of the run carries it.</summary>
        [Test]
        public void APlexClaimIsWrittenOnEveryChannelOfTheRun()
        {
            var claims = TwoPlexes.Select(f => Plex(f, f.StartsWith("Plex1") ? "A" : "B")).ToList();
            var d = SdrfDrafter.Draft(Project(Tmt10), TwoPlexes, claims);

            Assert.That(Of(d, "Plex1_F02.raw").Select(r => r.Plex!.Value), Is.All.EqualTo("A"));
            Assert.That(Of(d, "Plex2_F01.raw").Select(r => r.Plex!.Value), Is.All.EqualTo("B"));
            Assert.That(d.Rows.All(r => r.Plex!.Source == SdrfDraftSource.Deposit));

            var written = Written(SdrfDrafter.ToDocument(d), "Plex2_F02.raw").ToList();
            Assert.That(written, Has.Count.EqualTo(10));
            Assert.That(written.Select(r => r["comment[plex]"]), Is.All.EqualTo("B"));
            Assert.That(written.Select(r => r["comment[plex source]"]), Is.All.EqualTo("deposited"));
        }

        /// <summary>The fractions of one plex carry the same samples, so a channel nothing names is named by its plex, as
        /// MetaMorpheus names one (<c>Plex1 126</c>): TMT126 in both fractions of plex A is one sample. Its biological
        /// replicate stays <c>default</c>, because nothing names that sample.</summary>
        [Test]
        public void AChannelNothingNamesIsNamedByItsPlex()
        {
            var claims = TwoPlexes.Select(f => Plex(f, f.StartsWith("Plex1") ? "A" : "B")).ToList();
            var d = SdrfDrafter.Draft(Project(Tmt10), TwoPlexes, claims);

            string Name(string file, string label) => Of(d, file).Single(r => r.Label!.Value == label).SourceName.Value;
            Assert.That(Name("Plex1_F01.raw", "TMT126"), Is.EqualTo("A TMT126"));
            Assert.That(Name("Plex1_F02.raw", "TMT126"), Is.EqualTo("A TMT126"), "one sample in both fractions");
            Assert.That(Name("Plex2_F01.raw", "TMT131"), Is.EqualTo("B TMT131"));
            Assert.That(d.Rows.All(r => r.SourceName.Source == SdrfDraftSource.Default));
            Assert.That(d.Rows.All(r => r.BiologicalReplicate.Source == SdrfDraftSource.Default));
        }

        /// <summary>A claim about the whole deposit makes every labelled run one plex; a claim about a file beats it.</summary>
        [Test]
        public void ADepositWidePlexClaimMakesEveryRunOnePlex()
        {
            var d = SdrfDrafter.Draft(Project(Tmt10), TwoPlexes, new[] { Plex("", "1"), Plex("Plex2_F02.raw", "2") });

            Assert.That(Of(d, "Plex1_F01.raw").Select(r => r.Plex!.Value), Is.All.EqualTo("1"));
            Assert.That(Of(d, "Plex2_F02.raw").Select(r => r.Plex!.Value), Is.All.EqualTo("2"));
        }

        [Test]
        public void PlexClaimsThatDisagreeStateNone()
        {
            var d = SdrfDrafter.Draft(Project(Tmt10), TwoPlexes, new[] { Plex("Plex1_F01.raw", "A"), Plex("Plex1_F01.raw", "B") });

            Assert.That(Of(d, "Plex1_F01.raw").All(r => r.Plex!.Source == SdrfDraftSource.NotAvailable));
            Assert.That(Of(d, "Plex1_F01.raw").Select(r => r.SourceName.Value), Has.Some.EqualTo("Plex1_F01 TMT126"));
            Assert.That(d.EvidenceNotes.Select(n => n.Why), Has.Some.Contains("disagree"));
        }

        /// <summary>A plex is the set of labelled samples one run carries: a label-free run has none.</summary>
        [Test]
        public void APlexClaimOnALabelFreeRunIsNotApplied()
        {
            var d = SdrfDrafter.Draft(Project("Label-free quantification of liver lysates."), new[] { "S1.raw" }, new[] { Plex("S1.raw", "A") });

            Assert.That(d.Rows.Single().Plex, Is.Null);
            Assert.That(d.EvidenceNotes.Select(n => n.Why), Has.Some.Contains("only a labelled run has a plex"));
        }

        /// <summary>Two numbers that each count every group 1..n are two readings of the names, and nothing chooses.</summary>
        [Test]
        public void TwoNumbersThatCountTheStatedFractionsStateNone()
        {
            var files = new[] { "Set1_Cut1_x.raw", "Set1_Cut2_x.raw", "Set2_Cut1_x.raw", "Set2_Cut2_x.raw" };
            var d = SdrfDrafter.Draft(Project("Labelled with TMT10plex reagents and separated into two fractions."), files);

            Assert.That(d.Rows, Has.Count.EqualTo(40));
            Assert.That(d.Rows.All(r => r.Fraction.Source == SdrfDraftSource.NotAvailable));
        }

        /// <summary>QP-S48 (b): QuantProject's reader reads any source name as a real sample, and refuses a channel only by
        /// QP-S23's marker. So a channel nothing names gets a name scoped to its run and keeps <c>default</c>.</summary>
        [Test]
        public void AChannelNothingNamesIsNamedForItsRunAndKeepsTheDefaultMarker()
        {
            var d = SdrfDrafter.Draft(Project(Tmt10), Files);

            var row = Of(d, "Plex1_F01.raw").First();
            Assert.That(row.SourceName.Value, Is.EqualTo("Plex1_F01 TMT126"));
            Assert.That(row.SourceName.Source, Is.EqualTo(SdrfDraftSource.Default));
            Assert.That((row.BiologicalReplicate.Value, row.BiologicalReplicate.Source), Is.EqualTo(("1", SdrfDraftSource.Default)));
            Assert.That(d.Rows.Select(r => r.SourceName.Value).Distinct().Count(), Is.EqualTo(20));

            var doc = SdrfDrafter.ToDocument(d);
            Assert.That(doc.Results.All(r => r["comment[biological replicate source]"] == "default"));
        }

        /// <summary>QP-S48 (b): a made-up name another row already uses would make two channels one sample to every reader.
        /// It is numbered, as MetaMorpheus's writer numbers one (IsobaricSourceNames).</summary>
        [Test]
        public void AMadeUpNameAlreadyTakenIsNumbered()
        {
            var d = SdrfDrafter.Draft(Project(Tmt10), new[] { "S1.raw", "S1.mzML", "S1.mgf" });

            var first = d.Rows.Where(r => r.Label!.Value == "TMT126").Select(r => r.SourceName.Value).ToList();
            Assert.That(first, Is.EquivalentTo(new[] { "S1 TMT126", "S1 TMT126 (2)", "S1 TMT126 (3)" }));
            Assert.That(d.Rows.Select(r => r.SourceName.Value).Distinct().Count(), Is.EqualTo(d.Rows.Count));
        }

        /// <summary>A multiplexed run's name describes the run (its plex, its fraction), never one channel's sample: a
        /// condition read from <c>WT_1</c> would put every channel of the run in WT. The record's deposit-wide facts stay.</summary>
        [Test]
        public void CellsReadFromAFileNameAreNotWrittenOnItsChannels()
        {
            var names = new[] { "WT_1.raw", "WT_2.raw", "KO_1.raw", "KO_2.raw" };
            var labelFree = SdrfDrafter.Draft(Project("Label-free quantification."), names);
            Assume.That(labelFree.Rows.Any(r => r.Factors.Any(f => f.Source == SdrfDraftSource.Inferred)),
                "the fixture must carry a condition read from the names");

            var d = SdrfDrafter.Draft(Project(Tmt10), names);

            Assert.That(d.Rows.SelectMany(r => r.Factors).All(f => f.Source == SdrfDraftSource.NotAvailable));
            Assert.That(d.Rows.All(r => r.Organism.Source == SdrfDraftSource.PrideProjectRecord));
            Assert.That(d.Rows.All(r => r.OrganismPart.Value == "liver"));
        }

        [Test]
        public void ARecordWhoseOnlyKitWordIsTmt6plexStatesNoKit()
        {
            var d = SdrfDrafter.Draft(Project("Peptides were labelled with TMT6plex reagents."), Files);

            Assert.That(d.Rows, Has.Count.EqualTo(2), "one row per file: no kit, so no channels");
            Assert.That(d.Rows.All(r => r.Label!.Source == SdrfDraftSource.NotAvailable));
            Assert.That(d.Rows[0].Label!.Evidence, Does.Contain("TMT6plex"));
            var doc = SdrfDrafter.ToDocument(d);
            Assert.That(doc.Results.Select(r => r["comment[label]"]), Is.All.EqualTo("not available"),
                "not `label free`: the record says the runs are labelled");
        }

        [Test]
        public void ADepositThatNamesNoIsobaricLabelDraftsExactlyAsBefore()
        {
            var d = SdrfDrafter.Draft(Project("Label-free quantification with MaxLFQ."), Files);

            Assert.That(d.Rows, Has.Count.EqualTo(2));
            Assert.That(d.Rows.All(r => r.Label == null && r.Plex == null));
            Assert.That(d.Rows.Select(r => r.Fraction.Value), Is.EqualTo(new[] { "1", "2" }), "the names' fractions, as before");
            var doc = SdrfDrafter.ToDocument(d);
            Assert.That(doc.Results.Select(r => r["comment[label]"]), Is.All.EqualTo("NT=label free sample;AC=MS:1002038"));
            Assert.That(doc.Header, Has.None.EqualTo("comment[plex]"));
        }

        /// <summary>A kit read from the spectra (PXReprise's QC) outranks the record's words, as a measured instrument
        /// outranks text (PXR-F10): PXD025618's record says TMT10 and its spectra carry TMT11's 131C.</summary>
        [Test]
        public void AKitReadFromTheSpectraOutranksTheRecord()
        {
            var d = SdrfDrafter.Draft(Project(Tmt10), Files, new[] { Kit("", "TMT11plex") });

            Assert.That(Of(d, "Plex1_F01.raw").Select(r => r.Label!.Value).Last(), Is.EqualTo("TMT131C"));
            Assert.That(d.Rows.All(r => r.Label!.Source == SdrfDraftSource.Deposit));
            var doc = SdrfDrafter.ToDocument(d);
            var row = doc.Results.First();
            Assert.That(row["comment[label source]"], Is.EqualTo("deposited"));
            Assert.That(row["comment[label source reference]"], Is.EqualTo("02b_qc/qc_report.json"));
            Assert.That(row["comment[label source method]"], Is.EqualTo("rules"));
            Assert.That(d.EvidenceNotes.Select(n => n.Why), Has.None.Contain("only characteristics"),
                "a kit claim is the label's evidence, not a column evidence cannot fill");
        }

        /// <summary>A kit read from the spectra is the smallest kit holding every channel seen, so it says which channels were
        /// used, not which kit was bought (PXReprise 044). PXD028531's record says TMT11 and its spectra show 9 of TMT10's
        /// channels; PXD002528's show 4 of TMT10's, which TMT6 holds. A record kit that holds every channel of the claimed
        /// kit stands, and the claim is reported.</summary>
        [TestCase("TMT11plex", "TMT10plex", 11, "TMT131C")]
        [TestCase("TMT11plex", "TMT6plex", 11, "TMT131C")]
        [TestCase("TMT10plex", "TMT6plex", 10, "TMT131")]
        [TestCase("TMTpro 18plex", "TMTpro 16plex", 18, "TMT135N")]
        public void ASpectraKitTheRecordsKitHoldsLeavesTheRecordsKit(string recordKit, string spectraKit, int channels, string last)
        {
            var d = SdrfDrafter.Draft(Project($"Peptides were labelled with {recordKit} reagents."), Files, new[] { Kit("", spectraKit) });

            var labels = Of(d, "Plex1_F01.raw").Select(r => r.Label!.Value).ToList();
            Assert.That((labels.Count, labels.Last()), Is.EqualTo((channels, last)));
            Assert.That(d.Rows.All(r => r.Label!.Source == SdrfDraftSource.PrideProjectRecord));
            Assert.That(d.EvidenceNotes.Where(n => n.Column == "comment[label]" && n.EvidenceValue == spectraKit).Select(n => n.Why),
                Has.Some.Contain("holds every"));
        }

        /// <summary>The record's kit stands only when it holds the claimed kit: a channel the record's kit lacks (PXD025618's
        /// 131C) or another reagent outranks it. TMTpro's reporters sit at TMT11's m/z, and iTRAQ 4's at iTRAQ 8's.</summary>
        [TestCase("TMT10plex", "TMT11plex", 11)]
        [TestCase("TMTpro 16plex", "TMT11plex", 11)]
        [TestCase("TMT11plex", "TMTpro 16plex", 16)]
        [TestCase("iTRAQ 8-plex", "iTRAQ 4plex", 4)]
        public void ASpectraKitTheRecordsKitDoesNotHoldOutranksIt(string recordKit, string spectraKit, int channels)
        {
            var d = SdrfDrafter.Draft(Project($"Peptides were labelled with {recordKit} reagents."), Files, new[] { Kit("", spectraKit) });

            Assert.That(Of(d, "Plex1_F01.raw").Count(), Is.EqualTo(channels));
            Assert.That(d.Rows.All(r => r.Label!.Source == SdrfDraftSource.Deposit));
        }

        /// <summary>Only a kit read from the spectra is a lower bound. A paper naming TMT10 where the record names TMT11 is a
        /// statement that disagrees, and evidence outranks the record.</summary>
        [Test]
        public void AKitReadFromThePaperStillOutranksTheRecord()
        {
            var paper = new SdrfEvidence("", "", "comment[label]", "TMT10plex", "paper", "Methods", "text", SdrfEvidenceConfidence.Certain);

            var d = SdrfDrafter.Draft(Project("Peptides were labelled with TMT11plex reagents."), Files, new[] { paper });

            Assert.That(Of(d, "Plex1_F01.raw").Count(), Is.EqualTo(10));
        }

        /// <summary>In a record's text TMT6plex may be the modification's name, so it states no kit; a claim whose whole value
        /// is a kit's name (a kit read from the spectra) is a statement about the kit, and TMT 6-plex is one (PXReprise read 11
        /// TMT6 deposits that way).</summary>
        [TestCase("TMT6plex", "TMT126", "TMT131", 6)]
        [TestCase("TMT 6-plex", "TMT126", "TMT131", 6)]
        [TestCase("TMT10plex", "TMT126", "TMT131", 10)]
        [TestCase("TMTpro 18plex", "TMT126", "TMT135N", 18)]
        [TestCase("iTRAQ 8plex", "ITRAQ113", "ITRAQ121", 8)]
        public void AClaimWhoseValueIsAKitStatesThatKitTmt6Included(string value, string first, string last, int channels)
        {
            var d = SdrfDrafter.Draft(Project("Isobaric labelling."), new[] { "S1.raw" }, new[] { Kit("S1.raw", value) });

            var labels = d.Rows.Select(r => r.Label!.Value).ToList();
            Assert.That(labels, Has.Count.EqualTo(channels));
            Assert.That((labels.First(), labels.Last()), Is.EqualTo((first, last)));
        }
        [Test]
        public void KitClaimsThatDisagreeStateNoKit()
        {
            var d = SdrfDrafter.Draft(Project(Tmt10), Files, new[] { Kit("", "TMT11plex"), Kit("", "TMTpro 16plex") });

            Assert.That(d.Rows, Has.Count.EqualTo(2));
            Assert.That(d.Rows.All(r => r.Label!.Source == SdrfDraftSource.NotAvailable));
            Assert.That(d.EvidenceNotes.Where(n => n.Column == "comment[label]").Select(n => n.Why), Has.Some.Contain("disagree"));
        }

        /// <summary>One deposit can hold labelled and label-free runs (PXD014565 has label-free, SILAC and TMT runs). A kit
        /// claimed for one file makes only that file channels.</summary>
        [Test]
        public void AKitClaimedForOneFileMakesOnlyThatFileChannels()
        {
            var d = SdrfDrafter.Draft(Project("Label-free and TMT quantification."), new[] { "lf.raw", "tmt.raw" },
                new[] { Kit("tmt.raw", "TMT10plex") });

            Assert.That(Of(d, "tmt.raw").Count(), Is.EqualTo(10));
            Assert.That(Of(d, "lf.raw").Single().Label!.Source, Is.EqualTo(SdrfDraftSource.NotAvailable),
                "the record says TMT for the deposit, so a file no claim describes is labelled, with no kit known");
        }

        [Test]
        public void AKitClaimedForOneFileOfALabelFreeRecordLeavesTheOthersLabelFree()
        {
            var d = SdrfDrafter.Draft(Project("Label-free quantification."), new[] { "lf.raw", "tmt.raw" },
                new[] { Kit("tmt.raw", "TMT10plex") });

            Assert.That(Of(d, "tmt.raw").Count(), Is.EqualTo(10));
            Assert.That(Of(d, "lf.raw").Single().Label, Is.Null);
            var doc = SdrfDrafter.ToDocument(d);
            Assert.That(Written(doc, "lf.raw").Single()["comment[label]"], Is.EqualTo("label free sample"),
                "bare in a document that holds channels");
        }

        /// <summary>A claim about a set of files (a pattern) is a claim about each file it matches, and only those.</summary>
        [Test]
        public void AKitClaimedForAFilePatternMakesChannelsOfTheFilesItMatches()
        {
            var claim = Kit("", "TMT10plex") with { DataFilePattern = "tmt_*.raw" };

            var d = SdrfDrafter.Draft(Project("Label-free quantification."), new[] { "lf_1.raw", "tmt_1.raw", "tmt_2.raw" }, new[] { claim });

            Assert.That(Of(d, "tmt_1.raw").Count(), Is.EqualTo(10));
            Assert.That(Of(d, "tmt_2.raw").Count(), Is.EqualTo(10));
            Assert.That(Of(d, "lf_1.raw").Single().Label, Is.Null);
        }

        /// <summary>A claim about a file beats a claim about the whole deposit. The deposit-wide claim it overrides is
        /// reported for that file; a file's claim that agrees with it overrides nothing.</summary>
        [Test]
        public void AClaimAboutAFileOverridesTheDepositWideClaimAndIsReported()
        {
            var files = new[] { "Plex1_F01.raw", "Plex1_F02.raw", "Plex1_F03.raw" };
            var claims = new[] { Kit("", "TMT10plex"), Kit("Plex1_F02.raw", "TMT11plex"), Kit("Plex1_F03.raw", "tmt10plex ") };

            var d = SdrfDrafter.Draft(Project("Isobaric labelling."), files, claims);

            Assert.That(Of(d, "Plex1_F01.raw").Count(), Is.EqualTo(10));
            Assert.That(Of(d, "Plex1_F02.raw").Count(), Is.EqualTo(11));
            Assert.That(d.EvidenceNotes.Where(n => n.Why.Contains("overrides the deposit-wide claim")).Select(n => (n.DataFile, n.EvidenceValue)),
                Is.EqualTo(new[] { ("Plex1_F02.raw", "TMT10plex") }));
        }

        /// <summary>A claim that names only the family (TMT) says the runs are labelled, not with which kit: one row per file,
        /// its label <c>not available</c>, citing the claim.</summary>
        [Test]
        public void AKitClaimThatNamesOnlyTheFamilyStatesNoKit()
        {
            var d = SdrfDrafter.Draft(Project("Isobaric labelling."), Files, new[] { Kit("", "TMT") });

            Assert.That(d.Rows, Has.Count.EqualTo(2));
            Assert.That(d.Rows.All(r => r.Label!.Source == SdrfDraftSource.NotAvailable));
            Assert.That(d.Rows[0].Label!.Evidence, Does.Contain("'TMT', which names no kit with its size"));
        }

        /// <summary>Only a guess is withheld: a likely kit claim states its kit, as a certain one does.</summary>
        [Test]
        public void ALikelyKitClaimStatesItsKit()
        {
            var likely = Kit("", "TMT11plex") with { Confidence = SdrfEvidenceConfidence.Likely };

            var d = SdrfDrafter.Draft(Project(Tmt10), Files, new[] { likely });

            Assert.That(Of(d, "Plex1_F01.raw").Select(r => r.Label!.Value).Last(), Is.EqualTo("TMT131C"));
            Assert.That(d.Rows.All(r => r.Label!.Source == SdrfDraftSource.Deposit));
        }

        /// <summary>A kit claim the drafter cannot use (a guess, a method it does not know, a value that names no TMT or
        /// iTRAQ kit) is reported and changes nothing: the record's TMT10 stands.</summary>
        [TestCase(true, "spectra", "TMT11plex", "a guess is kept for review, never applied")]
        [TestCase(false, "reporter ions", "TMT11plex", "the method 'reporter ions' is not one the drafter knows")]
        [TestCase(false, "spectra", "label free sample", "only a TMT or iTRAQ kit is read")]
        public void AKitClaimTheDrafterCannotUseIsReportedAndTheRecordsKitStands(bool guess, string method, string value, string why)
        {
            var claim = Kit("", value) with { Method = method, Confidence = guess ? SdrfEvidenceConfidence.Guess : SdrfEvidenceConfidence.Certain };

            var d = SdrfDrafter.Draft(Project(Tmt10), Files, new[] { claim });

            Assert.That(Of(d, "Plex1_F01.raw").Count(), Is.EqualTo(10));
            Assert.That(d.Rows.All(r => r.Label!.Source == SdrfDraftSource.PrideProjectRecord));
            Assert.That(d.EvidenceNotes.Where(n => n.Column == "comment[label]" && n.EvidenceValue == value).Select(n => n.Why),
                Has.Some.Contain(why));
        }

        /// <summary>The same claims are reported where nothing is labelled: on a record that names no isobaric labelling,
        /// and on a deposit with no raw files. ApplyEvidence leaves every kit claim to the isobaric step, so a claim it
        /// dropped there would leave no trace (sdrf G92).</summary>
        [TestCase(true, "spectra", "TMT11plex", "a guess is kept for review, never applied")]
        [TestCase(false, "reporter ions", "TMT11plex", "the method 'reporter ions' is not one the drafter knows")]
        [TestCase(false, "spectra", "label free sample", "only a TMT or iTRAQ kit is read")]
        public void AKitClaimTheDrafterCannotUseIsReportedWhereNothingIsLabelled(bool guess, string method, string value, string why)
        {
            var claim = Kit("", value) with { Method = method, Confidence = guess ? SdrfEvidenceConfidence.Guess : SdrfEvidenceConfidence.Certain };

            var labelFree = SdrfDrafter.Draft(Project("Label-free quantification."), Files, new[] { claim });
            var noFiles = SdrfDrafter.Draft(Project(Tmt10), Array.Empty<string>(), new[] { claim });

            Assert.That(labelFree.Rows, Has.Count.EqualTo(2));
            Assert.That(labelFree.Rows.All(r => r.Label == null), "the rows are label free, as before");
            Assert.That(noFiles.Rows, Is.Empty);
            Assert.That(labelFree.EvidenceNotes.Where(n => n.Column == "comment[label]" && n.EvidenceValue == value).Select(n => n.Why),
                Has.Some.Contain(why), "a record that names no labelling");
            Assert.That(noFiles.EvidenceNotes.Where(n => n.Column == "comment[label]" && n.EvidenceValue == value).Select(n => n.Why),
                Has.Some.Contain(why), "a deposit with no raw files");
        }

        /// <summary>A kit claim about a file the deposit does not have labels nothing, and a claim reported beside it stays
        /// reported.</summary>
        [TestCase(false)]
        [TestCase(true)]
        public void AKitClaimAboutAFileTheDepositDoesNotHaveLabelsNothing(bool withAGuess)
        {
            var claims = new List<SdrfEvidence> { Kit("absent.raw", "TMT10plex") };
            if (withAGuess) claims.Add(Kit("", "TMT11plex") with { Confidence = SdrfEvidenceConfidence.Guess });

            var d = SdrfDrafter.Draft(Project("Label-free quantification."), Files, claims);

            Assert.That(d.Rows, Has.Count.EqualTo(2));
            Assert.That(d.Rows.All(r => r.Label == null && r.Plex == null));
            Assert.That(d.EvidenceNotes.Any(n => n.Why.Contains("a guess is kept for review")), Is.EqualTo(withAGuess));
        }

        [Test]
        public void ANullAmongTheClaimsIsSkipped()
        {
            var d = SdrfDrafter.Draft(Project(Tmt10), Files, new[] { null!, Kit("", "TMT11plex") });

            Assert.That(Of(d, "Plex1_F01.raw").Count(), Is.EqualTo(11));
        }

        /// <summary>Only a plex nothing states is written exactly <c>not available</c>; a stated one (P2: MaxQuant's
        /// Experiment) is written per row as stated, with its source.</summary>
        [Test]
        public void AStatedPlexIsWrittenWithItsSource()
        {
            var d = SdrfDrafter.Draft(Project(Tmt10), Files);
            var stated = d with
            {
                Rows = d.Rows.Select(r => r with
                {
                    Plex = new SdrfDraftCell(r.DataFile == "Plex1_F01.raw" ? "A" : "B", SdrfDraftSource.Deposit, "MaxQuant's Experiment",
                        Reference: "txt/summary.txt", Method: "rules")
                }).ToList()
            };

            var doc = SdrfDrafter.ToDocument(stated);

            Assert.That(Written(doc, "Plex1_F01.raw").Select(r => r["comment[plex]"]), Is.All.EqualTo("A"));
            Assert.That(Written(doc, "Plex1_F02.raw").Select(r => r["comment[plex]"]), Is.All.EqualTo("B"));
            Assert.That(doc.Results.Select(r => r["comment[plex source]"]), Is.All.EqualTo("deposited"));
            Assert.That(doc.Results.Select(r => r["comment[plex source reference]"]), Is.All.EqualTo("txt/summary.txt"));
        }

        /// <summary>A claim about a whole multiplexed run describes the run: its characteristics (organism part) hold for every
        /// channel, but a condition or a sample name would put every channel in one condition or make them one sample.</summary>
        [Test]
        public void AClaimAboutAWholeRunNamesNoChannelsConditionOrSample()
        {
            var claims = new[]
            {
                new SdrfEvidence("Plex1_F01.raw", "", "characteristics[strain]", "C57BL/6J", "publication", "Methods", "text", SdrfEvidenceConfidence.Certain),
                new SdrfEvidence("Plex1_F01.raw", "", "factor value[age]", "old", "deposit", "design.xlsx!A2", "design-table", SdrfEvidenceConfidence.Certain),
                new SdrfEvidence("Plex1_F01.raw", "", "source name", "mouse 7", "publication", "Table S1", "file-key", SdrfEvidenceConfidence.Certain),
                new SdrfEvidence("Plex1_F01.raw", "", "characteristics[biological replicate]", "3", "publication", "Table S1", "file-key", SdrfEvidenceConfidence.Certain),
            };

            var d = SdrfDrafter.Draft(Project(Tmt10), Files, claims);

            var run = Of(d, "Plex1_F01.raw").ToList();
            Assert.That(run.All(r => r.Characteristics["characteristics[strain]"].Value == "C57BL/6J"));
            Assert.That(run.SelectMany(r => r.Factors).All(f => f.Source == SdrfDraftSource.NotAvailable));
            Assert.That(run.Select(r => r.SourceName.Value), Has.None.EqualTo("mouse 7"));
            Assert.That(run.All(r => r.BiologicalReplicate.Source == SdrfDraftSource.Default), "one replicate number for a whole run would number every channel alike");
            Assert.That(d.EvidenceNotes.Where(n => n.DataFile == "Plex1_F01.raw").Select(n => n.Why),
                Has.Some.Contain("channel"));
        }

        /// <summary>The point of the whole change: a drafted TMT SDRF goes into QuantProject's reader and is refused, naming
        /// what is missing, instead of being searched with an invented design (PXR-F15; their QP-S48).</summary>
        [Test]
        public void ADraftedIsobaricSdrfIsRefusedByTheDesignReaderNotGuessed()
        {
            Assume.That(IsobaricMassTag.TryGetIsobaricMassTag(IsobaricMassTagType.TMT10, out var tag), "TMT10 must be known");
            var doc = SdrfDrafter.ToDocument(SdrfDrafter.Draft(Project(Tmt10), Files));

            var design = SdrfIsobaricDesign.Read(doc, new SdrfIsobaricDesignOptions { Tag = tag });

            Assert.That(design.IsValid, Is.False);
        }

        [Test]
        public void AnImprovedCuratedSdrfStillJoinsAnIsobaricDraft()
        {
            var draft = SdrfDrafter.Draft(Project(Tmt10), Files);
            var curated = SdrfDrafter.ToDocument(SdrfDrafter.Draft(Project("Label-free quantification."), Files));

            Assert.DoesNotThrow(() => SdrfImprover.Improve(curated, draft));
        }
    }
}
