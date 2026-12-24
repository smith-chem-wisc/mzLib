using System;
using System.Collections.Generic;
using System.Diagnostics.CodeAnalysis;
using System.Linq;
using MassSpectrometry;
using MzLibUtil;
using NUnit.Framework;
using Omics.Digestion;
using Omics.Modifications;
using Proteomics.ProteolyticDigestion;
using Readers;
using UsefulProteomicsDatabases;

namespace Test.FileReadingTests
{
    /// <summary>
    /// Tests for building an SDRF document from mzLib-native inputs.
    ///
    /// The behaviour these pin hardest is what the builder REFUSES to do: invent a sample fact,
    /// copy an accession from an input, or write a plausible neighbour for a term it cannot
    /// resolve. Each of those produces a document that passes validation and says nothing true.
    /// </summary>
    [TestFixture]
    [ExcludeFromCodeCoverage]
    public class TestSdrfBuilder
    {
        private static CvParam Psi(string accession)
        {
            Assert.That(ControlledVocabulary.PsiMs.TryGetByAccession(accession, out var t), Is.True);
            return t;
        }

        private static Modification Mod(string id, string motif, string unimod, string locationRestriction = "Anywhere.")
        {
            ModificationMotif.TryGetMotif(motif, out var target);
            return new Modification(
                _originalId: id, _modificationType: "Common", _target: target,
                _locationRestriction: locationRestriction,
                _databaseReference: new Dictionary<string, IList<string>> { { "Unimod", new List<string> { unimod } } });
        }

        /// <summary>The one modification cell a build writes for <paramref name="mod"/>, as a fixed modification.</summary>
        private static string FixedModificationCell(Modification mod) =>
            SdrfBuilder.Build(new[]
                {
                    new SdrfRowInput(Sample(), Assay() with
                    {
                        FixedModifications = new[] { mod },
                        VariableModifications = Array.Empty<Modification>()
                    })
                })
                .Results[0]["comment[modification parameters]"];

        private static SdrfSample Sample(string name = "Sample 1") => new()
        {
            SourceName = name,
            Organism = new CvParam("NCBITaxon", "NCBITaxon:9606", "Homo sapiens", ""),
            Characteristics = new Dictionary<string, CvParam>
            {
                ["characteristics[organism part]"] = new CvParam("UBERON", "UBERON:0002107", "liver", "")
            },
            BiologicalReplicate = 1,
            Label = new CvParam("", "", "label free sample", "")
        };

        private static SdrfAssay Assay(string file = "a.raw") => new()
        {
            DataFileName = file,
            AssayName = "run " + file,
            Instrument = Psi("MS:1001911"),
            PrecursorMassTolerance = new PpmTolerance(5),
            ProductMassTolerance = new PpmTolerance(20),
            CleavageAgent = ProteaseDictionary.Dictionary["trypsin"],
            FixedModifications = new[] { Mod("Carbamidomethyl on C", "C", "4") },
            VariableModifications = new[] { Mod("Oxidation on M", "M", "35") },
            DissociationType = DissociationType.HCD,
            AcquisitionMethod = new CvParam("PRIDE", "PRIDE:0000627", "Data-dependent acquisition", ""),
            TechnicalReplicate = 1,
            Fraction = 1
        };

        [Test]
        public void BuildsAValidDocument()
        {
            var document = SdrfBuilder.Build(new[] { new SdrfRowInput(Sample(), Assay()) });
            var result = SdrfValidator.Validate(document);

            Assert.That(result.IsValid, Is.True,
                "errors: " + string.Join(" | ", result.Errors.Select(e => e.ToString())));
            Assert.That(document.Results.Count, Is.EqualTo(1));
        }

        /// <summary>
        /// A row names both the acquisition and the file the search read, so a calibrated search
        /// neither hides the transformation nor gives up the join to the deposited raw file.
        /// </summary>
        [Test]
        public void ASearchedDerivativeIsNamedBesideTheAcquiredFile()
        {
            var calibrated = Assay("a.raw") with { SearchedDataFileName = "a-calib.mzML" };
            var uncalibrated = Assay("b.raw");
            var document = SdrfBuilder.Build(new[]
            {
                new SdrfRowInput(Sample("S1"), calibrated),
                new SdrfRowInput(Sample("S2"), uncalibrated)
            });

            var header = document.Header.ToList();
            Assert.That(header.IndexOf("comment[searched data file]"),
                Is.EqualTo(header.IndexOf("comment[data file]") + 1), "the two file columns sit together");
            Assert.That(document.Results[0]["comment[data file]"], Is.EqualTo("a.raw"));
            Assert.That(document.Results[0]["comment[searched data file]"], Is.EqualTo("a-calib.mzML"));
            Assert.That(document.Results[1]["comment[searched data file]"], Is.EqualTo("b.raw"),
                "a row searched from its acquired file names that file again, not a reserved word");
            Assert.That(SdrfValidator.Validate(document).Errors, Is.Empty);
        }

        /// <summary>
        /// A caller that never sets it gets exactly the document it got before: no new column.
        /// </summary>
        [Test]
        public void NoSearchedDataFileColumnUnlessARowSetsOne()
        {
            var document = SdrfBuilder.Build(new[] { new SdrfRowInput(Sample(), Assay()) });
            Assert.That(document.Header, Does.Not.Contain("comment[searched data file]"));
        }

        [Test]
        public void WritesEveryColumnAsAControlledVocabularyTerm()
        {
            var row = SdrfBuilder.Build(new[] { new SdrfRowInput(Sample(), Assay()) }).Results[0];

            Assert.That(row["characteristics[organism]"], Is.EqualTo("NT=Homo sapiens;AC=NCBITaxon:9606"));
            Assert.That(row["comment[instrument]"], Is.EqualTo("NT=Q Exactive;AC=MS:1001911"));
            // MS:1001313 is "Trypsin/P", NOT plain Trypsin (MS:1001251). The builder is faithfully
            // emitting what mzLib's embedded proteases.tsv says, and that row is wrong -- the same
            // bug that makes every mzIdentML MetaMorpheus exports declare Trypsin/P for ordinary
            // trypsin. Pinned deliberately so this test FAILS when the proteases.tsv fix lands,
            // rather than quietly agreeing with whatever the data says.
            Assert.That(row["comment[cleavage agent details]"], Does.Contain("AC=MS:1001313"),
                "expected to change to MS:1001251 once the proteases.tsv trypsin row is corrected");
            Assert.That(row["comment[proteomics data acquisition method]"],
                Is.EqualTo("NT=Data-dependent acquisition;AC=PRIDE:0000627"));
        }

        private static CvParam Pride(string name)
        {
            Assert.That(ControlledVocabulary.Pride.TryGetByName(name, out var t), Is.True, name);
            return t;
        }

        /// <summary>Two channels of one TMT file: one assay, two samples, two labels.</summary>
        private static SdrfRowInput[] TwoTmtChannels() => new[]
        {
            new SdrfRowInput(Sample("Patient 1") with { Label = Pride("TMT126") }, Assay("plex1.raw")),
            new SdrfRowInput(Sample("Patient 2") with { Label = Pride("TMT127N") }, Assay("plex1.raw"))
        };

        [Test]
        public void TheLabelIsAccessionedByDefault()
        {
            var document = SdrfBuilder.Build(TwoTmtChannels());

            Assert.That(document.Results.Select(r => r["comment[label]"]),
                Is.EqualTo(new[] { "NT=TMT126;AC=PRIDE:0000516", "NT=TMT127N;AC=PRIDE:0000519" }));
        }

        /// <summary>
        /// Bare writes the resolved term's name and nothing else, and only in comment[label]. The
        /// document must still validate, and mzLib's own auditor must read every label as bare and the
        /// file as channel-level. That is the reading quantms depends on.
        /// </summary>
        [Test]
        public void ABareLabelIsTheTermsNameAlone_AndNoOtherColumnChanges()
        {
            var document = SdrfBuilder.Build(TwoTmtChannels(),
                new SdrfBuilderOptions { LabelForm = SdrfLabelForm.Bare });

            Assert.That(document.Results.Select(r => r["comment[label]"]),
                Is.EqualTo(new[] { "TMT126", "TMT127N" }));
            Assert.That(document.Results[0]["characteristics[organism]"], Is.EqualTo("NT=Homo sapiens;AC=NCBITaxon:9606"),
                "Only the label is exempt from the controlled-vocabulary form.");
            Assert.That(document.Results[0]["comment[instrument]"], Is.EqualTo("NT=Q Exactive;AC=MS:1001911"));

            var validation = SdrfValidator.Validate(document);
            Assert.That(validation.IsValid, Is.True,
                "errors: " + string.Join(" | ", validation.Errors.Select(e => e.ToString())));

            var audit = SdrfQuantAuditor.Audit(document);
            Assert.That(audit.BareLabelCells, Is.EqualTo(2), audit.ToReport());
            Assert.That(audit.AccessionedLabelCells, Is.EqualTo(0), audit.ToReport());
            Assert.That(audit.Kind, Is.EqualTo(SdrfQuantKind.ChannelLevel), audit.ToReport());
        }

        [Test]
        public void ABareLabelWithNoNameKeepsItsAccessionRatherThanLosingIt()
        {
            var row = new SdrfRowInput(Sample() with { Label = new CvParam("PRIDE", "PRIDE:0000519", "", "") }, Assay());

            var document = SdrfBuilder.Build(new[] { row }, new SdrfBuilderOptions { LabelForm = SdrfLabelForm.Bare });

            Assert.That(document.Results[0]["comment[label]"], Is.EqualTo("AC=PRIDE:0000519"));
        }

        [Test]
        public void AMissingLabelIsTreatedAlikeInEitherForm()
        {
            var row = new SdrfRowInput(Sample() with { Label = null }, Assay());

            Assert.Throws<MzLibException>(() => SdrfBuilder.Build(new[] { row },
                new SdrfBuilderOptions { LabelForm = SdrfLabelForm.Bare }));

            var lenient = SdrfBuilder.Build(new[] { row },
                new SdrfBuilderOptions { LabelForm = SdrfLabelForm.Bare, RequireSampleMetadata = false });
            Assert.That(lenient.Results[0]["comment[label]"], Is.EqualTo("not available"));
        }

        [Test]
        public void ABareLabelCannotCarryASeparator()
        {
            var row = new SdrfRowInput(Sample() with { Label = new CvParam("", "", "TMT\t126", "") }, Assay());

            Assert.Throws<ArgumentException>(() => SdrfBuilder.Build(new[] { row },
                new SdrfBuilderOptions { LabelForm = SdrfLabelForm.Bare }));
        }

        [Test]
        public void ModificationsCarryAccessionTargetAndFixedOrVariable()
        {
            var row = SdrfBuilder.Build(new[] { new SdrfRowInput(Sample(), Assay()) }).Results[0];
            var mods = row.All("comment[modification parameters]");

            Assert.That(mods.Count, Is.EqualTo(2));

            // EXACT, not Does.Contain. The contains-form passed for as long as NT= carried
            // "Carbamidomethyl on C" — the motif duplicated into the name field, where the
            // specification puts only the bare name and leaves the residue to TA=. Every other
            // column in this fixture is pinned exactly; these two were the only ones that were not,
            // which is precisely why a green suite could not see it.
            Assert.That(mods[0], Is.EqualTo("NT=Carbamidomethyl;AC=UNIMOD:4;TA=C;MT=Fixed"));
            Assert.That(mods[1], Is.EqualTo("NT=Oxidation;AC=UNIMOD:35;TA=M;MT=Variable"));
        }

        /// <summary>
        /// mzLib's Modification carries the motif in IdWithMotif ("Oxidation on M") and the bare
        /// name in OriginalId (Modification.cs:57-84). SDRF wants the bare name in NT= and the
        /// residue in TA=, so a cell named from IdWithMotif states the residue twice and states it
        /// once in a field that is not for it.
        /// </summary>
        [Test]
        public void TheModificationNameIsBareAndTheResidueAppearsOnlyInTa()
        {
            var mod = Mod("Oxidation on M", "M", "35");
            Assert.That(mod.IdWithMotif, Is.EqualTo("Oxidation on M"),
                "the input really does carry the motif; that is what makes this worth pinning");
            Assert.That(mod.OriginalId, Is.EqualTo("Oxidation"));

            var assay = Assay() with
            {
                FixedModifications = Array.Empty<Modification>(),
                VariableModifications = new[] { mod }
            };
            string cell = SdrfBuilder.Build(new[] { new SdrfRowInput(Sample(), assay) })
                .Results[0]["comment[modification parameters]"];

            Assert.That(cell, Is.EqualTo("NT=Oxidation;AC=UNIMOD:35;TA=M;MT=Variable"));
            Assert.That(cell, Does.Not.Contain(" on "), "the motif belongs to TA=, not to NT=");
        }

        /// <summary>
        /// NT= is the name Unimod gives the accession, not the search engine's own id for it. MetaMorpheus calls
        /// UNIMOD:737 "TMT10" and UNIMOD:21 "Phosphorylation"; the 28 curated SDRFs carrying UNIMOD:737 name it
        /// TMT6plex in 31,179 cells, never TMT10 (PXReprise's PXD034564 search, MetaMorpheus 1.1.13, wrote TMT10).
        /// An accession the embedded Unimod does not hold keeps the modification's own name.
        /// </summary>
        [Test]
        [TestCase("TMT10", "K", "737", "NT=TMT6plex;AC=UNIMOD:737;TA=K;MT=Fixed")]
        [TestCase("Phosphorylation", "S", "21", "NT=Phospho;AC=UNIMOD:21;TA=S;MT=Fixed")]
        [TestCase("Carbamidomethyl", "C", "4", "NT=Carbamidomethyl;AC=UNIMOD:4;TA=C;MT=Fixed")]
        [TestCase("Custom", "K", "99999999", "NT=Custom;AC=UNIMOD:99999999;TA=K;MT=Fixed")]
        public void AModificationIsNamedAsUnimodNamesItsAccession(string id, string motif, string unimod, string expected)
        {
            Assert.That(FixedModificationCell(Mod(id, motif, unimod)), Is.EqualTo(expected));
        }

        /// <summary>
        /// A terminal modification says which terminus in PP=, and names a residue in TA= only when it has one.
        /// mzLib's "N-terminal." is the intact protein N-terminus and "Peptide N-terminal." any peptide's
        /// (ModificationLocalization.ModFits). The curated corpus writes TMT's N-terminal label as
        /// "NT=TMT6plex;AC=UNIMOD:737;PP=Any N-term;MT=Fixed" and never writes TA=X; MetaMorpheus 1.1.13 wrote
        /// "NT=TMT10;AC=UNIMOD:737;TA=X;MT=Fixed", which says neither where the label sits nor anything true in TA=.
        /// </summary>
        [Test]
        [TestCase("TMT10", "X", "737", "Peptide N-terminal.", "NT=TMT6plex;AC=UNIMOD:737;PP=Any N-term;MT=Fixed")]
        [TestCase("Acetylation", "X", "1", "N-terminal.", "NT=Acetyl;AC=UNIMOD:1;PP=Protein N-term;MT=Fixed")]
        [TestCase("Amidation", "X", "2", "Peptide C-terminal.", "NT=Amidated;AC=UNIMOD:2;PP=Any C-term;MT=Fixed")]
        [TestCase("Amidation", "X", "2", "C-terminal.", "NT=Amidated;AC=UNIMOD:2;PP=Protein C-term;MT=Fixed")]
        [TestCase("Gln->pyro-Glu", "Q", "28", "Peptide N-terminal.", "NT=Gln->pyro-Glu;AC=UNIMOD:28;TA=Q;PP=Any N-term;MT=Fixed")]
        public void ATerminalModificationSaysWhichTerminusAndNamesNoResidueItDoesNotHave(string id, string motif,
            string unimod, string location, string expected)
        {
            Assert.That(FixedModificationCell(Mod(id, motif, unimod, location)), Is.EqualTo(expected));
        }

        [Test]
        public void DissociationResolvesFromThePinnedVocabulary()
        {
            var row = SdrfBuilder.Build(new[] { new SdrfRowInput(Sample(), Assay()) }).Results[0];
            Assert.That(row["comment[dissociation method]"], Does.Contain("AC=MS:1000422"));
        }

        [Test]
        public void TolerancesAreWrittenAsValueAndUnit()
        {
            var row = SdrfBuilder.Build(new[] { new SdrfRowInput(Sample(), Assay()) }).Results[0];
            Assert.That(row["comment[precursor mass tolerance]"], Is.EqualTo("5 ppm"));
            Assert.That(row["comment[fragment mass tolerance]"], Is.EqualTo("20 ppm"));

            var absolute = Assay() with { ProductMassTolerance = new AbsoluteTolerance(0.02) };
            var daltons = SdrfBuilder.Build(new[] { new SdrfRowInput(Sample(), absolute) }).Results[0];
            Assert.That(daltons["comment[fragment mass tolerance]"], Is.EqualTo("0.02 Da"));
        }

        /// <summary>
        /// A tolerance is a number in a file format, not a number shown to a person. Under the
        /// machine's own culture this wrote "0,02 Da" on a de-DE box, which no SDRF consumer parses
        /// — and the rest of the suite could not see it, because the machine it runs on is en-US.
        /// </summary>
        [Test]
        [SetCulture("de-DE")]
        public void TolerancesAreWrittenInInvariantCultureWhateverTheMachineIsSetTo()
        {
            Assert.That(0.02d.ToString(), Is.EqualTo("0,02"),
                "guard on the fixture itself: this test proves nothing unless the culture took");

            var assay = Assay() with
            {
                PrecursorMassTolerance = new PpmTolerance(5.5),
                ProductMassTolerance = new AbsoluteTolerance(0.02)
            };
            var row = SdrfBuilder.Build(new[] { new SdrfRowInput(Sample(), assay) }).Results[0];

            Assert.That(row["comment[precursor mass tolerance]"], Is.EqualTo("5.5 ppm"));
            Assert.That(row["comment[fragment mass tolerance]"], Is.EqualTo("0.02 Da"));
        }

        /// <summary>
        /// The specification asks for vMAJOR.MINOR.PATCH. Stripping only a lowercase prefix turned a
        /// caller's "V1.1.0" into "vV1.1.0", and nothing downstream validates this column, so the
        /// malformed value went out silently.
        /// </summary>
        [Test]
        public void TheSdrfVersionPrefixIsWrittenOnceWhateverCasingTheCallerSupplied()
        {
            string Version(string supplied) => SdrfBuilder
                .Build(new[] { new SdrfRowInput(Sample(), Assay()) },
                       new SdrfBuilderOptions { SdrfVersion = supplied, SdrfTemplate = "" })
                .Results[0]["comment[sdrf version]"];

            Assert.That(Version("1.1.0"), Is.EqualTo("v1.1.0"));
            Assert.That(Version("v1.1.0"), Is.EqualTo("v1.1.0"));
            Assert.That(Version("V1.1.0"), Is.EqualTo("v1.1.0"));
        }

        // ---------------- what it refuses to do ----------------

        /// <summary>
        /// The decision this whole feature turns on. A builder that pads a missing sample fact with
        /// a reserved word produces a document that passes every validator, generates no drift
        /// findings, and cannot answer a question.
        /// </summary>
        [Test]
        public void AMissingSampleFactFailsRatherThanBecomingNotAvailable()
        {
            var sample = Sample() with { Organism = null };

            var thrown = Assert.Throws<MzLibException>(
                () => SdrfBuilder.Build(new[] { new SdrfRowInput(sample, Assay()) }));

            Assert.That(thrown.Message, Does.Contain("characteristics[organism]"));
            Assert.That(thrown.Message, Does.Contain("cannot be mined"));
        }

        [Test]
        public void OptingOutExplicitlyIsAllowedAndCoverageThenFlagsIt()
        {
            var sample = Sample() with { Organism = null };
            var options = new SdrfBuilderOptions { RequireSampleMetadata = false };

            var document = SdrfBuilder.Build(new[] { new SdrfRowInput(sample, Assay()) }, options);

            Assert.That(document.Results[0]["characteristics[organism]"], Is.EqualTo("not available"));
            Assert.That(SdrfValidator.Validate(document).IsValid, Is.True, "still passes validation");

            var collection = new SdrfCollection(new[] { document }, new[] { "opted-out" });
            Assert.That(SdrfCoverage.Uninformative(collection).Select(c => c.Column),
                Does.Contain("characteristics[organism]"),
                "which is exactly why the coverage metric exists");
        }

        [Test]
        public void AnUnmappableDissociationTypeIsOmittedNotApproximated()
        {
            // aEPD has no PSI-MS term. Writing a near neighbour would silently join this run to the
            // wrong population.
            var assay = Assay() with { DissociationType = DissociationType.aEPD };

            Assert.That(() => SdrfBuilder.Build(new[] { new SdrfRowInput(Sample(), assay) }),
                Throws.TypeOf<MzLibException>());

            var lenient = SdrfBuilder.Build(new[] { new SdrfRowInput(Sample(), assay) },
                new SdrfBuilderOptions { RequireSampleMetadata = false });
            Assert.That(lenient.Results[0]["comment[dissociation method]"], Is.EqualTo("not available"));
        }

        [Test]
        public void ZeroBasedReplicatesAreRejected()
        {
            // mzLib's SpectraFileInfo stores these 0-based; SDRF is 1-based. Forwarding directly
            // would write a 0 that every consumer reads as an error.
            var assay = Assay() with { Fraction = 0 };
            var thrown = Assert.Throws<MzLibException>(
                () => SdrfBuilder.Build(new[] { new SdrfRowInput(Sample(), assay) }));
            Assert.That(thrown.Message, Does.Contain("1-based"));
        }

        [Test]
        public void AnUnknownReplicateIsLeftOutAndAnUnknownFractionIsNotAvailable()
        {
            // MetaMorpheus #2816 review: with no experimental design, writing 1 states that every run is its own
            // unfractionated sample -- a filled cell that no coverage report can flag. Specification v2.0.0 leaves an
            // unknown replicate column out and does not allow `not available` in it; the fraction is still required.
            var sample = Sample() with { BiologicalReplicate = null };
            var assay = Assay() with { TechnicalReplicate = null, Fraction = null };
            var options = new SdrfBuilderOptions { RequireSampleMetadata = false };

            var document = SdrfBuilder.Build(new[] { new SdrfRowInput(sample, assay) }, options);

            Assert.That(document.Header, Has.None.Contains("replicate]"));
            Assert.That(document.Results[0]["comment[fraction identifier]"], Is.EqualTo("not available"));
            Assert.That(document.Results[0].Cells, Has.Count.EqualTo(document.Header.Count));
            var thrown = Assert.Throws<MzLibException>(() => SdrfBuilder.Build(new[] { new SdrfRowInput(Sample(), assay) }));
            Assert.That(thrown!.Message, Does.Contain("comment[fraction identifier]"), "refused like any missing fact when metadata is required");
            Assert.That(SdrfBuilder.Build(new[] { new SdrfRowInput(Sample(), Assay()) }).Results[0]["comment[fraction identifier]"],
                Is.EqualTo("1"), "the default is still 1");
        }

        /// <summary>
        /// Specification v2.0.0: "A replicate column that is present needs a value in every row." So one unknown row leaves
        /// the column out for all of them, a pool included, and the two columns are decided apart.
        /// </summary>
        [Test]
        public void OneUnknownReplicateLeavesOutTheWholeColumn([Values] bool biological, [Values] bool pooled)
        {
            var known = new SdrfRowInput(Sample("S1") with { BiologicalReplicate = pooled ? null : 2, Pooled = pooled }, Assay("a.raw") with { TechnicalReplicate = 3 });
            var unknown = biological
                ? new SdrfRowInput(Sample("S2") with { BiologicalReplicate = null }, Assay("b.raw"))
                : new SdrfRowInput(Sample("S2"), Assay("b.raw") with { TechnicalReplicate = null });
            var lenient = new SdrfBuilderOptions { RequireSampleMetadata = false };

            var document = SdrfBuilder.Build(new[] { known, unknown }, lenient);

            string left = biological ? "characteristics[biological replicate]" : "comment[technical replicate]";
            string kept = biological ? "comment[technical replicate]" : "characteristics[biological replicate]";
            Assert.That(document.Header, Has.None.EqualTo(left).And.Some.EqualTo(kept));
            Assert.That(document.Results[0][kept], Is.EqualTo(biological ? "3" : pooled ? "pooled" : "2"));
            Assert.That(document.Results.Select(r => r["comment[data file]"]), Is.EqualTo(new[] { "a.raw", "b.raw" }), "the later cells still line up");

            var refused = Assert.Throws<MzLibException>(() => SdrfBuilder.Build(new[] { known, unknown }));
            Assert.That(refused!.Message, Does.Contain(left), "a caller that requires its metadata is told, not given a thinner file");
        }

        /// <summary>A 0-based number is a caller error whether or not another row makes the column go.</summary>
        [Test]
        public void AZeroBasedReplicateIsRefusedEvenWhereItsColumnIsLeftOut([Values] bool biological)
        {
            var unknown = new SdrfRowInput(Sample("S1") with { BiologicalReplicate = null }, Assay("a.raw") with { TechnicalReplicate = null });
            var zero = biological
                ? new SdrfRowInput(Sample("S2") with { BiologicalReplicate = 0 }, Assay("b.raw"))
                : new SdrfRowInput(Sample("S2"), Assay("b.raw") with { TechnicalReplicate = 0 });

            var thrown = Assert.Throws<MzLibException>(() =>
                SdrfBuilder.Build(new[] { unknown, zero }, new SdrfBuilderOptions { RequireSampleMetadata = false }));
            Assert.That(thrown!.Message, Does.Contain("1-based"));
        }

        /// <summary>
        /// The base template's own pattern, and VERSIONING.adoc: a core template has the specification's major version,
        /// every other template has its own.
        /// </summary>
        [TestCase("2.0.0", "ms-proteomics v2.0.0")]
        [TestCase("v2.1.0", "NT=ms-proteomics;VV=v2.0.0")]
        [TestCase("2.0.0", "NT=human;VV=v1.1.0")]
        [TestCase("1.1.0", "NT=ms-proteomics;VV=v1.1.0")]
        [TestCase("", "NT=ms-proteomics;VV=v1.1.0")]
        public void ATemplateThatAgreesWithTheVersionIsWrittenAsGiven(string version, string template)
        {
            var document = SdrfBuilder.Build(new[] { new SdrfRowInput(Sample(), Assay()) },
                new SdrfBuilderOptions { SdrfVersion = version, SdrfTemplate = template });
            Assert.That(document.Results[0]["comment[sdrf template]"], Is.EqualTo(template));
        }

        [TestCase("3.0.0", "NT=ms-proteomics;VV=v2.0.0", "major")]
        [TestCase("1.1.0", "ms-proteomics v2.0.0", "major")]
        [TestCase("2.0.0", "NT=ms-proteomics", "NT=name;VV=vX.Y.Z")]
        [TestCase("2.0.0", "NT=ms-proteomics;VV=2.0.0", "NT=name;VV=vX.Y.Z")]
        [TestCase("2.0.0", "ms-proteomics v2.0.0\n", "NT=name;VV=vX.Y.Z")]
        public void ATemplateThatIsMalformedOrDisagreesWithTheVersionIsRefused(string version, string template, string says)
        {
            var thrown = Assert.Throws<ArgumentException>(() => SdrfBuilder.Build(new[] { new SdrfRowInput(Sample(), Assay()) },
                new SdrfBuilderOptions { SdrfVersion = version, SdrfTemplate = template }));
            Assert.That(thrown!.Message, Does.Contain(says));
        }

        [Test]
        public void APooledSampleIsWrittenPooledAndIsNotAMissingFact()
        {
            // The spec: "For pooled samples, use `pooled` for biological replicate" (v1.1.0 README.adoc:333).
            // QuantProject reads it as a reference role (their 041), so it is a statement, never refused as missing.
            var row = SdrfBuilder.Build(new[] { new SdrfRowInput(Sample() with { Pooled = true }, Assay()) }).Results[0];
            Assert.That(row["characteristics[biological replicate]"], Is.EqualTo("pooled"));

            var unnumbered = Sample() with { Pooled = true, BiologicalReplicate = null };
            Assert.That(SdrfBuilder.Build(new[] { new SdrfRowInput(unnumbered, Assay()) }).Results[0]["characteristics[biological replicate]"],
                Is.EqualTo("pooled"), "a pool has no replicate number, so a null one is not missing under RequireSampleMetadata");
        }

        [Test]
        public void APooledSampleWithAReplicateNumberIsRefused()
        {
            var sample = Sample() with { Pooled = true, BiologicalReplicate = 3 };

            var thrown = Assert.Throws<MzLibException>(() => SdrfBuilder.Build(new[] { new SdrfRowInput(sample, Assay()) }));

            Assert.That(thrown!.Message, Does.Contain("pooled").And.Contain("3"));
        }

        [Test]
        public void AThermoNameOnlyInstrumentIsResolvedAgainstPsiMs()
        {
            // A RAW file yields a name with an empty accession. Resolving it here is correct;
            // putting an ontology in the raw reader would not be.
            var assay = Assay() with { Instrument = new CvParam("MS", "", "Orbitrap Fusion Lumos", "") };
            var row = SdrfBuilder.Build(new[] { new SdrfRowInput(Sample(), assay) }).Results[0];

            Assert.That(row["comment[instrument]"], Is.EqualTo("NT=Orbitrap Fusion Lumos;AC=MS:1002732"));
        }

        [Test]
        public void AQExactiveRawFileNameIsResolvedWithoutItsAnalyzerSuffix()
        {
            // A Q Exactive HF's RAW file names the model "Q Exactive HF Orbitrap"; PSI-MS names it "Q Exactive HF".
            var assay = Assay() with { Instrument = new CvParam("MS", "", "Q Exactive HF Orbitrap", "") };
            var row = SdrfBuilder.Build(new[] { new SdrfRowInput(Sample(), assay) }).Results[0];

            Assert.That(row["comment[instrument]"], Is.EqualTo("NT=Q Exactive HF;AC=MS:1002523"));
        }

        [Test]
        public void ADeviceFamilyNameIsNeverResolvedToATermThatIsNoInstrument()
        {
            // A RAW file that records no model falls back to its device family, typically "MS"
            // (ThermoRawFileReader.BuildInstrumentModel). A bare name lookup resolved that to UO:0000028
            // "millisecond" (exact synonym "ms", matched ignoring case) and wrote it as the instrument.
            var assay = Assay() with { Instrument = new CvParam("MS", "", "MS", "") };
            var row = SdrfBuilder.Build(new[] { new SdrfRowInput(Sample(), assay) }).Results[0];

            Assert.That(row["comment[instrument]"], Is.EqualTo("NT=MS"), "named, but no term claimed");
        }

        [Test]
        public void AnUnresolvableInstrumentNameIsWrittenWithoutAnAccession()
        {
            var assay = Assay() with { Instrument = new CvParam("MS", "", "Some Prototype Instrument", "") };
            var row = SdrfBuilder.Build(new[] { new SdrfRowInput(Sample(), assay) }).Results[0];

            Assert.That(row["comment[instrument]"], Is.EqualTo("NT=Some Prototype Instrument"));
            Assert.That(row["comment[instrument]"], Does.Not.Contain("AC="),
                "the spec permits a name alone; inventing an accession would be worse");
        }

        // ---------------- document shape ----------------

        [Test]
        public void RowsPadToTheWidestModificationCount()
        {
            var many = Assay("a.raw") with
            {
                VariableModifications = new[] { Mod("Oxidation on M", "M", "35"), Mod("Acetyl on K", "K", "1") }
            };
            var few = Assay("b.raw") with { VariableModifications = Array.Empty<Modification>() };

            var document = SdrfBuilder.Build(new[]
            {
                new SdrfRowInput(Sample("Sample 1"), many),
                new SdrfRowInput(Sample("Sample 2"), few)
            });

            Assert.That(document.Header.IndexesOf("comment[modification parameters]").Count, Is.EqualTo(3));
            Assert.That(document.Results[1].All("comment[modification parameters]").Skip(1),
                Is.All.EqualTo("not applicable"));
            Assert.That(document.Results.Select(r => r.Cells.Count).Distinct().Count(), Is.EqualTo(1),
                "a ragged document is what the reader had to be taught to tolerate; do not author one");
        }

        [Test]
        public void ColumnsAreInSpecificationBlockOrder()
        {
            var document = SdrfBuilder.Build(new[] { new SdrfRowInput(Sample(), Assay()) },
                new SdrfBuilderOptions
                {
                    ProteomeXchangeAccession = "PXD000070",
                    Software = new CvParam("MS", "MS:1002826", "MetaMorpheus", ""),
                    SoftwareVersion = "1.0.0"
                });
            var names = document.Header.ToList();

            Assert.That(names.IndexOf("source name"), Is.EqualTo(0));
            Assert.That(names.IndexOf("characteristics[organism]"),
                Is.LessThan(names.IndexOf("assay name")));
            Assert.That(names.IndexOf("assay name"), Is.LessThan(names.IndexOf("comment[instrument]")));
            Assert.That(SdrfValidator.Validate(document).Warnings.Any(w => w.Rule == "ColumnOrdering"),
                Is.False);
        }

        [Test]
        public void ProvenanceTiesOurAssayParametersToTheirSamples()
        {
            var document = SdrfBuilder.Build(new[] { new SdrfRowInput(Sample(), Assay()) },
                new SdrfBuilderOptions
                {
                    ProteomeXchangeAccession = "PXD000070",
                    Software = new CvParam("MS", "MS:1002826", "MetaMorpheus", ""),
                    SoftwareVersion = "1.0.7"
                });
            var row = document.Results[0];

            Assert.That(row["comment[proteomexchange accession number]"], Is.EqualTo("PXD000070"));
            Assert.That(row["comment[software]"], Does.Contain("AC=MS:1002826").And.Contain("VV=1.0.7"));
            Assert.That(row["comment[sdrf version]"], Is.EqualTo("v2.0.0"));
        }

        /// <summary>
        /// Specification v2.0.0's validator warns about a file that declares no version or no template, and about a
        /// backbone template older than v2.0.0.
        /// </summary>
        [Test]
        public void EveryDocumentDeclaresItsSpecificationVersionAndTemplateOnEveryRow()
        {
            var rows = new[] { new SdrfRowInput(Sample("Sample 1"), Assay("a.raw")), new SdrfRowInput(Sample("Sample 2"), Assay("b.raw")) };
            var document = SdrfBuilder.Build(rows);

            Assert.That(document.Results.Select(r => r["comment[sdrf version]"]), Is.All.EqualTo("v2.0.0"));
            Assert.That(document.Results.Select(r => r["comment[sdrf template]"]), Is.All.EqualTo("NT=ms-proteomics;VV=v2.0.0"));

            var bare = SdrfBuilder.Build(rows, new SdrfBuilderOptions { SdrfVersion = "", SdrfTemplate = "" });
            Assert.That(bare.Header, Has.None.StartsWith("comment[sdrf "));
            Assert.That(bare.Results.Select(r => r.Cells.Count), Is.All.EqualTo(bare.Header.Count));
        }

        [Test]
        public void TheBuiltDocumentRoundTrips()
        {
            var document = SdrfBuilder.Build(new[]
            {
                new SdrfRowInput(Sample("Sample 1"), Assay("a.raw")),
                new SdrfRowInput(Sample("Sample 2"), Assay("b.raw"))
            });

            string path = System.IO.Path.Combine(
                TestContext.CurrentContext.TestDirectory, $"built_{Guid.NewGuid():N}.sdrf.tsv");
            try
            {
                document.WriteResults(path);
                var reloaded = new SdrfDocument(path);

                Assert.That(reloaded.Header.ToList(), Is.EqualTo(document.Header.ToList()));
                Assert.That(reloaded.Results.Count, Is.EqualTo(2));
                Assert.That(reloaded.Results[0].Cells, Is.EqualTo(document.Results[0].Cells));
                Assert.That(SdrfValidator.Validate(reloaded).IsValid, Is.True);
            }
            finally
            {
                if (System.IO.File.Exists(path)) System.IO.File.Delete(path);
            }
        }

        /// <summary>
        /// A caller that supplies no characteristics at all still gets every required column.
        ///
        /// This is the one gap the rest of this fixture could not see, because Sample() has always
        /// populated organism part — so every other test here proved the builder writes a column it
        /// was handed, never that it writes one it was not. MetaMorpheus, which populates nothing,
        /// produced documents with the column ABSENT for as long as that was true.
        ///
        /// Absent is strictly worse than empty. SdrfCoverage reports the fill rate of columns that
        /// exist, so it cannot report a column that is not there; the document reads as complete
        /// precisely where it says least.
        /// </summary>
        [Test]
        public void RequiredCharacteristicsAreEmittedEvenWhenTheCallerSuppliesNone()
        {
            var sample = Sample() with { Characteristics = new Dictionary<string, CvParam>() };
            var options = new SdrfBuilderOptions { RequireSampleMetadata = false };

            var document = SdrfBuilder.Build(new[] { new SdrfRowInput(sample, Assay()) }, options);

            Assert.That(document.Header.Contains("characteristics[organism part]"), Is.True,
                "SDRF requires this column of every document; a caller that supplies no value must " +
                "still get the column, or nothing downstream can see that it says nothing.");
            Assert.That(document.Results[0]["characteristics[organism part]"], Is.EqualTo("not available"),
                "The specification permits the reserved word here, and a fifth of the curated corpus " +
                "uses one. Empty and honest beats absent.");
            Assert.That(SdrfValidator.Validate(document).IsValid, Is.True);
        }

        /// <summary>
        /// The strict path is unchanged: asking for sample metadata and not supplying it still
        /// throws rather than quietly writing a reserved word.
        /// </summary>
        [Test]
        public void RequiringSampleMetadataStillRefusesAnUnsuppliedRequiredCharacteristic()
        {
            var sample = Sample() with { Characteristics = new Dictionary<string, CvParam>() };

            Assert.That(() => SdrfBuilder.Build(new[] { new SdrfRowInput(sample, Assay()) }),
                Throws.TypeOf<MzLibException>());
        }

        [Test]
        public void EmptyInputIsRejected()
        {
            Assert.That(() => SdrfBuilder.Build(Array.Empty<SdrfRowInput>()),
                Throws.TypeOf<ArgumentException>());
            Assert.That(() => SdrfBuilder.Build(null), Throws.TypeOf<ArgumentNullException>());
        }

        /// <summary>
        /// RequireSampleMetadata = false exists so that a finished search is never thrown away, so
        /// nothing under it may throw. SdrfCell.ToCell rightly refuses a term with neither a name nor
        /// an accession, and three cell writers could hand it one: an instrument, a digestion agent
        /// and a modification that each name nothing.
        /// </summary>
        [Test]
        public void ALenientBuildDoesNotThrowOnATermThatNamesNothing()
        {
            var assay = Assay() with
            {
                Instrument = new CvParam("MS", "", "", ""),
                CleavageAgent = new Protease("", CleavageSpecificity.Full, "", "", new List<DigestionMotif>()),
                FixedModifications = Array.Empty<Modification>(),
                VariableModifications = new[] { new Modification() }
            };
            var options = new SdrfBuilderOptions { RequireSampleMetadata = false };

            SdrfDocument document = null;
            Assert.That(() => document = SdrfBuilder.Build(new[] { new SdrfRowInput(Sample(), assay) }, options),
                Throws.Nothing);

            Assert.That(document.Results[0]["comment[instrument]"], Is.EqualTo("not available"));
            Assert.That(document.Results[0]["comment[cleavage agent details]"], Is.EqualTo("not available"));
            Assert.That(document.Results[0]["comment[modification parameters]"], Is.EqualTo("not available"));
        }

        /// <summary>
        /// And the strict path still refuses it — but as the MzLibException this class contracts for,
        /// not as an ArgumentException escaping a formatting helper.
        /// </summary>
        [Test]
        public void TheStrictPathRefusesATermThatNamesNothingWithTheUsualException()
        {
            var assay = Assay() with { Instrument = new CvParam("MS", "", "", "") };

            Assert.That(() => SdrfBuilder.Build(new[] { new SdrfRowInput(Sample(), assay) }),
                Throws.TypeOf<MzLibException>());
        }

        /// <summary>
        /// Build null-checks its argument, so the members it then dereferences are checked too.
        /// Without this, a null Assay or Characteristics surfaced as a NullReferenceException thrown
        /// from inside a LINQ lambda, naming neither the row nor what was missing.
        /// </summary>
        [Test]
        public void ARowWithANullPartIsRejectedAsAnArgumentException()
        {
            var sample = Sample();
            var assay = Assay();

            Assert.That(() => SdrfBuilder.Build(new SdrfRowInput[] { null }),
                Throws.TypeOf<ArgumentException>());
            Assert.That(() => SdrfBuilder.Build(new[] { new SdrfRowInput(null, assay) }),
                Throws.TypeOf<ArgumentException>());
            Assert.That(() => SdrfBuilder.Build(new[] { new SdrfRowInput(sample, null) }),
                Throws.TypeOf<ArgumentException>());
            Assert.That(() => SdrfBuilder.Build(new[] { new SdrfRowInput(sample with { Characteristics = null }, assay) }),
                Throws.TypeOf<ArgumentException>());
            Assert.That(() => SdrfBuilder.Build(new[] { new SdrfRowInput(sample, assay with { FixedModifications = null }) }),
                Throws.TypeOf<ArgumentException>());
            Assert.That(() => SdrfBuilder.Build(new[] { new SdrfRowInput(sample, assay with { VariableModifications = null }) }),
                Throws.TypeOf<ArgumentException>());
            Assert.That(() => SdrfBuilder.Build(new[] { new SdrfRowInput(sample with { RawCharacteristics = null }, assay) }),
                Throws.TypeOf<ArgumentException>());
            Assert.That(() => SdrfBuilder.Build(new[] { new SdrfRowInput(sample with { FactorValues = null }, assay) }),
                Throws.TypeOf<ArgumentException>());
        }

        #region Carrying somebody else's sample facts through (REQ-2)

        /// <summary>
        /// Free-text characteristics reach the document, and their keys join the SAME header union as
        /// the term-valued ones. If they did not, a row would carry a cell the header never declared
        /// and the table would go ragged -- the defect class this builder has been fixed for twice.
        /// </summary>
        [Test]
        public void FreeTextCharacteristicsAreWrittenAndJoinTheHeaderUnion()
        {
            var sample = Sample() with
            {
                RawCharacteristics = new Dictionary<string, string>
                {
                    ["characteristics[age]"] = "58Y",
                    ["characteristics[sex]"] = "female"
                }
            };

            var document = SdrfBuilder.Build(new[] { new SdrfRowInput(sample, Assay()) });

            Assert.That(document.Header.Contains("characteristics[age]"), Is.True);
            Assert.That(document.Header.Contains("characteristics[sex]"), Is.True);
            Assert.That(document.Results.Single()["characteristics[age]"], Is.EqualTo("58Y"));
            Assert.That(document.Results.Single()["characteristics[sex]"], Is.EqualTo("female"));
            Assert.That(document.Results.Single().Cells.Count, Is.EqualTo(document.Header.Count),
                "Every row is exactly as wide as the header.");
            Assert.That(SdrfValidator.Validate(document).Errors, Is.Empty);
        }

        /// <summary>
        /// A column only SOME rows carry still appears once, and the rows without it say so with a
        /// reserved word rather than going short. Under <see cref="SdrfBuilderOptions.RequireSampleMetadata"/>
        /// too, deliberately: that option (D17) governs the columns the SPECIFICATION requires, and
        /// this column exists only because another row supplied it. One undescribed sample must not
        /// fail the whole document.
        /// </summary>
        [Test]
        public void AColumnOnlyOneRowCarriesIsStillOneColumn()
        {
            var described = Sample("Sample 1") with
            {
                RawCharacteristics = new Dictionary<string, string> { ["characteristics[age]"] = "58Y" }
            };

            var document = SdrfBuilder.Build(new[]
            {
                new SdrfRowInput(described, Assay("a.raw")),
                new SdrfRowInput(Sample("Sample 2"), Assay("b.raw"))
            }, new SdrfBuilderOptions { RequireSampleMetadata = true });

            Assert.That(document.Header.Count(c => c == "characteristics[age]"), Is.EqualTo(1));
            Assert.That(document.Results[0]["characteristics[age]"], Is.EqualTo("58Y"));
            Assert.That(document.Results[1]["characteristics[age]"], Is.EqualTo(SdrfReserved.NotAvailable));
            Assert.That(document.Results.All(r => r.Cells.Count == document.Header.Count), Is.True);
        }

        /// <summary>
        /// Reserved words carried in from another document survive. An SDRF built from a config
        /// design may say "not available" for a fact PRIDE does not hold (D27), and that word is the
        /// file's one honest statement about the cell.
        /// </summary>
        [Test]
        public void ACarriedReservedWordIsWrittenAsItArrived()
        {
            var sample = Sample() with
            {
                RawCharacteristics = new Dictionary<string, string>
                    { ["characteristics[age]"] = SdrfReserved.NotAvailable }
            };

            var document = SdrfBuilder.Build(new[] { new SdrfRowInput(sample, Assay()) });

            Assert.That(document.Results.Single()["characteristics[age]"],
                Is.EqualTo(SdrfReserved.NotAvailable));
        }

        /// <summary>
        /// One column space, two dictionaries: a key in both is refused rather than resolved.
        /// Preferring either silently is how one column comes to mean a term on some rows and free
        /// text on others, and no reading of the caller's intent is obviously right.
        /// </summary>
        [Test]
        public void AKeyInBothCharacteristicDictionariesIsRefused()
        {
            var sample = Sample() with
            {
                RawCharacteristics = new Dictionary<string, string>
                    { ["characteristics[organism part]"] = "liver" }
            };

            Assert.That(() => SdrfBuilder.Build(new[] { new SdrfRowInput(sample, Assay()) }),
                Throws.TypeOf<ArgumentException>()
                    .With.Message.Contains("characteristics[organism part]"),
                "The message has to name the column; the caller has a dictionary, not a row number.");
        }

        /// <summary>
        /// A factorial study varies two things and says so in two columns. Carrying only the first
        /// would discard the second variable silently, and nothing downstream could see it happen.
        /// </summary>
        [Test]
        public void SeveralFactorValuesEachGetTheirOwnColumn()
        {
            var one = Sample("Sample 1") with
            {
                FactorValues = new Dictionary<string, string>
                {
                    ["factor value[disease]"] = "normal",
                    ["factor value[treatment]"] = "vehicle"
                }
            };
            var two = Sample("Sample 2") with
            {
                FactorValues = new Dictionary<string, string>
                {
                    ["factor value[disease]"] = "carcinoma",
                    ["factor value[treatment]"] = "drug"
                }
            };

            var document = SdrfBuilder.Build(new[]
            {
                new SdrfRowInput(one, Assay("a.raw")), new SdrfRowInput(two, Assay("b.raw"))
            });

            Assert.That(document.Header.Contains("factor value[disease]"), Is.True);
            Assert.That(document.Header.Contains("factor value[treatment]"), Is.True);
            Assert.That(document.Results[0]["factor value[treatment]"], Is.EqualTo("vehicle"));
            Assert.That(document.Results[1]["factor value[disease]"], Is.EqualTo("carcinoma"));
            Assert.That(SdrfValidator.Validate(document).Errors, Is.Empty);
        }

        /// <summary>
        /// The single FactorValue/FactorValueColumn pair still works -- it is the one-factor
        /// shorthand, and #2816 writes it -- but stating the row's factors twice is refused.
        /// </summary>
        [Test]
        public void TheSingleFactorShorthandStillWorks_AndCannotBeCombinedWithTheDictionary()
        {
            var shorthand = Sample() with
            {
                FactorValue = "normal",
                FactorValueColumn = "factor value[disease]"
            };

            var document = SdrfBuilder.Build(new[] { new SdrfRowInput(shorthand, Assay()) });
            Assert.That(document.Results.Single()["factor value[disease]"], Is.EqualTo("normal"));

            var both = shorthand with
            {
                FactorValues = new Dictionary<string, string> { ["factor value[disease]"] = "carcinoma" }
            };
            Assert.That(() => SdrfBuilder.Build(new[] { new SdrfRowInput(both, Assay()) }),
                Throws.TypeOf<ArgumentException>(),
                "Two statements of one row's factors that disagree is a caller error, and choosing " +
                "between them here would hide it.");
        }

        /// <summary>
        /// A sample with no value for a factor another row declares is NOT APPLICABLE to it, which is
        /// a different claim from "not available" and the right one: the study did not measure that
        /// variable for this sample.
        /// </summary>
        [Test]
        public void ASampleOutsideAFactorSaysNotApplicable()
        {
            var withFactor = Sample("Sample 1") with
            {
                FactorValues = new Dictionary<string, string> { ["factor value[disease]"] = "normal" }
            };

            var document = SdrfBuilder.Build(new[]
            {
                new SdrfRowInput(withFactor, Assay("a.raw")),
                new SdrfRowInput(Sample("Sample 2"), Assay("b.raw"))
            });

            Assert.That(document.Results[1]["factor value[disease]"], Is.EqualTo(SdrfReserved.NotApplicable));
        }

        /// <summary>
        /// The header is deterministic whatever order the caller's dictionaries enumerate in. Two
        /// rows naming their columns in opposite orders must not produce two different documents.
        /// </summary>
        [Test]
        public void TheHeaderIsTheSameWhateverOrderTheCallerNamesColumnsIn()
        {
            var forwards = Sample("Sample 1") with
            {
                RawCharacteristics = new Dictionary<string, string>
                    { ["characteristics[age]"] = "58Y", ["characteristics[sex]"] = "female" },
                FactorValues = new Dictionary<string, string>
                    { ["factor value[disease]"] = "normal", ["factor value[treatment]"] = "vehicle" }
            };
            var backwards = Sample("Sample 2") with
            {
                RawCharacteristics = new Dictionary<string, string>
                    { ["characteristics[sex]"] = "male", ["characteristics[age]"] = "61Y" },
                FactorValues = new Dictionary<string, string>
                    { ["factor value[treatment]"] = "drug", ["factor value[disease]"] = "carcinoma" }
            };

            var one = SdrfBuilder.Build(new[]
                { new SdrfRowInput(forwards, Assay("a.raw")), new SdrfRowInput(backwards, Assay("b.raw")) });
            var other = SdrfBuilder.Build(new[]
                { new SdrfRowInput(backwards, Assay("b.raw")), new SdrfRowInput(forwards, Assay("a.raw")) });

            Assert.That(one.Header.ToString(), Is.EqualTo(other.Header.ToString()));
        }

        /// <summary>
        /// The round trip REQ-2 actually makes: read somebody else's document, lift a sample block
        /// out of it, and write that block into a document this search produced. What the depositor
        /// said about the sample has to survive the journey unchanged.
        /// </summary>
        [Test]
        public void ASampleBlockLiftedFromOneDocumentCanBeWrittenIntoAnother()
        {
            var incomingHeader = new SdrfHeader(new[]
            {
                "source name", "characteristics[organism]", "characteristics[age]",
                "characteristics[sex]", "characteristics[biological replicate]", "assay name",
                "comment[data file]", "factor value[disease]"
            });
            var incoming = new SdrfDocument(incomingHeader, new[]
            {
                new SdrfRow(incomingHeader, new[]
                    { "Sample 1", "Homo sapiens", "58Y", "female", "2", "run x", "x.raw", "normal" })
            });

            var block = SdrfSampleBlock.BySourceName(incoming, out var problems)["Sample 1"];
            Assert.That(problems, Is.Empty);

            // The builder writes organism and biological replicate from their own properties and
            // refuses them as dictionary keys, so a caller copying a block in skips those two and
            // sets the properties. Organism needs a term, which the block's free text is not; the
            // replicate is a number.
            var builtIn = new[] { "characteristics[organism]", "characteristics[biological replicate]" };
            var sample = Sample("Sample 1") with
            {
                BiologicalReplicate = int.Parse(block["characteristics[biological replicate]"]!),
                RawCharacteristics = block.CharacteristicColumns
                    .Except(builtIn, StringComparer.Ordinal)
                    .ToDictionary(c => c, c => block[c]!, StringComparer.Ordinal),
                FactorValues = block.FactorValueColumns
                    .ToDictionary(c => c, c => block[c], StringComparer.Ordinal)
            };

            var written = SdrfBuilder.Build(new[] { new SdrfRowInput(sample, Assay()) });
            SdrfRow row = written.Results.Single();

            Assert.That(row["characteristics[age]"], Is.EqualTo("58Y"));
            Assert.That(row["characteristics[sex]"], Is.EqualTo("female"));
            Assert.That(row["factor value[disease]"], Is.EqualTo("normal"));
            Assert.That(row["characteristics[biological replicate]"], Is.EqualTo("2"));
            Assert.That(written.Header.Count(c => c == "characteristics[biological replicate]"), Is.EqualTo(1));
            Assert.That(written.Header.Count(c => c == "characteristics[organism]"), Is.EqualTo(1));
            Assert.That(SdrfValidator.Validate(written).Errors, Is.Empty,
                "The document a search writes after carrying somebody else's sample facts is still " +
                "a valid SDRF.");
        }

        /// <summary>
        /// Organism and biological replicate are written from their own properties, unconditionally.
        /// A dictionary key naming either used to add a SECOND column of the same name, and the
        /// validator does not look for duplicate columns, so the document passed. Both are among
        /// the columns a deposited sample block carries, so copying one in whole is how it happens.
        /// </summary>
        [TestCase("characteristics[organism]", "Organism", false)]
        [TestCase("characteristics[organism]", "Organism", true)]
        [TestCase("characteristics[biological replicate]", "BiologicalReplicate", false)]
        [TestCase("characteristics[biological replicate]", "BiologicalReplicate", true)]
        public void AColumnTheBuilderWritesItselfIsRefusedAsACharacteristic(
            string column, string property, bool asTerm)
        {
            var sample = asTerm
                ? Sample() with
                {
                    Characteristics = new Dictionary<string, CvParam>(Sample().Characteristics)
                        { [column] = new CvParam("NCBITaxon", "NCBITaxon:9606", "Homo sapiens", "") }
                }
                : Sample() with { RawCharacteristics = new Dictionary<string, string> { [column] = "2" } };

            Assert.That(() => SdrfBuilder.Build(new[] { new SdrfRowInput(sample, Assay()) }),
                Throws.ArgumentException
                    .With.Message.Contains(column)
                    .And.Message.Contains(property));
        }

        /// <summary>
        /// The term-or-free-text rule holds across the DOCUMENT, not just within a row. The header
        /// union merges both rows' keys into one column, so a term on row 1 and free text on row 2
        /// would give that column two meanings as surely as one row putting it in both dictionaries.
        /// </summary>
        [Test]
        public void ATermOnOneRowAndFreeTextOnAnotherIsRefused()
        {
            var term = Sample("Sample 1");
            var free = Sample("Sample 2") with
            {
                Characteristics = new Dictionary<string, CvParam>(),
                RawCharacteristics = new Dictionary<string, string>
                    { ["characteristics[organism part]"] = "liver" }
            };

            Assert.That(() => SdrfBuilder.Build(new[]
                {
                    new SdrfRowInput(term, Assay("a.raw")),
                    new SdrfRowInput(free, Assay("b.raw"))
                }),
                Throws.TypeOf<ArgumentException>()
                    .With.Message.Contains("characteristics[organism part]"));
        }

        /// <summary>
        /// A blank key would become a column with no name -- or, for a factor, vanish from the header
        /// and take its value with it. All three dictionaries refuse one alike.
        /// </summary>
        [Test]
        public void ABlankColumnNameIsRefusedInEveryDictionary()
        {
            var sample = Sample();

            Assert.That(() => SdrfBuilder.Build(new[] { new SdrfRowInput(sample with
                {
                    Characteristics = new Dictionary<string, CvParam>
                        { [" "] = new CvParam("UBERON", "UBERON:0002107", "liver", "") }
                }, Assay()) }),
                Throws.TypeOf<ArgumentException>());
            Assert.That(() => SdrfBuilder.Build(new[] { new SdrfRowInput(sample with
                {
                    RawCharacteristics = new Dictionary<string, string> { [""] = "58Y" }
                }, Assay()) }),
                Throws.TypeOf<ArgumentException>());
            Assert.That(() => SdrfBuilder.Build(new[] { new SdrfRowInput(sample with
                {
                    FactorValues = new Dictionary<string, string> { [" "] = "normal" }
                }, Assay()) }),
                Throws.TypeOf<ArgumentException>());
        }

        /// <summary>
        /// The scope boundary, pinned: a REPEATED column is kept whole on the read side but carried
        /// as its first value on the write side, because the input holds one value per column. Nine
        /// corpus files repeat characteristics[organism part]. If the builder ever grows a
        /// list-valued input, this test is the one to change.
        /// </summary>
        [Test]
        public void ARepeatedColumnIsCarriedAsItsFirstValueOnly()
        {
            var incomingHeader = new SdrfHeader(new[]
            {
                "source name", "characteristics[organism part]", "characteristics[organism part]",
                "assay name", "comment[data file]"
            });
            var incoming = new SdrfDocument(incomingHeader, new[]
            {
                new SdrfRow(incomingHeader, new[] { "Sample 1", "liver", "left lobe", "run x", "x.raw" })
            });
            var block = SdrfSampleBlock.BySourceName(incoming, out _)["Sample 1"];
            Assert.That(block.All("characteristics[organism part]"), Has.Count.EqualTo(2),
                "The read side keeps both, so a caller CAN see what the write side will drop.");

            var sample = Sample("Sample 1") with
            {
                Characteristics = new Dictionary<string, CvParam>(),
                RawCharacteristics = block.CharacteristicColumns
                    .ToDictionary(c => c, c => block[c]!, StringComparer.Ordinal)
            };
            var written = SdrfBuilder.Build(new[] { new SdrfRowInput(sample, Assay()) });

            Assert.That(written.Header.Count(c => c == "characteristics[organism part]"), Is.EqualTo(1));
            Assert.That(written.Results.Single().All("characteristics[organism part]"),
                Is.EqualTo(new[] { "liver" }));
        }

        #endregion
    }
}
