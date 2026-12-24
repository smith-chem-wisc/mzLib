using System;
using System.Collections.Generic;
using System.Diagnostics.CodeAnalysis;
using System.IO;
using System.Linq;
using System.Text.RegularExpressions;
using MassSpectrometry;
using NUnit.Framework;
using Readers;

namespace Test.FileReadingTests
{
    /// <summary>
    /// Covers <see cref="SdrfLabelFreeDesign"/>, the SDRF → label-free design projection (QuantProject
    /// M7). Its whole contract is "a design MetaMorpheus accepts, or a refusal that says why", because
    /// an invalid ExperimentalDesign.tsv makes MetaMorpheus skip quantification with only a warning.
    /// The two real fixtures are aging's hand-written SDRFs; everything else is built in memory so the
    /// one defect under test is the only thing wrong.
    /// </summary>
    [TestFixture]
    [ExcludeFromCodeCoverage]
    public class TestSdrfLabelFreeDesign
    {
        private const string Genotype = "factor value[genotype]";
        private const string Treatment = "factor value[treatment]";

        private static string Fixture(string name) =>
            Path.Combine(TestContext.CurrentContext.TestDirectory, "FileReadingTests",
                "ExternalFileTypes", "SdrfDesign", name);

        private static SdrfLabelFreeDesignOptions Declared(params string[] columns) =>
            new() { ConditionColumns = columns };

        /// <summary>
        /// A label-free SDRF in memory: one row per (file, condition, biorep, fraction, techrep).
        /// </summary>
        private static SdrfDocument Document(params (string File, string Condition, string Biorep, string Fraction, string Techrep)[] rows)
        {
            var header = new SdrfHeader(new[]
            {
                "source name", "characteristics[biological replicate]", "assay name", "comment[label]",
                "comment[fraction identifier]", "comment[technical replicate]", "comment[data file]",
                "factor value[condition]"
            });
            return new SdrfDocument(header, rows.Select(r => new SdrfRow(header, new[]
            {
                $"{r.Condition} {r.Biorep}", r.Biorep, "run " + r.File, "label free sample",
                r.Fraction, r.Techrep, r.File, r.Condition
            })));
        }

        /// <summary>Loads a fixture and rewrites one column's cells, for a variant of a real file.</summary>
        private static SdrfDocument Rewritten(string fixture, string column, Func<SdrfRow, string> value)
        {
            var original = new SdrfDocument(Fixture(fixture));
            var header = original.Header;
            int index = header.IndexOf(column);
            Assert.That(index, Is.GreaterThanOrEqualTo(0), $"{fixture} has no '{column}'");
            return new SdrfDocument(header, original.Results.Select(row =>
            {
                var cells = row.Cells.ToArray();
                cells[index] = value(row);
                return new SdrfRow(header, cells);
            }).ToList());
        }

        // ---------------------------------------------------------------- PXD067622

        [Test]
        public void Pxd067622WithBothFactorsDeclaredGivesEightConditionsOfThree()
        {
            var design = SdrfLabelFreeDesign.Read(Fixture("PXD067622.sdrf.tsv"), Declared(Genotype, Treatment));

            Assert.That(design.Refusals, Is.Empty, design.Report());
            Assert.That(design.Notes, Is.Empty, "the SDRF already numbers replicates 1..3 per condition");
            Assert.That(design.FileKeyColumn, Is.EqualTo("comment[data file]"));
            Assert.That(design.Files, Has.Count.EqualTo(24));

            var conditions = design.Files.GroupBy(f => f.Condition).ToList();
            Assert.That(conditions, Has.Count.EqualTo(8));
            Assert.That(conditions.Select(c => c.Key),
                Does.Contain("SPRTN-TurboID WT_DMSO (vehicle)"), "the declared columns joined with '_', in declared order");
            foreach (var condition in conditions)
            {
                // The model is 0-based: replicates 1..3 are 0..2.
                Assert.That(condition.Select(f => f.BiologicalReplicate), Is.EquivalentTo(new[] { 0, 1, 2 }), condition.Key);
                Assert.That(condition.Select(f => f.Fraction), Is.All.EqualTo(0));
                Assert.That(condition.Select(f => f.TechnicalReplicate), Is.All.EqualTo(0));
            }
        }

        /// <summary>
        /// QP-S42 (c), ruled 2026-11-11: with no column declared, every factor value column makes the condition, in the
        /// SDRF's order, and a note says so. PXD067622 names genotype then treatment, so it reads exactly as declaring
        /// both does; it used to be refused.
        /// </summary>
        [Test]
        public void Pxd067622WithNoDeclarationCombinesBothFactorColumnsInTheSdrfsOrder()
        {
            var undeclared = SdrfLabelFreeDesign.Read(Fixture("PXD067622.sdrf.tsv"));
            var declared = SdrfLabelFreeDesign.Read(Fixture("PXD067622.sdrf.tsv"), Declared(Genotype, Treatment));

            Assert.That(undeclared.Refusals, Is.Empty, undeclared.Report());
            Assert.That(undeclared.ConditionColumns, Is.EqualTo(new[] { Genotype, Treatment }));
            Assert.That(undeclared.Files.Select(f => (f.FullFilePathWithExtension, f.Condition, f.BiologicalReplicate)),
                Is.EqualTo(declared.Files.Select(f => (f.FullFilePathWithExtension, f.Condition, f.BiologicalReplicate))));
            Assert.That(undeclared.Notes.Single(), Does.Contain("every factor value column")
                .And.Contain($"'{Genotype}' + '{Treatment}'"));
            Assert.That(declared.Notes, Is.Empty, "declared columns need no note");
            Assert.That(undeclared.Report(), Does.Contain($"Condition from: {Genotype} + {Treatment}"));
        }

        [Test]
        public void AnUnknownFactorInACombinedColumnSaysEveryFactorColumnWasUsed()
        {
            var design = SdrfLabelFreeDesign.Read(Fixture("PXD049018.sdrf.tsv"));

            Assert.That(design.Refusals, Has.Count.EqualTo(20), "one per row: every treatment is 'not available'");
            Assert.That(design.Refusals, Has.All.Contain($"'{Treatment}' is 'not available'"));
            Assert.That(design.Refusals, Has.All.Contain("none was declared, so every factor value column makes the condition"));
            Assert.That(design.Refusals, Has.All.Contain("(UnknownFactorIsOwnCondition)"));
        }

        /// <summary>
        /// Study-wide numbering (CA_DMSO4-6, ... CA_FA22-24) is kept exactly as the SDRF gives it, never ranked
        /// back to 1..3, and each condition not numbered 1..N is reported as numbering style, not lost samples,
        /// because every row of the SDRF is searched.
        /// </summary>
        [Test]
        public void StudyWideReplicateNumbersAreKeptAsWrittenAndReported()
        {
            var studyWide = Rewritten("PXD067622.sdrf.tsv", "characteristics[biological replicate]",
                row => Regex.Match(row["comment[data file]"]!, @"(\d+)\.raw$").Groups[1].Value);

            var design = SdrfLabelFreeDesign.Read(studyWide, Declared(Genotype, Treatment));

            Assert.That(design.Refusals, Is.Empty, design.Report());
            Assert.That(design.Files.Select(f => f.BiologicalReplicate + 1), Is.EqualTo(studyWide.Results
                .Select(row => int.Parse(row["characteristics[biological replicate]"]!))), "every number as written");
            Assert.That(design.Notes, Has.Count.EqualTo(7), "every condition but WT_DMSO, which is already 1..3");
            Assert.That(design.Notes, Does.Contain(
                "Condition 'SPRTN-TurboID CA_formaldehyde 1 mM, 1 h': biological replicates 22, 23, 24, kept as the SDRF numbers them. " +
                "Every row of the SDRF is searched, so the gaps are how the SDRF numbers its samples, not lost samples."));
            Assert.That(design.Report(), Does.Contain("22, 23, 24"), "printed, not only stored");
        }

        // ---------------------------------------------------------------- PXD049018

        [Test]
        public void Pxd049018IsRefusedWhenTheUnknownTreatmentIsDeclared()
        {
            var design = SdrfLabelFreeDesign.Read(Fixture("PXD049018.sdrf.tsv"), Declared(Genotype, Treatment));

            Assert.That(design.IsValid, Is.False);
            Assert.That(design.Refusals, Has.Count.EqualTo(20), "one per row, each naming its file");
            Assert.That(design.Refusals[0], Does.Contain("MSB67868ABand_01.raw")
                .And.Contain($"'{Treatment}' is 'not available'"));
        }

        /// <summary>
        /// Leaving the unknown treatment out does NOT make the two pulldowns replicates of each
        /// other: the SDRF gives both biological replicate 1, so each band is claimed by two files.
        /// MetaMorpheus would reject that as a duplicate, so it is refused here.
        /// </summary>
        [Test]
        public void Pxd049018WithOnlyGenotypeDeclaredIsRefusedBecauseBothSamplesAreReplicateOne()
        {
            var design = SdrfLabelFreeDesign.Read(Fixture("PXD049018.sdrf.tsv"), Declared(Genotype));

            Assert.That(design.IsValid, Is.False);
            Assert.That(design.Refusals, Has.Count.EqualTo(10), "one per band");
            Assert.That(design.Refusals[0], Does.Contain("biorep 1 fraction 1 techrep 1 is named by 2 files")
                .And.Contain("MSB67868ABand_01.raw").And.Contain("MSB67869ABand_01.raw"));
            Assert.That(design.Refusals, Has.None.Contain("reads like"),
                "QP-S45: the names differ by the sample's number, not a fraction or an injection, so no hint");
        }

        /// <summary>
        /// QP-S44: stating that files whose treatment nobody knows are a condition of their own does not make the two
        /// pulldowns two conditions. Both are 'not available', so they are one condition, both replicate 1, and still
        /// refused as sharing one replicate: the statement never invents what tells samples apart.
        /// </summary>
        [Test]
        public void Pxd049018StatedOwnConditionIsOneConditionAndStillRefusesItsTwoSamplesAsOneReplicate()
        {
            var design = SdrfLabelFreeDesign.Read(Fixture("PXD049018.sdrf.tsv"), new SdrfLabelFreeDesignOptions
            {
                ConditionColumns = new[] { Genotype, Treatment },
                UnknownFactorIsOwnCondition = true,
            });

            Assert.That(design.Refusals, Has.Count.EqualTo(10), "one per band, as with genotype alone");
            Assert.That(design.Refusals[0], Does.StartWith("Condition 'Flag-TurboID-NES_not available' biorep 1 fraction 1"));
            Assert.That(design.Notes, Has.Some.Contain($"'{Treatment}' is 'not available' for 20 file(s), kept as a level of its own"));
        }

        /// <summary>
        /// With the treatment known, the fixture is two conditions of one sample each, ten fractions
        /// copied verbatim (MAP-34).
        /// </summary>
        [Test]
        public void Pxd049018WithTheTreatmentKnownGivesTwoConditionsOfTenFractions()
        {
            var known = Rewritten("PXD049018.sdrf.tsv", Treatment,
                row => row["source name"]!.EndsWith("68A") ? "cGAMP" : "mock");

            var design = SdrfLabelFreeDesign.Read(known, Declared(Treatment));

            Assert.That(design.Refusals, Is.Empty, design.Report());
            Assert.That(design.Files.GroupBy(f => f.Condition).Select(g => g.Key), Is.EquivalentTo(new[] { "cGAMP", "mock" }));
            var band10 = design.Files.Single(f => f.FullFilePathWithExtension == "MSB67869ABand_10.raw");
            Assert.That(band10.Fraction, Is.EqualTo(9), "fraction 10, 0-based");
            Assert.That(band10.BiologicalReplicate, Is.EqualTo(0));
        }

        // ---------------------------------------------------------------- what MetaMorpheus would reject

        // A gap in fractions or technical replicates is kept and noted, like one in biological replicates, and
        // in the same words. MetaMorpheus quantifies it with a warning (the MetaMorpheus change shipping with this).
        [Test]
        public void AFractionGapIsNotedNotRefusedAndAMissingLastFractionIsNoGap()
        {
            var gap = SdrfLabelFreeDesign.Read(Document(
                ("a1.raw", "A", "1", "1", "1"), ("a3.raw", "A", "1", "3", "1"),
                ("b1.raw", "A", "2", "1", "1"), ("b2.raw", "A", "2", "2", "1"), ("b3.raw", "A", "2", "3", "1")));
            Assert.That(gap.Refusals, Is.Empty, gap.Report());
            Assert.That(gap.Files.Single(f => f.FullFilePathWithExtension == "a3.raw").Fraction, Is.EqualTo(2), "fraction 3, 0-based, as given");
            Assert.That(gap.Notes, Has.One.EqualTo("Condition 'A' biorep 1: fractions 1, 3, kept as the SDRF numbers them. " +
                                                   "Every row of the SDRF is searched, so the gaps are how the SDRF numbers its files, not lost files."));

            var missingLast = SdrfLabelFreeDesign.Read(Document(
                ("a1.raw", "A", "1", "1", "1"), ("a2.raw", "A", "1", "2", "1"),
                ("b1.raw", "A", "2", "1", "1"), ("b2.raw", "A", "2", "2", "1"), ("b3.raw", "A", "2", "3", "1")));
            Assert.That(missingLast.Refusals, Is.Empty, missingLast.Report());
            Assert.That(missingLast.Notes, Has.None.Contain("fractions"), missingLast.Report());
        }

        [Test]
        public void ATechnicalReplicateGapIsNotedNotRefused()
        {
            var design = SdrfLabelFreeDesign.Read(Document(
                ("a1.raw", "A", "1", "1", "1"), ("a3.raw", "A", "1", "1", "3")));

            Assert.That(design.Refusals, Is.Empty, design.Report());
            Assert.That(design.Notes, Has.One.EqualTo("Condition 'A' biorep 1 fraction 1: technical replicates 1, 3, kept as the SDRF numbers them. " +
                                                      "Every row of the SDRF is searched, so the gaps are how the SDRF numbers its files, not lost files."));
        }

        [Test]
        public void AFractionGapAfterDroppedRowsSaysTheFileMayNotBeSearched()
        {
            var design = SdrfLabelFreeDesign.Read(Document(
                    ("a1.raw", "A", "1", "1", "1"), ("a2.raw", "A", "1", "2", "1"), ("a3.raw", "A", "1", "3", "1")),
                new SdrfLabelFreeDesignOptions { SearchedFiles = new[] { "a1.raw", "a3.raw" } });

            Assert.That(design.Refusals, Is.Empty, design.Report());
            Assert.That(design.Notes, Has.One.EqualTo("Condition 'A' biorep 1: fractions 1, 3, kept as the SDRF numbers them. " +
                                                      "Rows were dropped from the SDRF, so a missing number may be a file that is not searched."));
        }

        [TestCase("0")]
        [TestCase("-1")]
        [TestCase("1.5")]
        [TestCase("F1")]
        [TestCase("not available")]
        [TestCase("")]
        public void AFractionThatIsNotAPositiveIntegerIsRefused(string fraction)
        {
            var design = SdrfLabelFreeDesign.Read(Document(("a1.raw", "A", "1", fraction, "1")));

            Assert.That(design.Refusals.Single(), Is.EqualTo(
                $"Line 2 (a1.raw): 'comment[fraction identifier]' is '{fraction}', not an integer of 1 or more."));
        }

        [Test]
        public void EveryReasonIsReportedNotOnlyTheFirst()
        {
            var design = SdrfLabelFreeDesign.Read(Document(
                ("a1.raw", "A", "x", "1", "1"), ("a2.raw", "A", "1", "0", "1"), ("a3.raw", "A", "1", "1", "")));

            Assert.That(design.Refusals, Has.Count.EqualTo(3), design.Report());
        }

        /// <summary>
        /// A document with no column naming a file and no rows is refused for both at once, and builds nothing.
        /// No biological replicate column is not a refusal: the numbers are added (see below).
        /// </summary>
        [Test]
        public void ADocumentMissingWhatEveryDesignNeedsIsRefusedForEachReason()
        {
            var header = new SdrfHeader(new[] { "source name", "comment[label]", "factor value[condition]" });
            var design = SdrfLabelFreeDesign.Read(new SdrfDocument(header, new List<SdrfRow>()));

            Assert.That(design.Refusals, Is.EqualTo(new[]
            {
                "The SDRF has neither 'comment[searched data file]' nor 'comment[data file]', so no row names a file.",
                "The SDRF has no rows."
            }), design.Report());
            Assert.That(design.FileKeyColumn, Is.Null);
            Assert.That(design.Files, Is.Empty);
        }

        [Test]
        public void AFileNamedByTwoRowsIsRefused()
        {
            var design = SdrfLabelFreeDesign.Read(Document(
                ("a1.raw", "A", "1", "1", "1"), ("A1.raw", "B", "1", "1", "1")));

            Assert.That(design.Refusals.Single(), Does.Contain("'a1.raw' is named by 2 rows (lines 2, 3)"));
        }

        // ---------------------------------------------------------------- the condition (MAP-07, QP-S14)

        [Test]
        public void TheOnlyFactorColumnIsUsedWhenNoneIsDeclared()
        {
            var design = SdrfLabelFreeDesign.Read(Document(("a1.raw", "A", "1", "1", "1")));

            Assert.That(design.ConditionColumns, Is.EqualTo(new[] { "factor value[condition]" }));
            Assert.That(design.Files.Single().Condition, Is.EqualTo("A"));
        }

        /// <summary>
        /// SDRF-P1 (sdrf 012): the only factor column is refused when it is unknown in even one row,
        /// and since nothing was declared, the remedy is to declare, not to leave a column out.
        /// </summary>
        [Test]
        public void AnUnknownFactorInTheOnlyFactorColumnIsRefusedAndTheRemedyIsToDeclare()
        {
            var design = SdrfLabelFreeDesign.Read(Document(
                ("a1.raw", "A", "1", "1", "1"), ("a2.raw", "not available", "1", "1", "1")));

            Assert.That(design.Refusals.Single(), Does.StartWith("Line 3 (a2.raw): 'factor value[condition]' is 'not available'.")
                .And.Contain("it is the only factor value column and none was declared")
                .And.Contain("declare the column(s) the condition should be built from")
                .And.Contain("a condition of their own (UnknownFactorIsOwnCondition)"), "QP-S44: the third way on");
        }

        [Test]
        public void AnUnknownFactorInADeclaredColumnNamesLeavingItOutAsTheRemedy()
        {
            var design = SdrfLabelFreeDesign.Read(Document(("a1.raw", "not applicable", "1", "1", "1")),
                Declared("factor value[condition]"));

            Assert.That(design.Refusals.Single(), Does.Contain(
                "fill it in, leave the column out of the declared condition columns to pool these rows, or state that files whose " +
                "factor nobody stated are a condition of their own (UnknownFactorIsOwnCondition)."));
        }

        [Test]
        public void ADeclaredColumnThatIsNotInTheSdrfIsRefusedNamingTheOnesThatAre()
        {
            var design = SdrfLabelFreeDesign.Read(Document(("a1.raw", "A", "1", "1", "1")), Declared("factor value[Condition]"));

            Assert.That(design.Refusals.Single(), Does.Contain("'factor value[Condition]' is not in the SDRF")
                .And.Contain("'factor value[condition]'"), "column names match case-sensitively");
        }

        [Test]
        public void AConditionColumnDeclaredTwiceIsRefused()
        {
            var design = SdrfLabelFreeDesign.Read(Document(("a1.raw", "A", "1", "1", "1")),
                Declared("factor value[condition]", "factor value[condition]"));

            Assert.That(design.Refusals.Single(), Is.EqualTo("The condition column 'factor value[condition]' is declared more than once."));
        }

        [Test]
        public void TwoFactorCombinationsThatJoinToOneConditionAreRefused()
        {
            var header = new SdrfHeader(new[] { "comment[data file]", "characteristics[biological replicate]", "factor value[x]", "factor value[y]" });
            var sdrf = new SdrfDocument(header, new[]
            {
                new SdrfRow(header, new[] { "a.raw", "1", "a_b", "c" }),
                new SdrfRow(header, new[] { "b.raw", "1", "a", "b_c" }),
            });

            var design = SdrfLabelFreeDesign.Read(sdrf, Declared("factor value[x]", "factor value[y]"));

            Assert.That(design.Refusals.Single(), Does.StartWith("Condition 'a_b_c' comes from 2 different sets of factor values"));
        }

        [Test]
        public void OneConditionSpelledTwoWaysIsRefused()
        {
            var design = SdrfLabelFreeDesign.Read(Document(("a1.raw", "DMSO", "1", "1", "1"), ("a2.raw", "dmso", "2", "1", "1")));

            Assert.That(design.Refusals.Single(), Does.Contain("comes from 2 different sets of factor values"));
        }

        // ---------------------------------------------------------------- files (MAP-12) and the search

        /// <summary>
        /// A searched path is known by its file name whichever separator it uses, on any platform: a search run on
        /// Windows records <c>D:\search\a1.raw</c>, and its output is read on Linux too, where <see cref="Path.GetFileName(string)"/>
        /// splits only <c>/</c> and returned the whole path as the name (bridge SDRF-B5). The design keeps the path the
        /// search gave, and the written file names the file alone, as MetaMorpheus matches it. (On Windows both separators
        /// split, so these cases cannot fail there; they guard every platform the suite runs on.)
        /// </summary>
        [TestCase(@"D:\search\a1.raw", @"D:\search\b1.raw")]
        [TestCase("/data/search/a1.raw", "/data/search/b1.raw")]
        public void ASearchedPathIsKnownByItsFileNameWhicheverSeparatorItUses(string a, string b)
        {
            var design = SdrfLabelFreeDesign.Read(Document(("a1.raw", "A", "1", "1", "1"), ("b1.raw", "B", "1", "1", "1")),
                new SdrfLabelFreeDesignOptions { SearchedFiles = new[] { a, b } });

            Assert.That(design.Refusals, Is.Empty, design.Report());
            Assert.That(design.Files.Select(f => f.FullFilePathWithExtension), Is.EqualTo(new[] { a, b }), "the path the search gave");
            string path = Path.Combine(TestContext.CurrentContext.WorkDirectory, $"{Guid.NewGuid():N}_ExperimentalDesign.tsv");
            try
            {
                design.WriteExperimentalDesignTsv(path);
                Assert.That(File.ReadAllLines(path).Skip(1).Select(l => l.Split('\t')[0]), Is.EqualTo(new[] { "a1.raw", "b1.raw" }));
            }
            finally
            {
                File.Delete(path);
            }
        }

        /// <summary>An SDRF cell that carries a folder, written with either separator, names the file at its end.</summary>
        [TestCase(@"D:\deposit\")]
        [TestCase("/deposit/")]
        public void AnSdrfCellWithAFolderNamesTheFileAtItsEnd(string folder)
        {
            var design = SdrfLabelFreeDesign.Read(Document((folder + "a1.raw", "A", "1", "1", "1"), (folder + "b1.raw", "B", "1", "1", "1")),
                new SdrfLabelFreeDesignOptions { SearchedFiles = new[] { "a1.raw", "b1.raw" } });

            Assert.That(design.Refusals, Is.Empty, design.Report());
            Assert.That(design.Files.Select(f => f.FullFilePathWithExtension), Is.EqualTo(new[] { "a1.raw", "b1.raw" }));
        }

        /// <summary>
        /// A run that is a folder (Bruker's <c>.d</c>) written with a trailing separator, in the SDRF or by the search, is
        /// known by the folder's name. <see cref="Path.GetFileName(string)"/> gives an empty name for <c>a1.d/</c> on every
        /// platform, so the row named no file and the searched run had no row.
        /// </summary>
        [Test]
        public void AFolderRunWrittenWithATrailingSeparatorIsKnownByItsName()
        {
            var design = SdrfLabelFreeDesign.Read(Document(("a1.d/", "A", "1", "1", "1"), (@"b1.d\", "B", "1", "1", "1")),
                new SdrfLabelFreeDesignOptions { SearchedFiles = new[] { @"C:\runs\a1.d\", "/runs/b1.d/" } });

            Assert.That(design.Refusals, Is.Empty, design.Report());
            Assert.That(design.Notes, Is.Empty, "no row is dropped as naming no file");
            Assert.That(design.Files.Select(f => SdrfFileNamePattern.FileName(f.FullFilePathWithExtension)), Is.EqualTo(new[] { "a1.d", "b1.d" }));
            string path = Path.Combine(TestContext.CurrentContext.WorkDirectory, $"{Guid.NewGuid():N}_ExperimentalDesign.tsv");
            try
            {
                design.WriteExperimentalDesignTsv(path);
                Assert.That(File.ReadAllLines(path).Skip(1).Select(l => l.Split('\t')[0]), Is.EqualTo(new[] { "a1.d", "b1.d" }),
                    "the written design names each run, not an empty name");
            }
            finally
            {
                File.Delete(path);
            }
        }

        [Test]
        public void TheSearchedDataFileIsTheKeyWhenPresent()
        {
            var header = new SdrfHeader(new[]
            {
                "characteristics[biological replicate]", "comment[data file]", "comment[searched data file]", "factor value[condition]"
            });
            var sdrf = new SdrfDocument(header, new[] { new SdrfRow(header, new[] { "1", "a1.raw", "a1-calib.mzML", "A" }) });

            var design = SdrfLabelFreeDesign.Read(sdrf);

            Assert.That(design.FileKeyColumn, Is.EqualTo("comment[searched data file]"));
            Assert.That(design.Files.Single().FullFilePathWithExtension, Is.EqualTo("a1-calib.mzML"));
        }

        /// <summary>
        /// A row the search does not read is dropped and reported, and the numbers of the rows left are kept: a
        /// partial download of replicates 2 and 3 is a design of replicates 2 and 3, which says a number may be
        /// missing because its file was not searched.
        /// </summary>
        [Test]
        public void RowsForFilesNotSearchedAreDroppedAndTheNumbersOfTheRestKept()
        {
            var sdrf = Document(("a1.raw", "A", "1", "1", "1"), ("a2.raw", "A", "2", "1", "1"), ("a3.raw", "A", "3", "1", "1"));
            var searched = new[] { @"C:\data\a2.raw", @"C:\data\a3.raw" };

            var design = SdrfLabelFreeDesign.Read(sdrf, new SdrfLabelFreeDesignOptions { SearchedFiles = searched });

            Assert.That(design.Refusals, Is.Empty, design.Report());
            Assert.That(design.Notes, Does.Contain("Line 2 ('a1.raw') dropped: the search does not read that file."));
            Assert.That(design.Notes, Does.Contain("Condition 'A': biological replicates 2, 3, kept as the SDRF numbers them. " +
                "Rows were dropped from the SDRF, so a missing number may be a sample whose file is not searched."));
            Assert.That(design.Files.Select(f => (f.FullFilePathWithExtension, f.BiologicalReplicate)),
                Is.EqualTo(new[] { (@"C:\data\a2.raw", 1), (@"C:\data\a3.raw", 2) }), "the searched paths, replicates 2 and 3");
        }

        /// <summary>
        /// MetaMorpheus skips rows for files it does not search before it validates anything, so a
        /// problem confined to such a row must not refuse the design.
        /// </summary>
        [Test]
        public void AProblemInARowTheSearchDoesNotReadDoesNotRefuse()
        {
            var searched = new SdrfLabelFreeDesignOptions { SearchedFiles = new[] { "a2.raw", "a3.raw" } };

            var badFraction = SdrfLabelFreeDesign.Read(Document(
                ("a1.raw", "A", "1", "not available", "1"), ("a2.raw", "A", "1", "1", "1"), ("a3.raw", "A", "2", "1", "1")), searched);
            Assert.That(badFraction.Refusals, Is.Empty, badFraction.Report());
            Assert.That(badFraction.Notes, Does.Contain("Line 2 ('a1.raw') dropped: the search does not read that file."));
            Assert.That(badFraction.Files, Has.Count.EqualTo(2));

            var repeated = SdrfLabelFreeDesign.Read(Document(
                ("a1.raw", "A", "1", "1", "1"), ("a1.raw", "A", "2", "1", "1"), ("a2.raw", "A", "1", "1", "1"), ("a3.raw", "A", "2", "1", "1")), searched);
            Assert.That(repeated.Refusals, Is.Empty, repeated.Report());

            var caseCollision = SdrfLabelFreeDesign.Read(Document(
                ("a1.raw", "a", "1", "1", "1"), ("a2.raw", "A", "1", "1", "1"), ("a3.raw", "A", "2", "1", "1")), searched);
            Assert.That(caseCollision.Refusals, Is.Empty, caseCollision.Report());

            var emptyFile = SdrfLabelFreeDesign.Read(Document(
                ("", "A", "1", "1", "1"), ("a2.raw", "A", "1", "1", "1"), ("a3.raw", "A", "2", "1", "1")), searched);
            Assert.That(emptyFile.Refusals, Is.Empty, emptyFile.Report());
            Assert.That(emptyFile.Notes, Does.Contain("Line 2 dropped: 'comment[data file]' is empty, so it names no searched file."));
        }

        /// <summary>
        /// The same problems in a searched row still refuse: dropping first must not hide them.
        /// </summary>
        [Test]
        public void AProblemInASearchedRowStillRefuses()
        {
            var searched = new SdrfLabelFreeDesignOptions { SearchedFiles = new[] { "a1.raw", "a2.raw" } };
            var design = SdrfLabelFreeDesign.Read(Document(
                ("a1.raw", "A", "1", "not available", "1"), ("a2.raw", "A", "2", "1", "1")), searched);

            Assert.That(design.Refusals.Single(), Does.Contain("Line 2 (a1.raw)"));
        }

        /// <summary>
        /// MetaMorpheus matches each design row to the FIRST searched path with that name, so a second
        /// same-named file is never defined and quantification is skipped.
        /// </summary>
        [Test]
        public void TwoSearchedFilesSharingANameAreRefused()
        {
            var sdrf = Document(("x.raw", "A", "1", "1", "1"), ("y.raw", "A", "2", "1", "1"));

            var design = SdrfLabelFreeDesign.Read(sdrf, new SdrfLabelFreeDesignOptions
            {
                SearchedFiles = new[] { @"C:\dir1\x.raw", @"C:\dir2\x.raw", @"C:\dir1\y.raw" }
            });
            Assert.That(design.Refusals.Single(), Does.Contain(@"'C:\dir1\x.raw', 'C:\dir2\x.raw' share the name 'x.raw'"));
            Assert.That(design.Files, Is.Empty);

            var one = SdrfLabelFreeDesign.Read(sdrf, new SdrfLabelFreeDesignOptions
            {
                SearchedFiles = new[] { @"C:\dir1\x.raw", @"C:\dir1\x.raw", @"C:\dir1\y.raw" }
            });
            Assert.That(one.Refusals, Is.Empty, "the same path listed twice is one file");
        }

        [Test]
        public void ASearchedFileListNamingNoFileIsRefused()
        {
            foreach (var searched in new[] { Array.Empty<string>(), new[] { " " } })
            {
                var design = SdrfLabelFreeDesign.Read(Document(("a1.raw", "A", "1", "1", "1")),
                    new SdrfLabelFreeDesignOptions { SearchedFiles = searched });

                Assert.That(design.IsValid, Is.False);
                Assert.That(design.Refusals.Single(), Is.EqualTo("SearchedFiles was given but names no file, so no row could be kept."));
                Assert.That(design.Files, Is.Empty);
            }
        }

        [Test]
        public void ASearchedFileWithNoRowIsRefused()
        {
            var design = SdrfLabelFreeDesign.Read(Document(("a1.raw", "A", "1", "1", "1")),
                new SdrfLabelFreeDesignOptions { SearchedFiles = new[] { "a1.raw", "a2.raw" } });

            Assert.That(design.Refusals.Single(), Does.StartWith("Searched file 'a2.raw' has no SDRF row."));
        }

        /// <summary>
        /// MetaMorpheus matches names exactly, so a stem match is not a match. The refusal points to
        /// SdrfSearchScope, which owns the MAP-12 join, rather than joining here.
        /// </summary>
        [Test]
        public void ASearchedFileMatchedOnlyByStemIsRefusedWithAPointerToTheJoin()
        {
            var design = SdrfLabelFreeDesign.Read(Document(("a1.raw", "A", "1", "1", "1")),
                new SdrfLabelFreeDesignOptions { SearchedFiles = new[] { "A1-calib.mzML" } });

            Assert.That(design.Refusals, Has.Count.EqualTo(1), design.Report());

            var exact = SdrfLabelFreeDesign.Read(Document(("a1.raw", "A", "1", "1", "1")),
                new SdrfLabelFreeDesignOptions { SearchedFiles = new[] { "a1.mzML" } });
            Assert.That(exact.Refusals.Single(), Does.Contain("line 2 names 'a1.raw'").And.Contain("SdrfSearchScope"));
        }

        [Test]
        public void AnIsobaricSdrfIsRefused()
        {
            var header = new SdrfHeader(new[] { "characteristics[biological replicate]", "comment[label]", "comment[data file]", "factor value[condition]" });
            var sdrf = new SdrfDocument(header, new[] { new SdrfRow(header, new[] { "1", "TMT126", "plex1.raw", "A" }) });

            var design = SdrfLabelFreeDesign.Read(sdrf);

            Assert.That(design.Refusals.Single(), Does.Contain("'TMT126', not label free"));
        }

        [Test]
        public void TheAccessionedLabelFreeFormIsAccepted()
        {
            var header = new SdrfHeader(new[] { "characteristics[biological replicate]", "comment[label]", "comment[data file]", "factor value[condition]" });
            var sdrf = new SdrfDocument(header, new[] { new SdrfRow(header, new[] { "1", "AC=MS:1002038;NT=label free sample", "a.raw", "A" }) });

            Assert.That(SdrfLabelFreeDesign.Read(sdrf).Refusals, Is.Empty);
        }

        // ---------------------------------------------------------------- a join's rows (SdrfSearchScoping, QP-S38)

        /// <summary>
        /// Read from the join itself, a refusal names the line of the SDRF file: b2.raw's bad number is on line 5, though it
        /// is the third row the join kept. Read from the join's document, the same refusal says line 4.
        /// </summary>
        [Test]
        public void AJoinsRowsAreReportedOnTheLinesOfTheSdrfFile()
        {
            var sdrf = Document(
                ("a1.raw", "A", "1", "1", "1"),
                ("a2.raw", "A", "2", "1", "1"),
                ("b1.raw", "B", "1", "1", "1"),
                ("b2.raw", "B", "x", "1", "1"));
            var searched = new[] { "a1.raw", "b1.raw", "b2.raw" };
            var scoping = SdrfSearchScope.Restrict(sdrf, searched);
            var options = new SdrfLabelFreeDesignOptions { SearchedFiles = searched };

            var design = SdrfLabelFreeDesign.Read(scoping, options);

            Assert.That(scoping.SourceLines, Is.EqualTo(new[] { 2, 4, 5 }));
            Assert.That(design.Refusals.Single(), Does.StartWith("Line 5 (b2.raw):"));
            Assert.That(SdrfLabelFreeDesign.Read(scoping.Document, options).Refusals.Single(), Does.StartWith("Line 4 (b2.raw):"),
                "the document alone can only number its own rows");
        }

        /// <summary>
        /// A gap in the numbers of a join's rows: the note says how many rows the join set aside, so the gap may be a sample
        /// whose file is not searched. Read from the join's document alone, the note wrongly says every row is searched.
        /// </summary>
        [Test]
        public void AGapNoteSaysHowManyRowsTheJoinSetAside()
        {
            var sdrf = Document(
                ("a1.raw", "A", "1", "1", "1"),
                ("a2.raw", "A", "2", "1", "1"),
                ("a3.raw", "A", "3", "1", "1"),
                ("b1.raw", "B", "1", "1", "1"),
                ("b2.raw", "B", "2", "1", "1"),
                ("c1.raw", "C", "1", "1", "1"));
            var searched = new[] { "a1.raw", "a3.raw", "b1.raw", "b2.raw" };
            var scoping = SdrfSearchScope.Restrict(sdrf, searched);

            var design = SdrfLabelFreeDesign.Read(scoping, new SdrfLabelFreeDesignOptions { SearchedFiles = searched });

            Assert.That(design.Refusals, Is.Empty, design.Report());
            Assert.That(scoping.RowsSetAside, Is.EqualTo(2));
            Assert.That(design.Notes.Single(), Is.EqualTo("Condition 'A': biological replicates 1, 3, kept as the SDRF numbers them. " +
                "2 SDRF row(s) were set aside because the search does not read their files, so a missing number may be a sample " +
                "whose file is not searched."));
            Assert.That(SdrfLabelFreeDesign.Read(scoping.Document, new SdrfLabelFreeDesignOptions { SearchedFiles = searched })
                .Notes.Single(), Does.EndWith("Every row of the SDRF is searched, so the gaps are how the SDRF numbers its samples, not lost samples."));
        }

        [Test]
        public void AFractionGapNoteSaysHowManyRowsTheJoinSetAside()
        {
            var sdrf = Document(
                ("a1_f1.raw", "A", "1", "1", "1"),
                ("a1_f2.raw", "A", "1", "2", "1"),
                ("a1_f3.raw", "A", "1", "3", "1"));
            var searched = new[] { "a1_f1.raw", "a1_f3.raw" };

            var design = SdrfLabelFreeDesign.Read(SdrfSearchScope.Restrict(sdrf, searched),
                new SdrfLabelFreeDesignOptions { SearchedFiles = searched });

            Assert.That(design.Refusals, Is.Empty, design.Report());
            Assert.That(design.Notes.Single(), Is.EqualTo("Condition 'A' biorep 1: fractions 1, 3, kept as the SDRF numbers them. " +
                "1 SDRF row(s) were set aside because the search does not read their files, so a missing number may be a file " +
                "that is not searched."));
        }

        [Test]
        public void AJoinThatSetsNothingAsideSaysEveryRowIsSearched()
        {
            var sdrf = Document(("a1.raw", "A", "1", "1", "1"), ("a3.raw", "A", "3", "1", "1"));
            var searched = new[] { "a1.raw", "a3.raw" };

            var design = SdrfLabelFreeDesign.Read(SdrfSearchScope.Restrict(sdrf, searched),
                new SdrfLabelFreeDesignOptions { SearchedFiles = searched });

            Assert.That(design.Notes.Single(), Does.EndWith(
                "Every row of the SDRF is searched, so the gaps are how the SDRF numbers its samples, not lost samples."));
        }

        /// <summary>A scoping built directly carries no source lines and no count, so it is read as its document.</summary>
        [Test]
        public void AScopingBuiltDirectlyIsReadAsItsDocument()
        {
            var sdrf = Document(("a1.raw", "A", "1", "1", "1"), ("a3.raw", "A", "3", "1", "1"), ("b1.raw", "B", "x", "1", "1"));
            var none = Array.Empty<string>();

            var design = SdrfLabelFreeDesign.Read(new SdrfSearchScoping(sdrf, none, none, none, none));

            Assert.That(design.Report(), Is.EqualTo(SdrfLabelFreeDesign.Read(sdrf).Report()));
            Assert.That(design.Refusals.Single(), Does.StartWith("Line 4 (b1.raw):"));
        }

        [Test]
        public void SourceLinesThatAreNotOnePerRowAreRefusedAsAnArgument()
        {
            var sdrf = Document(("a1.raw", "A", "1", "1", "1"), ("a2.raw", "A", "2", "1", "1"));
            var none = Array.Empty<string>();
            var scoping = new SdrfSearchScoping(sdrf, none, none, none, none) { SourceLines = new[] { 2 } };

            Assert.That(() => SdrfLabelFreeDesign.Read(scoping),
                Throws.ArgumentException.With.Message.Contains("1 source line(s) for 2 row(s)"));
            Assert.That(() => SdrfLabelFreeDesign.Read((SdrfSearchScoping)null!), Throws.ArgumentNullException);
        }

        // ---------------------------------------------------------------- the written file

        /// <summary>
        /// The model is 0-based and ExperimentalDesign.tsv is 1-based; pinned in both directions,
        /// byte for byte, in MetaMorpheus's column order (FileName, Condition, Biorep, Fraction, Techrep).
        /// </summary>
        [Test]
        public void TheWrittenFileIsOneBasedInMetaMorpheusColumnOrder()
        {
            var design = SdrfLabelFreeDesign.Read(Document(
                ("a1.raw", "A", "5", "1", "1"), ("a2.raw", "A", "5", "2", "1"), ("a3.raw", "A", "5", "2", "2"), ("b1.raw", "B", "1", "1", "1")));
            Assert.That(design.Files[2], Is.EqualTo(new SpectraFileInfo("a3.raw", "A", 4, 1, 1)), "0-based, and 5 kept as 5");

            string path = Path.Combine(TestContext.CurrentContext.WorkDirectory, $"{Guid.NewGuid():N}_ExperimentalDesign.tsv");
            try
            {
                design.WriteExperimentalDesignTsv(path);

                Assert.That(File.ReadAllText(path), Is.EqualTo(
                    "FileName\tCondition\tBiorep\tFraction\tTechrep\n" +
                    "a1.raw\tA\t5\t1\t1\n" +
                    "a2.raw\tA\t5\t2\t1\n" +
                    "a3.raw\tA\t5\t2\t2\n" +
                    "b1.raw\tB\t1\t1\t1\n"));
            }
            finally
            {
                File.Delete(path);
            }
        }

        [Test]
        public void ARefusedDesignWritesNothingAndBuildsNothing()
        {
            var design = SdrfLabelFreeDesign.Read(Document(("a1.raw", "A", "1", "0", "1")));
            string path = Path.Combine(TestContext.CurrentContext.WorkDirectory, $"{Guid.NewGuid():N}_ExperimentalDesign.tsv");

            Assert.That(() => design.WriteExperimentalDesignTsv(path), Throws.InvalidOperationException);
            Assert.That(File.Exists(path), Is.False);
            Assert.That(() => design.ToExperimentalDesign(), Throws.InvalidOperationException);
        }

        [Test]
        public void AValidDesignBecomesAnExperimentalDesignKeyedByFileName()
        {
            var design = SdrfLabelFreeDesign.Read(Document(("a1.raw", "A", "1", "1", "1"), ("b1.raw", "B", "1", "1", "1")))
                .ToExperimentalDesign();

            Assert.That(design.FileNameSampleInfoDictionary.Keys, Is.EquivalentTo(new[] { "a1.raw", "b1.raw" }));
            Assert.That(design.FileNameSampleInfoDictionary["A1.RAW"].Single().Condition, Is.EqualTo("A"));
        }
        // ---------------------------------------------------------------- numbers the SDRF does not give

        /// <summary>A label-free SDRF in memory with chosen source names and replicate cells.</summary>
        private static SdrfDocument Samples(bool withReplicateColumn, params (string Source, string Biorep, string File, string Condition, string Fraction)[] rows)
        {
            var columns = new List<string> { "source name" };
            if (withReplicateColumn) columns.Add("characteristics[biological replicate]");
            columns.AddRange(new[] { "comment[label]", "comment[fraction identifier]", "comment[data file]", "factor value[condition]" });
            var header = new SdrfHeader(columns);
            return new SdrfDocument(header, rows.Select(r =>
            {
                var cells = new List<string> { r.Source };
                if (withReplicateColumn) cells.Add(r.Biorep);
                cells.AddRange(new[] { "label free sample", r.Fraction, r.File, r.Condition });
                return new SdrfRow(header, cells.ToArray());
            }));
        }

        /// <summary>
        /// With no replicate column the numbers are added, one per sample: the two fractions of one source name
        /// share a number, and the report names every number added.
        /// </summary>
        [Test]
        public void WithNoReplicateColumnEachSampleIsNumberedOnceAndReported()
        {
            var design = SdrfLabelFreeDesign.Read(Samples(false,
                ("mouse X", "", "x_f1.raw", "A", "1"), ("mouse X", "", "x_f2.raw", "A", "2"),
                ("mouse Y", "", "y_f1.raw", "A", "1"), ("mouse Y", "", "y_f2.raw", "A", "2")));

            Assert.That(design.Refusals, Is.Empty, design.Report());
            Assert.That(design.Files.Select(f => f.BiologicalReplicate + 1), Is.EqualTo(new[] { 1, 1, 2, 2 }));
            Assert.That(design.Notes, Does.Contain(
                "Condition 'A': the SDRF gives no biological replicate for 2 sample(s), so these were numbered here: 'mouse X' -> 1, 'mouse Y' -> 2."));
        }

        /// <summary>
        /// A number added beside numbers the SDRF gives comes after the highest of them, never into a gap: a gap may
        /// be a lost sample, and replicate N may be subject N of another condition.
        /// </summary>
        [TestCase("not available")]
        [TestCase("not applicable")]
        [TestCase("")]
        public void AnAddedNumberNeverReusesOneTheSdrfGives(string missing)
        {
            var design = SdrfLabelFreeDesign.Read(Samples(true,
                ("s1", "1", "a.raw", "A", "1"), ("s3", "3", "b.raw", "A", "1"), ("s?", missing, "c.raw", "A", "1")));

            Assert.That(design.Refusals, Is.Empty, design.Report());
            Assert.That(design.Files.Select(f => f.BiologicalReplicate + 1), Is.EqualTo(new[] { 1, 3, 4 }), "1 and 3 kept, 4 added after them");
            Assert.That(design.Notes, Does.Contain("Condition 'A': the SDRF gives no biological replicate for 1 sample(s), so these were numbered here: 's?' -> 4."));
        }

        /// <summary>
        /// The gap note is over the numbers the SDRF gives, so a number added beside them cannot hide a gap: given 1, 2
        /// and 4, the unnumbered sample becomes 5 and the missing 3 is still reported.
        /// </summary>
        [Test]
        public void AnAddedNumberDoesNotHideAGapInTheNumbersGiven()
        {
            var design = SdrfLabelFreeDesign.Read(Samples(true,
                ("s1", "1", "a.raw", "A", "1"), ("s2", "2", "b.raw", "A", "1"), ("s4", "4", "c.raw", "A", "1"),
                ("s?", "not available", "d.raw", "A", "1")));

            Assert.That(design.Refusals, Is.Empty, design.Report());
            Assert.That(design.Files.Select(f => f.BiologicalReplicate + 1), Is.EqualTo(new[] { 1, 2, 4, 5 }));
            Assert.That(design.Notes, Does.Contain("Condition 'A': biological replicates 1, 2, 4, kept as the SDRF numbers them. " +
                "Every row of the SDRF is searched, so the gaps are how the SDRF numbers its samples, not lost samples."));
            Assert.That(design.Notes, Does.Contain("Condition 'A': the SDRF gives no biological replicate for 1 sample(s), so these were numbered here: 's?' -> 5."));
        }

        /// <summary>
        /// A row with no number whose source name carries exactly one number on its other rows in the condition is the
        /// same sample, so it takes that number rather than becoming a second sample.
        /// </summary>
        [Test]
        public void AnUnnumberedRowOfANumberedSampleTakesItsNumber()
        {
            var design = SdrfLabelFreeDesign.Read(Samples(true,
                ("mouse X", "2", "x_f1.raw", "A", "1"), ("mouse X", "not available", "x_f2.raw", "A", "2"),
                ("mouse Y", "1", "y_f1.raw", "A", "1"), ("mouse Y", "1", "y_f2.raw", "A", "2")));

            Assert.That(design.Refusals, Is.Empty, design.Report());
            Assert.That(design.Files.Select(f => f.BiologicalReplicate + 1), Is.EqualTo(new[] { 2, 2, 1, 1 }));
            Assert.That(design.Notes, Does.Contain("Condition 'A': the SDRF gives no biological replicate for 1 sample(s), " +
                "so these were numbered here: 'mouse X' -> 2 (the number its other rows give)."));
        }

        /// <summary>
        /// A row with no number whose source name carries several numbers in the condition cannot be placed, so the
        /// design is refused rather than guessing.
        /// </summary>
        [Test]
        public void AnUnnumberedRowOfASampleWithSeveralNumbersIsRefused()
        {
            var design = SdrfLabelFreeDesign.Read(Samples(true,
                ("mouse X", "1", "x_f1.raw", "A", "1"), ("mouse X", "2", "x_f2.raw", "A", "2"),
                ("mouse X", "not available", "x_f3.raw", "A", "3")));

            Assert.That(design.IsValid, Is.False);
            Assert.That(design.Refusals, Does.Contain("Line 4 (x_f3.raw): the SDRF gives no biological replicate, and the other rows of " +
                "'mouse X' in condition 'A' give several (1, 2), so which one it is cannot be told."));
        }

        // ---------------------------------------------------------------- pooled reference files (GR-20)

        private sealed record RoleRow(string Source, string File, string Condition, string Biorep = "1",
            string SampleType = "not available", string PooledSample = "not pooled", string Techrep = "1");

        /// <summary>A label-free SDRF in memory carrying the two columns besides the replicate that can mark a pooled reference.</summary>
        private static SdrfDocument RoleSamples(params RoleRow[] rows)
        {
            var header = new SdrfHeader(new[]
            {
                "source name", "characteristics[sample type]", "characteristics[pooled sample]", "characteristics[biological replicate]",
                "comment[label]", "comment[fraction identifier]", "comment[technical replicate]", "comment[data file]", "factor value[condition]"
            });
            return new SdrfDocument(header, rows.Select(r => new SdrfRow(header, new[]
            {
                r.Source, r.SampleType, r.PooledSample, r.Biorep, "label free sample", "1", r.Techrep, r.File, r.Condition
            })));
        }

        /// <summary>STAT1's analysis samples for a design: a pooled reference must be none of them.</summary>
        private static IReadOnlyList<string> AnalysisSampleIds(SdrfLabelFreeDesign design) =>
            global::Quantification.Differential.AnalysisSample.FromExperimentalDesign(design.ToExperimentalDesign()).Select(s => s.SampleId).ToList();

        private static string[] WrittenDesign(SdrfLabelFreeDesign design)
        {
            string path = Path.Combine(TestContext.CurrentContext.WorkDirectory, $"RefPool_{Guid.NewGuid():N}_ExperimentalDesign.tsv");
            try
            {
                design.WriteExperimentalDesignTsv(path);
                return File.ReadAllLines(path);
            }
            finally
            {
                File.Delete(path);
            }
        }

        /// <summary>
        /// Each way a label-free SDRF marks a pooled sample (a QC pool, a reference) is enough on its own, as for an isobaric
        /// channel (sdrf QP-S28 and QP-S31, ruled 2026-10-08; for the label-free design, ruled 2026-10-26). The file is kept,
        /// quantified as before, and carried as a reference, so STAT1 leaves it out of every comparison, and
        /// ExperimentalDesign.tsv says so in its Sample Type column. <c>comment[reference channel]</c> names a channel, which
        /// a label-free file has none of, so it is not one of them here.
        /// </summary>
        [TestCase("sample type reference")]
        [TestCase("sample type pooled")]
        [TestCase("pooled sample")]
        [TestCase("biological replicate pooled")]
        [TestCase("biological replicate Pooled")]
        public void EachReferenceSignalAloneMarksTheFileAReference(string signal)
        {
            var pool = new RoleRow("QC pool", "pool.raw", "A", Biorep: "3");
            pool = signal switch
            {
                "sample type reference" => pool with { SampleType = "NT=reference;AC=PRIDE:0000899" },
                "sample type pooled" => pool with { SampleType = "pooled" },
                "pooled sample" => pool with { PooledSample = "SN=s1;SN=s2" },
                "biological replicate pooled" => pool with { Biorep = "pooled" },
                "biological replicate Pooled" => pool with { Biorep = "Pooled" },
                _ => throw new ArgumentException(signal),
            };

            var design = SdrfLabelFreeDesign.Read(RoleSamples(
                new RoleRow("s1", "a.raw", "A", Biorep: "1"), new RoleRow("s2", "b.raw", "A", Biorep: "2"), pool));

            Assert.That(design.Refusals, Is.Empty, design.Report());
            Assert.That(design.Files.Select(f => Path.GetFileName(f.FullFilePathWithExtension)), Does.Contain("pool.raw"), "the file is kept");
            Assert.That(AnalysisSampleIds(design), Is.EqualTo(new[] { "A_1", "A_2" }), "the pool is in no comparison");

            var written = WrittenDesign(design);
            Assert.That(written[0], Is.EqualTo(SdrfLabelFreeDesign.ExperimentalDesignHeader + "\tSample Type"));
            Assert.That(written[1], Does.EndWith("\tstudy sample"));
            Assert.That(written.Single(l => l.StartsWith("pool.raw")), Does.EndWith("\t3\t1\t1\treference"));
        }

        /// <summary>A design without a reference file is written exactly as before: no Sample Type column.</summary>
        [Test]
        public void WithoutAReferenceExperimentalDesignTsvIsWrittenAsBefore()
        {
            var design = SdrfLabelFreeDesign.Read(RoleSamples(
                new RoleRow("s1", "a.raw", "A", SampleType: "NT=study sample;AC=PRIDE:0000898"),
                new RoleRow("s2", "b.raw", "B", PooledSample: "not applicable")));

            Assert.That(design.Refusals, Is.Empty, design.Report());
            Assert.That(WrittenDesign(design), Is.EqualTo(new[] { SdrfLabelFreeDesign.ExperimentalDesignHeader, "a.raw\tA\t1\t1\t1", "b.raw\tB\t1\t1\t1" }));
            Assert.That(AnalysisSampleIds(design), Is.EqualTo(new[] { "A_1", "B_1" }));
            Assert.That(design.Report(), Does.Contain("Reference files: none marked"));
        }

        /// <summary>
        /// A <c>pooled</c> replicate gives no number, so one is added, by the rule for any sample the SDRF gives no number
        /// (Q13): per sample, after the highest its condition uses, never changing a number the SDRF gives. A QC pool injected
        /// three times is one sample: its three technical replicates share the number.
        /// </summary>
        [Test]
        public void APooledReplicateIsNumberedByTheNoNumberRuleAndSaysSo()
        {
            var design = SdrfLabelFreeDesign.Read(RoleSamples(
                new RoleRow("s1", "a.raw", "A", Biorep: "1"), new RoleRow("s4", "b.raw", "A", Biorep: "4"),
                new RoleRow("QC pool", "qc1.raw", "A", Biorep: "pooled", Techrep: "1"),
                new RoleRow("QC pool", "qc2.raw", "A", Biorep: "pooled", Techrep: "2")));

            Assert.That(design.Refusals, Is.Empty, design.Report());
            var written = WrittenDesign(design);
            Assert.That(written.Single(l => l.StartsWith("b.raw")), Is.EqualTo("b.raw\tA\t4\t1\t1\tstudy sample"), "a given number is kept");
            Assert.That(written.Single(l => l.StartsWith("qc1.raw")), Is.EqualTo("qc1.raw\tA\t5\t1\t1\treference"));
            Assert.That(written.Single(l => l.StartsWith("qc2.raw")), Is.EqualTo("qc2.raw\tA\t5\t1\t2\treference"));
            Assert.That(design.Notes, Has.Some.Contains("'QC pool' -> 5"));
            Assert.That(design.Report(), Does.Contain("Reference files: 2 (qc1.raw, qc2.raw)"));
        }

        /// <summary>
        /// Signals that disagree (a sample type of study sample beside a <c>pooled</c> replicate) are reported, and the file
        /// is read as a reference: a pool read as a study sample pulls its group towards the mean of all groups.
        /// </summary>
        [Test]
        public void SignalsThatDisagreeAreReportedAndTheFileIsAReference()
        {
            var design = SdrfLabelFreeDesign.Read(RoleSamples(
                new RoleRow("s1", "a.raw", "A"),
                new RoleRow("QC pool", "pool.raw", "A", Biorep: "pooled", SampleType: "NT=study sample;AC=PRIDE:0000898", PooledSample: "not pooled")));

            Assert.That(design.Refusals, Is.Empty, design.Report());
            Assert.That(AnalysisSampleIds(design), Is.EqualTo(new[] { "A_1" }));
            Assert.That(design.Notes, Has.Some.Contains("Line 3 (pool.raw) is marked a reference by biological replicate 'pooled'")
                .And.Some.Contains("sample type 'study sample'").And.Some.Contains("read as a reference"));
        }

        /// <summary>
        /// A deposited label-free SDRF (PXD009086, curated): a hypothalamus MasterMix pool injected three times beside the
        /// study birds, its replicate <c>pooled</c>. Before GR-20 the design was refused for exactly those three cells; now
        /// the three files are one reference sample, kept and out of every comparison.
        /// </summary>
        [Test]
        public void Pxd009086ReadsItsMasterMixPoolAsAReference()
        {
            var design = SdrfLabelFreeDesign.Read(Fixture("PXD009086.subset.sdrf.tsv"));

            Assert.That(design.Refusals, Is.Empty, design.Report());
            Assert.That(design.Files, Has.Count.EqualTo(11));
            Assert.That(AnalysisSampleIds(design), Is.EqualTo(new[] { "fasting_1", "fasting_2", "fed_1", "fed_2" }));

            var written = WrittenDesign(design);
            Assert.That(written[0], Does.EndWith("\tSample Type"));
            Assert.That(written.Where(l => l.EndsWith("\treference")).Select(l => l.Split('\t')[0]),
                Is.EqualTo(new[] { "141113_MasterMix_A.raw", "141113_MasterMix_B.raw", "141113_MasterMix_C.raw" }));
            Assert.That(written.Single(l => l.StartsWith("141113_MasterMix_C.raw")), Is.EqualTo("141113_MasterMix_C.raw\tnot applicable\t1\t1\t3\treference"));
        }

        // ---------------------------------------------------------------- every sample marked (GR-20, ruled 2026-10-26)

        /// <summary>
        /// When every sample of a design carries a pooled signal, the mark says how the samples were made, not that they
        /// are references: all are study samples, and the notes say which signal. A mark on only some samples is a
        /// reference, as before.
        /// </summary>
        [Test]
        public void AMarkOnEverySampleSaysHowTheyWereMadeButOnSomeItMarksAReference()
        {
            var every = SdrfLabelFreeDesign.Read(RoleSamples(
                new RoleRow("pool A1", "a1.raw", "A", PooledSample: "pooled"), new RoleRow("pool A2", "a2.raw", "A", Biorep: "2", PooledSample: "pooled"),
                new RoleRow("pool B1", "b1.raw", "B", PooledSample: "pooled")));
            Assert.That(every.Refusals, Is.Empty, every.Report());
            Assert.That(AnalysisSampleIds(every), Is.EqualTo(new[] { "A_1", "A_2", "B_1" }));
            Assert.That(every.Notes, Has.Some.EqualTo("Every sample in this design is marked by pooled sample, so the mark says how the " +
                "samples were made, not that they are pooled references: all are read as study samples."));
            Assert.That(WrittenDesign(every)[0], Is.EqualTo(SdrfLabelFreeDesign.ExperimentalDesignHeader), "no file is a reference");

            var some = SdrfLabelFreeDesign.Read(RoleSamples(
                new RoleRow("s1", "a1.raw", "A"), new RoleRow("pool", "pool.raw", "A", Biorep: "2", PooledSample: "pooled")));
            Assert.That(some.Refusals, Is.Empty, some.Report());
            Assert.That(AnalysisSampleIds(some), Is.EqualTo(new[] { "A_1" }), "a mark on some samples still marks a reference");
            Assert.That(some.Notes, Has.None.Contains("Every sample in this design"));
        }

        /// <summary>
        /// A mark on every sample clears only the marks that can say how a sample was made (pooled sample, a pooled
        /// replicate). An explicit role stands: a QC file whose sample type is reference stays a reference, with or without
        /// the pooled mark the other samples carry, and is in no comparison.
        /// </summary>
        [TestCase("pooled")]
        [TestCase("not pooled")]
        public void AnExplicitReferenceKeepsItsRoleWhenEveryOtherSampleIsMarkedPooled(string qcPooledSample)
        {
            var design = SdrfLabelFreeDesign.Read(RoleSamples(
                new RoleRow("pool A1", "a1.raw", "A", PooledSample: "pooled"), new RoleRow("pool A2", "a2.raw", "A", Biorep: "2", PooledSample: "pooled"),
                new RoleRow("pool B1", "b1.raw", "B", PooledSample: "pooled"),
                new RoleRow("QC pool", "qc.raw", "A", Biorep: "3", SampleType: "reference", PooledSample: qcPooledSample)));

            Assert.That(design.Refusals, Is.Empty, design.Report());
            Assert.That(design.Files.Single(f => Path.GetFileName(f.FullFilePathWithExtension) == "qc.raw").IsReference, Is.True,
                "the explicit role stands");
            Assert.That(AnalysisSampleIds(design), Is.EqualTo(new[] { "A_1", "A_2", "B_1" }), "the QC file is in no comparison");
            Assert.That(design.Notes, Has.Some.EqualTo("Every sample in this design is marked by pooled sample, so the mark says how the " +
                "samples were made, not that they are pooled references: all are read as study samples, except those that sample type " +
                "or reference channel marks as a reference."));
        }

        /// <summary>
        /// A role every sample carries tells no sample apart (ruled 2026-11-03), so, like a pooled mark on every sample, it is
        /// cleared: when every sample's sample type is <c>reference</c> or <c>pooled</c>, all are study samples, and the notes
        /// name the role.
        /// </summary>
        [TestCase("reference", "reference", "sample type 'reference'")]
        [TestCase("pooled", "pooled", "sample type 'pooled'")]
        [TestCase("NT=reference;AC=PRIDE:0000899", "pooled", "sample type 'reference' or sample type 'pooled'")]
        public void ARoleEverySampleCarriesTellsNoSampleApart(string sampleTypeA, string sampleTypeB, string roles)
        {
            var design = SdrfLabelFreeDesign.Read(RoleSamples(
                new RoleRow("s1", "a1.raw", "A", SampleType: sampleTypeA), new RoleRow("s2", "a2.raw", "A", Biorep: "2", SampleType: sampleTypeA),
                new RoleRow("s3", "b1.raw", "B", SampleType: sampleTypeB)));

            Assert.That(design.Refusals, Is.Empty, design.Report());
            Assert.That(design.Files.Where(f => f.IsReference), Is.Empty, "no file is a reference");
            Assert.That(AnalysisSampleIds(design), Is.EqualTo(new[] { "A_1", "A_2", "B_1" }));
            Assert.That(design.Notes, Has.Some.EqualTo($"Every sample in this design is marked a reference by {roles}, so the role " +
                "tells no sample apart: all are read as study samples."));
            Assert.That(WrittenDesign(design)[0], Is.EqualTo(SdrfLabelFreeDesign.ExperimentalDesignHeader));
        }

        /// <summary>
        /// A role on some samples still marks them references (review, 2026-11-02): one sample without a role is enough for
        /// every role to stand, and nothing is cleared.
        /// </summary>
        [Test]
        public void ARoleOnEverySampleButOneStillMarksAReference()
        {
            var design = SdrfLabelFreeDesign.Read(RoleSamples(
                new RoleRow("s1", "a1.raw", "A"),
                new RoleRow("QC pool", "qc1.raw", "A", Biorep: "2", SampleType: "reference", PooledSample: "not available"),
                new RoleRow("QC pool", "qc2.raw", "A", Biorep: "2", SampleType: "reference", PooledSample: "not available", Techrep: "2"),
                new RoleRow("blank pool", "blank.raw", "A", Biorep: "3", SampleType: "pooled", PooledSample: "not available")));

            Assert.That(design.Refusals, Is.Empty, design.Report());
            Assert.That(design.Files.Where(f => f.IsReference).Select(f => Path.GetFileName(f.FullFilePathWithExtension)),
                Is.EqualTo(new[] { "qc1.raw", "qc2.raw", "blank.raw" }));
            Assert.That(AnalysisSampleIds(design), Is.EqualTo(new[] { "A_1" }));
            Assert.That(design.Notes, Has.None.Contains("Every sample in this design"));
        }

        /// <summary>
        /// When a role on every sample is cleared, the pooled marks are judged over every sample, as in a design without the
        /// role: a mark on some samples still marks those references (a pool read as a study sample is the worse error), and a
        /// mark on every sample is cleared too.
        /// </summary>
        [TestCase(false)]
        [TestCase(true)]
        public void ARoleOnEverySampleIsClearedAndThePooledMarksAreJudgedWithoutIt(bool everySampleMarkedPooled)
        {
            string studyPooledSample = everySampleMarkedPooled ? "pooled" : "not pooled";
            var design = SdrfLabelFreeDesign.Read(RoleSamples(
                new RoleRow("s1", "a1.raw", "A", SampleType: "reference", PooledSample: studyPooledSample),
                new RoleRow("s2", "b1.raw", "B", SampleType: "reference", PooledSample: studyPooledSample),
                new RoleRow("QC pool", "qc.raw", "A", Biorep: "2", SampleType: "reference", PooledSample: "SN=s1;SN=s2")));

            Assert.That(design.Refusals, Is.Empty, design.Report());
            Assert.That(design.Files.Single(f => Path.GetFileName(f.FullFilePathWithExtension) == "qc.raw").IsReference,
                Is.EqualTo(!everySampleMarkedPooled));
            Assert.That(AnalysisSampleIds(design), Is.EqualTo(everySampleMarkedPooled ? new[] { "A_1", "A_2", "B_1" } : new[] { "A_1", "B_1" }));
            Assert.That(design.Notes, Has.Some.EqualTo("Every sample in this design is marked a reference by sample type 'reference', so " +
                "the role tells no sample apart: all are read as study samples" +
                (everySampleMarkedPooled ? "." : ", except those that pooled sample or a pooled replicate marks as a reference.")));
            Assert.That(design.Notes.Count(n => n.StartsWith("Every sample in this design is marked by pooled sample")),
                Is.EqualTo(everySampleMarkedPooled ? 1 : 0));
        }

        /// <summary>
        /// PXD011349 (deposited, label-free) writes characteristics[pooled sample] = pooled on all 56 rows, with integer
        /// replicates: each sample is itself a pool. They are the design's 56 study samples, as master reads them.
        /// </summary>
        [Test]
        public void Pxd011349PooledOnEveryRowIsStudySamplesAsOnMaster()
        {
            var design = SdrfLabelFreeDesign.Read(Fixture("PXD011349.sdrf.tsv"));

            Assert.That(design.Refusals, Is.Empty, design.Report());
            Assert.That(design.Files, Has.Count.EqualTo(56));
            Assert.That(AnalysisSampleIds(design), Has.Count.EqualTo(56));
            Assert.That(design.Notes, Has.Some.StartsWith("Every sample in this design is marked by pooled sample"));
            Assert.That(WrittenDesign(design)[0], Is.EqualTo(SdrfLabelFreeDesign.ExperimentalDesignHeader));
        }

        /// <summary>
        /// PXD056661 (deposited, label-free) writes a pooled replicate on every row. Master refuses it; now its nine
        /// samples are study samples, each numbered by the no-number rule within its assay.
        /// </summary>
        [Test]
        public void Pxd056661PooledReplicateOnEveryRowIsStudySamples()
        {
            var design = SdrfLabelFreeDesign.Read(Fixture("PXD056661.sdrf.tsv"));

            Assert.That(design.Refusals, Is.Empty, design.Report());
            Assert.That(AnalysisSampleIds(design), Has.Count.EqualTo(9));
            Assert.That(design.Notes, Has.Some.StartsWith("Every sample in this design is marked by biological replicate 'pooled'"));
            Assert.That(design.Notes, Has.Some.Contains("numbered here"));
        }

        [TestCase("0")]
        [TestCase("-1")]
        [TestCase("two")]
        public void AReplicateTheSdrfGivesThatIsNotAPositiveIntegerIsRefused(string biorep)
        {
            var design = SdrfLabelFreeDesign.Read(Samples(true, ("s1", "1", "a.raw", "A", "1"), ("s2", biorep, "b.raw", "A", "1")));

            Assert.That(design.Refusals, Is.EqualTo(new[]
            {
                $"Line 3 (b.raw): 'characteristics[biological replicate]' is '{biorep}', not an integer of 1 or more."
            }));
        }

        /// <summary>
        /// A sample name whose only number is not its replicate is reported, once per sample, and the SDRF's replicate
        /// is kept. A name with several numbers, or with the same number, is not.
        /// </summary>
        [Test]
        public void ASampleNameWhoseOneNumberDisagreesWithItsReplicateIsReported()
        {
            var design = SdrfLabelFreeDesign.Read(Samples(true,
                ("patient_07", "1", "p_f1.raw", "A", "1"), ("patient_07", "1", "p_f2.raw", "A", "2"),
                ("patient_02", "2", "q_f1.raw", "A", "1"), ("patient_02", "2", "q_f2.raw", "A", "2"),
                ("HeLa_2h_rep3", "3", "h_f1.raw", "A", "1"), ("HeLa_2h_rep3", "3", "h_f2.raw", "A", "2")));

            Assert.That(design.Refusals, Is.Empty, design.Report());
            Assert.That(design.Files.Select(f => f.BiologicalReplicate + 1), Is.EqualTo(new[] { 1, 1, 2, 2, 3, 3 }), "the SDRF's replicates, kept");
            Assert.That(design.Notes.Where(n => n.StartsWith("Line ")), Is.EqualTo(new[]
            {
                "Line 2: 'source name' is 'patient_07', whose only number (7) is not its biological replicate (1). " +
                "Kept as the SDRF gives it; check which is meant."
            }));
        }

        // ---------------------------------------------------------------- the 2026-11-11 grouping rulings (QP-S42 to QP-S45)

        /// <summary>An SDRF in memory with the given columns; each row gives one cell per column.</summary>
        private static SdrfDocument Table(string[] columns, params string[][] rows)
        {
            var header = new SdrfHeader(columns);
            return new SdrfDocument(header, rows.Select(r => new SdrfRow(header, r)));
        }

        private static readonly string[] NoFactorColumns =
        {
            "source name", "characteristics[organism]", "characteristics[organism part]", "characteristics[individual]",
            "characteristics[disease]", "characteristics[biological replicate]", "comment[technical replicate]", "comment[label]", "comment[data file]",
        };

        /// <summary>Two samples, one per file, with no factor value column: liver and heart of two mice; disease stated for one.</summary>
        private static SdrfDocument LiverAndHeart(string secondOrganismPart = "heart") => Table(NoFactorColumns,
            new[] { "mouse 1 liver", "Mus musculus", "liver", "mouse 1", "not available", "1", "1", "label free sample", "a.raw" },
            new[] { "mouse 2 " + secondOrganismPart, "Mus musculus", secondOrganismPart, "mouse 2", "normal", "2", "1", "label free sample", "b.raw" });

        /// <summary>
        /// QP-S42 (b), ruled 2026-11-11: no factor value column is always refused, never read as one group. The refusal
        /// names the condition-like characteristic that differs (organism part) as what may be the groups, leaves out one
        /// that differs between replicates by nature (individual) and ones that do not differ (organism; disease, whose
        /// only stated value is 'normal': 'not available' is not a value), and names both ways on.
        /// </summary>
        [Test]
        public void NoFactorColumnIsRefusedNamingTheCharacteristicThatDiffersAndTheWaysOn()
        {
            var design = SdrfLabelFreeDesign.Read(LiverAndHeart());

            Assert.That(design.IsValid, Is.False);
            Assert.That(design.Refusals.Single(), Does.StartWith("No condition: the SDRF has no factor value columns and none was declared.")
                .And.Contain("'characteristics[organism part]' (liver, heart)")
                .And.Not.Contain("characteristics[individual]")
                .And.Not.Contain("'characteristics[organism]'")
                .And.Not.Contain("characteristics[disease]")
                .And.Contain("Declare the column(s) the condition is built from")
                .And.Contain("(SingleCondition)"));
        }

        [Test]
        public void NoFactorColumnWithNothingDifferingIsRefusedWithoutNamingAnything()
        {
            var design = SdrfLabelFreeDesign.Read(LiverAndHeart(secondOrganismPart: "liver"));

            Assert.That(design.Refusals.Single(), Does.Not.Contain("differ between the samples")
                .And.Contain("(SingleCondition)"));
        }

        /// <summary>QP-S42 (b): the user may state one group, and the data are then processed as one condition.</summary>
        [Test]
        public void AStatedSingleConditionMakesEveryFileThatCondition()
        {
            var design = SdrfLabelFreeDesign.Read(LiverAndHeart(), new SdrfLabelFreeDesignOptions { SingleCondition = "proteome" });

            Assert.That(design.Refusals, Is.Empty, design.Report());
            Assert.That(design.Files.Select(f => f.Condition), Is.EqualTo(new[] { "proteome", "proteome" }));
            Assert.That(design.Files.Select(f => f.BiologicalReplicate + 1), Is.EqualTo(new[] { 1, 2 }), "numbers still the SDRF's");
            Assert.That(design.SingleCondition, Is.EqualTo("proteome"));
            Assert.That(design.ConditionColumns, Is.Empty);
            Assert.That(design.Notes, Is.Empty, "no factor column was set aside");
            Assert.That(design.Report(), Does.Contain("Condition from: one condition, 'proteome', as stated"));
        }

        /// <summary>
        /// Ruled 2026-11-11: one group, stated, also sets aside the factor value columns an SDRF does have, and a note names
        /// each one, so a setting left on from another deposit is visible.
        /// </summary>
        [Test]
        public void AStatedSingleConditionSetsTheFactorColumnsAsideAndNamesThem()
        {
            var design = SdrfLabelFreeDesign.Read(Document(("a1.raw", "A", "1", "1", "1"), ("b1.raw", "B", "2", "1", "1")),
                new SdrfLabelFreeDesignOptions { SingleCondition = "all" });

            Assert.That(design.Refusals, Is.Empty, design.Report());
            Assert.That(design.Files.Select(f => f.Condition), Is.All.EqualTo("all"));
            Assert.That(design.Notes.Single(), Is.EqualTo(
                "Every sample is condition 'all', as stated, so the SDRF's factor value column(s) 'factor value[condition]' are set aside."));
        }

        [Test]
        public void ASingleConditionGivenWithConditionColumnsIsRefused()
        {
            var design = SdrfLabelFreeDesign.Read(Document(("a1.raw", "A", "1", "1", "1")), new SdrfLabelFreeDesignOptions
            {
                ConditionColumns = new[] { "factor value[condition]" },
                SingleCondition = "all",
            });

            Assert.That(design.Refusals.Single(), Does.Contain("and a single condition ('all') were both given"));
        }

        [TestCase("")]
        [TestCase("  ")]
        public void ABlankSingleConditionIsRefused(string blank)
        {
            var design = SdrfLabelFreeDesign.Read(LiverAndHeart(), new SdrfLabelFreeDesignOptions { SingleCondition = blank });

            Assert.That(design.Refusals.Single(), Does.StartWith("The single condition is blank."));
        }

        /// <summary>QP-S44, ruled 2026-11-11: stated, files whose factor nobody stated are a condition of their own.</summary>
        [Test]
        public void FilesWhoseFactorIsUnknownAreAConditionOfTheirOwnWhenStated()
        {
            var design = SdrfLabelFreeDesign.Read(Document(
                    ("a1.raw", "A", "1", "1", "1"), ("a2.raw", "A", "2", "1", "1"),
                    ("x1.raw", "not available", "1", "1", "1"), ("x2.raw", "not available", "2", "1", "1")),
                new SdrfLabelFreeDesignOptions { UnknownFactorIsOwnCondition = true });

            Assert.That(design.Refusals, Is.Empty, design.Report());
            Assert.That(design.Files.Select(f => f.Condition), Is.EqualTo(new[] { "A", "A", "not available", "not available" }));
            Assert.That(design.Notes.Single(), Is.EqualTo(
                "'factor value[condition]' is 'not available' for 2 file(s), kept as a level of its own, as stated, so those files " +
                "make a condition of their own: 'x1.raw', 'x2.raw'."));
        }

        [Test]
        public void ABlankFactorStatedAsItsOwnConditionIsReadAsNotAvailable()
        {
            var design = SdrfLabelFreeDesign.Read(Document(("a1.raw", "A", "1", "1", "1"), ("x1.raw", "", "1", "1", "1")),
                new SdrfLabelFreeDesignOptions { UnknownFactorIsOwnCondition = true });

            Assert.That(design.Refusals, Is.Empty, design.Report());
            Assert.That(design.Files.Single(f => f.FullFilePathWithExtension == "x1.raw").Condition, Is.EqualTo("not available"));
            Assert.That(design.Notes.Single(), Does.StartWith(
                "'factor value[condition]' is empty for 1 file(s), written 'not available' and kept as a level of its own"));
        }

        [Test]
        public void ABlankFactorIsRefusedAndTheRefusalOffersItsOwnCondition()
        {
            var design = SdrfLabelFreeDesign.Read(Document(("a1.raw", "A", "1", "1", "1"), ("x1.raw", "", "1", "1", "1")));

            Assert.That(design.Refusals.Single(), Does.StartWith("Line 3 (x1.raw): 'factor value[condition]' is empty.")
                .And.Contain("(UnknownFactorIsOwnCondition)"));
        }

        /// <summary>
        /// QP-S45, ruled 2026-11-11: files the SDRF puts at one replicate are refused, never renumbered; when their names
        /// differ only by a fraction-like or injection-like number the refusal says so and names the column to fix.
        /// </summary>
        [TestCase("X_F01.raw", "X_F02.raw", "a fraction ('F01', 'F02')", "comment[fraction identifier]")]
        [TestCase("X_fr_1.raw", "X_fr_2.raw", "a fraction ('fr_1', 'fr_2')", "comment[fraction identifier]")]
        [TestCase("X_rep1.raw", "X_rep2.raw", "a repeat injection ('rep1', 'rep2')", "comment[technical replicate]")]
        [TestCase("X-01.raw", "X-02.raw", "a repeat injection ('-01', '-02')", "comment[technical replicate]")]
        public void FilesSharingAReplicateWhoseNamesReadLikeFractionsOrInjectionsGetAHint(string first, string second,
            string reading, string column)
        {
            var design = SdrfLabelFreeDesign.Read(Document((first, "A", "1", "1", "1"), (second, "A", "1", "1", "1")));

            Assert.That(design.Refusals.Single(), Does.Contain("Different samples cannot share one replicate")
                .And.EndWith($"Their names differ only by a number that reads like {reading}: if they are " +
                             $"{(column.Contains("fraction") ? "fractions" : "repeat injections")} of one sample, give each its '{column}'."));
        }

        [TestCase("A.raw", "B.raw", Description = "no number")]
        [TestCase("X_F01.raw", "Y_F02.raw", Description = "two places differ")]
        [TestCase("sample7.raw", "sample8.raw", Description = "the word before the number is not a fraction or an injection")]
        [TestCase("X_01.raw", "X_02.raw", Description = "an underscore, not a hyphen, before a bare number")]
        [TestCase("X_F01.raw", "X_F001.raw", Description = "one number written two ways")]
        public void FilesSharingAReplicateWhoseNamesSayNothingGetNoHint(string first, string second)
        {
            var design = SdrfLabelFreeDesign.Read(Document((first, "A", "1", "1", "1"), (second, "A", "1", "1", "1")));

            Assert.That(design.Refusals.Single(), Does.EndWith("declare the factor that tells them apart."));
        }

        // ---------------------------------------------------------------- open questions (QP-S49)

        /// <summary>A label-free SDRF in memory with a word for where each biological replicate came from.</summary>
        private static SdrfDocument Sourced(params (string Source, string Biorep, string Marker, string File, string SampleType)[] rows)
        {
            var header = new SdrfHeader(new[]
            {
                "source name", "characteristics[biological replicate]", "characteristics[sample type]", "comment[label]",
                SdrfIsobaricDesign.BiologicalReplicateSourceColumn, "comment[technical replicate]", "comment[data file]", "factor value[condition]"
            });
            return new SdrfDocument(header, rows.Select(r => new SdrfRow(header, new[]
                { r.Source, r.Biorep, r.SampleType, "label free sample", r.Marker, "1", r.File, "A" })));
        }

        /// <summary>
        /// A study sample the SDRF gives no biological replicate still gives a design, as v2.0.0 allows, but it is an open
        /// question, by the same samples whether the column is absent or the cell says nothing.
        /// </summary>
        [TestCase(false, "")]
        [TestCase(true, "")]
        [TestCase(true, "not available")]
        public void SamplesWithNoStatedReplicateAreAnOpenQuestionUntilConfirmed(bool withColumn, string cell)
        {
            var sdrf = Samples(withColumn, ("mouse X", cell, "x_f1.raw", "A", "1"), ("mouse X", cell, "x_f2.raw", "A", "2"),
                ("mouse Y", cell, "y_f1.raw", "A", "1"), ("", cell, "z.raw", "B", "1"));

            var asked = SdrfLabelFreeDesign.Read(sdrf);
            var confirmed = SdrfLabelFreeDesign.Read(sdrf, new SdrfLabelFreeDesignOptions { ReplicatesConfirmed = true });

            Assert.That(asked.IsValid, asked.Report());
            Assert.That(asked.OpenQuestions, Is.EqualTo(new[]
            {
                "Condition 'A': the SDRF gives no biological replicate for 2 sample(s), so each was counted as a separate sample: 'mouse X', 'mouse Y'.",
                "Condition 'B': the SDRF gives no biological replicate for 1 sample(s), so each was counted as a separate sample: 'z.raw'.",
            }));
            Assert.That(confirmed.OpenQuestions, Is.Empty);
            Assert.That(confirmed.Report(), Is.EqualTo(asked.Report()), "confirming changes no number and hides no note");
        }

        /// <summary>
        /// Nothing is open when every study sample has a number: stated on its row, or on another row of the same sample. A
        /// pooled reference without one is no question, because no comparison uses it.
        /// </summary>
        [Test]
        public void StatedReplicatesAndPooledReferencesLeaveNoOpenQuestion()
        {
            var stated = SdrfLabelFreeDesign.Read(Samples(true,
                ("mouse X", "2", "x_f1.raw", "A", "1"), ("mouse X", "not available", "x_f2.raw", "A", "2")));
            var pool = SdrfLabelFreeDesign.Read(RoleSamples(
                new RoleRow("s1", "a.raw", "A"), new RoleRow("QC", "qc.raw", "A", Biorep: "pooled")));

            Assert.That(stated.IsValid, stated.Report());
            Assert.That(stated.OpenQuestions, Is.Empty);
            Assert.That(pool.Files.Count(f => f.IsReference), Is.EqualTo(1), pool.Report());
            Assert.That(pool.OpenQuestions, Is.Empty);
        }

        /// <summary>
        /// A replicate a drafter filled in is refused, as in an isobaric design, whatever the marker's case, and still listed as
        /// the open question. Once confirmed, the written numbers are used. A pooled reference is never refused for it.
        /// </summary>
        [Test]
        public void AFilledInReplicateIsRefusedUntilConfirmed()
        {
            var sdrf = Sourced(("s1", "1", "deposited", "a.raw", "not available"), ("s2", "4", "Default", "b.raw", "not available"),
                ("s3", "", "default", "c.raw", "not available"), ("QC", "9", "default", "qc.raw", "reference"));

            var asked = SdrfLabelFreeDesign.Read(sdrf);
            var confirmed = SdrfLabelFreeDesign.Read(sdrf, new SdrfLabelFreeDesignOptions { ReplicatesConfirmed = true });

            Assert.That(asked.Refusals, Is.EqualTo(new[]
            {
                "Line 3 (b.raw): 's2' has 'comment[biological replicate source]' 'Default', so its biological replicate was filled in rather than stated. State it, or remove the row.",
                "Line 4 (c.raw): 's3' has 'comment[biological replicate source]' 'default', so its biological replicate was filled in rather than stated. State it, or remove the row.",
            }));
            Assert.That(asked.OpenQuestions, Is.EqualTo(new[] { "The biological replicate of 2 sample(s) was filled in, not stated: 's2', 's3'." }));
            Assert.That(confirmed.Files.Select(f => f.BiologicalReplicate + 1), Is.EqualTo(new[] { 1, 4, 10, 9 }), confirmed.Report());
            Assert.That(confirmed.OpenQuestions, Is.Empty);
        }

        /// <summary>
        /// SDRF v2.0.0: a reader that writes 1 for a technical replicate the file leaves out says so. It is no open question,
        /// because two runs of one sample it cannot tell apart are refused.
        /// </summary>
        [Test]
        public void AMissingTechnicalReplicateColumnIsNotedAndNeverJoinsTwoRuns()
        {
            var one = SdrfLabelFreeDesign.Read(Samples(true, ("s1", "1", "a.raw", "A", "1")));
            var two = SdrfLabelFreeDesign.Read(Samples(true, ("s1", "1", "a.raw", "A", "1"), ("s1", "1", "b.raw", "A", "1")));
            var stated = SdrfLabelFreeDesign.Read(Document(("a.raw", "A", "1", "1", "1")));

            Assert.That(one.IsValid, one.Report());
            Assert.That(one.Notes.Single(), Does.StartWith("The SDRF has no 'comment[technical replicate]' column"));
            Assert.That(one.OpenQuestions, Is.Empty);
            Assert.That(two.IsValid, Is.False);
            Assert.That(stated.Notes, Is.Empty);
        }

        /// <summary>
        /// The question stands beside a refusal for another reason, so a caller sees both at once.
        /// </summary>
        [Test]
        public void ARefusedDesignStillListsItsOpenQuestions()
        {
            var shared = SdrfLabelFreeDesign.Read(Samples(false, ("s1", "", "a.raw", "A", "1"), ("s1", "", "b.raw", "A", "1")));
            var badFraction = SdrfLabelFreeDesign.Read(Samples(false, ("s1", "", "a.raw", "A", "1"), ("s2", "", "b.raw", "A", "x")));
            var severalNumbers = SdrfLabelFreeDesign.Read(Samples(true, ("s1", "1", "a.raw", "A", "1"), ("s1", "2", "b.raw", "A", "2"),
                ("s1", "", "c.raw", "A", "3"), ("s2", "", "d.raw", "A", "1")));

            foreach (var (design, sample) in new[] { (shared, "s1"), (badFraction, "s1"), (severalNumbers, "s2") })
            {
                Assert.That(design.IsValid, Is.False);
                Assert.That(design.OpenQuestions.Single(), Does.EndWith($"for 1 sample(s), so each was counted as a separate sample: '{sample}'."));
            }
        }
    }
}
