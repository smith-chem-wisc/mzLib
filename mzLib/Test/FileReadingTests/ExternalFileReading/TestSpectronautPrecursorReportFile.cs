using System;
using System.Collections.Generic;
using System.Diagnostics.CodeAnalysis;
using System.IO;
using System.Linq;
using FlashLFQ;
using MassSpectrometry;
using MzLibUtil;
using NUnit.Framework;
using Quantification;
using Readers;

namespace Test.FileReadingTests.ExternalFileReading
{
    /// <summary>
    /// Fixtures, all from public MassIVE deposits:
    /// <list type="bullet">
    /// <item>SpectronautPrecursor_pep_Report.tsv: 60 rows of MSV000098115's <c>_Report_pep.tsv</c>, one run. It is the
    /// thin precursor export deposits hold: EG.PrecursorId, EG.Qvalue (not filtered, up to 0.89) and quantities, but no
    /// retention time, m/z, charge column, PG.ProteinGroups or PG.Genes. Modifications <c>[Oxidation (M)]</c>,
    /// <c>[Acetyl (Protein N-term)]</c> and the siteless <c>[Biotin]</c>.</item>
    /// <item>Spectronaut10_fragment_Report.csv: every fragment row of 5 precursors from a Spectronaut 10 comma-separated
    /// export in MSV000087085. Mass-delta modifications in EG.ModifiedSequence; light and heavy acetyl labels in FG.Id.</item>
    /// <item>Spectronaut10_quoted_Report.csv: the same kind of export re-saved by R, every string quoted, plus a
    /// submitter's <c>sample_id</c> column.</item>
    /// </list>
    /// </summary>
    [TestFixture]
    [ExcludeFromCodeCoverage]
    internal class TestSpectronautPrecursorReportFile
    {
        private static string Fixture(string name) =>
            Path.Combine(TestContext.CurrentContext.TestDirectory, "FileReadingTests", "ExternalFileTypes", name);

        [Test]
        public void ThePepExportReadsWithChargeFromTheId()
        {
            var file = new SpectronautPrecursorReportFile(Fixture("SpectronautPrecursor_pep_Report.tsv"));
            Assert.That(file.Count(), Is.EqualTo(60));
            Assert.That(file.Software, Is.EqualTo(Software.Spectronaut));

            SpectronautPrecursor first = file.First();
            Assert.That(first.RunName, Is.EqualTo("240320_AKS_SD374566_YN1"));
            Assert.That(first.Condition, Is.EqualTo("YN"));
            Assert.That(first.PrecursorId, Is.EqualTo("_QLLGEHLTAILQK_.3"));
            Assert.That(first.Charge, Is.Null); // no FG.Charge column
            Assert.That(first.PrecursorCharge, Is.EqualTo(3));
            Assert.That(first.ChargeState, Is.EqualTo(3));
            Assert.That(first.ModifiedSequence, Is.EqualTo("_QLLGEHLTAILQK_"));
            Assert.That(first.FullSequence, Is.EqualTo("_QLLGEHLTAILQK_"));
            Assert.That(first.BaseSequence, Is.EqualTo("QLLGEHLTAILQK"));
            Assert.That(first.QValue, Is.EqualTo(0.12917055793935892));
            Assert.That(first.ProteinGroupQValue, Is.EqualTo(0));
            Assert.That(first.ProteinAccessions, Is.EqualTo("A2A432"));
            Assert.That(first.ProteinGroups, Is.Null);
            Assert.That(first.Quantity, Is.EqualTo(113.43197631835938)); // EG.TotalQuantity (Settings): no FG.Quantity here
            Assert.That(first.ProteinGroupInfos.Single().proteinAccessions, Is.EqualTo("A2A432"));
            Assert.That(double.IsNaN(first.RetentionTime));
            Assert.That(double.IsNaN(first.MonoisotopicMass));
        }

        [Test]
        public void ModificationsAreKeptAsWritten()
        {
            var file = new SpectronautPrecursorReportFile(Fixture("SpectronautPrecursor_pep_Report.tsv"));
            var biotin = file.Single(p => p.PrecursorId == "_ILNSFSVM[Oxidation (M)]PSPK[Biotin]_.2");
            Assert.That(biotin.FullSequence, Is.EqualTo("_ILNSFSVM[Oxidation (M)]PSPK[Biotin]_"));
            Assert.That(biotin.BaseSequence, Is.EqualTo("ILNSFSVMPSPK"));

            var acetyl = file.Single(p => p.PrecursorId == "_[Acetyl (Protein N-term)]GDDSEWLK_.2");
            Assert.That(acetyl.BaseSequence, Is.EqualTo("GDDSEWLK"));

            var singlyCharged = file.Single(p => p.PrecursorId == "_ILNSFSVM[Oxidation (M)]PSPK_.1");
            Assert.That(singlyCharged.PrecursorCharge, Is.EqualTo(1));

            // Not filtered at 1%: the reader keeps every q-value it is given
            Assert.That(file.Max(p => p.QValue), Is.EqualTo(0.8943779126152751));
            Assert.That(file.Count(p => p.ProteinGroupQuantityText == "NaN"), Is.EqualTo(4));
        }

        [Test]
        public void FragmentRowsCollapseToPrecursors()
        {
            var file = new SpectronautPrecursorReportFile(Fixture("Spectronaut10_fragment_Report.csv"));
            Assert.That(file.Count(), Is.EqualTo(5)); // 30 fragment rows of 5 precursors

            SpectronautPrecursor first = file.First();
            Assert.That(first.RunName, Is.EqualTo("20170514_Aging_DIA_D6_AcK_19_1"));
            Assert.That(first.FragmentGroupId, Is.EqualTo("_K[Acetyl (K)]K[Acetyl (K)]LLAK[Acetyl D3 (K)]DLR_.2"));
            Assert.That(first.ModifiedSequenceText, Is.EqualTo("_K[+42]K[+42]LLAK[+42]DLR_"));
            Assert.That(first.StrippedSequence, Is.EqualTo("KKLLAKDLR")); // EG.StrippedSequence in Spectronaut 10
            Assert.That(first.Charge, Is.EqualTo(2));
            Assert.That(first.PrecursorMz, Is.EqualTo(607.388916015625));
            Assert.That(first.QValue, Is.EqualTo(0.00285647621940142));
            Assert.That(first.Decoy, Is.False);
            Assert.That(first.ProteinGroups, Is.EqualTo("A0JNU3"));
            Assert.That(first.MonoisotopicMass, Is.EqualTo(607.388916015625 * 2 - 2 * 1.007276466812).Within(1e-6));

            var last = file.Last();
            Assert.That(last.FragmentGroupId, Does.Contain("M[+O]"));
            Assert.That(last.ModifiedSequenceText, Is.EqualTo("_K[+42]K[+42]DLK[+42]M[+16]SVLISK[+42]LNDTE_"));
            Assert.That(last.PrecursorCharge, Is.EqualTo(3));
        }

        /// <summary>
        /// EG.ModifiedSequence, written as mass deltas, is the same for light and heavy acetyl label channels. The four
        /// precursors of KKLLAKDLR differ in m/z, so the sequence FlashLFQ keys on has to come from FG.Id.
        /// </summary>
        [Test]
        public void LabelChannelsKeepDistinctSequences()
        {
            var file = new SpectronautPrecursorReportFile(Fixture("Spectronaut10_fragment_Report.csv"));
            var channels = file.Where(p => p.BaseSequence == "KKLLAKDLR").ToList();
            Assert.That(channels, Has.Count.EqualTo(4));
            Assert.That(channels.Select(p => p.ModifiedSequenceText).Distinct().Count(), Is.EqualTo(1));
            Assert.That(channels.Select(p => p.FullSequence).Distinct().Count(), Is.EqualTo(4));
            Assert.That(channels.Select(p => p.PrecursorMz).Distinct().Count(), Is.EqualTo(3)); // two channels share an m/z
        }

        [Test]
        public void TheRQuotedCsvParsesAndIgnoresTheExtraColumn()
        {
            var file = new SpectronautPrecursorReportFile(Fixture("Spectronaut10_quoted_Report.csv"));
            Assert.That(file.Count(), Is.EqualTo(2));
            Assert.That(file.First().FragmentGroupId, Is.EqualTo("_K[Acetyl (K)]K[Acetyl (K)]LLAK[Acetyl D3 (K)]DLR_.2"));
            Assert.That(file.First().Decoy, Is.False);
        }

        [Test]
        public void FlashLfqIsToldWhatIsMissing()
        {
            var pep = new SpectronautPrecursorReportFile(Fixture("SpectronautPrecursor_pep_Report.tsv"));
            var e = Assert.Throws<MzLibException>(() => pep.GetQuantifiableResults());
            Assert.That(e!.Message, Does.Contain("it has no retention time (EG.ApexRT, EG.MeanApexRT or EG.RTEmpirical) and no " +
                "precursor m/z (FG.PrecMz) column."));

            // Spectronaut 10 exported m/z but no retention time
            var fragments = new SpectronautPrecursorReportFile(Fixture("Spectronaut10_fragment_Report.csv"));
            e = Assert.Throws<MzLibException>(() => fragments.GetQuantifiableResults());
            Assert.That(e!.Message, Does.Contain("retention time"));
            Assert.That(e.Message, Does.Not.Contain("FG.PrecMz"));
        }

        /// <summary>A path that does not exist is not a report without the columns FlashLFQ needs.</summary>
        [Test]
        public void AMissingReportIsNotQuantified()
        {
            var file = new SpectronautPrecursorReportFile("missing_Report.tsv");
            var e = Assert.Throws<FileNotFoundException>(() => file.GetQuantifiableResults());
            Assert.That(e!.Message, Does.Contain("missing_Report.tsv"));
            Assert.Throws<FileNotFoundException>(() => file.MakeIdentifications(new List<SpectraFileInfo> { new(@"D:\Data\run1.raw", "A", 0, 0, 0) }));
        }

        /// <summary>Records set in memory come from no file, so there is no header to check their columns against.</summary>
        [Test]
        public void PrecursorsSetInMemoryAreQuantifiedWithoutAFile()
        {
            var precursor = new SpectronautPrecursor { RunName = "run1", PrecursorId = "_PEPTIDEK_.2", PrecursorMz = 500.25, ApexRetentionTime = 12.5 };
            var file = new SpectronautPrecursorReportFile { Results = new List<SpectronautPrecursor> { precursor } };
            Assert.That(file.GetQuantifiableResults().Single(), Is.SameAs(precursor));
        }

        /// <summary>
        /// A report exported with a retention time and m/z reaches FlashLFQ. No deposited export had both, so the report is
        /// written here: a target at q 0.001 with one member and one gene, a target at q 0.2 with a Filtered quantity, and a
        /// decoy at q 0.005 with no protein group.
        /// </summary>
        [Test]
        public void AReportWithRetentionTimeAndMzIsQuantifiedOnEgQvalue()
        {
            string path = Path.Combine(TestContext.CurrentContext.TestDirectory, $"flashlfq_{Guid.NewGuid():N}_Report.tsv");
            File.WriteAllText(path,
                "R.FileName\tPG.ProteinGroups\tPG.Genes\tEG.PrecursorId\tFG.Charge\tFG.PrecMz\tEG.ApexRT\tEG.Qvalue\tEG.PEP\tEG.Cscore\tEG.IsDecoy\tFG.Quantity\r\n" +
                "run1\tP12345\tGENE1\t_PEPTIDEK_.2\t2\t500.25\t12.5\t0.001\t0.01\t3.5\tFalse\t1000\r\n" +
                "run1\tP12345;Q67890\tGENE1;GENE2\t_ELVISLIVESK_.3\t3\t400.5\t20.1\t0.2\t0.6\t0.5\tFalse\tFiltered\r\n" +
                "run1\t\t\t_KEDILSIVLE_.2\t2\t600.3\t30.2\t0.005\t0.05\t1.2\tTrue\t200\r\n");
            var spectraFiles = new List<SpectraFileInfo> { new(@"D:\Data\run1.raw", "A", 0, 0, 0) };
            try
            {
                var file = new SpectronautPrecursorReportFile(path);
                Assert.That(file.Single(r => r.PrecursorId == "_ELVISLIVESK_.3").QuantityState, Is.EqualTo(SpectronautValueState.Filtered));

                List<Identification> identifications = file.MakeIdentifications(spectraFiles);
                Assert.That(identifications, Has.Count.EqualTo(3));

                Identification target = identifications.Single(id => id.ModifiedSequence == "_PEPTIDEK_");
                Assert.That(target.QValue, Is.EqualTo(0.001)); // EG.Qvalue
                Assert.That(target.PsmScore, Is.EqualTo(3.5)); // EG.Cscore
                Assert.That(target.Ms2RetentionTimeInMinutes, Is.EqualTo(12.5));
                Assert.That(target.PrecursorChargeState, Is.EqualTo(2));
                Assert.That(target.MonoisotopicMass, Is.EqualTo(500.25 * 2 - 2 * 1.007276466812).Within(1e-6));
                Assert.That(target.FileInfo.FullFilePathWithExtension, Is.EqualTo(@"D:\Data\run1.raw"));
                Assert.That(target.ProteinGroups.Single().GeneName, Is.EqualTo("GENE1")); // one member, one gene

                // two members and two genes: neither gene is tied to a member. P12345 is the group the first record made,
                // shared, so it keeps GENE1; Q67890 is new and gets no gene.
                Identification twoMembers = identifications.Single(id => id.ModifiedSequence == "_ELVISLIVESK_");
                Assert.That(twoMembers.ProteinGroups.Select(pg => pg.ProteinGroupName), Is.EquivalentTo(new[] { "P12345", "Q67890" }));
                Assert.That(twoMembers.ProteinGroups.Single(pg => pg.ProteinGroupName == "P12345"), Is.SameAs(target.ProteinGroups.Single()));
                Assert.That(twoMembers.ProteinGroups.Single(pg => pg.ProteinGroupName == "Q67890").GeneName, Is.EqualTo(""));

                Identification decoy = identifications.Single(id => id.IsDecoy);
                Assert.That(decoy.UseForProteinQuant, Is.False);
                Assert.That(decoy.ProteinGroups.Single().ProteinGroupName, Is.EqualTo(""));

                // filtered on EG.Qvalue: the q 0.2 target goes, the decoy below 1% stays for match-between-runs
                var kept = file.MakeQuantifiedIdentifications(spectraFiles, out QuantifiedPsmTier? tier);
                Assert.That(tier, Is.EqualTo(QuantifiedPsmTier.QValue));
                Assert.That(kept.Select(id => id.ModifiedSequence), Is.EquivalentTo(new[] { "_PEPTIDEK_", "_KEDILSIVLE_" }));
            }
            finally
            {
                File.Delete(path);
            }
        }

        /// <summary>
        /// Asked for the PEP, a precursor with none has no q-value, not the best possible one: a report without EG.PEP, or
        /// a row that leaves it blank. Written here, as no deposited export has a retention time and m/z.
        /// </summary>
        [Test]
        public void AMissingPepIsNotAQValueOfZero()
        {
            string header = "R.FileName\tEG.PrecursorId\tFG.PrecMz\tEG.ApexRT\tEG.Qvalue\tEG.IsDecoy";
            var rows = new[]
            {
                "run1\t_PEPTIDEK_.2\t500.25\t12.5\t0.001\tFalse",
                "run1\t_ELVISLIVESK_.3\t400.5\t20.1\t0.6\tFalse",
                "run1\t_KEDILSIVLE_.2\t600.3\t30.2\t0.4\tTrue",
            };
            var spectraFiles = new List<SpectraFileInfo> { new(@"D:\Data\run1.raw", "A", 0, 0, 0) };
            string path = Path.Combine(TestContext.CurrentContext.TestDirectory, $"nopep_{Guid.NewGuid():N}_Report.tsv");
            try
            {
                File.WriteAllLines(path, rows.Prepend(header));
                var without = new SpectronautPrecursorReportFile(path).MakeIdentifications(spectraFiles, usePepQValue: true);
                Assert.That(without, Has.Count.EqualTo(3));
                Assert.That(without.Select(id => id.QValue), Is.All.NaN);

                var peps = new[] { "0.02", "", "NaN" };
                File.WriteAllLines(path, rows.Zip(peps, (row, pep) => $"{row}\t{pep}").Prepend(header + "\tEG.PEP"));
                var with = new SpectronautPrecursorReportFile(path).MakeIdentifications(spectraFiles, usePepQValue: true);
                Assert.That(with.Select(id => id.QValue), Is.EqualTo(new[] { 0.02, double.NaN, double.NaN }));
            }
            finally
            {
                File.Delete(path);
            }
        }

        /// <summary>A report with neither EG.PrecursorId nor FG.Id, and no charge, keys its precursors on EG.ModifiedSequence.</summary>
        [Test]
        public void AReportWithOnlyEgModifiedSequenceKeysOnIt()
        {
            string path = Path.Combine(TestContext.CurrentContext.TestDirectory, $"modseq_{Guid.NewGuid():N}_Report.tsv");
            File.WriteAllText(path,
                "R.FileName\tEG.ModifiedSequence\tFG.Quantity\r\n" +
                "run1\t_PEPT[Phospho (STY)]IDE_\t5\r\n" +
                "run1\t_PEPT[Phospho (STY)]IDE_\t5\r\n");
            try
            {
                var file = new SpectronautPrecursorReportFile(path);
                SpectronautPrecursor only = file.Single(); // the repeated row has the same key, so it collapses
                Assert.That(only.PrecursorKey, Is.EqualTo("_PEPT[Phospho (STY)]IDE_."));
                Assert.That(only.ModifiedSequence, Is.EqualTo("_PEPT[Phospho (STY)]IDE_"));
                Assert.That(only.BaseSequence, Is.EqualTo("PEPTIDE"));
                Assert.That(only.PrecursorCharge, Is.Null);
                Assert.That(only.ChargeState, Is.EqualTo(0));
            }
            finally
            {
                File.Delete(path);
            }
        }

        [Test]
        public void RunsMapToSpectraFiles()
        {
            var file = new SpectronautPrecursorReportFile(Fixture("SpectronautPrecursor_pep_Report.tsv"));
            var map = file.FileNameToFilePath(new List<string> { @"D:\data\240320_AKS_SD374566_YN1.raw", @"D:\data\other.raw" });
            Assert.That(map, Has.Count.EqualTo(1));
            Assert.That(map["240320_AKS_SD374566_YN1"], Is.EqualTo(@"D:\data\240320_AKS_SD374566_YN1.raw"));
        }

        [Test]
        public void FactoryBuiltFileReportsSpectronautAndWritingIsNotSupported()
        {
            Assert.That(new SpectronautPrecursorReportFile().Software, Is.EqualTo(Software.Spectronaut));
            var file = FileReader.ReadQuantifiableResultFile(Fixture("SpectronautPrecursor_pep_Report.tsv"));
            Assert.That(file, Is.TypeOf<SpectronautPrecursorReportFile>());
            Assert.Throws<NotSupportedException>(() => ((SpectronautPrecursorReportFile)file).WriteResults("x_Report.tsv"));
        }
    }
}
