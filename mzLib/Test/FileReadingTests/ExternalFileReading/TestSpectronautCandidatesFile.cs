using System;
using System.Collections.Generic;
using System.Diagnostics.CodeAnalysis;
using System.IO;
using System.Linq;
using MzLibUtil;
using NUnit.Framework;
using Readers;

namespace Test.FileReadingTests.ExternalFileReading
{
    /// <summary>
    /// Spectronaut19_candidates.tsv holds 13 rows of the Spectronaut 19.2 candidates table of MSV000096226 (mouse brain,
    /// one comparison, RF / Old, 5,335 protein groups), file order kept:
    /// <list type="bullet">
    /// <item>the first 8 rows;</item>
    /// <item>a group whose Group repeats an id that ProteinGroups lists once (P05784;P05784);</item>
    /// <item>a two-protein group with per-member genes;</item>
    /// <item>a contaminant with NaN UniProtIds and Genes and blank GO columns (P04264);</item>
    /// <item>a blank GO Molecular Function;</item>
    /// <item>the row with the largest q-value.</item>
    /// </list>
    /// Spectronaut_candidates.xls is the first 8 rows of MSV000098115's table, several comparisons, tab text under an
    /// .xls name. Both deposits are CC0 1.0; see SPECTRONAUT_PROVENANCE.md.
    /// </summary>
    [TestFixture]
    [ExcludeFromCodeCoverage]
    internal class TestSpectronautCandidatesFile
    {
        private static string Fixture(string name) =>
            Path.Combine(TestContext.CurrentContext.TestDirectory, "FileReadingTests", "ExternalFileTypes", name);

        private static SpectronautCandidatesFile Table => new(Fixture("Spectronaut19_candidates.tsv"));

        private static string WriteTemporary(string name, string text)
        {
            string path = Path.Combine(TestContext.CurrentContext.TestDirectory, $"{Guid.NewGuid():N}_{name}");
            File.WriteAllText(path, text);
            return path;
        }

        [Test]
        public void LoadsEveryRowWithFileTypeAndSoftware()
        {
            var file = Table;
            Assert.That(file.Count(), Is.EqualTo(13));
            Assert.That(file.FileType, Is.EqualTo(SupportedFileType.SpectronautCandidates));
            Assert.That(file.Software, Is.EqualTo(Software.Spectronaut));
            Assert.That(file.Select(r => r.Comparison).Distinct(), Is.EqualTo(new[] { "RF / Old" }));
        }

        [Test]
        public void FactoryBuiltFileReportsSpectronaut()
        {
            Assert.That(new SpectronautCandidatesFile().Software, Is.EqualTo(Software.Spectronaut));
            var read = FileReader.ReadResultFile(Fixture("Spectronaut19_candidates.tsv"));
            Assert.That(read, Is.TypeOf<SpectronautCandidatesFile>());
            Assert.That(((SpectronautCandidatesFile)read).Software, Is.EqualTo(Software.Spectronaut));
        }

        [Test]
        public void FirstRowFieldByField()
        {
            SpectronautCandidate first = Table.First();
            Assert.That(first.Comparison, Is.EqualTo("RF / Old"));
            Assert.That(first.Group, Is.EqualTo("Q05793"));
            Assert.That(first.ProteinGroups, Is.EqualTo("Q05793"));
            Assert.That(first.AvgLog2Ratio, Is.EqualTo(-0.48305434066758607));
            Assert.That(first.AbsoluteAvgLog2Ratio, Is.EqualTo(0.48305434066758607));
            Assert.That(first.PValue, Is.EqualTo(2.342452019386434E-27));
            Assert.That(first.QValue, Is.EqualTo(9.711806072376156E-24));
            Assert.That(first.NumberOfRatios, Is.EqualTo(760));
            Assert.That(first.UniProtIds, Is.EqualTo("Q05793"));
            Assert.That(first.Genes, Is.EqualTo("Hspg2"));
            Assert.That(first.ProteinDescriptions, Is.EqualTo("Basement membrane-specific heparan sulfate proteoglycan core protein"));
            Assert.That(first.ProteinNames, Is.EqualTo("PGBM_MOUSE"));
            Assert.That(first.UniqueTotalPeptides, Is.EqualTo(61));
            Assert.That(first.PercentChange, Is.EqualTo(-28.453868911942426));
            Assert.That(first.Ratio, Is.EqualTo(0.7154613108805757));
            Assert.That(first.ConditionNumerator, Is.EqualTo("RF"));
            Assert.That(first.ConditionDenominator, Is.EqualTo("Old"));
            Assert.That(first.GoCellularComponent, Does.StartWith("extracellular region,proteinaceous extracellular matrix,"));
            Assert.That(first.GoMolecularFunction, Does.StartWith("protease binding,calcium ion binding"));
            Assert.That(first.GoBiologicalProcess, Does.StartWith("angiogenesis,endochondral ossification"));
            Assert.That(first.Members, Is.EqualTo(new[] { "Q05793" }));
            // the ratio is the numerator over the denominator, and the log ratio its log
            Assert.That(Math.Log2(first.Ratio!.Value), Is.EqualTo(first.AvgLog2Ratio!.Value).Within(1e-12));
        }

        [Test]
        public void LastRowFieldByField()
        {
            SpectronautCandidate last = Table.Last();
            Assert.That(last.Group, Is.EqualTo("Q9CY18"));
            Assert.That(last.PValue, Is.EqualTo(0.999939873287937));
            Assert.That(last.QValue, Is.EqualTo(0.7770854198035213));
            Assert.That(last.Genes, Is.EqualTo("Snx7"));
            Assert.That(last.UniqueTotalPeptides, Is.EqualTo(4));
        }

        [Test]
        public void ListsAreAttributedOnlyWhenTheyCanBe()
        {
            var rows = Table.ToList();

            var pair = rows.Single(r => r.Group == "P0C0S6;Q3THW5");
            Assert.That(pair.Members, Is.EqualTo(new[] { "P0C0S6", "Q3THW5" }));
            Assert.That(pair.PerMember(pair.Genes), Is.EqualTo(new[] { "H2afz", "H2afv" }));

            // Group repeats an id; ProteinGroups and Members hold it once
            var repeated = rows.Single(r => r.Group == "P05784;P05784");
            Assert.That(repeated.ProteinGroups, Is.EqualTo("P05784"));
            Assert.That(repeated.Members, Is.EqualTo(new[] { "P05784" }));

            // a contaminant: NaN UniProtIds and Genes, blank GO
            var contaminant = rows.Single(r => r.Group == "P04264");
            Assert.That(contaminant.Genes, Is.EqualTo("NaN"));
            Assert.That(contaminant.PerMember(contaminant.Genes), Is.Null);
            Assert.That(contaminant.GoCellularComponent, Is.Null.Or.Empty);
        }

        [Test]
        public void TheXlsVariantWithSeveralComparisonsReadsAsTabText()
        {
            Assert.That(Fixture("Spectronaut_candidates.xls").ParseFileType(), Is.EqualTo(SupportedFileType.SpectronautCandidates));
            var file = new SpectronautCandidatesFile(Fixture("Spectronaut_candidates.xls"));
            Assert.That(file.Count(), Is.EqualTo(8));
            Assert.That(file.Select(r => r.Comparison).Distinct().Count(), Is.EqualTo(5));
            var first = file.First();
            Assert.That(first.Comparison, Is.EqualTo("YDD / YN"));
            Assert.That(first.ConditionNumerator, Is.EqualTo("YDD"));
            Assert.That(first.ConditionDenominator, Is.EqualTo("YN"));
            Assert.That(first.QValue, Is.EqualTo(4.5203984088539764E-172));
        }

        /// <summary>The table is recognized by its header under any name, and other Spectronaut readers refuse it.</summary>
        [Test]
        public void DetectedByItsHeaderAndRefusedByTheReportReaders()
        {
            string path = WriteTemporary("renamed.tsv", File.ReadAllText(Fixture("Spectronaut19_candidates.tsv")));
            try
            {
                Assert.That(path.ParseFileType(), Is.EqualTo(SupportedFileType.SpectronautCandidates));
                var e = Assert.Throws<MzLibException>(() => new SpectronautProteinGroupReportFile(path).LoadResults());
                Assert.That(e!.Message, Does.Contain("its header is that of a candidates table"));
            }
            finally
            {
                File.Delete(path);
            }

            var report = Assert.Throws<MzLibException>(() => new SpectronautCandidatesFile(Fixture("Spectronaut19_PG_Report.tsv")).LoadResults());
            Assert.That(report!.Message, Does.Contain("is not a Spectronaut candidates table"));
        }

        [Test]
        public void ACommaVariantIsReadToo()
        {
            string path = WriteTemporary("candidates.csv",
                "Comparison (group1/group2),Group,AVG Log2 Ratio,Pvalue,Qvalue\r\n" +
                "\"A / B\",P1,1.5,0.001,0.01\r\n");
            try
            {
                Assert.That(path.ParseFileType(), Is.EqualTo(SupportedFileType.SpectronautCandidates));
                var only = new SpectronautCandidatesFile(path).Single();
                Assert.That(only.Comparison, Is.EqualTo("A / B"));
                Assert.That(only.AvgLog2Ratio, Is.EqualTo(1.5));
                Assert.That(only.ProteinGroups, Is.Null);
                Assert.That(only.Members, Is.EqualTo(new[] { "P1" }));
            }
            finally
            {
                File.Delete(path);
            }
        }

        [TestCase("Group", "Group")]
        [TestCase("Pvalue", "Pvalue")]
        public void AMissingCoreColumnThrowsMzLibExceptionNamingIt(string dropped, string named)
        {
            var columns = new List<string> { "Comparison (group1/group2)", "Group", "AVG Log2 Ratio", "Pvalue", "Qvalue" };
            columns.Remove(dropped);
            string path = WriteTemporary("missing_candidates.tsv", string.Join("\t", columns) + "\r\n" + string.Join("\t", columns.Select(_ => "1")) + "\r\n");
            try
            {
                var e = Assert.Throws<MzLibException>(() => new SpectronautCandidatesFile(path).LoadResults());
                Assert.That(e!.Message, Does.Contain($"has no {named} column").And.Contain(path));
            }
            finally
            {
                File.Delete(path);
            }
        }

        /// <summary>Both columns are required, so the message must not read as if either would do.</summary>
        [Test]
        public void TwoMissingCoreColumnsAreBothRequired()
        {
            string path = WriteTemporary("missing_two_candidates.tsv",
                "Comparison (group1/group2)\tAVG Log2 Ratio\tQvalue\r\nA / B\t1\t0.5\r\n");
            try
            {
                var e = Assert.Throws<MzLibException>(() => new SpectronautCandidatesFile(path).LoadResults());
                Assert.That(e!.Message, Does.Contain("has no Group and no Pvalue column"));
            }
            finally
            {
                File.Delete(path);
            }
        }

        /// <summary>
        /// Spectronaut corrects over all comparisons together by default: q/p times the p-value rank is one constant over
        /// the whole table, and is not when ranked within each comparison. This is what QValue's doc says.
        /// </summary>
        [Test]
        public void TheQValueIsCorrectedOverAllComparisonsTogether()
        {
            static double[] Tests(IEnumerable<SpectronautCandidate> rows) => rows.OrderBy(r => r.PValue)
                .Select((r, i) => r.QValue!.Value / r.PValue!.Value * (i + 1)).ToArray();

            var rows = new SpectronautCandidatesFile(Fixture("Spectronaut_candidates.xls")).ToList();
            Assert.That(Tests(rows), Is.All.EqualTo(31906).Within(1e-6));
            Assert.That(rows.GroupBy(r => r.Comparison).SelectMany(Tests).Min(), Is.LessThan(4000));
        }

        /// <summary>A PTM-level table: two modifications of one residue, whose Group cells differ only by an index.</summary>
        [Test]
        public void ThePtmLevelTableNamesItsModification()
        {
            string path = WriteTemporary("ptm_candidates.tsv",
                "Comparison (group1/group2)\tGroup\tProteinGroups\tPTM.ModificationTitle\tAVG Log2 Ratio\tPvalue\tQvalue\r\n" +
                "A / B\tP01584_K171_M1_17\tP01584\tGlyGly (K)\t1\t0.01\t0.02\r\n" +
                "A / B\tP01584_K171_M1_0\tP01584\tAcetyl (K)\t2\t0.02\t0.02\r\n");
            try
            {
                Assert.That(path.ParseFileType(), Is.EqualTo(SupportedFileType.SpectronautCandidates));
                var rows = new SpectronautCandidatesFile(path).ToList();
                Assert.That(rows.Select(r => r.ModificationTitle), Is.EqualTo(new[] { "GlyGly (K)", "Acetyl (K)" }));
                Assert.That(rows[0].Members, Is.EqualTo(new[] { "P01584" }));
            }
            finally
            {
                File.Delete(path);
            }

            Assert.That(Table.Select(r => r.ModificationTitle), Is.All.Null); // a protein-level table has no such column
        }

        /// <summary>A blank or NaN ProteinGroups cell falls back to Group, as an absent column does.</summary>
        [TestCase("")]
        [TestCase("NaN")]
        public void MembersFallBackToGroupWhenProteinGroupsHoldsNoValue(string proteinGroups)
        {
            string path = WriteTemporary("no_protein_groups_candidates.tsv",
                "Comparison (group1/group2)\tGroup\tProteinGroups\tGenes\tAVG Log2 Ratio\tPvalue\tQvalue\r\n" +
                $"A / B\tP1;P2\t{proteinGroups}\tG1;G2\t1\t0.01\t0.02\r\n");
            try
            {
                var only = new SpectronautCandidatesFile(path).Single();
                Assert.That(only.Members, Is.EqualTo(new[] { "P1", "P2" }));
                Assert.That(only.PerMember(only.Genes), Is.EqualTo(new[] { "G1", "G2" }));
            }
            finally
            {
                File.Delete(path);
            }
        }

        [TestCase("AVG Log2 Ratio", "up")]
        [TestCase("# of Ratios", "many")]
        public void ACorruptValueThrowsMzLibExceptionNamingTheFile(string column, string value)
        {
            var cells = new List<(string Column, string Value)>
                { ("Comparison (group1/group2)", "A / B"), ("Group", "P1"), ("AVG Log2 Ratio", "1"), ("Pvalue", "0.5"), ("Qvalue", "0.5") };
            cells.RemoveAll(cell => cell.Column == column);
            cells.Add((column, value));
            string path = WriteTemporary("corrupt_candidates.tsv",
                string.Join("\t", cells.Select(c => c.Column)) + "\r\n" + string.Join("\t", cells.Select(c => c.Value)) + "\r\n");
            try
            {
                var e = Assert.Throws<MzLibException>(() => new SpectronautCandidatesFile(path).LoadResults());
                Assert.That(e!.Message, Does.Contain(path));
            }
            finally
            {
                File.Delete(path);
            }
        }

        [Test]
        public void ANaNStatisticIsNull()
        {
            string path = WriteTemporary("nan_candidates.tsv",
                "Comparison (group1/group2)\tGroup\tAVG Log2 Ratio\tPvalue\tQvalue\t# Unique Total Peptides\r\n" +
                "A / B\tP1\tNaN\tNaN\t\tNaN\r\n");
            try
            {
                var only = new SpectronautCandidatesFile(path).Single();
                Assert.That(only.AvgLog2Ratio, Is.Null);
                Assert.That(only.PValue, Is.Null);
                Assert.That(only.QValue, Is.Null);
                Assert.That(only.UniqueTotalPeptides, Is.Null);
            }
            finally
            {
                File.Delete(path);
            }
        }

        [Test]
        public void AMissingFileThrowsFileNotFound()
        {
            var file = new SpectronautCandidatesFile(Fixture("no_such_candidates.tsv"));
            var e = Assert.Throws<FileNotFoundException>(() => file.LoadResults());
            Assert.That(e!.FileName, Does.EndWith("no_such_candidates.tsv"));
        }

        [Test]
        public void AnEmptyFileThrowsMzLibException()
        {
            string path = WriteTemporary("empty_candidates.tsv", "");
            try
            {
                Assert.That(Assert.Throws<MzLibException>(() => new SpectronautCandidatesFile(path).LoadResults())!.Message,
                    Does.Contain("is empty"));
            }
            finally
            {
                File.Delete(path);
            }
        }

        [Test]
        public void WritingIsNotSupported()
        {
            Assert.Throws<NotSupportedException>(() => Table.WriteResults("anything_candidates.tsv"));
        }
    }
}
