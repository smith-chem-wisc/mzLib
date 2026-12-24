using System;
using System.Collections.Generic;
using System.Diagnostics.CodeAnalysis;
using System.IO;
using System.Linq;
using FlashLFQ;
using MassSpectrometry;
using MzLibUtil;
using NUnit.Framework;
using Readers;

namespace Test.FileReadingTests.ExternalFileReading
{
    /// <summary>
    /// MaxQuant's msms.txt and evidence.txt. Three fixture pairs, cut from CC0 PRIDE deposits, whole CRLF lines, by
    /// tools/cut_maxquant_fixtures.py in the readers project (MAXQUANT_PROVENANCE.md). Each evidence fixture holds the rows
    /// its msms fixture links to:
    /// <list type="bullet">
    /// <item>MaxQuant 2.1.0.0, PXD064681: decoys (Reverse +, empty Proteins), a contaminant whose first protein is not
    /// CON__, TMT columns, six raw files;</item>
    /// <item>MaxQuant 2.6.5.0, PXD058611: msms.txt's Contaminant column (new in 2.6.5.0), a MULTI-SECPEP row, match-between-runs
    /// evidence rows (MULTI-MATCH and MULTI-MATCH-MSMS) with no MS/MS IDs, raw files named by numbers;</item>
    /// <item>MaxQuant 1.5.1.2, PXD036532: the older spellings (Precursor Full ScanNumber, Mass Error [ppm]), two-letter
    /// modification tokens (<c>_(ac)AAAATGLR_</c>), no Contaminant column in msms.txt.</item>
    /// </list>
    /// </summary>
    [TestFixture]
    [ExcludeFromCodeCoverage]
    internal class TestMaxQuantTables
    {
        private const string Msms21 = "MaxQuant2.1.0.0_PXD064681_msms.txt";
        private const string Evidence21 = "MaxQuant2.1.0.0_PXD064681_evidence.txt";
        private const string Msms26 = "MaxQuant2.6.5.0_PXD058611_msms.txt";
        private const string Evidence26 = "MaxQuant2.6.5.0_PXD058611_evidence.txt";
        private const string Msms15 = "MaxQuant1.5.1.2_PXD036532_msms.txt";
        private const string Evidence15 = "MaxQuant1.5.1.2_PXD036532_evidence.txt";

        private static string Fixture(string name) =>
            Path.Combine(TestContext.CurrentContext.TestDirectory, "FileReadingTests", "ExternalFileTypes", "MaxQuant", name);

        private string _outputDirectory;

        [OneTimeSetUp]
        public void OneTimeSetUp()
        {
            _outputDirectory = Path.Combine(TestContext.CurrentContext.TestDirectory, "MaxQuantTableTests");
            Directory.CreateDirectory(_outputDirectory);
        }

        [OneTimeTearDown]
        public void OneTimeTearDown()
        {
            if (Directory.Exists(_outputDirectory))
            {
                Directory.Delete(_outputDirectory, true);
            }
        }

        private string Write(string name, string text)
        {
            string path = Path.Combine(_outputDirectory, name);
            File.WriteAllText(path, text);
            return path;
        }

        [TestCase(Msms21, 17)]
        [TestCase(Msms26, 11)]
        [TestCase(Msms15, 10)]
        public void EveryMsmsRowIsRead(string name, int rows)
        {
            var file = new MaxQuantMsmsFile(Fixture(name));
            Assert.That(file.Count(), Is.EqualTo(rows));
            Assert.That(file.FileType, Is.EqualTo(SupportedFileType.MaxQuantMsms));
            Assert.That(file.Software, Is.EqualTo(Software.MaxQuant));
            Assert.That(file.EnumerateRecords().Count(), Is.EqualTo(rows));
        }

        [TestCase(Evidence21, 18)]
        [TestCase(Evidence26, 12)]
        [TestCase(Evidence15, 11)]
        public void EveryEvidenceRowIsRead(string name, int rows)
        {
            var file = new MaxQuantEvidenceFile(Fixture(name));
            Assert.That(file.Count(), Is.EqualTo(rows));
            Assert.That(file.FileType, Is.EqualTo(SupportedFileType.MaxQuantEvidence));
            Assert.That(file.Software, Is.EqualTo(Software.MaxQuant));
            Assert.That(file.EnumerateRecords().Count(), Is.EqualTo(rows));
        }

        [Test]
        public void TheFactoryBuildsEachReaderWithItsSoftware()
        {
            Assert.That(new MaxQuantMsmsFile().Software, Is.EqualTo(Software.MaxQuant));
            Assert.That(new MaxQuantEvidenceFile().Software, Is.EqualTo(Software.MaxQuant));
            Assert.That(FileReader.ReadResultFile(Fixture(Msms21)), Is.TypeOf<MaxQuantMsmsFile>());
            Assert.That(FileReader.ReadResultFile(Fixture(Evidence21)), Is.TypeOf<MaxQuantEvidenceFile>());
        }

        /// <summary>Authors rename MaxQuant's tables in deposits, so they are told apart by their headers, not their names.</summary>
        [TestCase(Msms15, SupportedFileType.MaxQuantMsms)]
        [TestCase(Evidence15, SupportedFileType.MaxQuantEvidence)]
        [TestCase(Msms26, SupportedFileType.MaxQuantMsms)]
        [TestCase(Evidence26, SupportedFileType.MaxQuantEvidence)]
        public void EachTableIsDetectedByItsHeaderUnderAnyName(string name, SupportedFileType expected)
        {
            Assert.That(Fixture(name).ParseFileType(), Is.EqualTo(expected));
            string renamed = Write("renamed_" + expected + ".txt", File.ReadAllText(Fixture(name)));
            Assert.That(renamed.ParseFileType(), Is.EqualTo(expected));
        }

        [Test]
        public void EachReaderRefusesTheOtherTable()
        {
            var e = Assert.Throws<MzLibException>(() => new MaxQuantMsmsFile(Fixture(Evidence21)).LoadResults());
            Assert.That(e!.Message, Does.Contain("is not a MaxQuant msms.txt: its header is that of a MaxQuant evidence.txt"));
            e = Assert.Throws<MzLibException>(() => new MaxQuantEvidenceFile(Fixture(Msms21)).LoadResults());
            Assert.That(e!.Message, Does.Contain("is not a MaxQuant evidence.txt: its header is that of a MaxQuant msms.txt"));
        }

        [Test]
        public void TheFirstMsmsRowReadsFieldByField()
        {
            MaxQuantMsms first = new MaxQuantMsmsFile(Fixture(Msms21)).First();
            Assert.That(first.Id, Is.EqualTo(0));
            Assert.That(first.RawFile, Is.EqualTo("221102_P-470-VL_043"));
            Assert.That(first.ScanNumber, Is.EqualTo(43483));
            Assert.That(first.ScanIndex, Is.EqualTo(18670));
            Assert.That(first.BaseSequence, Is.EqualTo("AAAEVNQEYGLDPK"));
            Assert.That(first.ModifiedSequence, Is.EqualTo("_AAAEVNQEYGLDPK_"));
            Assert.That(first.Modifications, Is.EqualTo("Unmodified"));
            Assert.That(first.Proteins, Is.EqualTo("P97807"));
            Assert.That(first.Accessions, Is.EqualTo(new[] { "P97807" }));
            Assert.That(first.GeneNames, Is.EqualTo("Fh"));
            Assert.That(first.Type, Is.EqualTo("MULTI-MSMS"));
            Assert.That(first.Fragmentation, Is.EqualTo("CID"));
            Assert.That(first.MassAnalyzer, Is.EqualTo("ITMS"));
            Assert.That(first.Charge, Is.EqualTo(3));
            Assert.That(first.MassToCharge, Is.EqualTo(502.24746));
            Assert.That(first.Mass, Is.EqualTo(1503.7205));
            Assert.That(first.RetentionTime, Is.EqualTo(83.402));
            Assert.That(first.Pep, Is.EqualTo(0.00051806));
            Assert.That(first.Score, Is.EqualTo(115.83));
            Assert.That(first.DeltaScore, Is.EqualTo(78.213));
            Assert.That(first.PrecursorFullScanNumber, Is.EqualTo(43451));
            Assert.That(first.NumberOfMatches, Is.EqualTo(28));
            Assert.That(first.EvidenceId, Is.EqualTo(0));
            Assert.That(first.ProteinGroupIds, Is.EqualTo("1067"));
            Assert.That(first.IsDecoy, Is.False);
            Assert.That(first.IsContaminant, Is.False);
            Assert.That(first.MassErrorDa, Is.Not.Null);
            Assert.That(first.PrecursorIntensity, Is.Not.Null);
            Assert.That(first.PrecursorIntensityFraction, Is.Not.Null);
        }

        /// <summary>MaxQuant 1.5.1.2's spellings read under the same properties: Precursor Full ScanNumber, Mass Error [ppm].</summary>
        [Test]
        public void TheOlderSpellingsReadUnderTheSameProperties()
        {
            var rows = new MaxQuantMsmsFile(Fixture(Msms15)).ToList();
            var first = rows[0];
            Assert.That(first.RawFile, Is.EqualTo("1806_AT_U_423"));
            Assert.That(first.ScanNumber, Is.EqualTo(10221));
            Assert.That(first.PrecursorFullScanNumber, Is.EqualTo(-1));
            Assert.That(first.MassErrorPpm, Is.EqualTo(0.090808));
            Assert.That(first.Fragmentation, Is.EqualTo("HCD"));
            // msms.txt has no contaminant column before 2.6.5.0
            Assert.That(rows.Select(r => r.IsContaminant), Is.All.False);
            // the two-letter tokens of MaxQuant up to 1.6.6 are kept as written
            Assert.That(rows.Last().ModifiedSequence, Is.EqualTo("_(ac)AAAATGLR_"));
            Assert.That(rows.Last().Modifications, Is.EqualTo("Acetyl (Protein N-term)"));
        }

        /// <summary>From MaxQuant 1.5.3.30 a decoy's Proteins is empty: the Reverse flag is what marks it.</summary>
        [Test]
        public void DecoysAreReadFromTheReverseFlag()
        {
            var msms = new MaxQuantMsmsFile(Fixture(Msms21)).ToList();
            var decoys = msms.Where(r => r.IsDecoy).ToList();
            Assert.That(decoys.Select(r => r.BaseSequence), Is.EqualTo(new[] { "AHISLSDVNMVIIK", "AQMMSIGSNGK", "CELELISK" }));
            Assert.That(decoys.Select(r => r.Accessions.Count), Is.All.EqualTo(0));

            var evidence = new MaxQuantEvidenceFile(Fixture(Evidence21)).ToList();
            var decoyEvidence = evidence.Single(r => r.Id == 2510);
            Assert.That(decoyEvidence.IsDecoy, Is.True);
            Assert.That(decoyEvidence.Proteins, Is.Empty);
            Assert.That(decoyEvidence.LeadingProteins, Is.EqualTo("REV__A2AHC3"));
            Assert.That(decoyEvidence.ProteinGroupInfos.Single().proteinAccessions, Is.EqualTo("REV__A2AHC3"));
        }

        [Test]
        public void ContaminantsAreReadFromTheirFlag()
        {
            // msms.txt has a Contaminant column from MaxQuant 2.6.5.0
            var msms26 = new MaxQuantMsmsFile(Fixture(Msms26)).ToList();
            Assert.That(msms26.Count(r => r.IsContaminant), Is.EqualTo(2));
            Assert.That(msms26.Where(r => r.IsContaminant).Select(r => r.Proteins), Is.All.StartWith("CON__"));

            // the flag can be set with CON__ elsewhere than first in the list
            var contaminant = new MaxQuantEvidenceFile(Fixture(Evidence21)).Single(r => r.Id == 28);
            Assert.That(contaminant.IsContaminant, Is.True);
            Assert.That(contaminant.Proteins, Does.StartWith("Q6IRU2;CON__Q3SX28"));
            Assert.That(contaminant.LeadingRazorProtein, Is.EqualTo("P58771"));
        }

        /// <summary>msms.txt's Evidence ID names the evidence row, whose MS/MS IDs list the msms rows back; both agree on
        /// raw file, sequence and charge.</summary>
        [TestCase(Msms21, Evidence21)]
        [TestCase(Msms26, Evidence26)]
        [TestCase(Msms15, Evidence15)]
        public void MsmsRowsAndEvidenceRowsLinkBothWays(string msmsName, string evidenceName)
        {
            var evidence = new MaxQuantEvidenceFile(Fixture(evidenceName)).ToDictionary(r => r.Id!.Value);
            foreach (var psm in new MaxQuantMsmsFile(Fixture(msmsName)))
            {
                var feature = evidence[psm.EvidenceId!.Value];
                Assert.That(feature.MsmsIdList, Does.Contain(psm.Id));
                Assert.That((feature.RawFile, feature.BaseSequence, feature.Charge), Is.EqualTo((psm.RawFile, psm.BaseSequence, psm.Charge)));
            }
        }

        [Test]
        public void TheFirstEvidenceRowReadsFieldByField()
        {
            MaxQuantEvidence first = new MaxQuantEvidenceFile(Fixture(Evidence21)).First();
            Assert.That(first.Id, Is.EqualTo(0));
            Assert.That(first.RawFile, Is.EqualTo("221102_P-470-VL_043"));
            Assert.That(first.FileName, Is.EqualTo("221102_P-470-VL_043"));
            Assert.That(first.BaseSequence, Is.EqualTo("AAAEVNQEYGLDPK"));
            Assert.That(first.FullSequence, Is.EqualTo("_AAAEVNQEYGLDPK_"));
            Assert.That(first.LeadingRazorProtein, Is.EqualTo("P97807"));
            Assert.That(first.Fraction, Is.EqualTo(6));
            Assert.That(first.Experiment, Is.Null); // this TMT search set fractions, not experiments
            Assert.That(first.Charge, Is.EqualTo(3));
            Assert.That(first.ChargeState, Is.EqualTo(3));
            Assert.That(first.Mass, Is.EqualTo(1503.72054));
            Assert.That(first.MonoisotopicMass, Is.EqualTo(1503.72054));
            Assert.That(first.RetentionTimeMinutes, Is.EqualTo(83.394));
            Assert.That(first.RetentionTime, Is.EqualTo(83.394));
            Assert.That(first.CalibratedRetentionTime, Is.EqualTo(83.394));
            Assert.That(first.Pep, Is.EqualTo(0.00051806));
            Assert.That(first.Score, Is.EqualTo(115.83));
            Assert.That(first.Intensity, Is.EqualTo(402290000));
            Assert.That(first.MsmsIds, Is.EqualTo("0"));
            Assert.That(first.BestMsms, Is.EqualTo(0));
            Assert.That(first.MsmsCount, Is.EqualTo(1));
            Assert.That(first.ProteinGroupInfos, Is.EqualTo(new List<(string, string, string)> { ("P97807", "Fh", "") }));
            Assert.That(first.IsMatchBetweenRuns, Is.False);
        }

        [Test]
        public void ExperimentsAndManyProteinsReadAsWritten()
        {
            var first = new MaxQuantEvidenceFile(Fixture(Evidence26)).First();
            Assert.That(first.RawFile, Is.EqualTo("184"));
            Assert.That(first.Experiment, Is.EqualTo("1"));
            Assert.That(first.ModifiedSequence, Is.EqualTo("_(Acetyl (Protein N-term))AAAAAAAAAAGAAGGR_"));
            // three proteins and one gene: the gene is not given to any of them
            Assert.That(first.ProteinGroupInfos.Select(p => p.proteinAccessions), Is.EqualTo(new[] { "Q8CCS6", "G3UY42", "G3UX74" }));
            Assert.That(first.ProteinGroupInfos.Select(p => p.geneName), Is.All.Empty);
        }

        /// <summary>MaxQuant's own match-between-runs rows carry no MS/MS: they are read, but not handed to FlashLFQ.</summary>
        [Test]
        public void MatchBetweenRunsRowsAreReadButNotQuantified()
        {
            var file = new MaxQuantEvidenceFile(Fixture(Evidence26));
            var matches = file.Where(r => r.IsMatchBetweenRuns).ToList();
            Assert.That(matches.Select(r => r.Type), Is.EqualTo(new[] { "MULTI-MATCH", "MULTI-MATCH", "MULTI-MATCH", "MULTI-MATCH-MSMS" }));
            Assert.That(matches.Select(r => r.MsmsIdList.Count), Is.All.EqualTo(0));
            Assert.That(matches.Select(r => r.MatchScore), Is.All.Not.Null);
            Assert.That(matches.Select(r => r.MatchTimeDifference), Is.All.Not.Null);
            Assert.That(file.GetQuantifiableResults().Count(), Is.EqualTo(file.Count() - 4));
        }

        /// <summary>
        /// evidence.txt reports no q-value, so FlashLFQ is given the one its PEPs imply. The nine identified rows of the
        /// 1.5.1.2 fixture have PEPs up to 0.019579, two of them above 0.01, and a mean of 0.0044, so all nine are kept.
        /// </summary>
        [Test]
        public void FlashLfqTakesTheQValueThePepsImply()
        {
            var file = new MaxQuantEvidenceFile(Fixture(Evidence15));
            var spectraFiles = SpectraFiles(file);
            var identified = file.Where(r => !r.IsMatchBetweenRuns).ToList();
            Assert.That(identified.Count(r => r.Pep >= 0.01), Is.EqualTo(2));

            List<Identification> identifications = file.MakeIdentifications(spectraFiles);

            Assert.That(identifications, Has.Count.EqualTo(9));
            Identification worst = identifications.First(id => id.ModifiedSequence == "_AAAALLAAVDR_");
            Assert.That(worst.QValue, Is.EqualTo(identified.Average(r => r.Pep!.Value)).Within(1e-12));
            Assert.That(worst.PsmScore, Is.EqualTo(25.238));
            Assert.That(worst.Ms2RetentionTimeInMinutes, Is.EqualTo(25.015));
            Assert.That(worst.FileInfo.FullFilePathWithExtension, Is.EqualTo(@"D:\Data\1806_AT_U_423.raw"));
            // a PEP q-value too, so usePepQValue gives the same value
            Assert.That(file.MakeIdentifications(spectraFiles, usePepQValue: true).Select(id => id.QValue),
                Is.EqualTo(identifications.Select(id => id.QValue)));

            Assert.That(file.MakeQuantifiedIdentifications(spectraFiles, out _), Has.Count.EqualTo(9));
            Assert.That(file.FileNameToFilePath(spectraFiles.Select(s => s.FullFilePathWithExtension).ToList()),
                Has.Count.EqualTo(spectraFiles.Count));
        }

        /// <summary>
        /// The implied q-value is the mean PEP of the targets at or below the row's PEP. Tied rows share it, a decoy takes it
        /// without adding to it, and a row with no PEP or no spectrum has none. Streamed rows have none either.
        /// </summary>
        [Test]
        public void ThePepQValueIsTheRunningMeanOfTheTargetPeps()
        {
            string path = Write("pep_evidence.txt", EvidenceHeader + "\tPEP\tReverse\r\n" +
                EvidenceRow("MULTI-MSMS", "0") + "\t0.03\t\r\n" +
                EvidenceRow("MULTI-MSMS", "1") + "\t0.001\t\r\n" +
                EvidenceRow("MULTI-MSMS", "2") + "\t0.02\t+\r\n" +
                EvidenceRow("MULTI-MSMS", "3") + "\t0.002\t\r\n" +
                EvidenceRow("MULTI-MSMS", "4") + "\t0.03\t\r\n" +
                EvidenceRow("MULTI-MSMS", "5") + "\tNaN\t\r\n" +
                EvidenceRow("MULTI-MATCH", "") + "\t0.5\t\r\n" +
                EvidenceRow("MULTI-MSMS", "6") + "\t0.0005\t+\r\n");
            var file = new MaxQuantEvidenceFile(path);

            double?[] expected = { 0.01575, 0.001, 0.0015, 0.0015, 0.01575, null, null, 0.0005 };
            var actual = file.Select(r => r.PepQValue).ToArray();
            Assert.That(actual, Has.Length.EqualTo(expected.Length));
            for (int i = 0; i < expected.Length; i++)
            {
                if (expected[i] is null)
                    Assert.That(actual[i], Is.Null, $"row {i}");
                else
                    Assert.That(actual[i], Is.EqualTo(expected[i]!.Value).Within(1e-12), $"row {i}");
            }
            Assert.That(file.EnumerateRecords().Select(r => r.PepQValue), Is.All.Null);

            // the row with no PEP reaches FlashLFQ, but passes no threshold
            var identifications = file.MakeIdentifications(SpectraFiles(file));
            Assert.That(identifications.Count(id => double.IsNaN(id.QValue)), Is.EqualTo(1));
            Assert.That(file.MakeQuantifiedIdentifications(SpectraFiles(file), out _), Has.Count.EqualTo(4));
        }

        /// <summary>
        /// MaxQuant writes a labeled peptide's mass without its label (the TMTpro fixture's first row is 608.4 Da light), so
        /// FlashLFQ would look for the wrong ions. The table still reads; only the hand-over to FlashLFQ is refused.
        /// </summary>
        [Test]
        public void ALabeledTableIsReadButRefusedForFlashLfq()
        {
            var tmt = new MaxQuantEvidenceFile(Fixture(Evidence21));
            Assert.That(tmt.Count(), Is.EqualTo(18));
            var e = Assert.Throws<MzLibException>(() => tmt.GetQuantifiableResults());
            Assert.That(e!.Message, Does.Contain("is from a labeled search").And.Contain("reporter intensity").And.Contain(tmt.FilePath));
            Assert.Throws<MzLibException>(() => tmt.MakeIdentifications(SpectraFiles(tmt)));

            foreach (string column in new[] { "Ratio H/L", "Ratio M/L normalized" })
            {
                string path = Write("silac_evidence.txt", EvidenceHeader + $"\t{column}\r\n" + EvidenceRow("MULTI-MSMS", "0") + "\t1.5\r\n");
                e = Assert.Throws<MzLibException>(() => new MaxQuantEvidenceFile(path).GetQuantifiableResults());
                Assert.That(e!.Message, Does.Contain(column.ToLowerInvariant()));
            }

            // records set in memory have no header to check
            var inMemory = new MaxQuantEvidenceFile { Results = tmt.Results };
            Assert.That(inMemory.GetQuantifiableResults().Count(), Is.EqualTo(18));
        }

        /// <summary>MaxQuant prefixes a timsTOF run's types with TIMS-, and 1.1.1.25 named its transfers SILAC-MATCH.</summary>
        [TestCase("TIMS-MULTI-MATCH", true)]
        [TestCase("SILAC-MATCH", true)]
        [TestCase("MULTI-MATCH-MSMS", true)]
        [TestCase("TIMS-MULTI-MSMS", false)]
        [TestCase("SILAC-MSMS", false)]
        [TestCase("ISO-MSMS", false)]
        [TestCase("MULTI-SECPEP", false)]
        public void EveryMatchTypeIsAMatchBetweenRuns(string type, bool isMatch)
        {
            string path = Write($"{type}_evidence.txt", EvidenceHeader + "\r\n" + EvidenceRow(type, isMatch ? "" : "0") + "\r\n");
            var file = new MaxQuantEvidenceFile(path);
            Assert.That(file.Single().IsMatchBetweenRuns, Is.EqualTo(isMatch));
            Assert.That(file.GetQuantifiableResults().Count(), Is.EqualTo(isMatch ? 0 : 1));
        }

        /// <summary>A bad id fails the read, naming the file, not a later access to MsmsIdList.</summary>
        [TestCase("1;x2")]
        [TestCase("99999999999")]
        public void AnMsmsIdThatIsNoNumberThrowsMzLibExceptionNamingTheFile(string ids)
        {
            string path = Write("bad_ids_evidence.txt", EvidenceHeader + "\r\n" + EvidenceRow("MULTI-MSMS", ids) + "\r\n");
            var e = Assert.Throws<MzLibException>(() => new MaxQuantEvidenceFile(path).GetQuantifiableResults());
            Assert.That(e!.Message, Does.Contain("Could not read MaxQuant evidence.txt").And.Contain(path));
        }

        /// <summary>A table with a header and no rows is read, not taken for one that has not been.</summary>
        [Test]
        public void AnEmptyTableIsNotReadAgain()
        {
            string path = Write("header_only_evidence.txt", EvidenceHeader + "\r\n");
            var file = new MaxQuantEvidenceFile(path);
            file.LoadResults();
            File.Delete(path); // reading it again would throw FileNotFoundException

            Assert.That(file.GetQuantifiableResults(), Is.Empty);
            Assert.That(file.FileNameToFilePath(new List<string>()), Is.Empty);

            // a new path is read
            file.FilePath = Fixture(Evidence15);
            Assert.That(file.GetQuantifiableResults().Count(), Is.EqualTo(9));
        }

        /// <summary>msmsScans.txt also has Raw file, Scan number and Modified sequence, but no Evidence ID in any version surveyed.</summary>
        [Test]
        public void MsmsScansIsNotTakenForMsms()
        {
            string path = Write("msmsScans.txt",
                "Raw file\tScan number\tRetention time\tIdentified\tMS/MS IDs\tSequence\tModified sequence\tCharge\tScore\r\n" +
                "run1\t1\t0.1\t-\t\t \t \t0\tNaN\r\n");
            Assert.That(path.ParseFileType(), Is.EqualTo(SupportedFileType.CruxResult)); // what any unclaimed .txt is
            Assert.Throws<MzLibException>(() => new MaxQuantMsmsFile(path).LoadResults());
        }

        private const string EvidenceHeader =
            "Raw file\tSequence\tModified sequence\tCharge\tRetention time\tMass\tLeading razor protein\tProteins\tType\tMS/MS IDs";

        private static string EvidenceRow(string type, string msmsIds) =>
            $"run1\tPEPTIDE\t_PEPTIDE_\t2\t10.5\t799.36\tP1\tP1\t{type}\t{msmsIds}";

        private static List<SpectraFileInfo> SpectraFiles(MaxQuantEvidenceFile file) => file.Select(r => r.RawFile).Distinct()
            .Select(run => new SpectraFileInfo($@"D:\Data\{run}.raw", "A", 0, 0, 0)).ToList();

        /// <summary>
        /// The spellings and values the CC0 fixtures cannot show, in synthetic tables: MaxQuant 1.2.2.5's Title Case
        /// (<c>Raw File</c>, <c>Modified Sequence</c>), 2.4.2.0's byte-order mark, a French machine's NaN (<c>Non
        /// numérique</c>), <c>Infinity</c>, blank cells, and <c>Contaminant</c> before 1.5.1.2.
        /// </summary>
        [Test]
        public void TitleCaseABomAndForeignNaNRead()
        {
            string path = Write("old_msms.txt", "\uFEFFRaw File\tScan Number\tSequence\tModified Sequence\tCharge\tScore\tEvidence ID\tPEP\tm/z\tReverse\tContaminant\r\n" +
                                                "run1\t100\tPEPTIDE\t_PEPTIDE_\t2\t50.5\t0\tNon numérique\tInfinity\t\t+\r\n" +
                                                "run1\t101\tPEPTIDEK\t_PEPTIDEK_\t2\t60.5\t1\t\tNaN\t+\t\r\n");

            Assert.That(path.ParseFileType(), Is.EqualTo(SupportedFileType.MaxQuantMsms));
            var rows = new MaxQuantMsmsFile(path).ToList();
            Assert.That(rows[0].RawFile, Is.EqualTo("run1"));
            Assert.That(rows[0].ScanNumber, Is.EqualTo(100));
            Assert.That(rows[0].Pep, Is.Null);
            Assert.That(rows[0].MassToCharge, Is.Null);
            Assert.That(rows[0].IsContaminant, Is.True);
            Assert.That(rows[1].Pep, Is.Null);
            Assert.That(rows[1].MassToCharge, Is.Null);
            Assert.That(rows[1].IsDecoy, Is.True);
            Assert.That(rows[1].Id, Is.Null);
        }

        /// <summary>A row with no protein at all still gives FlashLFQ one protein tuple, and a row with no Type is not a match.</summary>
        [Test]
        public void ARowWithNoProteinGivesOneEmptyTuple()
        {
            string path = Write("no_protein_evidence.txt",
                "Raw file\tSequence\tModified sequence\tCharge\tRetention time\tMass\tMS/MS IDs\tLeading razor protein\tProteins\r\n" +
                "run1\tPEPTIDE\t_PEPTIDE_\t2\t10.5\t799.36\t0\t\t\r\n");

            var only = new MaxQuantEvidenceFile(path).Single();
            Assert.That(only.ProteinGroupInfos, Is.EqualTo(new List<(string, string, string)> { ("", "", "") }));
            Assert.That(only.Type, Is.Null);
            Assert.That(only.IsMatchBetweenRuns, Is.False);
            Assert.That(new MaxQuantEvidenceFile(path).GetQuantifiableResults().Count(), Is.EqualTo(1));
        }

        [TestCase("Score", "1.2.3")]
        [TestCase("Charge", "2x")]
        [TestCase("Reverse", "yes")]
        public void ACellThatCannotBeReadThrowsMzLibExceptionNamingTheFile(string column, string value)
        {
            var cells = new List<(string Column, string Value)>
            {
                ("Raw file", "run1"), ("Scan number", "1"), ("Sequence", "PEPTIDE"), ("Modified sequence", "_PEPTIDE_"),
                ("Charge", "2"), ("Score", "1"), ("Evidence ID", "0"), ("Reverse", ""),
            };
            cells = cells.Select(c => c.Column == column ? (c.Column, value) : c).ToList();
            string path = Write($"corrupt_{column}_msms.txt",
                string.Join("\t", cells.Select(c => c.Column)) + "\r\n" + string.Join("\t", cells.Select(c => c.Value)) + "\r\n");

            var e = Assert.Throws<MzLibException>(() => new MaxQuantMsmsFile(path).LoadResults());
            Assert.That(e!.Message, Does.Contain("Could not read MaxQuant msms.txt").And.Contain(path));
        }

        [Test]
        public void AMissingCoreColumnIsNamed()
        {
            string path = Write("no_mass_evidence.txt",
                "Raw file\tSequence\tModified sequence\tCharge\tRetention time\tMS/MS IDs\tLeading razor protein\r\n" +
                "run1\tPEPTIDE\t_PEPTIDE_\t2\t10.5\t0\tP1\r\n");

            var e = Assert.Throws<MzLibException>(() => new MaxQuantEvidenceFile(path).LoadResults());
            Assert.That(e!.Message, Does.Contain("has no mass column").And.Contain(path));
        }

        [Test]
        public void AnEmptyFileOrAnotherToolsFileIsRefused()
        {
            string empty = Write("empty_msms.txt", "");
            Assert.That(Assert.Throws<MzLibException>(() => new MaxQuantMsmsFile(empty).LoadResults())!.Message, Does.Contain("is empty"));

            string other = Write("other_msms.txt", "Peptide\tCharge\r\nPEPTIDE\t2\r\n");
            Assert.That(Assert.Throws<MzLibException>(() => new MaxQuantMsmsFile(other).LoadResults())!.Message,
                Does.Contain("its header is that of a file no MaxQuant reader recognizes"));
            // a .txt no reader claims still falls through to Crux, whose extension is .txt
            Assert.That(other.ParseFileType(), Is.EqualTo(SupportedFileType.CruxResult));
        }

        [Test]
        public void AnUnreadableFileThrowsMzLibExceptionNamingIt()
        {
            string path = Write("locked_msms.txt", File.ReadAllText(Fixture(Msms21)));
            using (new FileStream(path, FileMode.Open, FileAccess.ReadWrite, FileShare.None))
            {
                var e = Assert.Throws<MzLibException>(() => new MaxQuantMsmsFile(path).LoadResults());
                Assert.That(e!.Message, Does.Contain("Could not read MaxQuant msms.txt").And.Contain(path));
            }
        }

        [Test]
        public void AMissingFileThrowsFileNotFound()
        {
            Assert.Throws<FileNotFoundException>(() => new MaxQuantMsmsFile(Fixture("no_such_msms.txt")).LoadResults());
            Assert.Throws<FileNotFoundException>(() => new MaxQuantMsmsFile(Fixture("no_such_msms.txt")).EnumerateRecords());
            var evidence = new MaxQuantEvidenceFile(Fixture("no_such_evidence.txt"));
            Assert.Throws<FileNotFoundException>(() => evidence.GetQuantifiableResults().ToList());
            Assert.Throws<FileNotFoundException>(() => evidence.FileNameToFilePath(new List<string>()));
        }

        [Test]
        public void WritingIsNotSupported()
        {
            Assert.Throws<NotSupportedException>(() => new MaxQuantMsmsFile(Fixture(Msms21)).WriteResults("out_msms.txt"));
            Assert.Throws<NotSupportedException>(() => new MaxQuantEvidenceFile(Fixture(Evidence21)).WriteResults("out_evidence.txt"));
        }
    }
}
