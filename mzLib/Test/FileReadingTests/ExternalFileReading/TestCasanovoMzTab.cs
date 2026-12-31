using NUnit.Framework;
using Readers.ExternalResults.ResultFiles;
using Readers;
using System;
using System.Diagnostics.CodeAnalysis;
using System.IO;
using System.Linq;
using System.Text.Json;

namespace Test.FileReadingTests.ExternalFileReading
{
    [TestFixture]
    [ExcludeFromCodeCoverage]
    internal class TestCasanovoMzTab
    {
        private static string directoryPath;

        [OneTimeSetUp]
        public void SetUp()
        {
            directoryPath = Path.Combine(TestContext.CurrentContext.TestDirectory,
                @"FileReadingTests\ReadingWritingTests");
            Directory.CreateDirectory(directoryPath);
        }

        [OneTimeTearDown]
        public void TearDown()
        {
            Directory.Delete(directoryPath, true);
        }

        [Test]
        public void TestCasanovoMzTabLoadsAndCountCorrect()
        {
            string filePath = Path.Combine(TestContext.CurrentContext.TestDirectory, @"FileReadingTests\ExternalFileTypes\Casanovo_5.0.0.mztab");
            var file = new CasanovoMzTabFile(filePath);
            Assert.That(file.Count(), Is.EqualTo(5));
            Assert.That(file.CanRead(filePath));

            // Header captured and ms_run parsed
            Assert.That(file.HeaderLines.Any(l => l.StartsWith("MTD\tmzTab-version")));
            Assert.That(file.MsRunDictionary.ContainsKey("ms_run[1]"));
            Assert.That(Path.GetFileName(file.MsRunDictionary["ms_run[1]"]).EndsWith(".mgf", StringComparison.InvariantCultureIgnoreCase));
        }

        [Test]
        public void TestCasanovoMzTabFirstAndLastCorrect()
        {
            string filePath = Path.Combine(TestContext.CurrentContext.TestDirectory, @"FileReadingTests\ExternalFileTypes\Casanovo_5.0.0.mztab");
            var file = new CasanovoMzTabFile(filePath);
            var first = file.First();
            var last = file.Last();

            // First record
            Assert.That(first.Id, Is.EqualTo(1));
            Assert.That(first.ModifiedSequence, Is.EqualTo("AGAHLQGGAK"));
            Assert.That(first.BaseSequence, Is.EqualTo("AGAHLQGGAK"));
            Assert.That(first.FullSequence, Is.EqualTo("AGAHLQGGAK"));
            Assert.That(first.Charge, Is.EqualTo(2));
            Assert.That(first.FileNameWithoutExtension, Is.EqualTo("GODWIN_022123_TISSUE_DDA_SF12"));
            Assert.That(first.OneBasedScanNumber, Is.EqualTo(1));
            Assert.That(first.AminoAcidScores.Length, Is.EqualTo(10));
            Assert.That(first.SpectraRef, Is.EqualTo("ms_run[1]:index=0"));
            Assert.That(first.RetentionTime, Is.Null);
            Assert.That(first.Start, Is.Null);
            Assert.That(first.End, Is.Null);

            // Last record
            Assert.That(last.Id, Is.EqualTo(5));
            Assert.That(last.ModifiedSequence, Is.EqualTo("RQEFEM[Oxidation]K"));
            Assert.That(last.BaseSequence, Is.EqualTo("RQEFEMK"));
            Assert.That(last.FullSequence, Is.EqualTo("RQEFEM[Common Variable:Oxidation on M]K"));
            Assert.That(last.Charge, Is.EqualTo(2));
            Assert.That(last.FileNameWithoutExtension, Is.EqualTo("GODWIN_022123_TISSUE_DDA_SF12"));
            Assert.That(last.OneBasedScanNumber, Is.EqualTo(7));
            Assert.That(last.AminoAcidScores.Length, Is.EqualTo(7));
            Assert.That(last.SpectraRef, Is.EqualTo("ms_run[1]:index=6"));
            Assert.That(last.RetentionTime, Is.Null);
            Assert.That(last.Start, Is.Null);
            Assert.That(last.End, Is.Null);
        }

        [Test]
        public void TestCasanovoMzTabReadWriteRoundTrip()
        {
            string filePath = Path.Combine(TestContext.CurrentContext.TestDirectory, @"FileReadingTests\ExternalFileTypes\Casanovo_5.0.0.mztab");
            string outPath = Path.Combine(directoryPath, "testCasanovoMzTab");

            var file = new CasanovoMzTabFile(filePath);
            file.WriteResults(outPath);

            var outFile = new CasanovoMzTabFile(outPath + ".mztab");
            Assert.That(outFile.Count(), Is.EqualTo(file.Count()));
            for (int i = 0; i < file.Count(); i++)
            {
                var original = JsonSerializer.Serialize(
                    file.ElementAt(i),
                    new JsonSerializerOptions
                    {
                        NumberHandling = System.Text.Json.Serialization.JsonNumberHandling.AllowNamedFloatingPointLiterals
                    });
                var written = JsonSerializer.Serialize(
                    outFile.ElementAt(i),
                    new JsonSerializerOptions
                    {
                        NumberHandling = System.Text.Json.Serialization.JsonNumberHandling.AllowNamedFloatingPointLiterals
                    });
                Assert.That(original, Is.EqualTo(written));
            }

            // Ensure file written contains PSH/PSM prefixes
            var lines = File.ReadAllLines(outPath + ".mztab");
            Assert.That(lines.Any(l => l.StartsWith("PSH\t")));
            Assert.That(lines.Any(l => l.StartsWith("PSM\t")));
        }

        [Test]
        public void Test_CommaDelimitedToDoubleArrayTypeConverter_ReadWrite()
        {
            var conv = new CommaDelimitedToDoubleArrayTypeConverter();
            var input = "0.1,0.2,,0.3"; // includes an empty value
            var arr = (double[])conv.ConvertFromString(input, row: null, memberMapData: null);
            Assert.That(arr, Is.EqualTo(new[] { 0.1, 0.2, 0.3 }).Within(1e-9));

            var outStr = conv.ConvertToString(new[] { 1.0, 2.5, 3.75 }, row: null, memberMapData: null);
            Assert.That(outStr, Is.EqualTo("1,2.5,3.75"));
        }

        [Test]
        public void Test_ModificationConverter_GetClosestMod_And_ParseFullSequence()
        {
            // GetClosestMod picks Oxidation on M
            var oxM = ModificationConverter.GetClosestMod("Oxidation", 'M');
            Assert.That(oxM.IdWithMotif, Does.Contain("Oxidation"));
            Assert.That(oxM.IdWithMotif, Does.Contain(" on M"));
            Assert.That(oxM.MonoisotopicMass ?? 15.9949, Is.EqualTo(15.9949).Within(0.01));

            // Parse MetaMorpheus-style full sequence
            var fullSeq = "KVHGSLARAGKVRGQTPKVAKQEKKKKKTGRAKRRM[Common Variable:Oxidation on M]QYNRRFVNVVPTFGKKKGPNANS";
            var dict = ModificationConverter.GetModificationDictionaryFromFullSequence(fullSeq);
            Assert.That(dict.Count, Is.EqualTo(1));
            var only = dict.Single();
            Assert.That(only.Value.IdWithMotif, Does.Contain("Oxidation"));
            Assert.That(only.Value.MonoisotopicMass ?? 15.9949, Is.EqualTo(15.9949).Within(0.01));

            // Parse non-MM style short sequence (fallback path)
            var dict2 = ModificationConverter.GetModificationDictionaryFromFullSequence("AM[Oxidation]A");
            Assert.That(dict2.Count, Is.EqualTo(1));
            Assert.That(dict2.Keys.Single(), Is.EqualTo(3)); // M at position 3
            Assert.That(dict2.Values.Single().IdWithMotif, Does.Contain("Oxidation"));
        }

        // Casanovo 5.2 (fixtures written by Casanovo 5.2.2 from DataFiles\tester.mgf and DataFiles\noPrecursorScans.mzML;
        // see CASANOVO_PROVENANCE.md) puts the bare sequence in the sequence column, the peptidoform in a ProForma column,
        // and the amino-acid scores in opt_global_aa_scores rather than opt_ms_run[1]_aa_scores.
        private static string Casanovo52Fixture(string name) =>
            Path.Combine(TestContext.CurrentContext.TestDirectory, @"FileReadingTests\ExternalFileTypes", name);

        private static CasanovoMzTabFile LoadCasanovo52(string name)
        {
            var file = new CasanovoMzTabFile(Casanovo52Fixture(name));
            file.LoadResults();
            return file;
        }

        [TestCase("Casanovo_5.2.2.mztab")]
        [TestCase("Casanovo_5.2.2_mzML.mztab")]
        public void Casanovo52OutputIsDetectedAsCasanovo(string name)
        {
            Assert.That(Casanovo52Fixture(name).ParseFileType(), Is.EqualTo(SupportedFileType.CasanovoMzTab));
        }

        [Test]
        public void Casanovo52ModificationsAreReadFromTheProFormaColumn()
        {
            var psms = LoadCasanovo52("Casanovo_5.2.2.mztab").Results.ToList();
            Assert.That(psms, Has.Count.EqualTo(5));

            // N-terminal carbamylation: the sequence column has none of it
            var carbamyl = psms[0];
            Assert.That(carbamyl.ModifiedSequence, Is.EqualTo("LYGPGLSPHR"));
            Assert.That(carbamyl.ProFormaSequence, Is.EqualTo("[Carbamyl]-LYGPGLSPHR"));
            Assert.That(carbamyl.Modifications, Is.EqualTo("0-Carbamyl (N-term):UNIMOD:5"));
            Assert.That(carbamyl.BaseSequence, Is.EqualTo("LYGPGLSPHR"));
            Assert.That(carbamyl.FullSequence, Is.EqualTo("[Common Artifact:Carbamyl on X]LYGPGLSPHR"));
            Assert.That(carbamyl.AllModsOneIsNterminus.Keys, Is.EquivalentTo(new[] { 1 }));

            // Carbamidomethyl on the 13th residue, C, which is key 14 when 1 is the N-terminus
            var carbamidomethyl = psms[3];
            Assert.That(carbamidomethyl.BaseSequence, Is.EqualTo("GASEDSWYRNPDCPQDYQYVELNK"));
            Assert.That(carbamidomethyl.FullSequence, Is.EqualTo("GASEDSWYRNPDC[Common Fixed:Carbamidomethyl on C]PQDYQYVELNK"));
            Assert.That(carbamidomethyl.AllModsOneIsNterminus.Keys, Is.EquivalentTo(new[] { 14 }));

            var acetyl = psms[4];
            Assert.That(acetyl.FullSequence, Is.EqualTo("[Common Biological:Acetylation on X]EQENDVVEPGGLR"));
            Assert.That(acetyl.AllModsOneIsNterminus[1].MonoisotopicMass, Is.EqualTo(42.010565).Within(1e-5));

            // An unmodified PSM: the ProForma column is the bare sequence
            var plain = psms[1];
            Assert.That(plain.ProFormaSequence, Is.EqualTo("ALVGAPAPANALDNGETPLTADLDSR"));
            Assert.That(plain.FullSequence, Is.EqualTo("ALVGAPAPANALDNGETPLTADLDSR"));
            Assert.That(plain.AllModsOneIsNterminus, Is.Empty);
        }

        [Test]
        public void Casanovo52AminoAcidScoresAreReadFromTheRenamedColumn()
        {
            foreach (string name in new[] { "Casanovo_5.2.2.mztab", "Casanovo_5.2.2_mzML.mztab" })
            {
                var psms = LoadCasanovo52(name).Results.ToList();
                Assert.That(psms.Select(p => p.AminoAcidScores), Is.All.Not.Null, name);
                Assert.That(psms.All(p => p.AminoAcidScores.Length == p.BaseSequence.Length), name);
            }

            var first = LoadCasanovo52("Casanovo_5.2.2.mztab").Results.First();
            Assert.That(first.AminoAcidScores[0], Is.EqualTo(0.82101).Within(1e-9));
            Assert.That(first.AminoAcidScores[^1], Is.EqualTo(0.97998).Within(1e-9));
        }

        [Test]
        public void Casanovo52MgfIndexGivesTheOneBasedPosition()
        {
            var psms = LoadCasanovo52("Casanovo_5.2.2.mztab").Results.ToList();

            Assert.That(psms.Select(p => p.SpectraRef), Is.EqualTo(Enumerable.Range(0, 5).Select(i => $"ms_run[1]:index={i}")));
            Assert.That(psms.Select(p => p.OneBasedScanNumber), Is.EqualTo(new[] { 1, 2, 3, 4, 5 }));
            Assert.That(psms.Select(p => p.FileNameWithoutExtension), Is.All.EqualTo("tester"));
        }

        [Test]
        public void Casanovo52MzmlSpectrumIdGivesItsScanNumber()
        {
            // For an mzML, Casanovo 5.2 writes the spectrum's id. These Thermo ids start at scan=20000, so a scan number
            // and a position in the file cannot be mistaken for each other.
            var psms = LoadCasanovo52("Casanovo_5.2.2_mzML.mztab").Results.ToList();
            Assert.That(psms, Has.Count.EqualTo(10));

            Assert.That(psms[0].SpectraRef, Is.EqualTo("ms_run[1]:controllerType=0 controllerNumber=1 scan=20000"));
            Assert.That(psms.Select(p => p.OneBasedScanNumber), Is.EqualTo(Enumerable.Range(20000, 10)));
            Assert.That(psms.Select(p => p.FileNameWithoutExtension), Is.All.EqualTo("noPrecursorScans"));
            Assert.That(psms[5].FullSequence, Is.EqualTo("[Common Artifact:Carbamyl on X]LVLDLLDHLLLLPR"));
        }

        [Test]
        public void Casanovo52FileWrittenAndReadBackKeepsItsPeptidoformsAndScores()
        {
            var original = LoadCasanovo52("Casanovo_5.2.2.mztab");
            string outPath = Path.Combine(directoryPath, "Casanovo_5.2.2_written.mztab");
            original.WriteResults(outPath);

            var written = new CasanovoMzTabFile(outPath);
            written.LoadResults();

            Assert.That(written.Results.Select(p => p.FullSequence), Is.EqualTo(original.Results.Select(p => p.FullSequence)));
            Assert.That(written.Results.Select(p => p.ProFormaSequence), Is.EqualTo(original.Results.Select(p => p.ProFormaSequence)));
            Assert.That(written.Results.Select(p => p.OneBasedScanNumber), Is.EqualTo(original.Results.Select(p => p.OneBasedScanNumber)));
            for (int i = 0; i < original.Results.Count; i++)
                Assert.That(written.Results[i].AminoAcidScores, Is.EqualTo(original.Results[i].AminoAcidScores).Within(1e-9));
        }

        // The named modifications Casanovo 5.2.2 declares (allowed_fixed_mods and allowed_var_mods in its MTD), in the
        // ProForma form it writes, with their Unimod monoisotopic masses. Its unnamed N-terminal +25.980265 is tested
        // below: a bare mass is resolved by mass, not by name.
        [TestCase("PEPC[Carbamidomethyl]TIDE", 5, 57.021464)]
        [TestCase("PEPM[Oxidation]TIDE", 5, 15.994915)]
        [TestCase("PEPN[Deamidated]TIDE", 5, 0.984016)]
        [TestCase("PEPQ[Deamidated]TIDE", 5, 0.984016)]
        [TestCase("[Acetyl]-PEPTIDE", 1, 42.010565)]
        [TestCase("[Carbamyl]-PEPTIDE", 1, 43.005814)]
        [TestCase("[Ammonia-loss]-QEPTIDE", 1, -17.026549)]
        public void Casanovo52ModificationVocabularyResolves(string proForma, int oneIsNterminusKey, double mass)
        {
            var mods = ModificationConverter.GetModificationDictionaryFromFullSequence(proForma);

            Assert.That(mods.Keys, Is.EquivalentTo(new[] { oneIsNterminusKey }));
            Assert.That(mods[oneIsNterminusKey].MonoisotopicMass, Is.EqualTo(mass).Within(1e-4));
        }

        // A mass shift with no name is resolved by mass, at its site and terminus, to the precision it is written with.
        // An N-terminal acetyl on a peptide starting with S stays at the N-terminus rather than becoming Acetyl on S.
        [TestCase("[+42.010565]-PEPTIDE", 1, 42.010565, "N-terminal")]
        [TestCase("[+42.010565]-SEPTIDE", 1, 42.010565, "N-terminal")]
        [TestCase("PEPC[+57.021464]TIDE", 5, 57.021464, "Anywhere")]
        [TestCase("PEPM[+15.99]TIDE", 5, 15.994915, "Anywhere")]
        public void BareMassShiftResolvesByMassSiteAndTerminus(string proForma, int oneIsNterminusKey, double mass, string restriction)
        {
            var mods = ModificationConverter.GetModificationDictionaryFromFullSequence(proForma);

            Assert.That(mods.Keys, Is.EquivalentTo(new[] { oneIsNterminusKey }));
            Assert.That(mods[oneIsNterminusKey].MonoisotopicMass, Is.EqualTo(mass).Within(1e-4));
            Assert.That(mods[oneIsNterminusKey].LocationRestriction, Does.Contain(restriction));
        }

        // Casanovo's unnamed N-terminal shift (carbamylation with ammonia loss) matches no single Unimod modification, so
        // it is refused rather than matched by name: name matching made it Tween80 (263.24 Da) at the C-terminus. A
        // nominal mass is too coarse to name one, and a bare mass needs a residue. A C-terminal amidation is refused too:
        // Unimod has two entries of that mass at the C-terminus, and the PSI location 8 shows it was read as the C-terminus.
        [TestCase("[+25.980265]-PEPTIDE", "matches no Unimod modification")]
        [TestCase("PEPTIDE-[-0.984016]", "at location 8 matches more than one Unimod modification (UNIMOD:2, UNIMOD:2141)")]
        [TestCase("[+42]-PEPTIDE", "fewer than two decimals")]
        [TestCase("[+42.010565]-", "no residue")]
        public void BareMassShiftThatNamesNoSingleModificationIsRefused(string proForma, string reason)
        {
            var e = Assert.Throws<MzLibUtil.MzLibException>(() => ModificationConverter.GetModificationDictionaryFromFullSequence(proForma));

            Assert.That(e!.Message, Does.Contain(proForma).And.Contain(reason));
        }

        // A modification only allowed at the C-terminus moves there when it ends the sequence, and only then.
        [TestCase("PEPTIDE-[Amidated]", 9)]
        [TestCase("PEPT[Amidated]IDE", 5)]
        public void CTerminalModificationMovesToTheCTerminusOnlyAtTheEnd(string fullSequence, int oneIsNterminusKey)
        {
            var mods = ModificationConverter.GetModificationDictionaryFromFullSequence(fullSequence);

            Assert.That(mods.Values.Single().LocationRestriction, Does.Contain("C-terminal"));
            Assert.That(mods.Keys, Is.EquivalentTo(new[] { oneIsNterminusKey }));
        }

        [Test]
        public void CasanovoPsmWithAnUnresolvedMassShiftIsKeptAndFlagged()
        {
            string text = File.ReadAllText(Casanovo52Fixture("Casanovo_5.2.2.mztab"));
            Assert.That(text, Does.Contain("\t[Carbamyl]-LYGPGLSPHR\t"));
            string path = Path.Combine(directoryPath, "Casanovo_5.2.2_massShift.mztab");
            File.WriteAllText(path, text.Replace("\t[Carbamyl]-LYGPGLSPHR\t", "\t[+25.980265]-LYGPGLSPHR\t"));

            var file = new CasanovoMzTabFile(path);
            file.LoadResults();

            var flagged = file.Results[0];
            Assert.That(file.Results, Has.Count.EqualTo(5));
            Assert.That(flagged.ModificationsResolved, Is.False);
            Assert.That(flagged.UnresolvedModificationReason, Does.Contain("+25.980265"));
            Assert.That(flagged.BaseSequence, Is.EqualTo("LYGPGLSPHR"));
            Assert.That(flagged.FullSequence, Is.Empty);
            Assert.That(flagged.AllModsOneIsNterminus, Is.Empty);
            Assert.That(file.Results.Skip(1).Select(p => p.ModificationsResolved), Is.All.True);
            Assert.That(file.Results.Skip(1).Select(p => p.UnresolvedModificationReason), Is.All.Null);
        }
    }
}
