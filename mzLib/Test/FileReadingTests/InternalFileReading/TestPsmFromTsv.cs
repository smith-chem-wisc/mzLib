using NUnit.Framework;
using Assert = NUnit.Framework.Legacy.ClassicAssert;
using System;
using System.Collections.Generic;
using System.IO;
using System.Linq;
using System.Text.RegularExpressions;
using NUnit.Framework.Legacy;
using MassSpectrometry;
using Omics.Fragmentation;
using Readers;
using MzLibUtil;
using FlashLFQ;

namespace Test.FileReadingTests.InternalFileReading
{
    [TestFixture]
    [System.Diagnostics.CodeAnalysis.ExcludeFromCodeCoverage]
    public static class TestPsmFromTsv
    {

        [Test]
        public static void ProteinGroupInfos_HandlesEmptyAccessionGeneOrganism()
        {
            // Regression test: ConstructProteinGroupInfo split Accession/Gene Name/Organism Name without a null
            // check, but GetOptionalValue returns null for empty cells, so a PSM row with no protein annotation
            // threw a NullReferenceException when ProteinGroupInfos was accessed (e.g. on the FlashLFQ
            // MakeIdentifications path over a real AllPSMs file). Build such a row from a real file and verify it
            // no longer throws and yields empty strings instead of null.
            string template = Path.Combine(TestContext.CurrentContext.TestDirectory,
                @"FileReadingTests\SearchResults", "BottomUpExample.psmtsv");
            string[] lines = File.ReadAllLines(template);
            string[] header = lines[0].Split('\t');
            int acc = Array.IndexOf(header, "Protein Accession");
            int gene = Array.IndexOf(header, "Gene Name");
            int org = Array.IndexOf(header, "Organism Name");
            NUnit.Framework.Assert.That(acc >= 0 && gene >= 0 && org >= 0, "template is missing an expected column");

            string[] cells = lines[1].Split('\t');
            cells[acc] = cells[gene] = cells[org] = ""; // empty cells -> GetOptionalValue returns null for these fields
            string tempPath = Path.Combine(Path.GetTempPath(), "EmptyProteinFields_" + Guid.NewGuid().ToString("N") + ".psmtsv");
            File.WriteAllLines(tempPath, new[] { lines[0], string.Join("\t", cells) });

            try
            {
                List<PsmFromTsv> psms = SpectrumMatchTsvReader.ReadPsmTsv(tempPath, out _);
                NUnit.Framework.Assert.That(psms.Count, Is.EqualTo(1));

                List<(string proteinAccessions, string geneName, string organism)> infos = null;
                NUnit.Framework.Assert.DoesNotThrow(() => infos = psms[0].ProteinGroupInfos);
                NUnit.Framework.Assert.That(infos.Count, Is.EqualTo(1));
                NUnit.Framework.Assert.That(infos[0].proteinAccessions, Is.EqualTo(""));
                NUnit.Framework.Assert.That(infos[0].geneName, Is.EqualTo(""));
                NUnit.Framework.Assert.That(infos[0].organism, Is.EqualTo(""));
            }
            finally
            {
                File.Delete(tempPath);
            }
        }

        [Test]
        [TestCase("oglycoSinglePsms.psmtsv", 2)] // oglyco
        [TestCase("oGlycoAllPsms.psmtsv", 10)] // oglyco - AllPsms
        [TestCase("nglyco_f5.psmtsv", 5)] // nglyco
        [TestCase("nglyco_f5_NewVersion.psmtsv", 5)]
        [TestCase("VariantCrossTest.psmtsv", 15)] // variant crossing
        [TestCase("XL_Intralinks.tsv", 6)] // variant crossing
        [TestCase("XLink.psmtsv", 19)] // variant crossing
        public static void TestPsmReaderWithMultipleEntryPoints(string path, int expected)
        {
            string psmFilePath = Path.Combine(TestContext.CurrentContext.TestDirectory, @"FileReadingTests\SearchResults",
                path);
            List<PsmFromTsv> parsedPsms = SpectrumMatchTsvReader.ReadPsmTsv(psmFilePath, out var warnings);
            NUnit.Framework.Assert.That(warnings.Count, Is.EqualTo(0));
            NUnit.Framework.Assert.That(parsedPsms.Count, Is.EqualTo(expected));

            PsmFromTsvFile psmFile = FileReader.ReadFile<PsmFromTsvFile>(psmFilePath);
            List<PsmFromTsv> psmFilePsms = psmFile.Results;
            NUnit.Framework.Assert.That(psmFilePsms.Count, Is.EqualTo(parsedPsms.Count));
            for (int i = 0; i < parsedPsms.Count; i++)
            {
                NUnit.Framework.Assert.That(parsedPsms[i].FullSequence, Is.EqualTo(psmFilePsms[i].FullSequence));
            }

            var spectralMatchFile = FileReader.ReadFile<SpectrumMatchFromTsvFile>(psmFilePath);
            List<SpectrumMatchFromTsv> spectralMatchFilePsms = spectralMatchFile.Results;
            NUnit.Framework.Assert.That(psmFilePsms.Count, Is.EqualTo(parsedPsms.Count));
            for (int i = 0; i < parsedPsms.Count; i++)
            {
                PsmFromTsv casted = spectralMatchFilePsms[i] as PsmFromTsv;
                if (casted == null) NUnit.Framework.Assert.Fail();

                NUnit.Framework.Assert.That(parsedPsms[i].FullSequence, Is.EqualTo(spectralMatchFilePsms[i].FullSequence));
            }
        }

        [Test]
        public static void ReadInternalIonsPsms()
        {
            string psmFile = @"FileReadingTests\SearchResults\internalIons.psmtsv";
            List<PsmFromTsv> parsedPsms = SpectrumMatchTsvReader.ReadPsmTsv(psmFile, out var warnings);
            Assert.AreEqual(10, parsedPsms.Count);
            var internalIons = parsedPsms[0].MatchedIons.Where(i => i.Annotation.Contains("yIb")).ToList();
            Assert.AreEqual(97, internalIons.Count);
        }

        [Test]
        public static void ReadInternalIonsPsms_IntensitiesCorrect()
        {
            string psmFile = @"FileReadingTests\SearchResults\internalIons.psmtsv";
            List<PsmFromTsv> parsedPsms = SpectrumMatchTsvReader.ReadPsmTsv(psmFile, out var warnings);
            Assert.AreEqual(10, parsedPsms.Count);

            var internalIons = parsedPsms[0].MatchedIons.Where(i => i.Annotation.Contains("yIb")).ToList();
            Assert.AreEqual(97, internalIons.Count);

            // Example: check a few known intensities from the file
            // yIb[2-6]+1:286.11465:1:177
            var ion = internalIons.FirstOrDefault(i => i.Annotation.StartsWith("yIb[2-6]+1"));
            Assert.IsNotNull(ion);
            Assert.AreEqual(177, ion.Intensity, 1e-6);

            // yIb[2-9]+1:457.17603:1:140
            ion = internalIons.FirstOrDefault(i => i.Annotation.StartsWith("yIb[2-9]+1"));
            Assert.IsNotNull(ion);
            Assert.AreEqual(140, ion.Intensity, 1e-6);

            // yIb[2-10]+1:514.20691:1:168
            ion = internalIons.FirstOrDefault(i => i.Annotation.StartsWith("yIb[2-10]+1"));
            Assert.IsNotNull(ion);
            Assert.AreEqual(168, ion.Intensity, 1e-6);
        }

        [Test]
        public static void ReadInternalIonsPsms_MassErrorCorrect()
        {
            string psmFile = @"FileReadingTests\SearchResults\internalIons.psmtsv";
            List<PsmFromTsv> parsedPsms = SpectrumMatchTsvReader.ReadPsmTsv(psmFile, out var warnings);
            Assert.AreEqual(10, parsedPsms.Count);

            var internalIons = parsedPsms[0].MatchedIons.Where(i => i.Annotation.Contains("yIb")).ToList();
            Assert.AreEqual(97, internalIons.Count);

            // Example: check a few known mass errors from the file
            // yIb[2-6]+1:286.11465:1:177:-0.00006
            var ion = internalIons.FirstOrDefault(i => i.Annotation.StartsWith("yIb[2-6]+1"));
            Assert.IsNotNull(ion);
            Assert.AreEqual(0.00006, ion.MassErrorDa, 1e-6);

            // yIb[2-9]+1:457.17603:1:140:-0.00296
            ion = internalIons.FirstOrDefault(i => i.Annotation.StartsWith("yIb[2-9]+1"));
            Assert.IsNotNull(ion);
            Assert.AreEqual(-0.00296, ion.MassErrorDa, 1e-6);

            // yIb[2-10]+1:514.20691:1:168:0.00646
            ion = internalIons.FirstOrDefault(i => i.Annotation.StartsWith("yIb[2-10]+1"));
            Assert.IsNotNull(ion);
            Assert.AreEqual(0.00646, ion.MassErrorDa, 1e-6);

            // Check MassErrorPpm as well (values from file: 0.21, -6.49, 12.59, etc.)
            Assert.AreEqual(0.21, internalIons.First(i => i.Annotation.StartsWith("yIb[2-6]+1")).MassErrorPpm, 1e-2);
            Assert.AreEqual(-6.49, internalIons.First(i => i.Annotation.StartsWith("yIb[2-9]+1")).MassErrorPpm, 1e-2);
            Assert.AreEqual(12.59, internalIons.First(i => i.Annotation.StartsWith("yIb[2-10]+1")).MassErrorPpm, 1e-2);
        }

        [Test]
        public static void TestOneOverK0Reading()
        {
            string psmFile = @"FileReadingTests\SearchResults\OneOverK0Example.psmtsv";
            List<PsmFromTsv> parsedPsms = SpectrumMatchTsvReader.ReadPsmTsv(psmFile, out var warnings);
            Assert.AreEqual(14, parsedPsms.Count);
            var oneOverK0 = parsedPsms[0].OneOverK0;
            NUnit.Framework.Assert.That(oneOverK0, Is.EqualTo(1.1068).Within(0.0001));
            var clonedPsm = new PsmFromTsv(parsedPsms[0], parsedPsms[0].FullSequence, 0);
            NUnit.Framework.Assert.That(clonedPsm.OneOverK0, Is.EqualTo(1.1068).Within(0.0001));
        }

        [Test]
        [TestCase(@"FileReadingTests\SearchResults\oglyco.psmtsv")]
        [TestCase(@"FileReadingTests\SearchResults\oglyco_NewVersion.psmtsv")]
        public static void ReadOGlycoPsms_LegacyVersion(string psmFile)
        {
            // In this test, we are testing that the glyco-specific fields are read correctly from older versions of the oglyco.psmtsv file.
            // There are few headers edited in the newer versions. In order to maintain backward compatibility, we need to ensure that the older files are still read correctly.
            List<GlycoPsmFromTsv> parsedPsms = SpectrumMatchTsvReader.ReadGlycoPsmTsv(psmFile, out var warnings);
            Assert.AreEqual(9, parsedPsms.Count);
            NUnit.Framework.Assert.That(parsedPsms.All(p=>p.FlankingResidues != null));
            NUnit.Framework.Assert.That(parsedPsms.All(p => p.TotalGlycanSites != null));
            NUnit.Framework.Assert.That(parsedPsms.All(p => p.NGlycanMotifCheck != null));
            NUnit.Framework.Assert.That(parsedPsms.All(p => p.AllPotentialGlycanLocalization != null));
        }

        [Test]
        [TestCase(@"FileReadingTests\SearchResults\oglyco.psmtsv")]
        [TestCase(@"FileReadingTests\SearchResults\oglyco_NewVersion.psmtsv")]
        [TestCase(@"FileReadingTests\SearchResults\oglycoWithWrongExtension.tsv")]
        public static void ReadOGlycoPsmsLocalizedGlycans_Glyco(string psmFile)
        {
            // Using direct glycopsm reader
            List<GlycoPsmFromTsv> parsedPsms = SpectrumMatchTsvReader.ReadGlycoPsmTsv(psmFile, out var warnings);
            Assert.AreEqual(9, parsedPsms.Count);

            // read glycans if applicable
            List<Tuple<int, string, double>> localGlycans = null;
            if (parsedPsms[0].GlycanLocalizationLevel != null)
            {
                localGlycans = GlycoPsmFromTsv.ReadLocalizedGlycan(parsedPsms[0].LocalizedGlycanInPeptide);
            }

            Assert.AreEqual(1, localGlycans.Count);
        }

        [Test]
        [TestCase(@"FileReadingTests\SearchResults\oglyco.psmtsv")]
        [TestCase(@"FileReadingTests\SearchResults\oglyco_NewVersion.psmtsv")]
        [TestCase(@"FileReadingTests\SearchResults\oglycoWithWrongExtension.tsv")]
        public static void ReadOGlycoPsmsLocalizedGlycans_Generic(string psmFile)
        {
            // Using generic psm reader and casting
            var parsedPsms = SpectrumMatchTsvReader.ReadTsv(psmFile, out var warnings).Cast<GlycoPsmFromTsv>().ToList();
            Assert.AreEqual(9, parsedPsms.Count);

            // read glycans if applicable
            List<Tuple<int, string, double>> localGlycans = null;
            if (parsedPsms[0].GlycanLocalizationLevel != null)
            {
                localGlycans = GlycoPsmFromTsv.ReadLocalizedGlycan(parsedPsms[0].LocalizedGlycanInPeptide);
            }

            Assert.AreEqual(1, localGlycans.Count);
        }

        [Test]
        [TestCase(@"FileReadingTests\SearchResults\oglyco.psmtsv")]
        [TestCase(@"FileReadingTests\SearchResults\oglyco_NewVersion.psmtsv")]
        [TestCase(@"FileReadingTests\SearchResults\oglycoWithWrongExtension.tsv")]
        public static void ReadOGlycoPsmsLocalizedGlycans_AsPsm(string psmFile)
        {
            // Using generic psm reader and casting
            var parsedPsms = SpectrumMatchTsvReader.ReadPsmTsv(psmFile, out var warnings).Cast<GlycoPsmFromTsv>().ToList();
            Assert.AreEqual(9, parsedPsms.Count);

            // read glycans if applicable
            List<Tuple<int, string, double>> localGlycans = null;
            if (parsedPsms[0].GlycanLocalizationLevel != null)
            {
                localGlycans = GlycoPsmFromTsv.ReadLocalizedGlycan(parsedPsms[0].LocalizedGlycanInPeptide);
            }

            Assert.AreEqual(1, localGlycans.Count);
        }

        [Test]
        [TestCase(@"FileReadingTests\SearchResults\oglyco.psmtsv")]
        [TestCase(@"FileReadingTests\SearchResults\oglyco_NewVersion.psmtsv")]
        public static void GlcyoPsmFromTsv_ModifiedPsmFunction(string path)
        {
            // Test that the GlycoPsmFromTsv modified PSM constructor works as intended
            // The modified PSM should have the same glycan information as the unmodified PSM
            var unModifiedPsm = SpectrumMatchTsvReader.ReadPsmTsv(path, out var warnings).Cast<GlycoPsmFromTsv>().First();
            string newFullSequence = "REVEDPQVAQLELGGGPGAGDLQT[O-Glycosylation:H1N1A2 on T]LALEVAQQKR";
            var modifiedPsm = new GlycoPsmFromTsv(unModifiedPsm, newFullSequence);
            Assert.AreEqual(newFullSequence, modifiedPsm.FullSequence); // make sure the full sequence is updated
            // make sure all glycan information is the same
            Assert.AreEqual(unModifiedPsm.BaseSeq, modifiedPsm.BaseSeq);
            Assert.AreEqual(unModifiedPsm.GlycanComposition, modifiedPsm.GlycanComposition);
            Assert.AreEqual(unModifiedPsm.GlycanMass, modifiedPsm.GlycanMass);
            Assert.AreEqual(unModifiedPsm.GlycanStructure, modifiedPsm.GlycanStructure);
            Assert.AreEqual(unModifiedPsm.GlycanLocalizationLevel, modifiedPsm.GlycanLocalizationLevel);
            Assert.AreEqual(unModifiedPsm.LocalizedGlycanInPeptide, modifiedPsm.LocalizedGlycanInPeptide);
            Assert.AreEqual(unModifiedPsm.LocalizedGlycanInProtein, modifiedPsm.LocalizedGlycanInProtein);
            Assert.AreEqual(unModifiedPsm.R138144, modifiedPsm.R138144);
            Assert.AreEqual(unModifiedPsm.LocalizedScores, modifiedPsm.LocalizedScores);
            Assert.AreEqual(unModifiedPsm.YionScore, modifiedPsm.YionScore);
            Assert.AreEqual(unModifiedPsm.DiagonosticIonScore, modifiedPsm.DiagonosticIonScore);
            Assert.AreEqual(unModifiedPsm.TotalGlycanSites, modifiedPsm.TotalGlycanSites);
        }

        [Test]
        [TestCase(@"FileReadingTests\SearchResults\nglyco_noLocalizationScore.psmtsv")]
        public static void ReadNGlycoPsms_nullCheck(string psmFile) 
        {
            // This test is to ensure that when reading older versions of nglyco.psmtsv files that do not value for several properties e.g. localizationScore and localizationLevel, the glyco-specific fields are still read correctly and the missing localization score fields do not cause any issues.
            var header = File.ReadLines(psmFile).First();
            Assert.That(header.Contains(SpectrumMatchFromTsvHeader.LocalizationScore));
            Assert.That(header.Contains(SpectrumMatchFromTsvHeader.GlycanLocalizationLevel));
            Assert.That(header.Contains(SpectrumMatchFromTsvHeader.LocalizedGlycanInPeptide));
            Assert.That(header.Contains(SpectrumMatchFromTsvHeader.LocalizedGlycanInProtein));
            Assert.That(header.Contains(SpectrumMatchFromTsvHeader.AllPotentialGlycanLocalization));
            Assert.That(header.Contains(SpectrumMatchFromTsvHeader.AllSiteSpecificLocalizationProbability));
            Assert.That(header.Contains(SpectrumMatchFromTsvHeader.GlycanStructure));
            Assert.That(header.Contains(SpectrumMatchFromTsvHeader.TotalGlycanSite));

            List<GlycoPsmFromTsv> parsedGsms = SpectrumMatchTsvReader.ReadGlycoPsmTsv(psmFile, out var warnings);
            Assert.AreEqual(18, parsedGsms.Count);
            Assert.That(parsedGsms.All(p => p is GlycoPsmFromTsv));
            Assert.That(parsedGsms.All(p => p.LocalizedGlycanInPeptide == null));
            Assert.That(parsedGsms.All(p => p.LocalizedGlycanInProtein == null));
            Assert.That(parsedGsms.All(p => p.LocalizedScores == null));
            Assert.That(parsedGsms.All(p => p.GlycanLocalizationLevel == null));
            Assert.That(parsedGsms.All(p => p.TotalGlycanSites == null));
            Assert.That(parsedGsms.All(p => p.GlycanStructure == null));
            Assert.That(parsedGsms.All(p => p.AllPotentialGlycanLocalization == null));
            Assert.That(parsedGsms.All(p => p.AllSiteSpecificLocalizationProbability == null));
        }

        [Test]
        public static void GlycoPsmReader_CreatesNormalPsmsForAllPSMFileWhenAppropriate()
        {
            int expectedGlyco = 9;
            int expectedNormal = 1;
            string path = @"FileReadingTests\SearchResults\oGlycoAllPsms.psmtsv";

            var parsedPsms = SpectrumMatchTsvReader.ReadPsmTsv(path, out var warnings);
            NUnit.Framework.Assert.That(warnings.Count, Is.EqualTo(0));
            Assert.AreEqual(expectedGlyco + expectedNormal, parsedPsms.Count);

            var glyco = parsedPsms.OfType<GlycoPsmFromTsv>().ToList();
            var normal = parsedPsms.Except(glyco).ToList();
            Assert.AreEqual(expectedGlyco, glyco.Count);
            Assert.AreEqual(expectedNormal, normal.Count);

            var parsedSpectralMatches = SpectrumMatchTsvReader.ReadTsv(path, out warnings);
            Assert.AreEqual(expectedGlyco + expectedNormal, parsedSpectralMatches.Count);

            glyco = parsedSpectralMatches.OfType<GlycoPsmFromTsv>().ToList();
            var norm= parsedSpectralMatches.Except(glyco).ToList();
            Assert.AreEqual(expectedGlyco, glyco.Count);
            Assert.AreEqual(expectedNormal, norm.Count);
        }

        [Test]
        public static void ReadExcelEditedPsms()
        {
            string psmFile = @"FileReadingTests\SearchResults\ExcelEditedPeptide.psmtsv";
            List<PsmFromTsv> parsedPsms = SpectrumMatchTsvReader.ReadPsmTsv(psmFile, out var warnings);
            Assert.AreEqual(1, parsedPsms.Count);
            IEnumerable<string> expectedIons = new string[] { "y3+1", "y4+1", "b4+1", "b5+1", "b6+1", "b8+1" };
            NUnit.Framework.Assert.That(6 == parsedPsms[0].MatchedIons.Select(p => p.Annotation).Intersect(expectedIons).Count());
        }

        [Test]
        public static void FailWhenPathIsBadAndContainsNoting()
        {
            string psmFile = @"DatabaseTests\bad4.fasta";
            var lines = File.ReadAllLines(psmFile).Length;

            // Throws the right type of exception
            NUnit.Framework.Assert.Throws<MzLibException>(() =>
            {
                SpectrumMatchTsvReader.ReadPsmTsv(psmFile, out _);
            });

            // Wrapped up the parsing exception in a MzLibException
            bool caught = false;
            List<string> warnings = [];
            List<PsmFromTsv> parsedPsms = [];
            try
            {
                parsedPsms = SpectrumMatchTsvReader.ReadPsmTsv(psmFile, out warnings);
            }
            catch (MzLibException e)
            {
                caught = true;
                NUnit.Framework.Assert.That(parsedPsms.Count == 0);
                NUnit.Framework.Assert.That(warnings.Count == lines);
                NUnit.Framework.Assert.That(e is MzLibException);
                NUnit.Framework.Assert.That(e.InnerException, Is.Not.Null);
                NUnit.Framework.Assert.That(e.InnerException, Is.TypeOf<MzLibException>());
                NUnit.Framework.Assert.That(e.InnerException.Message, Does.Contain("type not supported"));
            }

            NUnit.Framework.Assert.That(caught);
        }

        [Test]
        [TestCase(@"FileReadingTests\SearchResults\TDGPTMDSearchResults.psmtsv")]
        [TestCase(@"FileReadingTests\SearchResults\TDGPTMDSearchResults_NoNameAndGene.psmtsv")]
        public static void TestPsmFromTsvDisambiguatingConstructor(string file)
        {
            // initialize values
            string psmTsvPath = Path.Combine(TestContext.CurrentContext.TestDirectory, file);
            List<string> warnings = new();
            List<PsmFromTsv> psms = SpectrumMatchTsvReader.ReadPsmTsv(psmTsvPath, out warnings);
            PsmFromTsv psm = psms.First();

            bool missingNameAndGene = file.Contains("NoNameAndGene");

            // non ambiguous construction should not be successful
            string fullSeq = psm.FullSequence;
            fullSeq = fullSeq.Substring(0, fullSeq.Length - 1);
            PsmFromTsv modifiedPsm = new(psm, fullSeq);
            NUnit.Framework.Assert.That(modifiedPsm.FullSequence == fullSeq);

            // disambiguation construction
            var ambiguousPsms = psms.Where(p => p.FullSequence.Contains('|'));
            PsmFromTsv ambiguousPsm = ambiguousPsms.First();
            var fullSeqStrings = ambiguousPsm.FullSequence.Split('|');

            PsmFromTsv modifiedAmbiguousPsm = new(ambiguousPsm, fullSeqStrings[0]);
            List<string[]> test = new();
            foreach (var ambPsm in ambiguousPsms)
            {
                PsmFromTsv disambiguatedPSM = new(ambPsm, ambPsm.FullSequence.Split("|")[0]);
                NUnit.Framework.Assert.That(disambiguatedPSM.StartAndEndResiduesInProtein == ambPsm.StartAndEndResiduesInProtein.Split("|")[0]);
                NUnit.Framework.Assert.That(disambiguatedPSM.BaseSeq == ambPsm.BaseSeq.Split("|")[0]);
                NUnit.Framework.Assert.That(disambiguatedPSM.EssentialSeq == ambPsm.EssentialSeq.Split("|")[0]);
                NUnit.Framework.Assert.That(disambiguatedPSM.ProteinAccession == ambPsm.ProteinAccession.Split("|")[0]);
                NUnit.Framework.Assert.That(disambiguatedPSM.PeptideMonoMass == ambPsm.PeptideMonoMass.Split("|")[0]);
                NUnit.Framework.Assert.That(disambiguatedPSM.MassDiffDa == ambPsm.MassDiffDa.Split("|")[0]);
                NUnit.Framework.Assert.That(disambiguatedPSM.MassDiffPpm == ambPsm.MassDiffPpm.Split("|")[0]);

                var name = missingNameAndGene ? string.Empty : ambPsm.ProteinName.Split("|")[0];
                var gene = missingNameAndGene ? string.Empty : ambPsm.GeneName.Split("|")[0];

                NUnit.Framework.Assert.That(disambiguatedPSM.ProteinName == name);
                NUnit.Framework.Assert.That(disambiguatedPSM.GeneName == gene);

                for (int i = 0; i < ambPsm.MatchedIons.Count; i++)
                {
                    NUnit.Framework.Assert.That(disambiguatedPSM.MatchedIons[i] == ambPsm.MatchedIons[i]);
                }

                if (ambPsm.StartAndEndResiduesInProtein.Split("|").Count() > 1)
                {
                    for (int i = 1; i < ambPsm.StartAndEndResiduesInProtein.Split("|").Count(); i++)
                    {
                        disambiguatedPSM = new(ambPsm, ambPsm.FullSequence.Split("|")[i], i);
                        NUnit.Framework.Assert.That(disambiguatedPSM.StartAndEndResiduesInProtein == ambPsm.StartAndEndResiduesInProtein.Split("|")[i]);
                        NUnit.Framework.Assert.That(disambiguatedPSM.BaseSeq == ambPsm.BaseSeq.Split("|")[i]);
                        NUnit.Framework.Assert.That(disambiguatedPSM.EssentialSeq == ambPsm.EssentialSeq.Split("|")[i]);
                        NUnit.Framework.Assert.That(disambiguatedPSM.ProteinAccession == ambPsm.ProteinAccession.Split("|")[i]);
                        name = missingNameAndGene ? string.Empty : ambPsm.ProteinName.Split("|")[i];
                        gene = missingNameAndGene ? string.Empty : ambPsm.GeneName.Split("|")[i];
                        NUnit.Framework.Assert.That(disambiguatedPSM.ProteinName == name);
                        NUnit.Framework.Assert.That(disambiguatedPSM.GeneName == gene);

                        if (ambPsm.PeptideMonoMass.Split("|").Count() == 1)
                        {
                            NUnit.Framework.Assert.That(disambiguatedPSM.PeptideMonoMass == ambPsm.PeptideMonoMass.Split("|")[0]);
                            NUnit.Framework.Assert.That(disambiguatedPSM.MassDiffDa == ambPsm.MassDiffDa.Split("|")[0]);
                            NUnit.Framework.Assert.That(disambiguatedPSM.MassDiffPpm == ambPsm.MassDiffPpm.Split("|")[0]);
                        }
                        else
                        {
                            NUnit.Framework.Assert.That(disambiguatedPSM.PeptideMonoMass == ambPsm.PeptideMonoMass.Split("|")[i]);
                            NUnit.Framework.Assert.That(disambiguatedPSM.MassDiffDa == ambPsm.MassDiffDa.Split("|")[i]);
                            NUnit.Framework.Assert.That(disambiguatedPSM.MassDiffPpm == ambPsm.MassDiffPpm.Split("|")[i]);
                        }
                    }
                }
            }
        }

        [Test]
        public static void PrecursorMostAbundantMass_OptionalColumn_ReadsAndSurvivesDisambiguation()
        {
            string baseFile = Path.Combine(TestContext.CurrentContext.TestDirectory,
                @"FileReadingTests\SearchResults\TDGPTMDSearchResults.psmtsv");

            // A file WITHOUT the optional column: the property reads back null, so monoisotopic-mode
            // output is unaffected and old files still read.
            List<PsmFromTsv> withoutColumn = SpectrumMatchTsvReader.ReadPsmTsv(baseFile, out _);
            NUnit.Framework.Assert.That(withoutColumn.First().PrecursorMostAbundantMass, Is.Null);

            // Build a synthetic copy carrying "Precursor Most Abundant Mass" as the last column. Unlike the
            // mass-error column this is an observation of the precursor envelope, not a per-hypothesis value:
            // one number per row, never "|"-separated, even for an ambiguous match.
            string[] lines = File.ReadAllLines(baseFile);
            int headerWidth = lines[0].Split('\t').Length;
            var outLines = new List<string>
            {
                lines[0] + "\t" + SpectrumMatchFromTsvHeader.PrecursorMostAbundantMass
            };
            for (int i = 1; i < lines.Length; i++)
            {
                // Only append to rows that are exactly header-width, so the value always lands at the
                // registered column index. A ragged/short row would otherwise place it at that row's own
                // column count and the reader would map the wrong cell (mirrors the sibling test's guard).
                if (lines[i].Split('\t').Length != headerWidth)
                {
                    outLines.Add(lines[i]);
                    continue;
                }
                outLines.Add(lines[i] + "\t" + "1234.5678");
            }
            string syntheticFile = Path.Combine(TestContext.CurrentContext.TestDirectory,
                "PrecursorMostAbundantMass_synthetic.psmtsv");
            File.WriteAllLines(syntheticFile, outLines);

            try
            {
                List<PsmFromTsv> withColumn = SpectrumMatchTsvReader.ReadPsmTsv(syntheticFile, out _);

                PsmFromTsv psm = withColumn.First();
                NUnit.Framework.Assert.That(psm.PrecursorMostAbundantMass, Is.EqualTo(1234.5678).Within(1e-6));

                // The monoisotopic precursor mass is untouched by the new column.
                NUnit.Framework.Assert.That(psm.PrecursorMass,
                    Is.EqualTo(withoutColumn.First().PrecursorMass).Within(1e-6));

                // Disambiguating an ambiguous match carries the observation through unchanged - the envelope
                // apex is a property of the scan, so every hypothesis of the match shares it. Anchor the
                // ambiguous row's value to the concrete expectation first, so a null on either side fails
                // rather than letting the comparison degenerate to null == null.
                PsmFromTsv ambiguous = withColumn.First(p => p.FullSequence.Contains('|'));
                NUnit.Framework.Assert.That(ambiguous.PrecursorMostAbundantMass, Is.EqualTo(1234.5678).Within(1e-6));
                PsmFromTsv disambiguated = new(ambiguous, ambiguous.FullSequence.Split('|')[0], 0);
                NUnit.Framework.Assert.That(disambiguated.PrecursorMostAbundantMass,
                    Is.EqualTo(ambiguous.PrecursorMostAbundantMass));
            }
            finally
            {
                File.Delete(syntheticFile);
            }
        }

        [Test]
        public static void MostAbundantMassDiffPpm_OptionalColumn_ReadsAndDisambiguates()
        {
            string baseFile = Path.Combine(TestContext.CurrentContext.TestDirectory,
                @"FileReadingTests\SearchResults\TDGPTMDSearchResults.psmtsv");

            // A file WITHOUT the optional column: the property reads back null. The reader only
            // looks for the column when it is present, so monoisotopic-mode output is unaffected.
            List<PsmFromTsv> withoutColumn = SpectrumMatchTsvReader.ReadPsmTsv(baseFile, out _);
            NUnit.Framework.Assert.That(withoutColumn.First().MostAbundantMassDiffPpm, Is.Null);

            // Build a synthetic copy that DOES carry "Most Abundant Mass Diff (ppm)" as the last column.
            // Each row's cell mirrors the "|"-cardinality of that row's monoisotopic-mass cell, so an
            // ambiguous match disambiguates to the correct segment exactly as MassDiffPpm does.
            string[] lines = File.ReadAllLines(baseFile);
            string[] headerCells = lines[0].Split('\t');
            int monoIdx = Array.IndexOf(headerCells, SpectrumMatchFromTsvHeader.PeptideMonoMass);
            var outLines = new List<string>
            {
                lines[0] + "\t" + SpectrumMatchFromTsvHeader.MostAbundantMassDiffPpm
            };
            for (int i = 1; i < lines.Length; i++)
            {
                string[] cells = lines[i].Split('\t');
                if (cells.Length <= monoIdx) // blank or ragged line: leave it for the reader to skip
                {
                    outLines.Add(lines[i]);
                    continue;
                }
                int segments = cells[monoIdx].Split('|').Length;
                string cell = string.Join("|", Enumerable.Range(0, segments).Select(k => $"{10 + k}.5"));
                outLines.Add(lines[i] + "\t" + cell);
            }
            string syntheticFile = Path.Combine(TestContext.CurrentContext.TestDirectory,
                "MostAbundantMassDiffPpm_synthetic.psmtsv");
            File.WriteAllLines(syntheticFile, outLines);

            try
            {
                List<PsmFromTsv> withColumn = SpectrumMatchTsvReader.ReadPsmTsv(syntheticFile, out _);

                // Main-constructor read of the present optional column (single-segment, unambiguous row).
                PsmFromTsv single = withColumn.First(p => !p.FullSequence.Contains('|'));
                NUnit.Framework.Assert.That(single.MostAbundantMassDiffPpm, Is.EqualTo("10.5"));

                // Non-ambiguous disambiguation copies the value straight through.
                PsmFromTsv clone = new(single, single.FullSequence, 0);
                NUnit.Framework.Assert.That(clone.MostAbundantMassDiffPpm, Is.EqualTo(single.MostAbundantMassDiffPpm));

                // Ambiguous row with a single monoisotopic-mass segment -> the "count == 1" branch
                // resolves the optional column to segment [0].
                PsmFromTsv singleMonoAmbiguous = withColumn.First(p =>
                    p.FullSequence.Contains('|') && p.MonoisotopicMassString != null
                    && !p.MonoisotopicMassString.Contains('|') && p.MostAbundantMassDiffPpm != null);
                PsmFromTsv disambSingle = new(singleMonoAmbiguous, singleMonoAmbiguous.FullSequence.Split('|')[0], 0);
                NUnit.Framework.Assert.That(disambSingle.MostAbundantMassDiffPpm,
                    Is.EqualTo(singleMonoAmbiguous.MostAbundantMassDiffPpm.Split('|')[0]));

                // Ambiguous row with multiple monoisotopic-mass segments -> the "else" branch resolves
                // the optional column to the chosen index (0 here) segment.
                PsmFromTsv multiMonoAmbiguous = withColumn.First(p =>
                    p.FullSequence.Contains('|') && p.MonoisotopicMassString != null
                    && p.MonoisotopicMassString.Contains('|')
                    && p.MostAbundantMassDiffPpm != null && p.MostAbundantMassDiffPpm.Contains('|'));
                PsmFromTsv disambMulti = new(multiMonoAmbiguous, multiMonoAmbiguous.FullSequence.Split('|')[0], 0);
                NUnit.Framework.Assert.That(disambMulti.MostAbundantMassDiffPpm,
                    Is.EqualTo(multiMonoAmbiguous.MostAbundantMassDiffPpm.Split('|')[0]));
            }
            finally
            {
                File.Delete(syntheticFile);
            }
        }

        [Test]
        public static void LocalizationProbabilityColumns_AbsentInOldFiles_ReadAsNull()
        {
            string baseFile = Path.Combine(TestContext.CurrentContext.TestDirectory,
                @"FileReadingTests\SearchResults\TDGPTMDSearchResults.psmtsv");

            // A file written before the localization columns existed still reads, with every value null.
            List<PsmFromTsv> psms = SpectrumMatchTsvReader.ReadPsmTsv(baseFile, out _);
            NUnit.Framework.Assert.That(psms, Is.Not.Empty);
            NUnit.Framework.Assert.That(psms.All(p => p.LocalizedPlacement == null));
            NUnit.Framework.Assert.That(psms.All(p => p.LocalizationProbability == null));
            NUnit.Framework.Assert.That(psms.All(p => p.LocalizationQValue == null));
        }

        [Test]
        public static void LocalizationProbabilityColumns_ReadAndSurviveDisambiguation()
        {
            string baseFile = Path.Combine(TestContext.CurrentContext.TestDirectory,
                @"FileReadingTests\SearchResults\TDGPTMDSearchResults.psmtsv");
            List<PsmFromTsv> withoutColumns = SpectrumMatchTsvReader.ReadPsmTsv(baseFile, out _);

            // Build a synthetic copy carrying the three columns last. Odd rows get a full result, even rows
            // blank cells (what MetaMorpheus writes when nothing was computed), and every fourth row a blank
            // q-value alone (a decoy, an unconfident match, or a match with only one possible placement).
            string[] lines = File.ReadAllLines(baseFile);
            int headerWidth = lines[0].Split('\t').Length;
            var outLines = new List<string>
            {
                string.Join("\t", lines[0], SpectrumMatchFromTsvHeader.LocalizedPlacement,
                    SpectrumMatchFromTsvHeader.LocalizationProbability, SpectrumMatchFromTsvHeader.LocalizationQValue)
            };
            for (int i = 1; i < lines.Length; i++)
            {
                // only header-width rows, so the cells land at the registered column indices
                if (lines[i].Split('\t').Length != headerWidth)
                {
                    outLines.Add(lines[i]);
                    continue;
                }
                string cells = (i % 2 == 0) ? "\t\t"
                    : (i % 4 == 3) ? "S3,T4\t0.875\t"
                    : "S3,T4\t0.875\t0.0125";
                outLines.Add(lines[i] + "\t" + cells);
            }
            string syntheticFile = Path.Combine(TestContext.CurrentContext.TestDirectory,
                "LocalizationProbabilityColumns_synthetic.psmtsv");
            File.WriteAllLines(syntheticFile, outLines);

            try
            {
                List<PsmFromTsv> withColumns = SpectrumMatchTsvReader.ReadPsmTsv(syntheticFile, out _);
                // the new columns do not change which rows read
                NUnit.Framework.Assert.That(withColumns.Count, Is.EqualTo(withoutColumns.Count));

                PsmFromTsv full = withColumns.First(p => p.LocalizationQValue != null);
                NUnit.Framework.Assert.That(full.LocalizedPlacement, Is.EqualTo("S3,T4"));
                NUnit.Framework.Assert.That(full.LocalizationProbability, Is.EqualTo(0.875).Within(1e-9));
                NUnit.Framework.Assert.That(full.LocalizationQValue, Is.EqualTo(0.0125).Within(1e-9));

                PsmFromTsv noQValue = withColumns.First(p => p.LocalizedPlacement != null && p.LocalizationQValue == null);
                NUnit.Framework.Assert.That(noQValue.LocalizationProbability, Is.EqualTo(0.875).Within(1e-9));

                // blank cells read as null, the same as a missing column
                PsmFromTsv blank = withColumns.First(p => p.LocalizedPlacement == null);
                NUnit.Framework.Assert.That(blank.LocalizationProbability, Is.Null);
                NUnit.Framework.Assert.That(blank.LocalizationQValue, Is.Null);
                NUnit.Framework.Assert.That(withColumns.Count(p => p.LocalizedPlacement == null), Is.GreaterThan(0));
                NUnit.Framework.Assert.That(withColumns.Count(p => p.LocalizedPlacement != null), Is.GreaterThan(0));

                // one value per match, so every candidate of an ambiguous match carries it unchanged
                PsmFromTsv ambiguous = withColumns.First(p => p.FullSequence.Contains('|') && p.LocalizedPlacement != null);
                PsmFromTsv disambiguated = new(ambiguous, ambiguous.FullSequence.Split('|')[0], 0);
                NUnit.Framework.Assert.That(disambiguated.LocalizedPlacement, Is.EqualTo("S3,T4"));
                NUnit.Framework.Assert.That(disambiguated.LocalizationProbability, Is.EqualTo(0.875).Within(1e-9));
                NUnit.Framework.Assert.That(disambiguated.LocalizationQValue, Is.EqualTo(ambiguous.LocalizationQValue));

                PsmFromTsv clone = new(full, full.FullSequence, 0);
                NUnit.Framework.Assert.That(clone.LocalizedPlacement, Is.EqualTo(full.LocalizedPlacement));
                NUnit.Framework.Assert.That(clone.LocalizationProbability, Is.EqualTo(full.LocalizationProbability));
                NUnit.Framework.Assert.That(clone.LocalizationQValue, Is.EqualTo(full.LocalizationQValue));
            }
            finally
            {
                File.Delete(syntheticFile);
            }
        }

        [Test]
        public static void TestParseModification()
        {
            string psmTsvPath = Path.Combine(TestContext.CurrentContext.TestDirectory, @"FileReadingTests\SearchResults\TDGPTMDSearchResults.psmtsv");
            List<string> warnings = new();
            List<PsmFromTsv> psms = SpectrumMatchTsvReader.ReadPsmTsv(psmTsvPath, out warnings).Take(20).ToList();
            NUnit.Framework.Assert.That(warnings.Count == 2);
            Assert.AreEqual("Could not read line: 2", warnings[0]);
            Assert.AreEqual("Warning: 1 PSMs were not read.", warnings[1]);

            // psm with single modification
            PsmFromTsv singleMod = psms[0];
            var modDict = SpectrumMatchFromTsv.ParseModifications(singleMod.FullSequence);
            NUnit.Framework.Assert.That(modDict.Count == 1);
            NUnit.Framework.Assert.That(modDict.ContainsKey(37));
            NUnit.Framework.Assert.That(modDict.Values.First().Contains("Common Fixed:Carbamidomethyl on C"));

            // psm with two modifications
            PsmFromTsv twoMods = psms[15];
            modDict = SpectrumMatchFromTsv.ParseModifications(twoMods.FullSequence);
            NUnit.Framework.Assert.That(modDict.Count == 2);
            NUnit.Framework.Assert.That(modDict.ContainsKey(0) && modDict.ContainsKey(104));
            Assert.AreEqual(modDict[0], "UniProt:N-acetylserine on S");
            Assert.AreEqual(modDict[104], "UniProt:N5-methylglutamine on Q");

            // test sequence with mods at all relevant positions. Mods include cation mod to test bracket selectivity when parsing mods. 
            string allPosSeq = "[mod type1: testmodW on N-term]S[mod type2: testmodX on S]TGTSQ[Common Artifact: Fe[II] on Q]ADDC[mod type3: testmodY on C]-[mod type4: testmodZ on C-Term]";
            // test if the locations of mods are correct
            modDict = SpectrumMatchFromTsv.ParseModifications(allPosSeq);
            NUnit.Framework.Assert.That(modDict.Count == 5);
            Assert.AreEqual(modDict.Keys.Order(), new List<int>{ 0, 1, 6, 10, 11 });
            Assert.AreEqual(modDict[0], "mod type1: testmodW on N-term");
            Assert.AreEqual(modDict[1], "mod type2: testmodX on S");
            Assert.AreEqual(modDict[6], "Common Artifact: Fe[II] on Q");
            Assert.AreEqual(modDict[10], "mod type3: testmodY on C");
            Assert.AreEqual(modDict[11], "mod type4: testmodZ on C-Term");
        }

        [Test]
        public static void TestToString()
        {
            string psmTsvPath = Path.Combine(TestContext.CurrentContext.TestDirectory, @"FileReadingTests\SearchResults\TDGPTMDSearchResults.psmtsv");
            List<string> warnings = new();
            List<PsmFromTsv> psms = SpectrumMatchTsvReader.ReadPsmTsv(psmTsvPath, out warnings).Take(3).ToList();
            NUnit.Framework.Assert.That(warnings.Count == 2);
            Assert.AreEqual("Could not read line: 2", warnings[0]);
            Assert.AreEqual("Warning: 1 PSMs were not read.", warnings[1]);

            NUnit.Framework.Assert.That(psms[0].FullSequence.Equals(psms[0].ToString()));
            NUnit.Framework.Assert.That(psms[1].FullSequence.Equals(psms[1].ToString()));
            NUnit.Framework.Assert.That(psms[2].FullSequence.Equals(psms[2].ToString()));
        }

        [Test]
        public static void TestParenthesesRemovalForSilac()
        {
            string baseSequence = "ASDF(+8.01)ASDF";
            string cleanedSequence = SpectrumMatchFromTsv.RemoveParentheses(baseSequence);
            Assert.IsTrue(cleanedSequence.Equals("ASDFASDF"));
        }

        /// <summary>
        /// An entrapment decoy ("ED") is a decoy for every purpose. <c>ToLibrarySpectrum</c> tested
        /// <c>== "D"</c> and so wrote ED PSMs into a spectral library as targets.
        /// </summary>
        [TestCase("T", false, false)]
        [TestCase("D", true, false)]
        [TestCase("ET", false, true)]
        [TestCase("ED", true, true)]
        [TestCase("T|ET", false, true)]
        [TestCase("T|D", true, false)]
        public static void EntrapmentLabelsReadTheSameOnEveryPath(string label, bool isDecoy, bool isEntrapment)
        {
            string template = Path.Combine(TestContext.CurrentContext.TestDirectory, "FileReadingTests", "SearchResults", "TDGPTMDSearchResults.psmtsv");
            string[] lines = File.ReadAllLines(template);
            int column = Array.IndexOf(lines[0].Split('\t'), SpectrumMatchFromTsvHeader.DecoyContaminantTarget);
            for (int i = 1; i < lines.Length; i++)
            {
                string[] fields = lines[i].Split('\t');
                if (fields.Length > column)
                {
                    fields[column] = label;
                    lines[i] = string.Join('\t', fields);
                }
            }
            string path = Path.Combine(TestContext.CurrentContext.TestDirectory, $"entrapmentLabel_{label.Replace('|', '_')}.psmtsv");
            File.WriteAllLines(path, lines);

            PsmFromTsv psm;
            LightWeightSpectralMatch lightweight;
            try
            {
                psm = SpectrumMatchTsvReader.ReadPsmTsv(path, out _).First();
                lightweight = LightWeightSpectralMatchReader.ReadTsv(path, out _).First();
            }
            finally
            {
                File.Delete(path);
            }

            NUnit.Framework.Assert.That(psm.DecoyContamTarget, Is.EqualTo(label));
            NUnit.Framework.Assert.That((psm.IsDecoy, psm.IsEntrapment), Is.EqualTo((isDecoy, isEntrapment)));
            NUnit.Framework.Assert.That(psm.ToLibrarySpectrum().IsDecoy, Is.EqualTo(isDecoy));
            NUnit.Framework.Assert.That((lightweight.IsDecoy, lightweight.IsEntrapment), Is.EqualTo((isDecoy, isEntrapment)),
                "the lightweight reader must agree with the full one");
        }

        /// <summary>
        /// A PSM read from a file counts as the share of an entrapment discovery its own label and
        /// full sequence give it. T|ET is half an entrapment PSM when the two sequences differ, and
        /// none when both proteins carry the same peptide.
        /// </summary>
        [TestCase("ET", "PEPTIDEK", 1.0)]
        [TestCase("T|ET", "PEPTIDEK|PEPTLDEK", 0.5)]
        [TestCase("T|ET", "PEPTIDEK", 0.0)]
        [TestCase("T|D", "PEPTIDEK|PEPTLDEK", 0.0)]
        public static void APsmReadsItsShareOfAnEntrapmentDiscovery(string label, string fullSequence, double expected)
        {
            string template = Path.Combine(TestContext.CurrentContext.TestDirectory, "FileReadingTests", "SearchResults", "TDGPTMDSearchResults.psmtsv");
            string[] lines = File.ReadAllLines(template);
            string[] header = lines[0].Split('\t');
            int labelColumn = Array.IndexOf(header, SpectrumMatchFromTsvHeader.DecoyContaminantTarget);
            int sequenceColumn = Array.IndexOf(header, SpectrumMatchFromTsvHeader.FullSequence);
            string[] fields = lines.Skip(1).Select(l => l.Split('\t')).First(f => f.Length == header.Length);
            fields[labelColumn] = label;
            fields[sequenceColumn] = fullSequence;
            string path = Path.Combine(TestContext.CurrentContext.TestDirectory,
                $"entrapmentFraction_{label.Replace('|', '_')}_{fullSequence.Replace('|', '_')}.psmtsv");
            File.WriteAllLines(path, new[] { lines[0], string.Join('\t', fields) });

            PsmFromTsv psm;
            try
            {
                psm = SpectrumMatchTsvReader.ReadPsmTsv(path, out _).Single();
            }
            finally
            {
                File.Delete(path);
            }

            NUnit.Framework.Assert.That(psm.EntrapmentFraction, Is.EqualTo(expected).Within(1e-12));
        }

        [Test]
        [TestCase("oglycoSinglePsms.psmtsv", "(y3-97.98)+1", 21290)]
        [TestCase("nglyco_f5.psmtsv", "(M0-1337.45)+2", 5557)]
        public static void NeutralLossIon_ReadsItsOwnIntensityAndMassError(string fileName, string annotation, double intensity)
        {
            // Regression test: the loss's own number shifted the count, so the charge was read as both values
            string path = Path.Combine(TestContext.CurrentContext.TestDirectory, "FileReadingTests", "SearchResults", fileName);
            MatchedFragmentIon ion = SpectrumMatchTsvReader.ReadTsv(path, out _).First().MatchedIons.First(i => i.Annotation == annotation);

            NUnit.Framework.Assert.That(ion.Intensity, Is.EqualTo(intensity));
            NUnit.Framework.Assert.That(ion.MassErrorDa, Is.EqualTo(0).Within(0.1));
        }

        [Test]
        public static void MatchedIon_WithNoIntensityValue_ReadsTheFallbackOfOne()
        {
            // An intensity entry that carries no number ("y1+1:") is read as 1, not thrown on
            string path = Path.Combine(TestContext.CurrentContext.TestDirectory, "FileReadingTests", "SearchResults", "oglycoSinglePsms.psmtsv");
            string[] lines = File.ReadAllLines(path);
            var header = SpectrumMatchTsvReader.ParseHeader(lines[0]);
            string[] fields = lines[1].Split('\t');
            int column = header[SpectrumMatchFromTsvHeader.MatchedIonIntensities];
            string annotation = fields[column].Substring(1, fields[column].IndexOf(':') - 1);
            fields[column] = "[" + annotation + ":" + fields[column].Substring(fields[column].IndexOfAny(new[] { ',', ']' }));

            var psm = new PsmFromTsv(string.Join('\t', fields), new[] { '\t' }, header);

            NUnit.Framework.Assert.That(psm.MatchedIons.First(i => i.Annotation == annotation).Intensity, Is.EqualTo(1));
        }

        [Test]
        public static void TestSimpleToLibrarySpectrum()
        {
            string psmTsvPath = Path.Combine(TestContext.CurrentContext.TestDirectory, @"FileReadingTests\SearchResults\TDGPTMDSearchResults.psmtsv");
            List<string> warnings = new();
            List<PsmFromTsv> psms = SpectrumMatchTsvReader.ReadPsmTsv(psmTsvPath, out warnings).Take(3).ToList();
            NUnit.Framework.Assert.That(psms.All(p => p.CollisionEnergy == null));
            NUnit.Framework.Assert.That(warnings.Count == 2);
            Assert.AreEqual("Could not read line: 2", warnings[0]);
            Assert.AreEqual("Warning: 1 PSMs were not read.", warnings[1]);

            string librarySpectrum = psms[0].ToLibrarySpectrum().ToString();

            string expectedLibrarySpectrum = File.ReadAllText(Path.Combine(TestContext.CurrentContext.TestDirectory, @"FileReadingTests\SearchResults\simple.msp"));

            //not a great way to test equality but we are experiencing a great deal of 10th digit rounding differences
            Assert.AreEqual(Regex.Matches(expectedLibrarySpectrum, "ppm").Count, Regex.Matches(librarySpectrum, "ppm").Count);


            //the code below tests the addition and correct output for neutral loss fragments
            Product p = new Product(ProductType.bWaterLoss, FragmentationTerminus.N, 1, 1, 1, 18);
            MatchedFragmentIon matchedIon = new(p, 1, 1, 1);
            psms[0].MatchedIons.Add(matchedIon);
            string librarySpectrumWithNeutralLoss = psms[0].ToLibrarySpectrum().ToString();

            NUnit.Framework.Assert.That(librarySpectrumWithNeutralLoss.Contains("WaterLoss"));
        }

        [Test]
        [TestCase("FileReader - PsmFromTsv")]
        [TestCase("FileReader - SpectrumMatchFromTsv")]
        [TestCase("File Construction - PsmFromTsv")]
        [TestCase("File Construction - SpectrumMatchFromTsv")]
        public static void TestPsmFiles(string fileLoadingType)
        {
            string psmTsvPath = Path.Combine(TestContext.CurrentContext.TestDirectory, @"FileReadingTests\SearchResults\TDGPTMDSearchResults.psmtsv");
            List<PsmFromTsv> psms = SpectrumMatchTsvReader.ReadPsmTsv(psmTsvPath, out var warnings);
            NUnit.Framework.Assert.That(warnings.Count == 2);

            IResultFile loadedFile = null;
            switch (fileLoadingType)
            {
                case "FileReader - PsmFromTsv":
                    var file = FileReader.ReadFile<PsmFromTsvFile>(psmTsvPath);
                    file.LoadResults();
                    NUnit.Framework.Assert.That(file.Results.Count == psms.Count);
                    loadedFile = file;
                    break;

                case "FileReader - SpectrumMatchFromTsv":
                    var file2 = FileReader.ReadFile<SpectrumMatchFromTsvFile>(psmTsvPath);
                    file2.LoadResults();
                    NUnit.Framework.Assert.That(file2.Results.Count == psms.Count);
                    loadedFile = file2;
                    break;

                case "File Construction - PsmFromTsv":
                    var file3 = new PsmFromTsvFile(psmTsvPath);
                    file3.LoadResults();
                    NUnit.Framework.Assert.That(file3.Results.Count == psms.Count);
                    loadedFile = file3;
                    break;

                case "File Construction - SpectrumMatchFromTsv":
                    var file4 = new SpectrumMatchFromTsvFile(psmTsvPath);
                    file4.LoadResults();
                    NUnit.Framework.Assert.That(file4.Results.Count == psms.Count);
                    loadedFile = file4;
                    break;

                default:
                    NUnit.Framework.Assert.Fail();
                    break;
            }

            NUnit.Framework.Assert.That(loadedFile.FileType == SupportedFileType.psmtsv);
            NUnit.Framework.Assert.Throws<NotImplementedException>(() => { loadedFile.WriteResults(""); });
        }

        [Test]
        public static void ReadPsmFromTsvWithNewHeaderTerms()
        {
            string psmTsvPath = Path.Combine(TestContext.CurrentContext.TestDirectory, @"FileReadingTests\SearchResults\NewHeader.psmtsv");
            List<PsmFromTsv> psms = SpectrumMatchTsvReader.ReadPsmTsv(psmTsvPath, out var warnings);
            NUnit.Framework.Assert.That(warnings.Count == 2);

            IResultFile loadedFile = null;
            var file = FileReader.ReadFile<PsmFromTsvFile>(psmTsvPath);
            file.LoadResults();
            NUnit.Framework.Assert.That(file.Results.Count == psms.Count);
            loadedFile = file;

            var testResult = file.First();
            NUnit.Framework.Assert.That(testResult != null);
            NUnit.Framework.Assert.That(!double.IsNaN(testResult.PEP));
            NUnit.Framework.Assert.That(!double.IsNaN(testResult.PEP_QValue));
            NUnit.Framework.Assert.That(!double.IsNaN(testResult.RetentionTime));
        }

        [Test]
        public static void ReadXLinkPsmFromTsv()
        {
            string psmTsvPath = Path.Combine(TestContext.CurrentContext.TestDirectory, @"FileReadingTests\SearchResults\XLink.psmtsv");
            List<PsmFromTsv> psms = SpectrumMatchTsvReader.ReadPsmTsv(psmTsvPath, out var warnings);

            IResultFile loadedFile = null;
            var file = FileReader.ReadFile<PsmFromTsvFile>(psmTsvPath);
            file.LoadResults();
            NUnit.Framework.Assert.That(file.Results.Count == psms.Count);
            loadedFile = file;
        }

        [Test]
        [TestCase("BottomUpExample.psmtsv")] // Bottom-Up
        [TestCase("TDGPTMDSearchResults.psmtsv")] // TopDown
        public static void TestProteinGroupInfos(string path)
        {
            string psmFilePath = Path.Combine(TestContext.CurrentContext.TestDirectory, @"FileReadingTests\SearchResults",
                path);
            List<PsmFromTsv> parsedPsms = SpectrumMatchTsvReader.ReadPsmTsv(psmFilePath, out var warnings);

            SpectrumMatchFromTsv ambiguousResult = parsedPsms.First(psm => psm.Accession.Contains("|"));
            NUnit.Framework.Assert.That(ambiguousResult.Accession.Contains("|"));
            int ambiguityCount = ambiguousResult.Accession.Count(c => c == '|') + 1;
            Assert.AreEqual(ambiguityCount, ambiguousResult.ProteinGroupInfos.Count);

            CollectionAssert.AreEquivalent(ambiguousResult.ProteinGroupInfos.Select(g => g.proteinAccessions).ToList(),
                ambiguousResult.Accession.Split('|').ToList());
            CollectionAssert.AreEquivalent(ambiguousResult.ProteinGroupInfos.Select(g => g.geneName).ToList(),
                ambiguousResult.GeneName.Split('|').ToList());
            Assert.AreEqual(ambiguousResult.ProteinGroupInfos.Select(g => g.organism).First(),
                ambiguousResult.OrganismName); // All these results are specific to one Organism, so no ambiguity at the organismLevel
        }

        [Test]
        [TestCase("BottomUpExample.psmtsv", "04-30-13_CAST_Frac5_4uL.raw", @"D:/Data/This/Is/A/Folder/Tree/04-30-13_CAST_Frac4_6uL.mzML")] // Bottom-Up
        [TestCase("TDGPTMDSearchResults.psmtsv", "TDGPTMDSearchSingleSpectra.raw", @"C:/Data/FXN3_tr1_032017-calib.mzML")] // TopDown
        public static void TestFileNameFilePathDictionary(string path, string filePathA, string filePathB)
        {
            string psmFilePath = Path.Combine(TestContext.CurrentContext.TestDirectory, @"FileReadingTests\SearchResults",
                path);
            IQuantifiableResultFile file = FileReader.ReadQuantifiableResultFile(psmFilePath);
            List<string> filePaths = new List<string> { filePathA, filePathB };

            var dictionary = file.FileNameToFilePath(filePaths);
            NUnit.Framework.Assert.That(dictionary.Count == 2);
            NUnit.Framework.Assert.That(file.GetQuantifiableResults().Any(p => p.FileName.Equals(dictionary.Keys.First())));
            NUnit.Framework.Assert.That(file.GetQuantifiableResults().Any(p => p.FileName.Equals(dictionary.Keys.Last())));
        }

        [Test]
        public static void TestPsmFromTsvIdentifications()
        {
            string psmFilePath = Path.Combine(TestContext.CurrentContext.TestDirectory, @"FileReadingTests\SearchResults", "BottomUpExample.psmtsv");

            IQuantifiableResultFile file = FileReader.ReadQuantifiableResultFile(psmFilePath);
            SpectraFileInfo f1 = new SpectraFileInfo("04-30-13_CAST_Frac5_4uL.raw", "A", 0, 0, 0);
            SpectraFileInfo f2 = new SpectraFileInfo(@"D:/Data/This/Is/A/Folder/Tree/04-30-13_CAST_Frac4_6uL.mzML", "A", 0, 0, 0);
            var ids = file.MakeIdentifications(new() { f1, f2});

            CollectionAssert.AreEquivalent(ids.Select(i => i.ModifiedSequence), file.GetQuantifiableResults().Select(i => i.FullSequence));
        }

        [Test]
        public static void FilteringParams_MatchedIonWithEnvelope_SpectrumMatchReaderPsm()
        {
            List<string> errors = new();
            string psmFilePath = Path.Combine(TestContext.CurrentContext.TestDirectory, @"FileReadingTests\SearchResults", "BottomUpExample.psmtsv");
            SpectrumMatchParsingParameters parsingParams = new SpectrumMatchParsingParameters
            {
                FragmentIonsHavePlaceholderForEnvelope = true
            };

            List<PsmFromTsv> results = SpectrumMatchTsvReader.ReadPsmTsv(psmFilePath, out errors, parsingParams);
            NUnit.Framework.Assert.That(errors.Count, Is.EqualTo(0));
            foreach (var ion in results.SelectMany(p => p.MatchedIons))
                NUnit.Framework.Assert.That(ion is MatchedFragmentIonWithEnvelope, $"Expected MatchedFragmentIonWithEnvelope but got {ion.GetType().Name}");
        }

        [Test]
        public static void FilteringParams_MatchedIonWithEnvelope_SpectrumMatchReaderGeneric()
        {
            List<string> errors = new();
            string psmFilePath = Path.Combine(TestContext.CurrentContext.TestDirectory, @"FileReadingTests\SearchResults", "BottomUpExample.psmtsv");
            SpectrumMatchParsingParameters parsingParams = new SpectrumMatchParsingParameters
            {
                FragmentIonsHavePlaceholderForEnvelope = true
            };

            List<PsmFromTsv> results = SpectrumMatchTsvReader.ReadTsv<PsmFromTsv>(psmFilePath, out errors, parsingParams);
            NUnit.Framework.Assert.That(errors.Count, Is.EqualTo(0));
            foreach (var ion in results.SelectMany(p => p.MatchedIons))
                NUnit.Framework.Assert.That(ion is MatchedFragmentIonWithEnvelope, $"Expected MatchedFragmentIonWithEnvelope but got {ion.GetType().Name}");
        }

        [Test]
        public static void FilteringParams_MatchedIonWithEnvelope_PsmFromTsvFile()
        {
            string psmFilePath = Path.Combine(TestContext.CurrentContext.TestDirectory, @"FileReadingTests\SearchResults", "BottomUpExample.psmtsv");
            SpectrumMatchParsingParameters parsingParams = new SpectrumMatchParsingParameters
            {
                FragmentIonsHavePlaceholderForEnvelope = true
            };

            List<PsmFromTsv> results = new PsmFromTsvFile(psmFilePath, parsingParams).Results;
            foreach (var ion in results.SelectMany(p => p.MatchedIons))
                NUnit.Framework.Assert.That(ion is MatchedFragmentIonWithEnvelope, $"Expected MatchedFragmentIonWithEnvelope but got {ion.GetType().Name}");
        }

        [Test]
        public static void FilteringParams_MatchedIonWithEnvelope_SpectrumMatchReaderPsm_Glyco()
        {
            List<string> errors = new();
            string psmFilePath = Path.Combine(TestContext.CurrentContext.TestDirectory, @"FileReadingTests\SearchResults\oglyco.psmtsv");
            SpectrumMatchParsingParameters parsingParams = new SpectrumMatchParsingParameters
            {
                FragmentIonsHavePlaceholderForEnvelope = true
            };

            List<GlycoPsmFromTsv> results = SpectrumMatchTsvReader.ReadGlycoPsmTsv(psmFilePath, out errors, parsingParams);
            NUnit.Framework.Assert.That(errors.Count, Is.EqualTo(0));
            foreach (var ion in results.SelectMany(p => p.MatchedIons))
                NUnit.Framework.Assert.That(ion is MatchedFragmentIonWithEnvelope, $"Expected MatchedFragmentIonWithEnvelope but got {ion.GetType().Name}");
        }

        [Test]
        public static void FilteringParams_MatchedIonWithEnvelope_SpectrumMatchReaderGeneric_Glyco()
        {
            List<string> errors = new();
            string psmFilePath = Path.Combine(TestContext.CurrentContext.TestDirectory, @"FileReadingTests\SearchResults\oglyco.psmtsv");
            SpectrumMatchParsingParameters parsingParams = new SpectrumMatchParsingParameters
            {
                FragmentIonsHavePlaceholderForEnvelope = true
            };

            List<GlycoPsmFromTsv> results = SpectrumMatchTsvReader.ReadTsv<GlycoPsmFromTsv>(psmFilePath, out errors, parsingParams);
            NUnit.Framework.Assert.That(errors.Count, Is.EqualTo(0));
            foreach (var ion in results.SelectMany(p => p.MatchedIons))
                NUnit.Framework.Assert.That(ion is MatchedFragmentIonWithEnvelope, $"Expected MatchedFragmentIonWithEnvelope but got {ion.GetType().Name}");
        }

        [Test]
        public static void FilteringParams_DoNotParseFragmentIons()
        {
            string psmFilePath = Path.Combine(TestContext.CurrentContext.TestDirectory, @"FileReadingTests\SearchResults", "BottomUpExample.psmtsv");
            SpectrumMatchParsingParameters parsingParams = new SpectrumMatchParsingParameters
            {
                ParseMatchedFragmentIons = false
            };

            List<PsmFromTsv> results = new PsmFromTsvFile(psmFilePath, parsingParams).Results;
            foreach (var psm in results)
                NUnit.Framework.Assert.That(psm.MatchedIons, Is.Null.Or.Empty, $"Expected no matched ions but got {psm.MatchedIons?.Count ?? 0}");
        }

        [Test]
        public static void CTerminalResiduePositions_AgreeWithDocumentedOneBasedPosition()
        {
            string searchResultsDirectory = Path.Combine(TestContext.CurrentContext.TestDirectory,
                @"FileReadingTests\SearchResults");
            var psms = SpectrumMatchTsvReader.ReadPsmTsv(
                    Path.Combine(searchResultsDirectory, "BottomUpExample.psmtsv"), out _)
                .Cast<SpectrumMatchFromTsv>()
                .Concat(SpectrumMatchTsvReader.ReadGlycoPsmTsv(
                    Path.Combine(searchResultsDirectory, "oglyco.psmtsv"), out _));

            var cTerminalIons = psms
                .Where(psm => !psm.BaseSeq.Contains('|'))
                .SelectMany(psm => psm.MatchedIons
                    .Where(ion => ion.NeutralTheoreticalProduct.Terminus is FragmentationTerminus.C or FragmentationTerminus.ThreePrime)
                    .Select(ion => (Psm: psm, Ion: ion)))
                .ToList();

            NUnit.Framework.Assert.That(cTerminalIons, Is.Not.Empty);
            foreach (var match in cTerminalIons)
            {
                int sequenceLength = match.Psm.BaseSeq.Length;
                NUnit.Framework.Assert.That(match.Ion.NeutralTheoreticalProduct.ResiduePosition,
                    Is.EqualTo(sequenceLength - match.Ion.NeutralTheoreticalProduct.FragmentNumber + 1),
                    match.Ion.Annotation);
            }
        }

        /// <summary>
        /// Every PSM reader asks DecoyContaminantTargetLabel, so a value that is not a label is neither
        /// decoy nor entrapment on any path. Only the helper was tested with such a value. On real
        /// labels a raw <c>Contains('D')</c> or <c>Contains('E')</c> agrees with the helper, so any
        /// reader could revert to the raw test and nothing failed.
        /// </summary>
        [TestCase("Output too long for Excel")]
        [TestCase("Decoy")]
        public static void AValueThatIsNotALabelIsNeitherDecoyNorEntrapmentOnAnyPsmPath(string label)
        {
            string template = Path.Combine(TestContext.CurrentContext.TestDirectory, "FileReadingTests", "SearchResults", "TDGPTMDSearchResults.psmtsv");
            string[] lines = File.ReadAllLines(template);
            string[] header = lines[0].Split('\t');
            int column = Array.IndexOf(header, SpectrumMatchFromTsvHeader.DecoyContaminantTarget);
            string[] fields = lines.Skip(1).Select(l => l.Split('\t')).First(f => f.Length == header.Length);
            fields[column] = label;

            string directory = Path.Combine(Path.GetTempPath(), "mzLibTest_" + Guid.NewGuid().ToString("N"));
            Directory.CreateDirectory(directory);
            string path = Path.Combine(directory, "notALabel.psmtsv");
            PsmFromTsv psm;
            LightWeightSpectralMatch lightweight;
            try
            {
                File.WriteAllLines(path, new[] { lines[0], string.Join('\t', fields) });
                psm = SpectrumMatchTsvReader.ReadPsmTsv(path, out _).Single();
                lightweight = LightWeightSpectralMatchReader.ReadTsv(path, out _).Single();
            }
            finally
            {
                Directory.Delete(directory, true);
            }

            NUnit.Framework.Assert.That(psm.DecoyContamTarget, Is.EqualTo(label));
            NUnit.Framework.Assert.That((psm.IsDecoy, psm.IsEntrapment), Is.EqualTo((false, false)));
            NUnit.Framework.Assert.That(psm.ToLibrarySpectrum().IsDecoy, Is.False);
            NUnit.Framework.Assert.That((lightweight.IsDecoy, lightweight.IsEntrapment), Is.EqualTo((false, false)),
                "the lightweight reader must agree with the full one");
        }
    }
}
