using System;
using System.Collections.Generic;
using System.Diagnostics.CodeAnalysis;
using System.IO;
using System.Linq;
using MzLibUtil;
using NUnit.Framework;
using Readers;

namespace Test.FileReadingTests.ReadersInfrastructure
{
    [TestFixture]
    [ExcludeFromCodeCoverage]
    internal class TestSupportedFileExtensions
    {
        private static IEnumerable<TestCaseData> SupportedFileTypeTestCases()
        {
            yield return new TestCaseData(@"FileReadingTests\ExternalFileTypes\Ms2Feature_FlashDeconvOpenMs3.0.0_ms2.feature", SupportedFileType.Ms2Feature);
            yield return new TestCaseData(@"FileReadingTests\ExternalFileTypes\Ms1Feature_TopFDv1.6.2_ms1.feature", SupportedFileType.Ms1Feature);
            yield return new TestCaseData(@"FileReadingTests\ExternalFileTypes\mzrt_TopFDv1.6.2.mzrt.csv", SupportedFileType.TopFDMzrt);
            yield return new TestCaseData(@"FileReadingTests\ExternalFileTypes\Ms1Tsv_FlashDeconvOpenMs3.0.0_ms1.tsv", SupportedFileType.Ms1Tsv_FlashDeconv);
            yield return new TestCaseData(@"FileReadingTests\ExternalFileTypes\Tsv_FlashDeconvOpenMs3.0.0.tsv", SupportedFileType.Tsv_FlashDeconv);
            yield return new TestCaseData(@"FileReadingTests\SearchResults\ExcelEditedPeptide.psmtsv", SupportedFileType.psmtsv);
            yield return new TestCaseData(@"FileReadingTests\ExternalFileTypes\ToppicPrsm_TopPICv1.6.2_prsm.tsv", SupportedFileType.ToppicPrsm);
            yield return new TestCaseData(@"FileReadingTests\ExternalFileTypes\ToppicProteofrom_TopPICv1.6.2_proteoform.tsv", SupportedFileType.ToppicProteoform);
            yield return new TestCaseData(@"FileReadingTests\ExternalFileTypes\ToppicProteofromSingle_TopPICv1.6.2_proteoform_single.tsv", SupportedFileType.ToppicProteoformSingle);
            yield return new TestCaseData(@"FileReadingTests\ExternalFileTypes\ToppicPrsmSingle_TopPICv1.6.2_prsm_single.tsv", SupportedFileType.ToppicPrsmSingle);
            yield return new TestCaseData(@"FileReadingTests\ExternalFileTypes\FraggerPsm_FragPipev21.1_psm.tsv", SupportedFileType.MsFraggerPsm);
            yield return new TestCaseData(@"FileReadingTests\ExternalFileTypes\FraggerPeptide_FragPipev21.1individual_peptide.tsv", SupportedFileType.MsFraggerPeptide);
            yield return new TestCaseData(@"FileReadingTests\ExternalFileTypes\FraggerProtein_FragPipev21.1individual_protein.tsv", SupportedFileType.MsFraggerProtein);
            yield return new TestCaseData(@"FileReadingTests\ExternalFileTypes\FraggerPeptide_FragPipev21.1combined_peptide.tsv", SupportedFileType.MsFraggerPeptide);
            yield return new TestCaseData(@"FileReadingTests\ExternalFileTypes\FraggerProtein_FragPipev21.1combined_protein.tsv", SupportedFileType.MsFraggerProtein);
            yield return new TestCaseData(@"FileReadingTests\ExternalFileTypes\FlashLFQ_MzLib1.0.549_QuantifiedPeaks.tsv", SupportedFileType.FlashLFQQuantifiedPeak);
            yield return new TestCaseData(@"FileReadingTests\ExternalFileTypes\MsPathFinderT_TargetResults_IcTarget.tsv", SupportedFileType.MsPathFinderTTargets);
            yield return new TestCaseData(@"FileReadingTests\ExternalFileTypes\MsPathFinderT_DecoyResults_IcDecoy.tsv", SupportedFileType.MsPathFinderTDecoys);
            yield return new TestCaseData(@"FileReadingTests\ExternalFileTypes\MsPathFinderT_AllResults_IcTda.tsv", SupportedFileType.MsPathFinderTAllResults);
            yield return new TestCaseData(@"FileReadingTests\ExternalFileTypes\crux.txt", SupportedFileType.CruxResult);
            yield return new TestCaseData(@"FileReadingTests\ExternalFileTypes\EditedMSFraggerResults\experiment_annotation.tsv", SupportedFileType.ExperimentAnnotation);
            yield return new TestCaseData(@"FileReadingTests\SearchResults\XL_Intralinks.tsv", SupportedFileType.psmtsv);
            yield return new TestCaseData(@"DataFiles\sliced_ethcd.raw", SupportedFileType.ThermoRaw);
            yield return new TestCaseData(@"DataFiles\SmallCalibratibleYeast.mzml", SupportedFileType.MzML);
            yield return new TestCaseData(@"DataFiles\tester.mgf", SupportedFileType.Mgf);
            yield return new TestCaseData(@"DataFiles\centroid_1x_MS1_4x_autoMS2.d", SupportedFileType.BrukerD);
            yield return new TestCaseData(@"DataFiles\timsTOF_snippet.d", SupportedFileType.BrukerTimsTof);
            yield return new TestCaseData(@"FileReadingTests\ExternalFileTypes\Ms1Align_FlashDeconvOpenMs3.0.0_ms1.msalign", SupportedFileType.Ms1Align);
            yield return new TestCaseData(@"FileReadingTests\ExternalFileTypes\Ms2Align_FlashDeconvOpenMs3.0.0_ms2.msalign", SupportedFileType.Ms2Align);
            yield return new TestCaseData(@"FileReadingTests\ExternalFileTypes\Casanovo_5.2.2.mztab", SupportedFileType.CasanovoMzTab);
            yield return new TestCaseData(@"FileReadingTests\ExternalFileTypes\Casanovo_5.0.0.mztab", SupportedFileType.CasanovoMzTab);
            yield return new TestCaseData(@"FileReadingTests\ExternalFileTypes\MzTab\OpenMS3.7_ProteomicsLFQ_1_out.mzTab", SupportedFileType.MzTab);
            yield return new TestCaseData(@"FileReadingTests\ExternalFileTypes\MzTab\MaxQuant1.6.3.1_PXD011194_excerpt.mzTab", SupportedFileType.MzTab);
            yield return new TestCaseData(@"FileReadingTests\ExternalFileTypes\MzTab\ProteomeDiscoverer2.5_MSV000096151_excerpt.mzTab", SupportedFileType.MzTab);
            yield return new TestCaseData(@"FileReadingTests\ExternalFileTypes\MzTab\MassIVE_MSV000078886_excerpt.mzTab", SupportedFileType.MzTab);
            yield return new TestCaseData(@"FileReadingTests\ExternalFileTypes\MzTab\Mascot2.3_jmzTab_small_excerpt.mzTab", SupportedFileType.MzTab);
            yield return new TestCaseData(@"FileReadingTests\ExternalFileTypes\MzTab\PrideConverter_jmzTab_PRIDE_Example.mzTab", SupportedFileType.MzTab);
            yield return new TestCaseData(@"FileReadingTests\ExternalFileTypes\DiaNn_LongFormat_report.tsv", SupportedFileType.DiaNnReport);
            yield return new TestCaseData(@"FileReadingTests\ExternalFileTypes\DiaNn2_report.parquet", SupportedFileType.DiaNnReportParquet);
            yield return new TestCaseData(@"FileReadingTests\ExternalFileTypes\PXD000070.sdrf.tsv", SupportedFileType.Sdrf);
            yield return new TestCaseData(@"FileReadingTests\ExternalFileTypes\match_output_Lumos_Orbi.txt", SupportedFileType.PytheasResult);
            yield return new TestCaseData(@"DataFiles\PXD078927_msgf_1_1_0.mzid", SupportedFileType.MzIdentML);
            yield return new TestCaseData(@"DataFiles\SmallCalibratible_Yeast.mzID", SupportedFileType.MzIdentML);
            yield return new TestCaseData(@"DataFiles\PXD078927_msgf_1_1_0.mzid.gz", SupportedFileType.MzIdentMLGz);
            yield return new TestCaseData(@"FileReadingTests\ExternalFileTypes\MetaMorpheus_1.1.11_AllQuantifiedProteinGroups.tsv", SupportedFileType.MetaMorpheusQuantifiedProteinGroups);
            yield return new TestCaseData(@"FileReadingTests\ExternalFileTypes\MetaMorpheus_1.1.11_AllQuantifiedPeptides.tsv", SupportedFileType.FlashLFQQuantifiedPeptide);
            yield return new TestCaseData(@"FileReadingTests\ExternalFileTypes\MetaMorpheus_RNA_AllQuantifiedTranscriptGroups.tsv", SupportedFileType.MetaMorpheusQuantifiedTranscriptGroups);
            yield return new TestCaseData(@"FileReadingTests\ExternalFileTypes\MetaMorpheus_RNA_AllQuantifiedOligos.tsv", SupportedFileType.FlashLFQQuantifiedOligo);
            yield return new TestCaseData(@"FileReadingTests\DeNovoMapping\TestData\DeNovo_H1N1_C1_3_MappingSummary.tsv", SupportedFileType.DenovoMappingResult);
            yield return new TestCaseData(@"FileReadingTests\TestData\SiteOccupancy\Example_AllSiteOccupancy.tsv", SupportedFileType.SiteOccupancyTsv);
            yield return new TestCaseData(@"FileReadingTests\ExternalFileTypes\MaxQuant\MaxQuant2.1.0.0_PXD064681_msms.txt", SupportedFileType.MaxQuantMsms);
            yield return new TestCaseData(@"FileReadingTests\ExternalFileTypes\MaxQuant\MaxQuant2.1.0.0_PXD064681_evidence.txt", SupportedFileType.MaxQuantEvidence);
            yield return new TestCaseData(@"FileReadingTests\ExternalFileTypes\Spectronaut19_PG_Report.tsv", SupportedFileType.SpectronautProteinGroupReport);
            yield return new TestCaseData(@"FileReadingTests\ExternalFileTypes\SpectronautPrecursor_pep_Report.tsv", SupportedFileType.SpectronautPrecursorReport);
            yield return new TestCaseData(@"FileReadingTests\ExternalFileTypes\Spectronaut_TRICReport.tsv", SupportedFileType.SpectronautTricReport);
            yield return new TestCaseData(@"FileReadingTests\ExternalFileTypes\Spectronaut_PG_Pivot_Report.tsv", SupportedFileType.SpectronautPivotReport);
            yield return new TestCaseData(@"FileReadingTests\ExternalFileTypes\Spectronaut_PTMSiteReport.tsv", SupportedFileType.SpectronautPtmSiteReport);
            yield return new TestCaseData(@"FileReadingTests\ExternalFileTypes\Spectronaut19_ConditionSetup.tsv", SupportedFileType.SpectronautConditionSetup);
        }

        private static IEnumerable<SupportedFileType> EnumTestCases() => Enum.GetValues<SupportedFileType>();

        [Test, TestCaseSource(nameof(SupportedFileTypeTestCases))]
        [TestCase(@"FileReadingTests\ExternalFileTypes\XL_Intralinks_MIons.tsv", SupportedFileType.psmtsv)] // Read in intralink XL file even if it has a different extension
        public static void TestSupportedFileTypeExtensions(string filePath, SupportedFileType expectedType)
        {
            var supportedType = filePath.ParseFileType();
            Assert.That(supportedType, Is.EqualTo(expectedType));

            // These files are different ways of naming a psm file and will thus have different extensions when written by metamorpheus. 
            // The extension is not guaranteed to be the same as the file type.
            string[] skipTheseChecks = ["XL_Intralinks.tsv", "XL_Intralinks_MIons.tsv"];
            if (skipTheseChecks.Contains(Path.GetFileName(filePath)))
                return;

            var extension = expectedType.GetFileExtension();
            Assert.That(filePath.EndsWith(extension, StringComparison.InvariantCultureIgnoreCase));
        }

        [Test, TestCaseSource(nameof(SupportedFileTypeTestCases))]
        public static void TestIResultFileReaderWorks(string filePath, SupportedFileType expectedType)
        {
            IResultFile resultFile = FileReader.ReadResultFile(filePath);
            Assert.That(resultFile.FileType, Is.EqualTo(expectedType));
            Type resultFileClass = expectedType.GetResultFileType();
            var convertedFile = Convert.ChangeType(resultFile, resultFileClass);
            Assert.That(convertedFile, Is.Not.Null);
        }

        [Test]
        [TestCase("DatabaseTests/bad4.fasta", typeof(MzLibException))]
        [TestCase("DataFiles/xyzl.psmtsv", typeof(FileNotFoundException))]
        public static void TestIResultFileReaderThrowsException(string filePath, Type expectedExceptionType)
        {
            Assert.Throws(expectedExceptionType, () =>
            {
                FileReader.ReadResultFile(filePath);
            });
        }

        [Test]
        [TestCase(@"FileReadingTests\ExternalFileTypes\FraggerPsm_FragPipev21.1_psm.tsv", SupportedFileType.MsFraggerPsm)]
        [TestCase(@"FileReadingTests\ExternalFileTypes\DiaNn_LongFormat_report.tsv", SupportedFileType.DiaNnReport)]
        [TestCase(@"FileReadingTests\ExternalFileTypes\DiaNn2_report.parquet", SupportedFileType.DiaNnReportParquet)]
        [TestCase(@"FileReadingTests\ExternalFileTypes\Spectronaut_TRICReport.tsv", SupportedFileType.SpectronautTricReport)]
        [TestCase(@"FileReadingTests\ExternalFileTypes\SpectronautPrecursor_pep_Report.tsv", SupportedFileType.SpectronautPrecursorReport)]
        public static void TestIQuantifiableResultFileReaderWorks(string filePath, SupportedFileType expectedType)
        {
            IQuantifiableResultFile resultFile = FileReader.ReadQuantifiableResultFile(filePath);
            Assert.That(resultFile.FileType, Is.EqualTo(expectedType));
            Type resultFileClass = expectedType.GetResultFileType();
            var convertedFile = Convert.ChangeType(resultFile, resultFileClass);
            Assert.That(convertedFile, Is.Not.Null);
        }

        [Test]
        [TestCase("DataFiles/sliced_ethcd.raw", typeof(MzLibException))]
        [TestCase("DataFiles/xyzl.psmtsv", typeof(FileNotFoundException))]
        [TestCase(@"FileReadingTests\ExternalFileTypes\Ms1Feature_TopFDv1.6.2_ms1.feature", typeof(MzLibException))]
        public static void TestIQuantifiableResultFileReaderThrowsException(string filePath, Type expectedExceptionType)
        {
            Assert.Throws(expectedExceptionType, () =>
            {
                IResultFile resultFile = FileReader.ReadQuantifiableResultFile(filePath);
            });
        }

        [Test]
        public static void EnsureAllExtensionsAreUnique()
        {
            var allExtensions = Enum.GetValues<SupportedFileType>();
            Assert.That(allExtensions.Length, Is.EqualTo(allExtensions.Distinct().Count()));
        }

        [TestCaseSource(nameof(EnumTestCases))]
        public static void EnsureAllEnumExtensionsAreImplemented(SupportedFileType enumType)
        {
            // Ensure extensions are implemented for all enum values
            string extension = enumType.GetFileExtension();
            Assert.That(extension, Is.Not.Null.Or.Empty, $"Extension for {enumType} is not implemented.");

            // Ensure the enumType determination is implemented for all values 
            Type type = enumType.GetResultFileType();
            Assert.That(type, Is.Not.Null, $"Type for {enumType} is not implemented.");
        }

        [Test]
        public static void TestSupportedFileTypeExtension_Errors()
        {

            string badTest = "badFile.taco";
            Exception e = Assert.Throws<MzLibException>(() => badTest.ParseFileType());
            Assert.That(e?.Message, Is.EqualTo($"File type not supported"));

            badTest = "badTaco.feature";
            e = Assert.Throws<MzLibException>(() => badTest.ParseFileType());
            Assert.That(e?.Message, Is.EqualTo($"Feature file type not supported"));

            badTest = "badTaco.psm.csv";
            e = Assert.Throws<MzLibException>(() => badTest.ParseFileType());
            Assert.That(e?.Message, Is.EqualTo($"Csv file type not supported"));

            badTest = Path.Combine(TestContext.CurrentContext.TestDirectory, "ProteomicsTests", "ProteaseFilesForLoadingTests", "DoubleProtease.tsv");
            e = Assert.Throws<MzLibException>(() => badTest.ParseFileType());
            Assert.That(e?.Message, Is.EqualTo($"Tsv file type not supported"));

            badTest = Path.Combine(TestContext.CurrentContext.TestDirectory, "Codswallop_ms3.msalign");
            e = Assert.Throws<MzLibException>(() => badTest.ParseFileType());
            Assert.That(e?.Message, Is.EqualTo($"MsAlign file type not supported, must end with _msX.msalign where X is 1 or 2"));

            badTest = "reads.fastq.gz";
            e = Assert.Throws<MzLibException>(() => badTest.ParseFileType());
            Assert.That(e?.Message, Is.EqualTo($"Gz file type not supported"));

            var emptyFile = Path.Combine(TestContext.CurrentContext.TestDirectory, "emptyFile.tsv");
            File.Create(emptyFile).Close();
            e = Assert.Throws<MzLibException>(() => emptyFile.ParseFileType());
            Assert.That(e?.Message, Is.EqualTo($"Tsv file is empty"));
            File.Delete(emptyFile);

            // assure all values of enum have a file extension in the swithc method
            foreach (var value in Enum.GetValues<SupportedFileType>())
            {
                _ = value.GetFileExtension();
            }
        }

        [Test]
        public static void TestParseFileTypeMissingTxtFallsThroughToCrux()
        {
            string missingTxt = Path.Combine(TestContext.CurrentContext.TestDirectory, "definitely_missing_file_xyz.txt");
            Assert.That(File.Exists(missingTxt), Is.False);

            Assert.That(missingTxt.ParseFileType(), Is.EqualTo(SupportedFileType.CruxResult));
        }

        [Test]
        public static void TestGetFileExtension_Errors()
        {
            Exception e = Assert.Throws<MzLibException>(() => ((SupportedFileType)100).GetFileExtension());
            Assert.That(e?.Message,
                Is.EqualTo($"File type not supported"));
        }
    }
}
