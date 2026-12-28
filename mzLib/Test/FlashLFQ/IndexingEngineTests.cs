using System;
using NUnit.Framework;
using Readers;
using System.Collections.Generic;
using System.IO;
using System.Linq;
using Chemistry;
using FlashLFQ;
using MzLibUtil;
using Assert = NUnit.Framework.Legacy.ClassicAssert;
using MassSpectrometry;
using Test.FileReadingTests;

namespace Test.FlashLFQ
{
    [TestFixture]
    [System.Diagnostics.CodeAnalysis.ExcludeFromCodeCoverage]
    public static class IndexingEngineTests
    {

        private static string _fileToWrite = "indexingEngineTests.mzML";
        private static string _testMzMlFullFilePath = Path.Combine(TestContext.CurrentContext.TestDirectory, _fileToWrite);

        [OneTimeSetUp]
        public static void SetUp()
        {

            double intensity = 1e6;

            MsDataScan[] scanArrayAvailableToAllUnitTests = new MsDataScan[9];
            double[] intensityMultipliers = { 1, 2, 3, 4, 5, 4, 3, 2, 1 };

            // Create mzSpectra where two peaks appear very close together
            for (int s = 0; s < scanArrayAvailableToAllUnitTests.Length; s++)
            {
                double[] mz = new double[] { 500, 500.5, 501, 501.5, 502 };
                double[] intensities = Enumerable.Repeat(intensityMultipliers[s]*intensity, 5).ToArray();

                // add the scan
                scanArrayAvailableToAllUnitTests[s] = new MsDataScan(massSpectrum: new MzSpectrum(mz, intensities, false), oneBasedScanNumber: s + 1, msnOrder: 1, isCentroid: true,
                    polarity: Polarity.Positive, retentionTime: 1.0 + s / 10.0, scanWindowRange: new MzRange(400, 1600), scanFilter: "f",
                    mzAnalyzer: MZAnalyzerType.Orbitrap, totalIonCurrent: intensities.Sum(), injectionTime: 1.0, noiseData: null, nativeId: "scan=" + (s + 1));
            }

            // write the .mzML
            Readers.MzmlMethods.CreateAndWriteMyMzmlWithCalibratedSpectra(new FakeMsDataFile(scanArrayAvailableToAllUnitTests),
                _testMzMlFullFilePath, false);
        }

        [OneTimeTearDown]
        public static void TearDown()
        {
            File.Delete(_testMzMlFullFilePath);
        }

        [Test]
        public static void TestXicWithDoubleMzPeaks()
        {
            string fileToWrite = "myMzml.mzML";
            string peptide = "PEPTIDE";
            double intensity = 1e6;

            MsDataScan[] scans = new MsDataScan[10];
            double[] intensityMultipliers = { 1, 3, 1, 1, 3, 5, 10, 5, 3, 1 };
            ChemicalFormula cf = new Proteomics.AminoAcidPolymer.Peptide(peptide).GetChemicalFormula();
            IsotopicDistribution dist = IsotopicDistribution.GetDistribution(cf, 0.125, 1e-8);

            // Create mzSpectra where two peaks appear very close together
            for (int s = 0; s < scans.Length; s++)
            {
                double[] mz = dist.Masses.SelectMany(v => new List<double> { v.ToMz(1), (v + 0.0001).ToMz(1) }).ToArray();
                double[] intensities = dist.Intensities.SelectMany(v => new List<double> { v * intensity * intensityMultipliers[s], v * intensity }).ToArray();

                // add the scan
                scans[s] = new MsDataScan(massSpectrum: new MzSpectrum(mz, intensities, false), oneBasedScanNumber: s + 1, msnOrder: 1, isCentroid: true,
                    polarity: Polarity.Positive, retentionTime: 1.0 + s / 10.0, scanWindowRange: new MzRange(400, 1600), scanFilter: "f",
                    mzAnalyzer: MZAnalyzerType.Orbitrap, totalIonCurrent: intensities.Sum(), injectionTime: 1.0, noiseData: null, nativeId: "scan=" + (s + 1));
            }

            // write the .mzML
            Readers.MzmlMethods.CreateAndWriteMyMzmlWithCalibratedSpectra(new FakeMsDataFile(scans),
                Path.Combine(TestContext.CurrentContext.TestDirectory, fileToWrite), false);

            // set up spectra file info
            SpectraFileInfo file1 = new SpectraFileInfo(Path.Combine(TestContext.CurrentContext.TestDirectory, fileToWrite), "", 0, 0, 0);

            PeakIndexingEngine indexEngine = PeakIndexingEngine.InitializeIndexingEngine(file1);

            var xic = indexEngine.GetXicByScanIndex(dist.Masses.First().ToMz(1), zeroBasedStartIndex: 4, new PpmTolerance(20), 1);
            var shiftedXic = indexEngine.GetXicByScanIndex((dist.Masses.First() + 0.0001).ToMz(1), zeroBasedStartIndex: 4, new PpmTolerance(20), 1);

            Assert.That(xic.Count, Is.EqualTo(10));
            Assert.That(shiftedXic.Count, Is.EqualTo(10));
            Assert.That(Math.Abs(xic.First().M - shiftedXic.First().M), Is.GreaterThan(0.00001));

            // Check that the xics don't overlap at all
            xic.AddRange(shiftedXic);
            Assert.That(xic.ToHashSet().Count(), Is.EqualTo(20)); // The intersection of the two should yield twenty different IndexedMzPeaks 
        }

        [Test]
        public static void TestXicStops()
        {
            string fileToWrite = "myMzml.mzML";
            string peptide = "PEPTIDE";
            double intensity = 1e6;

            MsDataScan[] scans = new MsDataScan[10];
            double[] intensityMultipliers = { 1, 3, 0, 0, 3, 5, 10, 5, 3, 1 };
            ChemicalFormula cf = new Proteomics.AminoAcidPolymer.Peptide(peptide).GetChemicalFormula();
            IsotopicDistribution dist = IsotopicDistribution.GetDistribution(cf, 0.125, 1e-8);

            // Create mzSpectra where two peaks appear very close together
            for (int s = 0; s < scans.Length; s++)
            {
                double[] mz = dist.Masses.Select(v =>  v.ToMz(1)).ToArray();
                double[] intensities = dist.Intensities.Select(v => v * intensity * intensityMultipliers[s]).ToArray();

                // Turns out you can write a spectrum with a zero intensity peak and it's still recognized by FlashLFQ
                // So, this is a hack so that scans 3 and 4 don't have a peak at the mass We're looking for
                if(s == 2 || s == 3)
                {
                    mz = dist.Masses.Select(v => v.ToMz(2)).ToArray();
                }

                // add the scan
                scans[s] = new MsDataScan(massSpectrum: new MzSpectrum(mz, intensities, false), oneBasedScanNumber: s + 1, msnOrder: 1, isCentroid: true,
                    polarity: Polarity.Positive, retentionTime: 1.0 + s / 10.0, scanWindowRange: new MzRange(400, 1600), scanFilter: "f",
                    mzAnalyzer: MZAnalyzerType.Orbitrap, totalIonCurrent: intensities.Sum(), injectionTime: 1.0, noiseData: null, nativeId: "scan=" + (s + 1));
            }

            // write the .mzML
            Readers.MzmlMethods.CreateAndWriteMyMzmlWithCalibratedSpectra(new FakeMsDataFile(scans),
                Path.Combine(TestContext.CurrentContext.TestDirectory, fileToWrite), false);

            // set up spectra file info
            SpectraFileInfo file1 = new SpectraFileInfo(Path.Combine(TestContext.CurrentContext.TestDirectory, fileToWrite), "", 0, 0, 0);
            PeakIndexingEngine indexEngine = PeakIndexingEngine.InitializeIndexingEngine(file1);

            var xic = indexEngine.GetXicByScanIndex(dist.Masses.First().ToMz(1), zeroBasedStartIndex: 7, new PpmTolerance(20), 1);
            //var shiftedXic = indexEngine.GetXic((dist.Masses.First() + 0.0001).ToMz(1), zeroBasedStartIndex: 4, new PpmTolerance(20), 1);

            Assert.That(xic.Count, Is.EqualTo(6));
        }

        [Test]
        public static void TestXicIsBuiltFromDifferentBins()
        {
            string fileToWrite = "myMzml.mzML";
            string peptide = "PEPTIDE";
            double intensity = 1e6;

            MsDataScan[] scans = new MsDataScan[10];
            double[] intensityMultipliers = { 1, 3, 1, 1, 3, 5, 10, 5, 3, 1 };
            ChemicalFormula cf = new Proteomics.AminoAcidPolymer.Peptide(peptide).GetChemicalFormula();
            IsotopicDistribution dist = IsotopicDistribution.GetDistribution(cf, 0.125, 1e-8);

            // Create mzSpectra where two peaks appear very close together
            for (int s = 0; s < scans.Length; s++)
            {
                double[] mz = dist.Masses.Select(v => v.ToMz(1)).ToArray();
                double[] intensities = dist.Intensities.Select(v => v * intensity * intensityMultipliers[s]).ToArray();

                if (s % 2 == 0)
                {
                    mz = dist.Masses.Select(v => (v + 0.01).ToMz(1)).ToArray();
                }

                // add the scan
                scans[s] = new MsDataScan(massSpectrum: new MzSpectrum(mz, intensities, false), oneBasedScanNumber: s + 1, msnOrder: 1, isCentroid: true,
                    polarity: Polarity.Positive, retentionTime: 1.0 + s / 10.0, scanWindowRange: new MzRange(400, 1600), scanFilter: "f",
                    mzAnalyzer: MZAnalyzerType.Orbitrap, totalIonCurrent: intensities.Sum(), injectionTime: 1.0, noiseData: null, nativeId: "scan=" + (s + 1));
            }

            // write the .mzML
            Readers.MzmlMethods.CreateAndWriteMyMzmlWithCalibratedSpectra(new FakeMsDataFile(scans),
                Path.Combine(TestContext.CurrentContext.TestDirectory, fileToWrite), false);

            // set up spectra file info
            SpectraFileInfo file1 = new SpectraFileInfo(Path.Combine(TestContext.CurrentContext.TestDirectory, fileToWrite), "", 0, 0, 0);

            PeakIndexingEngine indexEngine = PeakIndexingEngine.InitializeIndexingEngine(file1);

            // due to the wide tolerance and the way the data was constructed, the XIC and shiftedXIC should match
            var xic = indexEngine.GetXicByScanIndex(dist.Masses.First().ToMz(1), zeroBasedStartIndex: 4, new PpmTolerance(20), 1);
            var shiftedXic = indexEngine.GetXicByScanIndex((dist.Masses.First() + 0.01).ToMz(1), zeroBasedStartIndex: 4, new PpmTolerance(20), 1);

            Assert.That(xic.Count, Is.EqualTo(10));
            Assert.That(shiftedXic.Count, Is.EqualTo(10));
            Assert.That(Math.Abs(xic.First().M - shiftedXic.First().M), Is.LessThan(0.00001));

            // Check that the xics are the same
            xic.AddRange(shiftedXic);
            Assert.That(xic.ToHashSet().Count(), Is.EqualTo(10)); // The intersection of the two should yield ten unique peaks
        }

        [Test]
        public static void TestInitializeIndexingEngine()
        {
            MsDataScan[] scans = new MsDataScan[10];
            for (int s = 0; s < scans.Length; s++)
            {
                scans[s] = new MsDataScan(massSpectrum: new MzSpectrum(new double[] { 1 }, new double[] { 1 }, false), oneBasedScanNumber: s + 1, msnOrder: 1, isCentroid: true,
                    polarity: Polarity.Positive, retentionTime: 1.0 + s / 10.0, scanWindowRange: new MzRange(400, 1600), scanFilter: "f",
                    mzAnalyzer: MZAnalyzerType.Orbitrap, totalIonCurrent: 0, injectionTime: 1.0, noiseData: null, nativeId: "scan=" + (s + 1));
            }

            var indexingEngine = PeakIndexingEngine.InitializeIndexingEngine(scans);
            Assert.IsNotNull(indexingEngine);
        }

        [Test]
        public static void TestGetIndexedPeakWithoutChargeState()
        {
            MsDataFile testFile = MsDataFileReader.GetDataFile(_testMzMlFullFilePath);
            var indexingEngine = PeakIndexingEngine.InitializeIndexingEngine(testFile);
            var peak = indexingEngine.GetIndexedPeak(500, 5, new PpmTolerance(20));
            Assert.IsNotNull(peak);
            Assert.That(peak.M, Is.EqualTo(500).Within(0.001));
            Assert.That(peak.ZeroBasedScanIndex, Is.EqualTo(5));
        }

        [Test]
        public static void TestGetXicWithRetentionTime()
        {
            MsDataFile testFile = MsDataFileReader.GetDataFile(_testMzMlFullFilePath);
            var indexingEngine = PeakIndexingEngine.InitializeIndexingEngine(testFile);
            var xic = indexingEngine.GetXic(500.0, 1.0, new PpmTolerance(20), 1);
            Assert.IsNotNull(xic);
            Assert.That(xic.Count, Is.EqualTo(9));
        }

        [Test]
        public static void TestGetXicWithStartIndex()
        {
            MsDataFile testFile = MsDataFileReader.GetDataFile(_testMzMlFullFilePath);
            var indexingEngine = PeakIndexingEngine.InitializeIndexingEngine(testFile);
            var xic = indexingEngine.GetXicByScanIndex(500.0, 0, new PpmTolerance(20), 1);
            Assert.IsNotNull(xic);
            Assert.That(xic.Count, Is.EqualTo(9));
        }

        [Test]
        public static void TestMissingXic()
        {
            MsDataFile testFile = MsDataFileReader.GetDataFile(_testMzMlFullFilePath);
            var indexingEngine = PeakIndexingEngine.InitializeIndexingEngine(testFile);
            var xic = indexingEngine.GetXicByScanIndex(400.0, 0, new PpmTolerance(20), 1);
            Assert.IsNotNull(xic);
            Assert.IsEmpty(xic);
        }

        [Test]
        public static void TestNotIndexedException()
         {
            PeakIndexingEngine indexingEngine = new();
            Assert.Throws<MzLibException>(() => indexingEngine.GetXicByScanIndex(500.0, 0, new PpmTolerance(20), 1));
        }

        [Test]
        public static void TestMassIndexingEngine()
        {
            string peptide = "PEPTIDE";
            double intensity = 1e6;
            var deconParameters = new ClassicDeconvolutionParameters(1, 20, 4, 3);

            MsDataScan[] scans = new MsDataScan[10];
            double[] intensityMultipliers = { 1, 3, 1, 1, 3, 5, 10, 5, 3, 1 };
            ChemicalFormula cf = new Proteomics.AminoAcidPolymer.Peptide(peptide).GetChemicalFormula();
            IsotopicDistribution dist = IsotopicDistribution.GetDistribution(cf, 0.125, 1e-8);
            int minCharge = 1; // Set a minimum charge state for indexing

            // Create mzSpectra
            for (int s = 0; s < scans.Length; s++)
            {
                double[] mz = dist.Masses.Select(v => v.ToMz(minCharge + 1)).Concat(dist.Masses.Select(v => v.ToMz(minCharge))).ToArray();
                double[] intensities = dist.Intensities.Select(v => v * intensity * intensityMultipliers[s]).Concat(dist.Intensities.Select(v => v * intensity * intensityMultipliers[s])).ToArray();

                // add the scan
                scans[s] = new MsDataScan(massSpectrum: new MzSpectrum(mz, intensities, false), oneBasedScanNumber: s + 1, msnOrder: 1, isCentroid: true,
                    polarity: Polarity.Positive, retentionTime: 1.0 + s / 10.0, scanWindowRange: new MzRange(400, 1600), scanFilter: "f",
                    mzAnalyzer: MZAnalyzerType.Orbitrap, totalIonCurrent: intensities.Sum(), injectionTime: 1.0, noiseData: null, nativeId: "scan=" + (s + 1));
            }

            //Test the mass indexing function
            var massIndexingEngine = new MassIndexingEngine();
            Assert.IsTrue(massIndexingEngine.IndexPeaks(scans, deconParameters));

            //Test GetXIC with indexed masses
            var xic1 = massIndexingEngine.GetXicByScanIndex(cf.MonoisotopicMass, 5, new PpmTolerance(20), 2, 1);
            Assert.That(xic1.Count, Is.EqualTo(10));

            //Test GetXIC with different charge states
            var xic2 = massIndexingEngine.GetXicByScanIndex(cf.MonoisotopicMass, 5, new PpmTolerance(20), 2, 2);
            Assert.That(xic2.Count, Is.EqualTo(10));

            //Test GetXIC with different starting scan and they should return the same list of peaks
            var xic3 = massIndexingEngine.GetXicByScanIndex(cf.MonoisotopicMass, 1, new PpmTolerance(20), 2, 1);
            for (int i = 0; i < xic1.Count; i++)
            {
                Assert.That(Object.ReferenceEquals(xic1[i], xic3[i]));
            }

            //Get XIC with a mass that does not belong to any bins, should return an empty list
            var xic4 = massIndexingEngine.GetXicByScanIndex(5000.0, 5, new PpmTolerance(20), 2, 1);
            Assert.That(xic4.IsNullOrEmpty());

            //Test the IndexPeaks method with a scan where the monoisotopic mass is less than the minimum
            massIndexingEngine = new MassIndexingEngine();
            double minMass = cf.MonoisotopicMass + 10; // Set a minimum mass that is greater than the peptide's monoisotopic mass

            //no peaks indexed
            Assert.Throws<MzLibException>(() => massIndexingEngine.IndexPeaks(scans, deconParameters, null, minMass, minCharge));


            //Test the IndexPeaks method with a scan where the scan charges are less than the minimum charge
            massIndexingEngine = new MassIndexingEngine();

            //no peaks indexed
            Assert.Throws<MzLibException>(() => massIndexingEngine.IndexPeaks(scans, deconParameters, null, cf.MonoisotopicMass, 10));
        }
        [Test]
        public static void TestIndexPeaksWithAPeptideThatIsTooLarge()
        {
            string peptide = "PEPTIDE";
            double intensity = 1e6;
            var deconParameters = new ClassicDeconvolutionParameters(1, 20, 4, 3);

            MsDataScan[] scans = new MsDataScan[10];
            double[] intensityMultipliers = { 1, 3, 1, 1, 3, 5, 10, 5, 3, 1 };
            ChemicalFormula cf = new Proteomics.AminoAcidPolymer.Peptide(peptide).GetChemicalFormula();
            List<ChemicalFormula> chemicalFormulaList = new List<ChemicalFormula>();
            for (int times = 0; times < 40; times++)
            {
                chemicalFormulaList.Add(cf);
            }
            ChemicalFormula cfTooLarge = ChemicalFormula.Combine(chemicalFormulaList);
            IsotopicDistribution dist = IsotopicDistribution.GetDistribution(cfTooLarge, 0.125, 1e-8);
            int minCharge = 1; // Set a minimum charge state for indexing

            // Create mzSpectra
            for (int s = 0; s < scans.Length; s++)
            {
                double[] mz = dist.Masses.Select(v => v.ToMz(minCharge + 1)).Concat(dist.Masses.Select(v => v.ToMz(minCharge))).ToArray();
                double[] intensities = dist.Intensities.Select(v => v * intensity * intensityMultipliers[s]).Concat(dist.Intensities.Select(v => v * intensity * intensityMultipliers[s])).ToArray();

                // add the scan
                scans[s] = new MsDataScan(massSpectrum: new MzSpectrum(mz, intensities, false), oneBasedScanNumber: s + 1, msnOrder: 1, isCentroid: true,
                    polarity: Polarity.Positive, retentionTime: 1.0 + s / 10.0, scanWindowRange: new MzRange(400, 1600), scanFilter: "f",
                    mzAnalyzer: MZAnalyzerType.Orbitrap, totalIonCurrent: intensities.Sum(), injectionTime: 1.0, noiseData: null, nativeId: "scan=" + (s + 1));
            }
            //Test the mass indexing function
            var massIndexingEngine = new MassIndexingEngine();
            // Expected behavior: IndexPeaks should throw MzLibException when no peaks can be indexed due to all scans having monoisotopic mass larger than the maximum mass.
            Assert.Throws<MzLibException>(() => massIndexingEngine.IndexPeaks(scans, deconParameters, null, 0, minCharge));
        }
        [Test]
        public static void TestMassIndexingEngineWithNearlyIsobaricPeptides()
        {
            int totalScans = 10;
            MsDataScan[] scans = new MsDataScan[totalScans];
            string lowerMassPeptide = "PEPTIDEFP";
            string higherMassPeptide = "PEPTIDELM"; // A peptide with a mass that is 0.01 Da higher than the lower mass peptide
            double intensity = 1e6;
            var deconParameters = new ClassicDeconvolutionParameters(1, 20, 4, 3);

            double[] lowerMassIntensityMultipliers = { 1, 3, 1, 1, 3, 5, 10, 5, 3, 1 };
            double[] higherMassIntensityMultipliers = { 1, 10, 20, 10, 1};
            ChemicalFormula chemicalFormulaLowerMassPeptide = new Proteomics.AminoAcidPolymer.Peptide(lowerMassPeptide).GetChemicalFormula();
            ChemicalFormula chemicalFormulaHigherMassPeptide = new Proteomics.AminoAcidPolymer.Peptide(higherMassPeptide).GetChemicalFormula();
            IsotopicDistribution lowerMassIsotopicDistribution = IsotopicDistribution.GetDistribution(chemicalFormulaLowerMassPeptide, 0.125, 1e-8);
            IsotopicDistribution higherMassIsotopicDistribution = IsotopicDistribution.GetDistribution(chemicalFormulaHigherMassPeptide, 0.125, 1e-8);
            Assert.That(1043.48114179643, Is.EqualTo(chemicalFormulaLowerMassPeptide.MonoisotopicMass).Within(0.001));
            Assert.That(1043.48451309975, Is.EqualTo(chemicalFormulaHigherMassPeptide.MonoisotopicMass).Within(0.001));

            double ppmDifference = (chemicalFormulaHigherMassPeptide.MonoisotopicMass - chemicalFormulaLowerMassPeptide.MonoisotopicMass) / chemicalFormulaLowerMassPeptide.MonoisotopicMass * 1e6;
            Assert.That(ppmDifference, Is.EqualTo(3.23).Within(0.01)); // 0.01 Da difference at 1043.48114179643 Da corresponds to approximately 3.23 ppm

            // Create mzSpectra
            for (int s = 0; s < totalScans; s++)
            {
                List<double> mzValues = lowerMassIsotopicDistribution.Masses.Select(v => v.ToMz(2)).Concat(lowerMassIsotopicDistribution.Masses.Select(v => v.ToMz(1))).ToList();
                List<double> intensities = lowerMassIsotopicDistribution.Intensities.Select(v => v * intensity * lowerMassIntensityMultipliers[s]).Concat(lowerMassIsotopicDistribution.Intensities.Select(v => v * intensity * lowerMassIntensityMultipliers[s])).ToList();

                if(s < 5)
                {
                    // For the first half of the scans, add the higher mass peptide
                    mzValues.AddRange(higherMassIsotopicDistribution.Masses.Select(v => v.ToMz(2)).Concat(higherMassIsotopicDistribution.Masses.Select(v => v.ToMz(1))));
                    intensities.AddRange(higherMassIsotopicDistribution.Intensities.Select(v => v * intensity * higherMassIntensityMultipliers[s]).Concat(higherMassIsotopicDistribution.Intensities.Select(v => v * intensity * higherMassIntensityMultipliers[s])));
                }


                // add the scan
                scans[s] = new MsDataScan(massSpectrum: new MzSpectrum(mzValues.ToArray(), intensities.ToArray(), false), oneBasedScanNumber: s + 1, msnOrder: 1, isCentroid: true,
                    polarity: Polarity.Positive, retentionTime: 1.0 + s / 10.0, scanWindowRange: new MzRange(100, 2000), scanFilter: "f",
                    mzAnalyzer: MZAnalyzerType.Orbitrap, totalIonCurrent: intensities.Sum(), injectionTime: 1.0, noiseData: null, nativeId: "scan=" + (s + 1));
            }

            //Test the mass indexing function
            var massIndexingEngine = new MassIndexingEngine();
            Assert.IsTrue(massIndexingEngine.IndexPeaks(scans, deconParameters));

            //Test GetXIC with indexed masses
            var lowerMassXic1 = massIndexingEngine.GetXicByScanIndex(chemicalFormulaLowerMassPeptide.MonoisotopicMass, 5, new PpmTolerance(20), 2, 1);
            Assert.That(lowerMassXic1.Count, Is.EqualTo(10));

            //Test GetXIC with different charge states
            var lowerMassXic2 = massIndexingEngine.GetXicByScanIndex(chemicalFormulaLowerMassPeptide.MonoisotopicMass, 5, new PpmTolerance(20), 2, 2);
            Assert.That(lowerMassXic2.Count, Is.EqualTo(10));

            //Test GetXIC with different starting scan and they should return the same list of peaks
            var lowerMassXic3 = massIndexingEngine.GetXicByScanIndex(chemicalFormulaLowerMassPeptide.MonoisotopicMass, 1, new PpmTolerance(20), 2, 1);
            for (int i = 0; i < lowerMassXic1.Count; i++)
            {
                Assert.That(lowerMassXic1[i], Is.SameAs(lowerMassXic3[i]));
            }

            //Test GetXIC with indexed masses
            //even thought the higher mass peptide is only present in the first 5 scans, it should still return 10 scans for the XIC because of the wide tolerance
            var higherMassXic1 = massIndexingEngine.GetXicByScanIndex(chemicalFormulaHigherMassPeptide.MonoisotopicMass, 5, new PpmTolerance(20), 2, 1);
            Assert.That(higherMassXic1.Count, Is.EqualTo(10));

            //Test GetXIC with different charge states
            var higherMassXic2 = massIndexingEngine.GetXicByScanIndex(chemicalFormulaHigherMassPeptide.MonoisotopicMass, 5, new PpmTolerance(20), 2, 2);
            Assert.That(higherMassXic2.Count, Is.EqualTo(10));

            //Test GetXIC with different starting scan and they should return the same list of peaks
            var higherMassXic3 = massIndexingEngine.GetXicByScanIndex(chemicalFormulaHigherMassPeptide.MonoisotopicMass, 1, new PpmTolerance(20), 2, 1);
            for (int i = 0; i < higherMassXic1.Count; i++)
            {
                Assert.That(higherMassXic1[i], Is.SameAs(higherMassXic3[i]));
            }

            //lower the tolerance here to separate the peaks. Now we should get 5 scans in the xic for the higher mass peptide
            //Test GetXIC with indexed masses
            higherMassXic1 = massIndexingEngine.GetXicByScanIndex(chemicalFormulaHigherMassPeptide.MonoisotopicMass, 5, new PpmTolerance(1), 2, 1);
            //this should be 5 but there is currently an error in deconvolution. when that gets fixed this should change to 5.
            Assert.That(higherMassXic1.Count, Is.EqualTo(4));

            //Test GetXIC with different charge states
            higherMassXic2 = massIndexingEngine.GetXicByScanIndex(chemicalFormulaHigherMassPeptide.MonoisotopicMass, 5, new PpmTolerance(1), 2, 2);
            //this should be 5 but there is currently an error in deconvolution. when that gets fixed this should change to 5.
            Assert.That(higherMassXic2.Count, Is.EqualTo(4));

            //Test GetXIC with different starting scan and they should return the same list of peaks
            higherMassXic3 = massIndexingEngine.GetXicByScanIndex(chemicalFormulaHigherMassPeptide.MonoisotopicMass, 1, new PpmTolerance(1), 2, 1);
            for (int i = 0; i < higherMassXic1.Count; i++)
            {
                Assert.That(higherMassXic1[i], Is.SameAs(higherMassXic3[i]));
            }

            //Get XIC with a mass that does not belong to any bins, should return an empty list
            var emptyXic4 = massIndexingEngine.GetXicByScanIndex(5000.0, 5, new PpmTolerance(20), 2, 1);
            Assert.That(emptyXic4.IsNullOrEmpty());

            //Test for proper handling of a null scan.
            MsDataScan nullScan = null;
            MsDataScan[] scansWithNull = scans.ToList().Append(nullScan).ToArray();
            massIndexingEngine = new MassIndexingEngine();
            Assert.That(massIndexingEngine.IndexPeaks(scansWithNull, deconParameters), Is.EqualTo(true));
            Assert.That(massIndexingEngine.GetXicByScanIndex(chemicalFormulaLowerMassPeptide.MonoisotopicMass, 5, new PpmTolerance(20), 2, 1).Count, Is.EqualTo(10));
        }
        [Test]
        public static void TestMassIndexingExceptions()
        {
            var massIndexingEngine = new MassIndexingEngine();
            Assert.That(massIndexingEngine.IndexPeaks(new MsDataScan[] { }, new ClassicDeconvolutionParameters(1, 20, 4, 3)), Is.EqualTo(false));
            try
            {
                massIndexingEngine.GetXicByScanIndex(500.0,  5, new PpmTolerance(20), 2, 1);
            } catch (MzLibException e)
            {
                Assert.That(e.Message, Is.EqualTo("Error: Attempt to retrieve XIC before peak indexing was performed"));
            }
        }
        [Test]
        public static void TestMassIndexingEngineNullable()
        {
            List<MsDataScan> scans = new List<MsDataScan>();
            for (int i = 0; i < 10; i++)
            {
                MsDataScan scan = null;
                scans.Add(scan);
            }
            var deconParameters = new ClassicDeconvolutionParameters(1, 20, 4, 3);
            var massIndexingEngine = MassIndexingEngine.InitializeMassIndexingEngine(scans.ToArray(), deconParameters);
            Assert.That(massIndexingEngine, Is.Null);
        }

        /// <summary>
        /// GetIndexedPeak is called billions of times by DIA extraction, and each call allocated a bin list, a LINQ index list
        /// and a closure. The allocation-free lookup must return exactly the peak the original composition did (bins in range,
        /// then a binary search in each, then the closest peak across bins), on dense random spectra with near-duplicate m/z.
        /// </summary>
        [Test]
        public static void GetIndexedPeakMatchesTheOriginalLookupExactly()
        {
            var random = new Random(17);
            var scans = new MsDataScan[40];
            for (int s = 0; s < scans.Length; s++)
            {
                double[] mz = Enumerable.Range(0, 3000).Select(_ => 400 + random.NextDouble() * 50).Order().ToArray();
                double[] intensity = mz.Select(_ => 1e4 + random.NextDouble() * 1e6).ToArray();
                scans[s] = new MsDataScan(new MzSpectrum(mz, intensity, false), s + 1, 1, true, Polarity.Positive, 1.0 + s / 10.0,
                    new MzRange(400, 1600), "f", MZAnalyzerType.Orbitrap, intensity.Sum(), 1.0, null, "scan=" + (s + 1));
            }
            var engine = PeakIndexingEngine.InitializeIndexingEngine(scans)!;

            for (int trial = 0; trial < 5000; trial++)
            {
                double target = 399.5 + random.NextDouble() * 51;
                int scan = random.Next(0, scans.Length);
                var tolerance = new PpmTolerance(new[] { 2.0, 10, 20, 50 }[trial % 4]);
                var bins = engine.GetBinsInRange(target, tolerance);
                var expected = bins.Count == 0 ? null
                    : PeakIndexingEngine.GetBestPeakFromBins(bins, target, scan,
                        bins.Select(b => PeakIndexingEngine.BinarySearchForIndexedPeak(b, scan)).ToList(), tolerance);

                Assert.AreSame(expected, engine.GetIndexedPeak(target, scan, tolerance), $"trial {trial}: {target} in scan {scan} at {tolerance}");
            }
        }

        /// <summary>
        /// A small peak 1 ppm from the target beside the peptide's own, 5 ppm away and 100 times taller, in every scan. Asked for the
        /// tallest within 10 ppm, both lookups take the peptide's peak; not asked, they take the closest, as they always have. A
        /// taller peak 15 ppm away is outside the 10 ppm and is never taken while a peak within them exists.
        /// </summary>
        [Test]
        [TestCase(500.0)]
        [TestCase(500.0035)] // the small peak and the peptide's own fall in different bins
        public static void TallestWithinTakesTheTallestPeakInsideItsToleranceOnly(double target)
        {
            double small = target * (1 + 1e-6), own = target * (1 + 5e-6), outside = target * (1 + 15e-6);
            var engine = PeakIndexingEngine.InitializeIndexingEngine(ScansOf(5, _ => new[] { (small, 1e4), (own, 1e6), (outside, 1e8) }))!;
            var wide = new PpmTolerance(20);
            var narrow = new PpmTolerance(10);

            Assert.That(engine.GetXic(target, 1.2, wide, 1).Select(p => p.Intensity), Is.EqualTo(Enumerable.Repeat(1e4, 5)));
            Assert.That(engine.GetXic(target, 1.2, wide, 1, tallestWithin: narrow).Select(p => p.Intensity), Is.EqualTo(Enumerable.Repeat(1e6, 5)));
            Assert.That(engine.GetIndexedPeak(target, 2, wide)!.Intensity, Is.EqualTo(1e4));
            Assert.That(engine.GetIndexedPeak(target, 2, wide, tallestWithin: narrow)!.Intensity, Is.EqualTo(1e6));
        }

        /// <summary>
        /// Where no peak is within the inner tolerance the closest within the outer one is still taken, so a trace is not cut short;
        /// of two equally tall peaks the closer is taken.
        /// </summary>
        [Test]
        public static void TallestWithinFallsBackToTheClosestPeak()
        {
            const double target = 500.0;
            double near = target * (1 + 12e-6), far = target * (1 + 18e-6), tieFar = target * (1 - 6e-6), tieClose = target * (1 + 2e-6);
            var engine = PeakIndexingEngine.InitializeIndexingEngine(ScansOf(2, s => s == 0 ? new[] { (near, 1e4), (far, 1e6) } : new[] { (tieFar, 1e5), (tieClose, 1e5) }))!;

            var xic = engine.GetXicByScanIndex(target, 0, new PpmTolerance(20), 1, tallestWithin: new PpmTolerance(10));

            Assert.That(xic.Select(p => p.M), Is.EqualTo(new[] { near, tieClose }).Within(1e-4));
        }

        /// <summary>
        /// FlashLFQ itself, on two runs with match-between-runs: a small peak closer in m/z than the peptide's own must not become its
        /// amount, neither in the run that identified it nor in the run it is transferred to.
        /// </summary>
        [Test]
        public static void FlashLfqIsNotMisledByASmallPeakCloserThanThePeptidesOwn()
        {
            string folder = Path.Combine(TestContext.CurrentContext.TestDirectory, nameof(FlashLfqIsNotMisledByASmallPeakCloserThanThePeptidesOwn));
            Directory.CreateDirectory(folder);
            string[] sequences = { "PEPTIDEK", "ELVISLIVESK", "SAMPLERPEPK", "ANTHERPEPTIDEK", "GREATSEQK", "LASTINLINEK" };
            const string transferred = "GREATSEQK";
            const int scanCount = 60;
            const double offCentre = 1 + 4e-6; // the runs measure every peptide 4 ppm high
            var files = new List<SpectraFileInfo>();
            var ids = new List<Identification>();
            try
            {
                foreach (int run in new[] { 0, 1 })
                {
                    var peaks = Enumerable.Range(0, scanCount).Select(_ => new List<(double Mz, double Intensity)>()).ToArray();
                    for (int p = 0; p < sequences.Length; p++)
                    {
                        var formula = new Proteomics.AminoAcidPolymer.Peptide(sequences[p]).GetChemicalFormula();
                        var isotopes = IsotopicDistribution.GetDistribution(formula, 0.125, 1e-8);
                        double tallest = isotopes.Intensities.Max();
                        int apex = 5 + 9 * p;
                        for (int s = apex - 4; s <= apex + 4; s++)
                        {
                            double height = 1e7 * Math.Exp(-Math.Pow(s - apex, 2) / 4.0);
                            foreach (var (mass, share) in isotopes.Masses.Zip(isotopes.Intensities).Where(i => i.Second > tallest / 50))
                                peaks[s].Add((mass.ToMz(2) * offCentre, height * share / tallest));
                            peaks[s].Add((isotopes.Masses.ElementAt(isotopes.Intensities.ToList().IndexOf(tallest)).ToMz(2), 2e4)); // the small, closer peak
                        }
                    }

                    var scans = peaks.Select((list, s) => { var o = list.OrderBy(p => p.Mz).ToArray(); return ScanOf(s, o); }).ToArray();
                    string path = Path.Combine(folder, $"run{run}.mzML");
                    MzmlMethods.CreateAndWriteMyMzmlWithCalibratedSpectra(new FakeMsDataFile(scans), path, false);
                    var file = new SpectraFileInfo(path, "a", run, 0, 0);
                    files.Add(file);
                    for (int p = 0; p < sequences.Length; p++)
                        if (run == 0 || sequences[p] != transferred)
                            ids.Add(new Identification(file, sequences[p], sequences[p], new Proteomics.AminoAcidPolymer.Peptide(sequences[p]).MonoisotopicMass,
                                1.0 + (5 + 9 * p) / 10.0 + 0.001, 2, new List<ProteinGroup> { new ProteinGroup("P" + p, "", "") }));
                }

                var results = new FlashLfqEngine(ids, matchBetweenRuns: true, silent: true, maxThreads: 1).Run();

                foreach (var file in files)
                    foreach (string sequence in sequences.Where(s => file == files[0] || s != transferred))
                        Assert.That(results.PeptideModifiedSequences[sequence].GetIntensity(file), Is.GreaterThan(1e6), $"{sequence} in {file.FilenameWithoutExtension}");
                var transfer = results.Peaks[files[1]].OfType<MbrChromatographicPeak>().Single(p => !p.RandomRt && p.Identifications[0].ModifiedSequence == transferred);
                Assert.That(transfer.Intensity, Is.GreaterThan(1e6));
            }
            finally
            {
                Directory.Delete(folder, true);
            }
        }

        private static MsDataScan[] ScansOf(int count, Func<int, (double Mz, double Intensity)[]> peaks) =>
            Enumerable.Range(0, count).Select(s => ScanOf(s, peaks(s))).ToArray();

        private static MsDataScan ScanOf(int index, (double Mz, double Intensity)[] peaks) =>
            new(new MzSpectrum(peaks.Select(p => p.Mz).ToArray(), peaks.Select(p => p.Intensity).ToArray(), false), index + 1, 1, true, Polarity.Positive,
                1.0 + index / 10.0, new MzRange(100, 2000), "f", MZAnalyzerType.Orbitrap, peaks.Sum(p => p.Intensity), 1.0, null, "scan=" + (index + 1));

        [Test]
        public static void TestIndexFitsInMemory()
        {
            // Unknown available memory never fits
            Assert.That(PeakIndexingEngine.IndexFitsInMemory(1, 0, 0), Is.False);
            // At the limit fits; one byte over does not
            Assert.That(PeakIndexingEngine.IndexFitsInMemory(100, 400, 1000), Is.True);
            Assert.That(PeakIndexingEngine.IndexFitsInMemory(101, 400, 1000), Is.False);
            // A machine already past the limit keeps nothing
            Assert.That(PeakIndexingEngine.IndexFitsInMemory(1, 600, 1000), Is.False);
        }

        [Test]
        public static void TestSerializeIndexKeepsASmallIndexInMemory()
        {
            SpectraFileInfo file = new SpectraFileInfo(_testMzMlFullFilePath, "", 0, 0, 0);
            string indexPath = Path.ChangeExtension(_testMzMlFullFilePath, ".ind");
            File.Delete(indexPath);
            PeakIndexingEngine indexingEngine = PeakIndexingEngine.InitializeIndexingEngine(file);
            var peakBefore = indexingEngine.GetIndexedPeak(501, 4, new PpmTolerance(10));

            // An idle machine with memory to spare, whatever the machine running the test is doing
            indexingEngine.SerializeIndex(memoryLoadBytes: 0, totalAvailableMemoryBytes: 1L << 40);
            Assert.That(File.Exists(indexPath), Is.False);

            indexingEngine.ClearIndex();
            Assert.That(() => indexingEngine.GetIndexedPeak(501, 4, new PpmTolerance(10)), Throws.TypeOf<MzLibException>());

            indexingEngine.DeserializeIndex();
            Assert.That(indexingEngine.GetIndexedPeak(501, 4, new PpmTolerance(10)), Is.SameAs(peakBefore));
        }

        [Test]
        public static void TestIndexWrittenToDiskRoundTrips()
        {
            SpectraFileInfo file = new SpectraFileInfo(_testMzMlFullFilePath, "", 0, 0, 0);
            string indexPath = Path.ChangeExtension(_testMzMlFullFilePath, ".ind");
            File.Delete(indexPath);
            PeakIndexingEngine indexingEngine = PeakIndexingEngine.InitializeIndexingEngine(file);
            var peakBefore = indexingEngine.GetIndexedPeak(501, 4, new PpmTolerance(10));

            indexingEngine.WriteIndexToDisk();
            Assert.That(File.Exists(indexPath), Is.True);
            indexingEngine.ClearIndex();

            indexingEngine.DeserializeIndex();
            Assert.That(File.Exists(indexPath), Is.False);
            var peakAfter = indexingEngine.GetIndexedPeak(501, 4, new PpmTolerance(10));
            Assert.That(peakAfter, Is.Not.SameAs(peakBefore));
            Assert.That(peakAfter, Is.EqualTo(peakBefore));
            Assert.That(peakAfter.Intensity, Is.EqualTo(peakBefore.Intensity));
            Assert.That(peakAfter.RetentionTime, Is.EqualTo(peakBefore.RetentionTime));
        }
    }
}
