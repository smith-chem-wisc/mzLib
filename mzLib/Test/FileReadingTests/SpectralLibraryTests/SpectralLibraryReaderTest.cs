using System;
using System.Collections.Generic;
using System.Globalization;
using System.IO;
using System.Linq;
using System.Threading.Tasks;
using NUnit.Framework;
using Omics.Fragmentation;
using Omics.SpectrumMatch;
using NUnit.Framework.Legacy;
using SpectralLibraryClass = Readers.SpectralLibrary.SpectralLibrary;

namespace Test.FileReadingTests.SpectralLibraryTests
{
    [TestFixture]
    public static class SpectralLibraryTest
    {
        [Test]
        public static void SpectralLibraryReaderTest()
        {
            var path = Path.Combine(TestContext.CurrentContext.TestDirectory, @"FileReadingTests\SpectralLibraryTests\SpectralLibraryData\myPrositLib.msp");

            var testLibraryWithoutDecoy = new SpectralLibraryClass(new List<string> { path });
            var librarySpectra = testLibraryWithoutDecoy.GetAllLibrarySpectra().ToList();

            Assert.That(librarySpectra.Count == 5);
            Assert.That(testLibraryWithoutDecoy.TryGetSpectrum("QSQHM[Common Variable:Oxidation on M]TEVVR", 5, out var spectrum));
            Assert.That(testLibraryWithoutDecoy.TryGetSpectrum("M[Common Variable:Oxidation on M]C[Common Fixed:Carbamidomethyl on C]SDSDGLAPPQHLIR", 2, out spectrum));

            testLibraryWithoutDecoy.TryGetSpectrum("ALAVDGAGKPGAEE", 2, out var test1);

            Assert.That(test1.ChargeState, Is.EqualTo(2));

            var frags = new List<(double mz, double intensity, ProductType ProductType, int fragmentNumber, int charge, double ppm)>
            {
                (148.06044, 0.03711248, ProductType.y, 1, 1, 0.0),
                (277.10303, 0.025135221, ProductType.y, 2, 1, 0.0),
                (185.12845, 0.8128169, ProductType.b, 2, 1, 0.0),
                (348.14014, 0.008474186, ProductType.y, 3, 1, 0.0),
                (256.16556, 1.0, ProductType.b, 3, 1, 0.0),
                (405.1616, 0.006187536, ProductType.y, 4, 1, 0.0),
                (203.08444, 0.00014141058, ProductType.y, 4, 2, 0.0),
                (355.23398, 0.1165214, ProductType.b, 4, 1, 0.0),
                (178.12064, 0.010349626, ProductType.b, 4, 2, 0.0),
                (502.21436, 0.7401104, ProductType.y, 5, 1, 0.0),
                (470.26093, 0.055574868, ProductType.b, 5, 1, 0.0),
                (235.6341, 0.005631463, ProductType.b, 5, 2, 0.0),
                (630.3093, 0.0679749, ProductType.y, 6, 1, 0.0),
                (527.2824, 0.02713329, ProductType.b, 6, 1, 0.0),
                (264.14484, 0.002669461, ProductType.b, 6, 2, 0.0),
                (687.3308, 0.38598263, ProductType.y, 7, 1, 0.0),
                (598.3195, 0.016116723, ProductType.b, 7, 1, 0.0),
                (758.3679, 0.1706151, ProductType.y, 8, 1, 0.0),
                (655.34094, 0.007904499, ProductType.b, 8, 1, 0.0),
                (815.3894, 0.5167622, ProductType.y, 9, 1, 0.0),
                (408.19833, 0.0012127026, ProductType.y, 9, 2, 0.0),
                (783.4359, 0.01972321, ProductType.b, 9, 1, 0.0),
                (930.4163, 0.8694488, ProductType.y, 10, 1, 0.0),
                (465.7118, 0.026939344, ProductType.y, 10, 2, 0.0),
                (1029.4847, 0.27091113, ProductType.y, 11, 1, 0.0),
                (515.24603, 0.020846518, ProductType.y, 11, 2, 0.0),
                (1100.5219, 0.22043262, ProductType.y, 12, 1, 0.0),
                (550.7646, 0.0036459658, ProductType.y, 12, 2, 0.0),
                (1008.5473, 0.0029647197, ProductType.b, 12, 1, 0.0),
                (1137.5898, 0.009047425, ProductType.b, 13, 1, 0.0),
                (569.2986, 7.061393e-05, ProductType.b, 13, 2, 0.0)
            };

            for (int i = 0; i < frags.Count; i++)
            {
                var frag = frags[i];
                var readFrag = test1.MatchedFragmentIons[i];

                Assert.That(frag.mz == readFrag.Mz);
                Assert.That(frag.intensity == readFrag.Intensity);
                Assert.That(frag.ProductType == readFrag.NeutralTheoreticalProduct.ProductType);
                Assert.That(frag.fragmentNumber == readFrag.NeutralTheoreticalProduct.FragmentNumber);
                Assert.That(frag.charge == readFrag.Charge);
                //Assert.That(frag.ppm == readFrag.MassErrorPpm);
            }

            // write the library w/ the ToString method
            var writtenPath = Path.Combine(TestContext.CurrentContext.TestDirectory, @"FileReadingTests\SpectralLibraryTests\SpectralLibraryData\testLibraryToString.msp");
            var str = librarySpectra.SelectMany(p => p.ToString().Split(new char[] { '\n' }));
            File.WriteAllLines(writtenPath, str);

            testLibraryWithoutDecoy.CloseConnections();

            // read the written library and make sure the results are readable
            testLibraryWithoutDecoy = new SpectralLibraryClass(new List<string> { writtenPath });
            librarySpectra = testLibraryWithoutDecoy.GetAllLibrarySpectra().ToList();

            Assert.That(librarySpectra.Count == 5);
            Assert.That(testLibraryWithoutDecoy.TryGetSpectrum("QSQHM[Common Variable:Oxidation on M]TEVVR", 5, out spectrum));
            Assert.That(testLibraryWithoutDecoy.TryGetSpectrum("M[Common Variable:Oxidation on M]C[Common Fixed:Carbamidomethyl on C]SDSDGLAPPQHLIR", 2, out spectrum));

            testLibraryWithoutDecoy.TryGetSpectrum("ALAVDGAGKPGAEE", 2, out test1);

            Assert.That(test1.ChargeState, Is.EqualTo(2));

            for (int i = 0; i < frags.Count; i++)
            {
                var frag = frags[i];
                var readFrag = test1.MatchedFragmentIons[i];

                Assert.That(frag.mz == readFrag.Mz);
                Assert.That(frag.intensity == readFrag.Intensity);
                Assert.That(frag.ProductType == readFrag.NeutralTheoreticalProduct.ProductType);
                Assert.That(frag.fragmentNumber == readFrag.NeutralTheoreticalProduct.FragmentNumber);
                Assert.That(frag.charge == readFrag.Charge);
                //Assert.That(frag.ppm == readFrag.MassErrorPpm);
            }

            testLibraryWithoutDecoy.CloseConnections();
            File.Delete(writtenPath);
        }

        
        [Test]
        public static void SpectralLibraryReaderTestNeutralLoss()
        {
            var path = Path.Combine(TestContext.CurrentContext.TestDirectory, @"FileReadingTests\SpectralLibraryTests\SpectralLibraryData\spectralLibraryNeutralLossTest.msp");

            var testLibraryWithoutDecoy = new SpectralLibraryClass(new List<string> { path });
            var librarySpectra = testLibraryWithoutDecoy.GetAllLibrarySpectra().ToList();
            Assert.That(librarySpectra[0].MatchedFragmentIons[9].NeutralTheoreticalProduct.NeutralLoss, Is.EqualTo(97.976895573));
            Assert.That(librarySpectra[0].MatchedFragmentIons[11].NeutralTheoreticalProduct.NeutralLoss, Is.EqualTo(97.976895573));
            Assert.That(librarySpectra[0].MatchedFragmentIons[13].NeutralTheoreticalProduct.NeutralLoss, Is.EqualTo(97.976895573));
            Assert.That(librarySpectra[0].MatchedFragmentIons[23].NeutralTheoreticalProduct.NeutralLoss, Is.EqualTo(97.976895573));

            testLibraryWithoutDecoy.TryGetSpectrum("ASVSELAC[Common Fixed:Carbamidomethyl on C]IYSALILHDDEVTVTEDKINALIKAAGVNVEPFWPGLFAKALANVNIGSLIC[Common Fixed:Carbamidomethyl on C]NVGAGGPAPAAGAAPAGGPAPSTAAAPAEEKKVEAKKEES[Common Biological:Phosphorylation on S]EES[Common Biological:Phosphorylation on S]DDDMGFGLFD", 11, out var test1);
            Assert.That(test1.ChargeState, Is.EqualTo(11));
            var frags = new List<(double mz, double intensity, ProductType ProductType, int fragmentNumber, int charge, double neutralLoss)>
            {
                 (474.22253552109225, 0.12327031966337068, ProductType.b, 5, 1, 0.0),
                (598.2911881692844, 0.17637685313108434, ProductType.y, 5, 1, 0.0),
                (587.3078660257297, 0.26448833020105406, ProductType.b, 6, 1, 0.0),
                (655.3122852061485, 0.2573965224084584, ProductType.y, 6, 1, 0.0),
                (786.3547054957799, 0.5973180470179946, ProductType.y, 7, 1, 0.0),
                (901.3828669653562, 0.1394747476004537, ProductType.y, 8, 1, 0.0),
                (931.4665832519531, 0.1434341615825174, ProductType.b, 9, 1, 0.0),
                (1298.4420166015627, 0.04799051344737827, ProductType.y, 11, 1, 0.0),
                (1194.1036493343909, 0.16497897552735782, ProductType.b, 22, 2, 0.0),
                (1412.6153999317123, 0.059408140384558945, ProductType.y, 24, 2, 97.976895573),

                (1610.16612195462, 0.06598126929193648, ProductType.y, 27, 2, 0.0),
                (1561.176395469285, 0.3655719849041352, ProductType.y, 27, 2, 97.976895573),
                (1596.6949731527957, 0.1196248007420883, ProductType.y, 28, 2,97.976895573),
                (1632.2140387967154, 0.1134099785167373, ProductType.y, 29, 2, 97.976895573),
                (1239.8634635821659, 0.19969145903784855, ProductType.y, 33, 3, 0.0),
                (1207.2033996967743, 0.4866798941848081, ProductType.y, 33, 3, 97.976895573),
                (1810.301461311722, 0.2822226465462767, ProductType.y, 33, 2, 97.976895573),
                (1282.2420159220214, 0.06365769264631967, ProductType.y, 36, 3, 97.976895573),
                (1333.9057047796402, 0.04957330666530949, ProductType.y, 37, 3, 0.0),
                (1042.7038942258248, 0.10714201465676373, ProductType.y, 39, 4, 0.0),
                (1389.9361001454733, 0.20027716863748268, ProductType.y, 39, 3, 0.0),
                (1018.2100179729548, 0.23609364592477405, ProductType.y, 39, 4, 97.976895573),
                (1357.2775984749799, 1, ProductType.y, 39, 3, 97.976895573),
                (1503.354187325224, 0.060227438209151066, ProductType.y, 45, 3, 97.976895573)
            };

            for (int i = 0; i < frags.Count; i++)
            {
                var frag = frags[i];
                var readFrag = test1.MatchedFragmentIons[i];

                Assert.That(frag.mz == readFrag.Mz);
                Assert.That(frag.intensity == readFrag.Intensity);
                Assert.That(frag.ProductType == readFrag.NeutralTheoreticalProduct.ProductType);
                Assert.That(frag.fragmentNumber == readFrag.NeutralTheoreticalProduct.FragmentNumber);
                Assert.That(frag.charge == readFrag.Charge);
                Assert.That(frag.neutralLoss == readFrag.NeutralTheoreticalProduct.NeutralLoss);
            }

            // write the library w/ the ToString method
            var writtenPath = Path.Combine(TestContext.CurrentContext.TestDirectory, @"FileReadingTests\SpectralLibraryTests\SpectralLibraryData\testLibraryToString.msp");
            var str = librarySpectra.SelectMany(p => p.ToString().Split(new char[] { '\n' }));
            File.WriteAllLines(writtenPath, str);

            testLibraryWithoutDecoy.CloseConnections();

            // read the written library and make sure the results are readable
            testLibraryWithoutDecoy = new SpectralLibraryClass(new List<string> { writtenPath });
            librarySpectra = testLibraryWithoutDecoy.GetAllLibrarySpectra().ToList();

            Assert.That(librarySpectra.Count == 1);

            testLibraryWithoutDecoy.TryGetSpectrum("ASVSELAC[Common Fixed:Carbamidomethyl on C]IYSALILHDDEVTVTEDKINALIKAAGVNVEPFWPGLFAKALANVNIGSLIC[Common Fixed:Carbamidomethyl on C]NVGAGGPAPAAGAAPAGGPAPSTAAAPAEEKKVEAKKEES[Common Biological:Phosphorylation on S]EES[Common Biological:Phosphorylation on S]DDDMGFGLFD", 11, out test1);

            Assert.That(test1.ChargeState, Is.EqualTo(11));
            double maxOfIntensity = frags.Select(p => p.intensity).ToList().Max();
            for (int i = 0; i < frags.Count; i++)
            {
                var frag = frags[i];
                var readFrag = test1.MatchedFragmentIons[i];

                Assert.That(frag.mz == readFrag.Mz);
                Assert.That(frag.intensity / maxOfIntensity == readFrag.Intensity);
                Assert.That(frag.ProductType == readFrag.NeutralTheoreticalProduct.ProductType);
                Assert.That(frag.fragmentNumber == readFrag.NeutralTheoreticalProduct.FragmentNumber);
                Assert.That(frag.charge == readFrag.Charge);
                Assert.That(frag.neutralLoss == readFrag.NeutralTheoreticalProduct.NeutralLoss);
            }

            testLibraryWithoutDecoy.CloseConnections();
            File.Delete(writtenPath);
        }

        [Test]
        public static void SpectralLibraryReaderTest_pDeep()
        {
            var path = Path.Combine(TestContext.CurrentContext.TestDirectory, @"FileReadingTests\SpectralLibraryTests\SpectralLibraryData\yeast2fake_pdeep_lib.msp");

            var testLibraryWithoutDecoy = new SpectralLibraryClass(new List<string> { path });
            var librarySpectra = testLibraryWithoutDecoy.GetAllLibrarySpectra().ToList();

            Assert.That(librarySpectra.Count, Is.EqualTo(5));
            Assert.That(testLibraryWithoutDecoy.TryGetSpectrum("VGIVPGEVIAPGM[Common Variable:Oxidation on M]R", 3, out var spectrum1));
            Assert.That(testLibraryWithoutDecoy.TryGetSpectrum("C[Common Fixed:Carbamidomethyl on C]TSC[Common Fixed:Carbamidomethyl on C]NGQGIKFVTR", 3, out var spectrum2));
            Assert.That(spectrum2.PrecursorMz, Is.EqualTo(543.2608252287667));
            Assert.That(spectrum2.RetentionTime, Is.EqualTo(2789.812255859375));

            testLibraryWithoutDecoy.TryGetSpectrum("YHPDKNPSEEAAEK", 3, out var test1);

            Assert.That(test1.PrecursorMz, Is.EqualTo(538.9179945621));
            Assert.That(test1.RetentionTime, Is.EqualTo(1361.375244140625));
            Assert.That(test1.ChargeState, Is.EqualTo(3));

            var frags = new List<(double mz, double intensity, ProductType ProductType, int fragmentNumber, int charge, double ppm)>
            {
                (301.1295080000, 10000.0, ProductType.b, 2, 1, 0.0),
                (657.8122378432, 1102.3, ProductType.y, 12, 2, 0.0),
                (974.4425296863, 1476.0, ProductType.y, 9, 1, 0.0),
                (860.3996026863, 7228.2, ProductType.y, 8, 1, 0.0),
                (763.3468386863, 1201.9, ProductType.y, 7, 1, 0.0),
                (418.2296246863, 1178.9, ProductType.y, 4, 1, 0.0),
                (347.1925106863, 1042.8, ProductType.y, 3, 1, 0.0)
            };

            for (int i = 0; i < frags.Count; i++)
            {
                var frag = frags[i];
                var readFrag = test1.MatchedFragmentIons[i];

                Assert.That(frag.mz == readFrag.Mz);
                Assert.That(frag.intensity == readFrag.Intensity);
                Assert.That(frag.ProductType == readFrag.NeutralTheoreticalProduct.ProductType);
                Assert.That(frag.fragmentNumber == readFrag.NeutralTheoreticalProduct.FragmentNumber);
                Assert.That(frag.charge == readFrag.Charge);
                //Assert.That(frag.ppm == readFrag.MassErrorPpm);
            }

            // write the library w/ the ToString method
            var writtenPath = Path.Combine(TestContext.CurrentContext.TestDirectory, @"FileReadingTests\SpectralLibraryTests\SpectralLibraryData\testLibraryToString.msp");
            var str = librarySpectra.SelectMany(p => p.ToString().Split(new char[] { '\n' }));
            File.WriteAllLines(writtenPath, str);

            testLibraryWithoutDecoy.CloseConnections();

            // read the written library and make sure the results are readable
            testLibraryWithoutDecoy = new SpectralLibraryClass(new List<string> { writtenPath });
            librarySpectra = testLibraryWithoutDecoy.GetAllLibrarySpectra().ToList();

            Assert.That(librarySpectra.Count == 5);
            Assert.That(testLibraryWithoutDecoy.TryGetSpectrum("VGIVPGEVIAPGM[Common Variable:Oxidation on M]R", 3, out var spectrum3));
            Assert.That(testLibraryWithoutDecoy.TryGetSpectrum("C[Common Fixed:Carbamidomethyl on C]TSC[Common Fixed:Carbamidomethyl on C]NGQGIKFVTR", 3, out var spectrum4));
            Assert.That(spectrum4.PrecursorMz, Is.EqualTo(543.2608252287667));
            Assert.That(spectrum4.RetentionTime, Is.EqualTo(2789.812255859375));


            testLibraryWithoutDecoy.TryGetSpectrum("YHPDKNPSEEAAEK", 3, out test1);

            Assert.That(test1.PrecursorMz, Is.EqualTo(538.9179945621));
            Assert.That(test1.RetentionTime, Is.EqualTo(1361.375244140625));
            Assert.That(test1.ChargeState, Is.EqualTo(3));
            double maxOfIntensity = frags.Select(p => p.intensity).ToList().Max();
            for (int i = 0; i < frags.Count; i++)
            {
                var frag = frags[i];
                var readFrag = test1.MatchedFragmentIons[i];

                Assert.That(frag.mz == readFrag.Mz);
                Assert.That(frag.intensity/ maxOfIntensity == readFrag.Intensity);
                Assert.That(frag.ProductType == readFrag.NeutralTheoreticalProduct.ProductType);
                Assert.That(frag.fragmentNumber == readFrag.NeutralTheoreticalProduct.FragmentNumber);
                Assert.That(frag.charge == readFrag.Charge);
                //Assert.That(frag.ppm == readFrag.MassErrorPpm);
            }

            testLibraryWithoutDecoy.CloseConnections();
            File.Delete(writtenPath);
        }

        [Test]
        public static void SpectralLibaryWithInternalIonsReaderTest()
        {
            var path = Path.Combine(TestContext.CurrentContext.TestDirectory, @"FileReadingTests\SpectralLibraryTests\SpectralLibraryData\librarySpectrumInternalIons.msp");
            var testLibraryWithoutDecoy = new SpectralLibraryClass(new List<string> { path });
            var librarySpectra = testLibraryWithoutDecoy.GetAllLibrarySpectra().ToList();

            Assert.That(librarySpectra.Count, Is.EqualTo(1));
            Assert.That(testLibraryWithoutDecoy.TryGetSpectrum("[Common Biological:Acetylation on X]AGVEEVAASGSHLNGDLDPDDREEGAASTAEEAAK", 3, out var spectrum));

            // Verify some standard ions exist
            var standardIons = spectrum.MatchedFragmentIons.Where(m => !m.NeutralTheoreticalProduct.IsInternalFragment).ToList();
            Assert.That(standardIons.Count, Is.GreaterThan(0), "Should have standard b/y ions");

            // Verify internal fragment ions are parsed correctly
            var internalIons = spectrum.MatchedFragmentIons.Where(m => m.NeutralTheoreticalProduct.IsInternalFragment).ToList();
            Assert.That(internalIons.Count, Is.GreaterThan(0), "Should have internal fragment ions");

            // Check a specific internal ion: bIb[31-34]^1 at m/z 401.166676
            var internalIon = internalIons.FirstOrDefault(i =>
                Math.Abs(i.Mz - 401.166676) < 0.001);
            Assert.That(internalIon, Is.Not.Null, "Should find internal ion at m/z 401.166676");

            var product = internalIon.NeutralTheoreticalProduct;
            Assert.That(product.IsInternalFragment, Is.True, "Should be marked as internal fragment");
            Assert.That(product.ProductType, Is.EqualTo(ProductType.b), "Primary type should be b");
            Assert.That(product.SecondaryProductType, Is.EqualTo(ProductType.b), "Secondary type should be b");
            Assert.That(product.FragmentNumber, Is.EqualTo(31), "Start residue should be 31");
            Assert.That(product.SecondaryFragmentNumber, Is.EqualTo(34), "End residue should be 34");
            Assert.That(internalIon.Charge, Is.EqualTo(1), "Charge should be 1");

            // Verify another internal ion: bIb[23-27]^1 at m/z 458.188136
            var internalIon2 = internalIons.FirstOrDefault(i =>
                Math.Abs(i.Mz - 458.188136) < 0.001);
            Assert.That(internalIon2, Is.Not.Null);
            Assert.That(internalIon2.NeutralTheoreticalProduct.FragmentNumber, Is.EqualTo(23));
            Assert.That(internalIon2.NeutralTheoreticalProduct.SecondaryFragmentNumber, Is.EqualTo(27));

            testLibraryWithoutDecoy.CloseConnections();
        }
        [Test]
        public static void SpectralLibaryWithInternalIonsWriteReadTest()
        {
            var path = Path.Combine(TestContext.CurrentContext.TestDirectory, @"FileReadingTests\SpectralLibraryTests\SpectralLibraryData\librarySpectrumInternalIons.msp");
            var testLibraryWithoutDecoy = new SpectralLibraryClass(new List<string> { path });
            var librarySpectra = testLibraryWithoutDecoy.GetAllLibrarySpectra().ToList();

            Assert.That(librarySpectra.Count, Is.EqualTo(1));
            Assert.That(testLibraryWithoutDecoy.TryGetSpectrum("[Common Biological:Acetylation on X]AGVEEVAASGSHLNGDLDPDDREEGAASTAEEAAK", 3, out var spectrum));

            // Count original internal ions
            var originalInternalIons = spectrum.MatchedFragmentIons
                .Where(m => m.NeutralTheoreticalProduct.IsInternalFragment).ToList();
            var originalStandardIons = spectrum.MatchedFragmentIons
                .Where(m => !m.NeutralTheoreticalProduct.IsInternalFragment).ToList();

            Assert.That(originalInternalIons.Count, Is.GreaterThan(0), "Should have internal fragment ions to test");
            Assert.That(originalStandardIons.Count, Is.GreaterThan(0), "Should have standard ions to test");

            // Write the library w/ the ToString method
            var writtenPath = Path.Combine(TestContext.CurrentContext.TestDirectory, @"SpectralLibrary\SpectralLibraryData\testInternalIonsToString.msp");
            var str = librarySpectra.SelectMany(p => p.ToString().Split(new char[] { '\n' }));
            File.WriteAllLines(writtenPath, str);

            testLibraryWithoutDecoy.CloseConnections();

            // Read the written library and verify internal ions are preserved
            var rereadLibrary = new SpectralLibraryClass(new List<string> { writtenPath });
            var rereadSpectra = rereadLibrary.GetAllLibrarySpectra().ToList();

            Assert.That(rereadSpectra.Count, Is.EqualTo(1), "Should have 1 spectrum after round-trip");
            Assert.That(rereadLibrary.TryGetSpectrum("[Common Biological:Acetylation on X]AGVEEVAASGSHLNGDLDPDDREEGAASTAEEAAK", 3, out var rereadSpectrum));

            // Verify internal ions were preserved
            var rereadInternalIons = rereadSpectrum.MatchedFragmentIons
                .Where(m => m.NeutralTheoreticalProduct.IsInternalFragment).ToList();
            var rereadStandardIons = rereadSpectrum.MatchedFragmentIons
                .Where(m => !m.NeutralTheoreticalProduct.IsInternalFragment).ToList();

            Assert.That(rereadInternalIons.Count, Is.EqualTo(originalInternalIons.Count),
                "Internal ion count should be preserved after round-trip");
            Assert.That(rereadStandardIons.Count, Is.EqualTo(originalStandardIons.Count),
                "Standard ion count should be preserved after round-trip");

            // Verify specific internal ion properties are preserved: bIb[31-34]^1 at m/z 401.166676
            var originalIon = originalInternalIons.FirstOrDefault(i => Math.Abs(i.Mz - 401.166676) < 0.001);
            var rereadIon = rereadInternalIons.FirstOrDefault(i => Math.Abs(i.Mz - 401.166676) < 0.001);

            Assert.That(originalIon, Is.Not.Null, "Should find original internal ion");
            Assert.That(rereadIon, Is.Not.Null, "Should find re-read internal ion");

            Assert.That(rereadIon.NeutralTheoreticalProduct.IsInternalFragment, Is.True);
            Assert.That(rereadIon.NeutralTheoreticalProduct.ProductType,
                Is.EqualTo(originalIon.NeutralTheoreticalProduct.ProductType), "ProductType should match");
            Assert.That(rereadIon.NeutralTheoreticalProduct.SecondaryProductType,
                Is.EqualTo(originalIon.NeutralTheoreticalProduct.SecondaryProductType), "SecondaryProductType should match");
            Assert.That(rereadIon.NeutralTheoreticalProduct.FragmentNumber,
                Is.EqualTo(originalIon.NeutralTheoreticalProduct.FragmentNumber), "FragmentNumber (start) should match");
            Assert.That(rereadIon.NeutralTheoreticalProduct.SecondaryFragmentNumber,
                Is.EqualTo(originalIon.NeutralTheoreticalProduct.SecondaryFragmentNumber), "SecondaryFragmentNumber (end) should match");
            Assert.That(rereadIon.Charge, Is.EqualTo(originalIon.Charge), "Charge should match");

            // Verify another internal ion: bIb[23-27]^1 at m/z 458.188136
            var originalIon2 = originalInternalIons.FirstOrDefault(i => Math.Abs(i.Mz - 458.188136) < 0.001);
            var rereadIon2 = rereadInternalIons.FirstOrDefault(i => Math.Abs(i.Mz - 458.188136) < 0.001);

            Assert.That(originalIon2, Is.Not.Null);
            Assert.That(rereadIon2, Is.Not.Null);
            Assert.That(rereadIon2.NeutralTheoreticalProduct.FragmentNumber, Is.EqualTo(23));
            Assert.That(rereadIon2.NeutralTheoreticalProduct.SecondaryFragmentNumber, Is.EqualTo(27));

            // Verify a standard ion is also preserved correctly
            var originalStdIon = originalStandardIons.FirstOrDefault(i =>
                i.NeutralTheoreticalProduct.ProductType == ProductType.b &&
                i.NeutralTheoreticalProduct.FragmentNumber == 1);
            var rereadStdIon = rereadStandardIons.FirstOrDefault(i =>
                i.NeutralTheoreticalProduct.ProductType == ProductType.b &&
                i.NeutralTheoreticalProduct.FragmentNumber == 1);

            Assert.That(originalStdIon, Is.Not.Null);
            Assert.That(rereadStdIon, Is.Not.Null);
            Assert.That(rereadStdIon.NeutralTheoreticalProduct.IsInternalFragment, Is.False);
            Assert.That(rereadStdIon.Charge, Is.EqualTo(originalStdIon.Charge));

            rereadLibrary.CloseConnections();
            File.Delete(writtenPath);
        }
        [Test]
        public static void TestDecoyLibrarySpectraGenerationWithInternalIons()
        {
            // Create standard b-ions (target)
            Product b1 = new Product(ProductType.b, FragmentationTerminus.N, 100, 1, 1, 0);
            Product b2 = new Product(ProductType.b, FragmentationTerminus.N, 200, 2, 2, 0);

            // Create internal fragment ions (target): bIb[2-5] and bIy[3-6]
            Product internal1 = new Product(ProductType.b, FragmentationTerminus.None, 300,
                fragmentNumber: 2, residuePosition: 2, neutralLoss: 0,
                secondaryProductType: ProductType.b, secondaryFragmentNumber: 5);
            Product internal2 = new Product(ProductType.b, FragmentationTerminus.None, 400,
                fragmentNumber: 3, residuePosition: 3, neutralLoss: 0,
                secondaryProductType: ProductType.y, secondaryFragmentNumber: 6);

            // Verify internal ion setup
            Assert.That(internal1.IsInternalFragment, Is.True);
            Assert.That(internal2.IsInternalFragment, Is.True);
            Assert.That(b1.IsInternalFragment, Is.False);

            // Create matched fragment ions for target spectrum
            MatchedFragmentIon mfi_b1 = new MatchedFragmentIon(b1, 100, 1000, 1);
            MatchedFragmentIon mfi_b2 = new MatchedFragmentIon(b2, 200, 2000, 1);
            MatchedFragmentIon mfi_internal1 = new MatchedFragmentIon(internal1, 300, 3000, 1);
            MatchedFragmentIon mfi_internal2 = new MatchedFragmentIon(internal2, 400, 4000, 1);

            var targetPeaks = new List<MatchedFragmentIon> { mfi_b1, mfi_b2, mfi_internal1, mfi_internal2 };
            var targetSpectrum = new LibrarySpectrum("PEPTIDE", 500.0, 2, targetPeaks, 10.0);

            // Create decoy products with different masses but matching ion types
            Product decoy_b1 = new Product(ProductType.b, FragmentationTerminus.N, 110, 1, 1, 0);
            Product decoy_b2 = new Product(ProductType.b, FragmentationTerminus.N, 210, 2, 2, 0);
            Product decoy_internal1 = new Product(ProductType.b, FragmentationTerminus.None, 310,
                fragmentNumber: 2, residuePosition: 2, neutralLoss: 0,
                secondaryProductType: ProductType.b, secondaryFragmentNumber: 5);
            Product decoy_internal2 = new Product(ProductType.b, FragmentationTerminus.None, 410,
                fragmentNumber: 3, residuePosition: 3, neutralLoss: 0,
                secondaryProductType: ProductType.y, secondaryFragmentNumber: 6);

            var decoyProducts = new List<Product> { decoy_b1, decoy_b2, decoy_internal1, decoy_internal2 };

            // Generate decoy spectrum
            var decoySpectrum = LibrarySpectrum.GetDecoyLibrarySpectrumFromTargetByReverse(targetSpectrum, decoyProducts);

            // Should have 4 matched ions
            Assert.That(decoySpectrum.Count, Is.EqualTo(4), "Should match all 4 ions");

            // Verify standard b-ions are matched correctly
            var decoy_mfi_b1 = decoySpectrum.FirstOrDefault(m =>
                m.NeutralTheoreticalProduct.FragmentNumber == 1 && !m.NeutralTheoreticalProduct.IsInternalFragment);
            Assert.That(decoy_mfi_b1, Is.Not.Null, "Should find decoy b1 ion");
            Assert.That(decoy_mfi_b1.Intensity, Is.EqualTo(1000), "Should preserve target intensity");
            Assert.That(decoy_mfi_b1.NeutralTheoreticalProduct.NeutralMass, Is.EqualTo(110), "Should use decoy mass");

            // Verify internal ions are matched correctly
            var decoy_mfi_internal1 = decoySpectrum.FirstOrDefault(m =>
                m.NeutralTheoreticalProduct.IsInternalFragment &&
                m.NeutralTheoreticalProduct.FragmentNumber == 2 &&
                m.NeutralTheoreticalProduct.SecondaryFragmentNumber == 5);
            Assert.That(decoy_mfi_internal1, Is.Not.Null, "Should find decoy internal ion bIb[2-5]");
            Assert.That(decoy_mfi_internal1.Intensity, Is.EqualTo(3000), "Should preserve target intensity");
            Assert.That(decoy_mfi_internal1.NeutralTheoreticalProduct.SecondaryProductType, Is.EqualTo(ProductType.b));

            var decoy_mfi_internal2 = decoySpectrum.FirstOrDefault(m =>
                m.NeutralTheoreticalProduct.IsInternalFragment &&
                m.NeutralTheoreticalProduct.FragmentNumber == 3 &&
                m.NeutralTheoreticalProduct.SecondaryFragmentNumber == 6);
            Assert.That(decoy_mfi_internal2, Is.Not.Null, "Should find decoy internal ion bIy[3-6]");
            Assert.That(decoy_mfi_internal2.Intensity, Is.EqualTo(4000));
            Assert.That(decoy_mfi_internal2.NeutralTheoreticalProduct.SecondaryProductType, Is.EqualTo(ProductType.y));
        }

        [Test]
        public static void TestDecoyLibrarySpectraGenerationInternalIonDoesNotMatchStandardIon()
        {
            // Create a standard b2 ion in the target spectrum
            Product b2_standard = new Product(ProductType.b, FragmentationTerminus.N, 200, 2, 2, 0);
            MatchedFragmentIon mfi_b2 = new MatchedFragmentIon(b2_standard, 200, 2000, 1);

            var targetPeaks = new List<MatchedFragmentIon> { mfi_b2 };
            var targetSpectrum = new LibrarySpectrum("PEPTIDE", 500.0, 2, targetPeaks, 10.0);

            // Create a decoy internal ion with FragmentNumber=2 (same as b2)
            // This should NOT match because one is internal and one is standard
            Product decoy_internal = new Product(ProductType.b, FragmentationTerminus.None, 250,
                fragmentNumber: 2, residuePosition: 2, neutralLoss: 0,
                secondaryProductType: ProductType.b, secondaryFragmentNumber: 5);

            var decoyProducts = new List<Product> { decoy_internal };

            // Generate decoy spectrum
            var decoySpectrum = LibrarySpectrum.GetDecoyLibrarySpectrumFromTargetByReverse(targetSpectrum, decoyProducts);

            // Should have 0 matches - internal ion should not match standard ion
            Assert.That(decoySpectrum.Count, Is.EqualTo(0),
                "Internal ion should NOT match standard ion with same FragmentNumber");
        }

        [Test]
        public static void TestDecoyLibrarySpectraGenerationInternalIonRequiresExactMatch()
        {
            // Create internal ion bIb[2-5] in target
            Product internal_target = new Product(ProductType.b, FragmentationTerminus.None, 300,
                fragmentNumber: 2, residuePosition: 2, neutralLoss: 0,
                secondaryProductType: ProductType.b, secondaryFragmentNumber: 5);
            MatchedFragmentIon mfi_internal = new MatchedFragmentIon(internal_target, 300, 3000, 1);

            var targetPeaks = new List<MatchedFragmentIon> { mfi_internal };
            var targetSpectrum = new LibrarySpectrum("PEPTIDE", 500.0, 2, targetPeaks, 10.0);

            // Create decoy internal ions with different secondary properties
            // bIb[2-6] - different end position
            Product decoy_wrongEnd = new Product(ProductType.b, FragmentationTerminus.None, 310,
                fragmentNumber: 2, residuePosition: 2, neutralLoss: 0,
                secondaryProductType: ProductType.b, secondaryFragmentNumber: 6);

            // bIy[2-5] - different secondary type
            Product decoy_wrongType = new Product(ProductType.b, FragmentationTerminus.None, 320,
                fragmentNumber: 2, residuePosition: 2, neutralLoss: 0,
                secondaryProductType: ProductType.y, secondaryFragmentNumber: 5);

            // bIb[2-5] - exact match
            Product decoy_exactMatch = new Product(ProductType.b, FragmentationTerminus.None, 330,
                fragmentNumber: 2, residuePosition: 2, neutralLoss: 0,
                secondaryProductType: ProductType.b, secondaryFragmentNumber: 5);

            var decoyProducts = new List<Product> { decoy_wrongEnd, decoy_wrongType, decoy_exactMatch };

            // Generate decoy spectrum
            var decoySpectrum = LibrarySpectrum.GetDecoyLibrarySpectrumFromTargetByReverse(targetSpectrum, decoyProducts);

            // Should have exactly 1 match - only the exact match
            Assert.That(decoySpectrum.Count, Is.EqualTo(1),
                "Should only match internal ion with exact same secondary properties");
            Assert.That(decoySpectrum[0].NeutralTheoreticalProduct.NeutralMass, Is.EqualTo(330),
                "Should match the exact match decoy product");
            Assert.That(decoySpectrum[0].Intensity, Is.EqualTo(3000),
                "Should preserve target intensity");
        }
        [Test]
        public static void TestDecoyLibrarySpectraGenerationFunction()
        {
            Product a = new Product(ProductType.b, FragmentationTerminus.N, 1, 1, 1, 0);
            Product b = new Product(ProductType.b, FragmentationTerminus.N, 2, 2, 1, 0);
            Product c = new Product(ProductType.b, FragmentationTerminus.N, 3, 3, 1, 0);
            Product d = new Product(ProductType.b, FragmentationTerminus.N, 4, 4, 1, 0);
            var decoyPeptideTheorProducts = new List<Product> { a, b, c, d };
            MatchedFragmentIon aa = new MatchedFragmentIon(a, 1, 1, 1);
            MatchedFragmentIon bb = new MatchedFragmentIon(b, 2, 2, 1);
            MatchedFragmentIon cc = new MatchedFragmentIon(c, 3, 3, 1);
            MatchedFragmentIon dd = new MatchedFragmentIon(d, 4, 4, 1);
            var peaks = new List<MatchedFragmentIon> { aa, bb, cc, dd };
            var librarySpectrum = new LibrarySpectrum("library", 0, 0, peaks, 0);
            var decoySpectum = LibrarySpectrum.GetDecoyLibrarySpectrumFromTargetByReverse(librarySpectrum, decoyPeptideTheorProducts);
            Assert.That(decoySpectum[0].NeutralTheoreticalProduct.ProductType == ProductType.b && decoySpectum[0].NeutralTheoreticalProduct.FragmentNumber == 1 && decoySpectum[0].Intensity == 1);
            Assert.That(decoySpectum[1].NeutralTheoreticalProduct.ProductType == ProductType.b && decoySpectum[1].NeutralTheoreticalProduct.FragmentNumber == 2 && decoySpectum[1].Intensity == 2);
            Assert.That(decoySpectum[2].NeutralTheoreticalProduct.ProductType == ProductType.b && decoySpectum[2].NeutralTheoreticalProduct.FragmentNumber == 3 && decoySpectum[2].Intensity == 3);
            Assert.That(decoySpectum[3].NeutralTheoreticalProduct.ProductType == ProductType.b && decoySpectum[3].NeutralTheoreticalProduct.FragmentNumber == 4 && decoySpectum[3].Intensity == 4);
        }

        [Test]
        public static void TestNegativeIonReading()
        {
            var path = Path.Combine(TestContext.CurrentContext.TestDirectory, @"FileReadingTests\SpectralLibraryTests\SpectralLibraryData\RnaSpectralLibrary.msp");

            var testLibraryWithoutDecoy = new SpectralLibraryClass(new List<string> { path });
            var librarySpectra = testLibraryWithoutDecoy.GetAllLibrarySpectra().ToList();

            Assert.That(librarySpectra.Count, Is.EqualTo(3));
            Assert.That(testLibraryWithoutDecoy.TryGetSpectrum("UUCAAGUAAUCCAGGAUAGGCU", -4, out var spectrum1));
            Assert.That(spectrum1.PrecursorMz, Is.EqualTo(1754.7326250495053));
            Assert.That(spectrum1.RetentionTime, Is.EqualTo(101.55053511946667));
            Assert.That(spectrum1.ChargeState, Is.EqualTo(-4));

            var frags = new List<(double mz, double intensity, ProductType ProductType, int fragmentNumber, int charge, double ppm)>
            {
                (1754.732796641353, 1, ProductType.M, 0, -4, 0.0),
                (1694.2156397364215, 0.18305825591795324, ProductType.c, 21, -4, 0.0), 
                (916.0830517829334, 0.9851827672345452, ProductType.dWaterLoss, 3, -1, 0.0), 
                (1245.1353067663367, 0.5200291013657108, ProductType.dWaterLoss, 4, -1, 0.0),
                (1574.1872280020955, 0.4963628951003168, ProductType.dWaterLoss, 5, -1, 0.0),
                (1926.91418476843, 0.2058209855536327, ProductType.dWaterLoss, 18, -3, 0.0),
                (628.0697610310524, 0.2605801076610621, ProductType.w, 2, -1, 0.0),
                (973.1145817718351, 0.3083674862193388, ProductType.w, 3, -1, 0.0),
                (893.1496897199996, 0.6432446006411601, ProductType.y, 3, -1, 0.0),
                (1238.1975015905555, 0.5120500414278845, ProductType.y, 4, -1, 0.0),
                (1567.2476667354226, 0.266732410843633, ProductType.y, 5, -1, 0.0),
                (1678.223510750143, 0.3100916505786839, ProductType.y, 21, -4, 0.0),
            };
            double maxOfIntensity = frags.Select(p => p.intensity).ToList().Max();
            for (int i = 0; i < frags.Count; i++)
            {
                var frag = frags[i];
                var readFrag = spectrum1.MatchedFragmentIons[i];

                Assert.That(frag.mz == readFrag.Mz);
                Assert.That(frag.intensity / maxOfIntensity == readFrag.Intensity);
                Assert.That(frag.ProductType == readFrag.NeutralTheoreticalProduct.ProductType);
                Assert.That(frag.fragmentNumber == readFrag.NeutralTheoreticalProduct.FragmentNumber);
                Assert.That(frag.charge == readFrag.Charge);
            }
        }

        [Test]
        public static void WriteXlSpectralLibraryTest()
        {
            var path = Path.Combine(TestContext.CurrentContext.TestDirectory, @"FileReadingTests\SpectralLibraryTests\SpectralLibraryData\SpectralLibrary_XL.msp");
            var testLibraryWithoutDecoy = new SpectralLibraryClass(new List<string> { path });

            // Check that SinglePeptides are written
            Assert.That(testLibraryWithoutDecoy.TryGetSpectrum("GNVINLSLGFSHPVDHQLPAGITAEC[Common Fixed:Carbamidomethyl on C]PTQTEIVLK", 4, out var spectrum));
            Product productWithNeutralLoss =
                new Product(ProductType.Y, FragmentationTerminus.C, 100, 1, 1, neutralLoss: 10.0);
            Product productWithNeutralLoss20 =
                new Product(ProductType.Y, FragmentationTerminus.C, 100, 1, 1, neutralLoss: 20.0);
            // Check that interLinks
            Assert.That(testLibraryWithoutDecoy.TryGetSpectrum("GVTVDKMTELR(6)SFTFVTKTPPAAVLLK(7)", 2, out var interLinkSpectrum));
            Assert.That(interLinkSpectrum.MatchedFragmentIons.Count, Is.EqualTo(17));
            Assert.That(interLinkSpectrum is CrosslinkLibrarySpectrum);
            CrosslinkLibrarySpectrum interSpectrum = (CrosslinkLibrarySpectrum)interLinkSpectrum;
            Assert.That(interSpectrum.BetaPeptideSpectrum.MatchedFragmentIons.Count, Is.EqualTo(13));
            Assert.That(interSpectrum.AlphaPeptideSequence, Is.EqualTo("GVTVDKMTELR"));
            Assert.That(interSpectrum.BetaPeptideSequence, Is.EqualTo("SFTFVTKTPPAAVLLK"));
            Assert.That(interSpectrum.BetaPeptideSpectrum.IsBetaPeptide);
            interLinkSpectrum.MatchedFragmentIons.Add(new MatchedFragmentIon(productWithNeutralLoss, 100, 100, 1));
            CrosslinkLibrarySpectrum spectrumDup = (CrosslinkLibrarySpectrum)interLinkSpectrum;
            spectrumDup.BetaPeptideSpectrum.MatchedFragmentIons.Add(new MatchedFragmentIon(productWithNeutralLoss20, 100, 100, 1));
            var spectrumString = spectrumDup.ToString();
            // Check neutral loss fragments are written correctly
            StringAssert.Contains("\"Y1^1-10/0ppm\"", spectrumString);
            StringAssert.Contains("\"Y1^1-20/0ppm\"\tBetaPeptideIon", spectrumString);


            // Check intraLinks
            Assert.That(testLibraryWithoutDecoy.TryGetSpectrum("LLDNAAADLAAISGQKPLITKAR(21)ITLNMGVGEAIADKK(14)", 5, out var intraLinkSpectrum));

            Assert.That(intraLinkSpectrum is CrosslinkLibrarySpectrum);
            CrosslinkLibrarySpectrum intraSpectrum = (CrosslinkLibrarySpectrum)interLinkSpectrum;
            Assert.That(intraSpectrum.BetaPeptideSpectrum.MatchedFragmentIons.Count, Is.GreaterThan(0));
        }

        [Test]
        public static void SpectralLibraryReader_Ms2Pip()
        {
            var libraryPath = Path.Combine(TestContext.CurrentContext.TestDirectory, @"FileReadingTests\SpectralLibraryTests\SpectralLibraryData\test_ms2pip.msp"); ;
            var pathList = new List<string> { libraryPath }; 
            var library = new SpectralLibraryClass(pathList);
            var librarySpectra = library.GetAllLibrarySpectra().ToList();

            Assert.That(librarySpectra.Count, Is.EqualTo(7));
            Assert.That(library.TryGetSpectrum("ACDEFGHIKLR", 3, out var spectrum2));
            Assert.That(spectrum2.PrecursorMz, Is.EqualTo(430.2209553149999));
            Assert.That(spectrum2.ChargeState, Is.EqualTo(3));

            var frags = new List<(double mz, double intensity, ProductType ProductType, int fragmentNumber, int charge, double ppm)>
            {
                (72.04434967, 74.10194699, ProductType.b, 1, 1, 0.0),
                (175.05354309, 632.40809361, ProductType.b, 2, 1, 0.0),
                (175.11891174, 3279.07850031, ProductType.y, 1, 1, 0.0),
                (288.20297241, 1577.68064374, ProductType.y, 2, 1, 0.0),
                (290.08047485, 177.88392646, ProductType.b, 3, 1, 0.0),
                (416.29794312, 457.91485614, ProductType.y, 3, 1, 0.0),
                (419.12307739, 208.68302331, ProductType.b, 4, 1, 0.0),
                (529.38201904, 2348.67177179, ProductType.y, 4, 1, 0.0),
                (566.19152832, 0.00000000, ProductType.b, 5, 1, 0.0),
                (623.21301270, 9.09656728, ProductType.b, 6, 1, 0.0),
                (666.44091797, 906.56324191, ProductType.y, 5, 1, 0.0),
                (723.46240234, 10000.00000000, ProductType.y, 6, 1, 0.0),
                (760.27191162, 0.00000000, ProductType.b, 7, 1, 0.0),
                (870.53082275, 1021.45991330, ProductType.y, 7, 1, 0.0),
                (873.35595703, 11.69348484, ProductType.b, 8, 1, 0.0),
                (999.57342529, 0.00000000, ProductType.y, 8, 1, 0.0),
                (1001.45092773, 3.20265984, ProductType.b, 9, 1, 0.0),
                (1114.53491211, 0.00000000, ProductType.b, 10, 1, 0.0),
                (1114.60034180, 25.10399987, ProductType.y, 9, 1, 0.0),
                (1217.60949707, 3.53704878, ProductType.y, 10, 1, 0.0)
            };

            for (int i = 0; i < frags.Count; i++)
            {
                var frag = frags[i];
                var readFrag = spectrum2.MatchedFragmentIons[i];

                Assert.That(frag.mz == readFrag.Mz);
                Assert.That(frag.intensity == readFrag.Intensity);
                Assert.That(frag.ProductType == readFrag.NeutralTheoreticalProduct.ProductType);
                Assert.That(frag.fragmentNumber == readFrag.NeutralTheoreticalProduct.FragmentNumber);
                Assert.That(frag.charge == readFrag.Charge);
            }
        }

        [Test]
        [TestCase(null)]
        [TestCase(0.0)]
        [TestCase(30.5)]
        [TestCase(-0.464)]
        public static void WrittenSpectrumReadsBackWithItsRetentionTime(double? retentionTime)
        {
            var written = PeptideSpectrum(retentionTime);

            var (read, _) = WriteAndRead(written);

            Assert.That(read.RetentionTime, Is.EqualTo(retentionTime));
            Assert.That(read.ToString(), Is.EqualTo(written.ToString()));
        }

        [Test]
        public static void SpectrumWithoutRetentionTimeIsWrittenWithoutTheField()
        {
            Assert.That(PeptideSpectrum(retentionTime: null).ToString(), Is.EqualTo(
                "Name: PEPTIDEK/2\nMW: 464.2504\nComment: Parent=464.2504\nNum peaks: 3\n" +
                "147.1128\t0.4\t\"y1^1/0ppm\"\n179.6079\t0.25\t\"y3^2-17.0265/0ppm\"\n227.1026\t1\t\"b2^1/0ppm\""));
        }

        [Test]
        public static void EmptyRetentionTimeFieldReadsAsNoRetentionTime()
        {
            string path = TemporaryLibraryPath();
            File.WriteAllText(path, "Name: PEPTIDEK/2\nMW: 464.2504\nComment: Parent=464.2504 RT=\nNum peaks: 1\n227.1026\t1\t\"b2^1/0ppm\"\n");

            var (read, _) = ReadAndDelete(path, "PEPTIDEK", 2);

            Assert.That(read.RetentionTime, Is.Null);
            Assert.That(read.MatchedFragmentIons.Count, Is.EqualTo(1));
        }

        [Test]
        [TestCase("peptide")]
        [TestCase("RNA")]
        [TestCase("crosslink")]
        public static void SpectrumIsWrittenAndReadTheSameInAnotherCulture(string kind)
        {
            LibrarySpectrum written = kind switch
            {
                "peptide" => PeptideSpectrum(retentionTime: -0.464),
                "RNA" => RnaSpectrum(),
                _ => CrosslinkSpectrum()
            };
            string invariantText = written.ToString();

            // A decimal comma, as in de-DE, and a minus sign that is not written as "-" and that "-" is not parsed as, as in ar-SA.
            var culture = (CultureInfo)CultureInfo.InvariantCulture.Clone();
            culture.NumberFormat.NumberDecimalSeparator = ",";
            culture.NumberFormat.NumberGroupSeparator = ".";
            culture.NumberFormat.NegativeSign = "\u061C-";

            var originalCulture = CultureInfo.CurrentCulture;
            string cultureText;
            LibrarySpectrum read;
            bool found;
            try
            {
                CultureInfo.CurrentCulture = culture;
                cultureText = written.ToString();
                (read, found) = WriteAndRead(written);
            }
            finally
            {
                CultureInfo.CurrentCulture = originalCulture;
            }

            Assert.That(cultureText, Is.EqualTo(invariantText));
            // The text holds everything the format carries, so equal text means every value was read back.
            Assert.That(read.ToString(), Is.EqualTo(invariantText));
            Assert.That(found);
        }

        private static LibrarySpectrum PeptideSpectrum(double? retentionTime)
        {
            var peaks = new List<MatchedFragmentIon>
            {
                new MatchedFragmentIon(new Product(ProductType.y, FragmentationTerminus.C, 146.1055, 1, 8, 0), 147.1128, 0.4, 1),
                new MatchedFragmentIon(new Product(ProductType.y, FragmentationTerminus.C, 357.2012, 3, 6, 17.0265), 179.6079, 0.25, 2),
                new MatchedFragmentIon(new Product(ProductType.b, FragmentationTerminus.N, 226.0954, 2, 2, 0), 227.1026, 1, 1)
            };
            return new LibrarySpectrum("PEPTIDEK", 464.2504, 2, peaks, retentionTime);
        }

        private static LibrarySpectrum RnaSpectrum()
        {
            var peaks = new List<MatchedFragmentIon>
            {
                new MatchedFragmentIon(new Product(ProductType.y, FragmentationTerminus.ThreePrime, 893.1497, 3, 4, 0), 892.1424, 1, -1),
                new MatchedFragmentIon(new Product(ProductType.y, FragmentationTerminus.ThreePrime, 1221.2018, 4, 3, 17.0265), 1220.1945, 0.25, -1),
                new MatchedFragmentIon(new Product(ProductType.w, FragmentationTerminus.ThreePrime, 1948.2291, 6, 1, 0), 973.1073, 0.5, -2)
            };
            return new LibrarySpectrum("GUACUG", 633.0817, -3, peaks, 12.5);
        }

        private static LibrarySpectrum CrosslinkSpectrum()
        {
            var alphaPeaks = new List<MatchedFragmentIon>
            {
                new MatchedFragmentIon(new Product(ProductType.b, FragmentationTerminus.N, 226.0954, 2, 2, 0), 225.0881, 0.4, -1),
                new MatchedFragmentIon(new Product(ProductType.y, FragmentationTerminus.C, 357.2012, 3, 6, 17.0265), 177.5933, 1, -2)
            };
            var betaPeaks = new List<MatchedFragmentIon>
            {
                new MatchedFragmentIon(new Product(ProductType.y, FragmentationTerminus.C, 128.0949, 1, 6, 18.0106), 127.0876, 0.25, -1)
            };
            return new CrosslinkLibrarySpectrum("PEPTIDEK(4)ELVISK(2)", 530.9325, -3, alphaPeaks, -0.5, betaPeaks);
        }

        /// <summary>
        /// TryGetSpectrum is called from MetaMorpheus's parallel search, and every add to the buffer and every eviction
        /// from it happens under <c>lock (LibrarySpectrumBuffer)</c>. A lookup that reads the buffer without that lock
        /// can meet a Dictionary another thread is changing, which may throw or return the wrong entry. So while
        /// another thread holds the lock, a lookup of a buffered spectrum must wait for it, and then find the spectrum.
        /// </summary>
        [Test]
        public static void ABufferedLookupWaitsForTheBufferLock()
        {
            var path = Path.Combine(TestContext.CurrentContext.TestDirectory, @"FileReadingTests\SpectralLibraryTests\SpectralLibraryData\myPrositLib.msp");
            var library = new SpectralLibraryClass(new List<string> { path });
            try
            {
                const string sequence = "ALAVDGAGKPGAEE";
                Assert.That(library.TryGetSpectrum(sequence, 2, out _), "the first lookup reads the file and buffers the spectrum");
                Assert.That(library.LibrarySpectrumBuffer.ContainsKey(sequence + "/2"));

                Task<bool> lookup;
                lock (library.LibrarySpectrumBuffer)
                {
                    lookup = Task.Run(() => library.TryGetSpectrum(sequence, 2, out _));
                    Assert.That(lookup.Wait(TimeSpan.FromMilliseconds(500)), Is.False,
                        "the lookup read the buffer while another thread held its lock");
                }

                Assert.That(lookup.Wait(TimeSpan.FromSeconds(30)) && lookup.Result, "once the lock is free the lookup finds the spectrum");
            }
            finally
            {
                library.CloseConnections();
            }
        }

        private static string TemporaryLibraryPath() => Path.Combine(TestContext.CurrentContext.TestDirectory,
            $@"FileReadingTests\SpectralLibraryTests\SpectralLibraryData\roundTrip_{TestContext.CurrentContext.Test.ID}.msp");

        private static (LibrarySpectrum Read, bool Found) WriteAndRead(LibrarySpectrum written)
        {
            string path = TemporaryLibraryPath();
            new SpectralLibraryClass { Results = new List<LibrarySpectrum> { written } }.WriteResults(path);
            return ReadAndDelete(path, written.Sequence, written.ChargeState);
        }

        private static (LibrarySpectrum Read, bool Found) ReadAndDelete(string path, string sequence, int charge)
        {
            // If the constructor throws it keeps the file open, so there is nothing to close or delete.
            var library = new SpectralLibraryClass(new List<string> { path });
            try
            {
                var read = library.GetAllLibrarySpectra().Single();
                bool found = library.ContainsSpectrum(sequence, charge) && library.TryGetSpectrum(sequence, charge, out _);
                return (read, found);
            }
            finally
            {
                library.CloseConnections();
                File.Delete(path);
            }
        }
    }
    
}
