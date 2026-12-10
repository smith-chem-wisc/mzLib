using FlashLFQ;
using MassSpectrometry;
using NUnit.Framework;
using System.Collections.Generic;
using System.IO;
using System.Linq;

namespace Test.FlashLFQ
{
    /// <summary>
    /// A file can be quantified from spectra other than the ones it is named by: the searched file (here a stand-in for an
    /// averaged file that does not exist on disk) stays the key of every result, and the peaks come from SpectraDataPath.
    /// </summary>
    [TestFixture]
    [System.Diagnostics.CodeAnalysis.ExcludeFromCodeCoverage]
    internal class TestSpectraDataPath
    {
        private static string TestData => Path.Combine(TestContext.CurrentContext.TestDirectory, "FlashLFQ", "TestData");

        [Test]
        public static void SpectraDataPathDefaultsToTheFilePath()
        {
            var file = new SpectraFileInfo(@"C:\Data\sample.mzML", "a", 1, 0, 0);
            Assert.That(file.SpectraDataPath, Is.EqualTo(@"C:\Data\sample.mzML"));

            var unset = new SpectraFileInfo(@"C:\Data\sample.mzML", "a", 1, 0, 0) { SpectraDataPath = "" };
            Assert.That(unset.SpectraDataPath, Is.EqualTo(@"C:\Data\sample.mzML"));

            var nulled = new SpectraFileInfo(@"C:\Data\sample.mzML", "a", 1, 0, 0) { SpectraDataPath = null };
            Assert.That(nulled.SpectraDataPath, Is.EqualTo(@"C:\Data\sample.mzML"));
        }

        [Test]
        public static void SpectraDataPathIsNotPartOfTheFilesIdentity()
        {
            var searched = new SpectraFileInfo(@"C:\Out\sample-averaged.mzML", "a", 1, 0, 0);
            var quantifiedElsewhere = new SpectraFileInfo(@"C:\Out\sample-averaged.mzML", "a", 1, 0, 0)
            {
                SpectraDataPath = @"C:\Data\sample.mzML"
            };

            Assert.That(quantifiedElsewhere.SpectraDataPath, Is.EqualTo(@"C:\Data\sample.mzML"));
            Assert.That(quantifiedElsewhere.FullFilePathWithExtension, Is.EqualTo(@"C:\Out\sample-averaged.mzML"));
            Assert.That(quantifiedElsewhere.FilenameWithoutExtension, Is.EqualTo("sample-averaged"));
            Assert.That(quantifiedElsewhere, Is.EqualTo(searched));
            Assert.That(quantifiedElsewhere.GetHashCode(), Is.EqualTo(searched.GetHashCode()));
            Assert.That(quantifiedElsewhere.CompareTo(searched), Is.EqualTo(0));
        }

        [Test]
        public static void FileIsQuantifiedFromItsSpectraDataPath()
        {
            string spectra = Path.Combine(TestData, "sliced-mzml.mzml");
            string searched = Path.Combine(TestData, "sliced-mzml-averaged.mzML");
            Assert.That(File.Exists(searched), Is.False, "the searched path must not exist, or this test proves nothing");

            var direct = new SpectraFileInfo(spectra, "a", 0, 0, 0);
            var redirected = new SpectraFileInfo(searched, "a", 0, 0, 0) { SpectraDataPath = spectra };

            FlashLfqResults directResults = Quantify(direct);
            FlashLfqResults redirectedResults = Quantify(redirected);

            ChromatographicPeak directPeak = directResults.Peaks[direct].Single();
            ChromatographicPeak redirectedPeak = redirectedResults.Peaks[redirected].Single();

            // the same spectra give the same peak, filed under the searched file
            Assert.That(redirectedPeak.Intensity, Is.GreaterThan(0));
            Assert.That(redirectedPeak.Intensity, Is.EqualTo(directPeak.Intensity));
            Assert.That(redirectedPeak.SpectraFileInfo.FullFilePathWithExtension, Is.EqualTo(searched));
            Assert.That(redirectedResults.SpectraFiles.Single().FullFilePathWithExtension, Is.EqualTo(searched));
            Assert.That(redirectedResults.PeptideModifiedSequences["EGFQVADGPLYR"].GetIntensity(redirected),
                Is.EqualTo(directResults.PeptideModifiedSequences["EGFQVADGPLYR"].GetIntensity(direct)));
        }

        /// <summary>
        /// Two files, more than one thread and match-between-runs: the next file is read while this one is quantified (its
        /// size is measured from SpectraDataPath), and each index is set aside and restored for MBR.
        /// </summary>
        [Test]
        public static void SeveralFilesAreQuantifiedFromTheirSpectraDataPaths()
        {
            string spectra = Path.Combine(TestData, "sliced-mzml.mzml");
            var file1 = new SpectraFileInfo(Path.Combine(TestData, "sample1-averaged.mzML"), "a", 0, 0, 0) { SpectraDataPath = spectra };
            var file2 = new SpectraFileInfo(Path.Combine(TestData, "sample2-averaged.mzML"), "a", 1, 0, 0) { SpectraDataPath = spectra };

            var pg = new ProteinGroup("MyProtein", "gene", "org");
            var ids = new List<Identification>
            {
                new(file1, "EGFQVADGPLYR", "EGFQVADGPLYR", 1350.65681, 94.12193, 2, new List<ProteinGroup> { pg }),
                new(file2, "EGFQVADGPLYR", "EGFQVADGPLYR", 1350.65681, 94.12193, 2, new List<ProteinGroup> { pg }),
            };

            var results = new FlashLfqEngine(new FlashLfqParameters { MatchBetweenRuns = true, MaxThreads = 2 }, ids).Run();

            foreach (var file in new[] { file1, file2 })
            {
                Assert.That(results.Peaks[file].Single().Intensity, Is.GreaterThan(0), file.FilenameWithoutExtension);
                Assert.That(File.Exists(Path.Combine(TestData, file.FilenameWithoutExtension + ".ind")), Is.False);
            }
            Assert.That(results.Peaks[file1].Single().Intensity, Is.EqualTo(results.Peaks[file2].Single().Intensity));
        }

        private static FlashLfqResults Quantify(SpectraFileInfo file)
        {
            var pg = new ProteinGroup("MyProtein", "gene", "org");
            var ids = new List<Identification>
            {
                new(file, "EGFQVADGPLYR", "EGFQVADGPLYR", 1350.65681, 94.12193, 2, new List<ProteinGroup> { pg }),
                new(file, "EGFQVADGPLYR", "EGFQVADGPLYR", 1350.65681, 94.05811, 2, new List<ProteinGroup> { pg }),
            };
            return new FlashLfqEngine(new FlashLfqParameters { MaxThreads = 1 }, ids).Run();
        }
    }
}
