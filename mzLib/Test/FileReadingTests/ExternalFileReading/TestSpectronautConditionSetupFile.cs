using System;
using System.Collections.Generic;
using System.Diagnostics.CodeAnalysis;
using System.IO;
using System.Linq;
using MassSpectrometry;
using MzLibUtil;
using NUnit.Framework;
using Readers;

namespace Test.FileReadingTests.ExternalFileReading
{
    /// <summary>
    /// Spectronaut19_ConditionSetup.tsv is the whole condition setup of MSV000096226: 10 runs, conditions Old (4) and RF (6),
    /// replicates 1-based, Fraction NA, Reference True for the Old condition.
    /// </summary>
    [TestFixture]
    [ExcludeFromCodeCoverage]
    internal class TestSpectronautConditionSetupFile
    {
        private static string FixturePath =>
            Path.Combine(TestContext.CurrentContext.TestDirectory, "FileReadingTests", "ExternalFileTypes", "Spectronaut19_ConditionSetup.tsv");

        [Test]
        public void ReadsEveryRun()
        {
            var file = new SpectronautConditionSetupFile(FixturePath);
            Assert.That(file.Count(), Is.EqualTo(10));
            SpectronautConditionSetupRow first = file.First();
            Assert.That(first.Number, Is.EqualTo(1));
            Assert.That(first.IsReferenceCondition, Is.True);
            Assert.That(first.RunLabel, Is.EqualTo("240418_AM_O1.raw"));
            Assert.That(first.RunStem, Is.EqualTo("240418_AM_O1"));
            Assert.That(first.Condition, Is.EqualTo("Old"));
            Assert.That(first.Fraction, Is.Null);
            Assert.That(first.Replicate, Is.EqualTo(1));
            Assert.That(first.QuantityCorrectionFactor, Is.EqualTo(1));
            Assert.That(first.FileName, Is.EqualTo("240418_AM_O1"));
            Assert.That(file.Count(r => r.Condition == "RF"), Is.EqualTo(6));
        }

        [Test]
        public void TheDesignIsZeroBasedAndNeverMarksAPooledReference()
        {
            SampleExperimentalDesign design = new SpectronautConditionSetupFile(FixturePath).ToExperimentalDesign();
            var files = design.FileNameSampleInfoDictionary.Values.SelectMany(s => s).Cast<SpectraFileInfo>().ToList();
            Assert.That(files, Has.Count.EqualTo(10));

            var o1 = files.Single(f => f.FilenameWithoutExtension == "240418_AM_O1");
            Assert.That(o1.Condition, Is.EqualTo("Old"));
            Assert.That(o1.BiologicalReplicate, Is.EqualTo(0));
            Assert.That(o1.Fraction, Is.EqualTo(0));
            Assert.That(o1.TechnicalReplicate, Is.EqualTo(0));

            var rf4 = files.Single(f => f.FilenameWithoutExtension == "240418_AM_ODR_RF_4");
            Assert.That(rf4.Condition, Is.EqualTo("RF"));
            Assert.That(rf4.BiologicalReplicate, Is.EqualTo(5));

            // Spectronaut's Reference marks the ratio denominator condition, not a pooled reference sample
            Assert.That(files.All(f => !f.IsReference));
        }

        [Test]
        public void RunsAreKeyedOnTheGivenSpectraFiles()
        {
            var paths = new SpectronautConditionSetupFile(FixturePath).Select(r => $@"D:\Data\{r.RunStem}.raw").ToList();
            var design = new SpectronautConditionSetupFile(FixturePath).ToExperimentalDesign(paths);
            var files = design.FileNameSampleInfoDictionary.Values.SelectMany(s => s).Cast<SpectraFileInfo>().ToList();
            Assert.That(files.Select(f => f.FullFilePathWithExtension), Is.EquivalentTo(paths));
        }

        [Test]
        public void ARunWithNoFileIsRefusedByName()
        {
            var e = Assert.Throws<MzLibException>(() =>
                new SpectronautConditionSetupFile(FixturePath).ToExperimentalDesign(new List<string> { @"D:\Data\240418_AM_O1.raw" }));
            Assert.That(e!.Message, Does.Contain("240418_AM_O2.raw"));
        }

        /// <summary>
        /// Results is empty, not an error, for a path that does not exist, and an empty design would hide the mistake.
        /// </summary>
        [Test]
        public void AMissingSetupGivesNoDesign()
        {
            var file = new SpectronautConditionSetupFile("missing_ConditionSetup.tsv");
            var e = Assert.Throws<FileNotFoundException>(() => file.ToExperimentalDesign());
            Assert.That(e!.Message, Does.Contain("missing_ConditionSetup.tsv"));
            Assert.Throws<FileNotFoundException>(() => file.ToExperimentalDesign(new List<string> { @"D:\Data\run1.raw" }));
        }

        [Test]
        public void RunsSetInMemoryGiveADesignWithoutAFile()
        {
            var file = new SpectronautConditionSetupFile
            {
                Results = new List<SpectronautConditionSetupRow> { new() { RunLabel = "run1.raw", ConditionText = "Old", Replicate = 2 } },
            };
            var only = (SpectraFileInfo)file.ToExperimentalDesign().FileNameSampleInfoDictionary.Values.Single().Single();
            Assert.That(only.Condition, Is.EqualTo("Old"));
            Assert.That(only.BiologicalReplicate, Is.EqualTo(1));
        }

        [Test]
        public void ARunWithNoConditionIsRefused()
        {
            string path = Path.Combine(TestContext.CurrentContext.TestDirectory, $"nocondition_{Guid.NewGuid():N}_ConditionSetup.tsv");
            File.WriteAllText(path, "Run Label\tCondition\tReplicate\r\nrun1.raw\tNot Defined\t1\r\n");
            try
            {
                var e = Assert.Throws<MzLibException>(() => new SpectronautConditionSetupFile(path).ToExperimentalDesign());
                Assert.That(e!.Message, Does.Contain("run1.raw"));
            }
            finally
            {
                File.Delete(path);
            }
        }

        [Test]
        [TestCase("", "is empty")]
        [TestCase("Run Label\tReplicate\r\nrun1.raw\t1\r\n", "has no Condition column")]
        [TestCase("Run Label\tCondition\tReplicate\r\nrun1.raw\tOld\tfirst\r\n", "Could not read")]
        public void AnUnreadableSetupIsRefusedNamingTheFile(string content, string expected)
        {
            string path = Path.Combine(TestContext.CurrentContext.TestDirectory, $"unreadable_{Guid.NewGuid():N}_ConditionSetup.tsv");
            File.WriteAllText(path, content);
            try
            {
                var e = Assert.Throws<MzLibException>(() => new SpectronautConditionSetupFile(path).LoadResults());
                Assert.That(e!.Message, Does.Contain(expected).And.Contain(path));
            }
            finally
            {
                File.Delete(path);
            }
        }

        [Test]
        [TestCase("NA")]
        [TestCase("0")]
        public void ARunWithNoReplicateIsRefused(string replicate)
        {
            string path = Path.Combine(TestContext.CurrentContext.TestDirectory, $"noreplicate_{Guid.NewGuid():N}_ConditionSetup.tsv");
            File.WriteAllText(path, $"Run Label\tCondition\tReplicate\r\nrun1.raw\tOld\t{replicate}\r\n");
            try
            {
                var e = Assert.Throws<MzLibException>(() => new SpectronautConditionSetupFile(path).ToExperimentalDesign());
                Assert.That(e!.Message, Does.Contain("run1.raw").And.Contain("replicate"));
            }
            finally
            {
                File.Delete(path);
            }
        }

        /// <summary>
        /// Fractions are 1-based in the setup and 0-based in the design. With no File Name column a run is matched on its
        /// Run Label alone, and a label matching two spectra files, or none, is refused.
        /// </summary>
        [Test]
        public void FractionsAreZeroBasedAndARunMustMatchOneFile()
        {
            string path = Path.Combine(TestContext.CurrentContext.TestDirectory, $"fractions_{Guid.NewGuid():N}_ConditionSetup.tsv");
            File.WriteAllText(path, "Run Label\tCondition\tReplicate\tFraction\r\nrunA_F1.raw\tOld\t1\t1\r\nrunA_F2.raw\tOld\t1\t2\r\n");
            try
            {
                var file = new SpectronautConditionSetupFile(path);
                var design = file.ToExperimentalDesign(new List<string> { @"D:\Data\runA_F1.raw", @"D:\Data\runA_F2.raw" });
                var files = design.FileNameSampleInfoDictionary.Values.SelectMany(s => s).Cast<SpectraFileInfo>().ToList();
                Assert.That(files.Single(f => f.FilenameWithoutExtension == "runA_F1").Fraction, Is.EqualTo(0));
                Assert.That(files.Single(f => f.FilenameWithoutExtension == "runA_F2").Fraction, Is.EqualTo(1));

                var twice = Assert.Throws<MzLibException>(() => file.ToExperimentalDesign(
                    new List<string> { @"D:\Data\runA_F1.raw", @"E:\Copy\runA_F1.mzML", @"D:\Data\runA_F2.raw" }));
                Assert.That(twice!.Message, Does.Contain("runA_F1.raw").And.Contain("matches 2 spectra files"));

                var none = Assert.Throws<MzLibException>(() => file.ToExperimentalDesign(new List<string> { @"D:\Data\other.raw" }));
                Assert.That(none!.Message, Does.Contain("runA_F1.raw").And.Contain("matches none"));
            }
            finally
            {
                File.Delete(path);
            }
        }

        [Test]
        public void FactoryBuiltFileReportsSpectronautAndWritingIsNotSupported()
        {
            Assert.That(new SpectronautConditionSetupFile().Software, Is.EqualTo(Software.Spectronaut));
            Assert.Throws<NotSupportedException>(() => new SpectronautConditionSetupFile(FixturePath).WriteResults("x_ConditionSetup.tsv"));
            Assert.Throws<FileNotFoundException>(() => new SpectronautConditionSetupFile("missing_ConditionSetup.tsv").LoadResults());
        }
    }
}
