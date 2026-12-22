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
    /// MaxQuant's settings files: summary.txt, parameters.txt and mqpar.xml. The fixtures are from CC0 PRIDE deposits
    /// (MAXQUANT_SETTINGS_PROVENANCE.md): MaxQuant 2.1.0.0's three files from PXD064681 (a TMTpro 16 MS3 search, six raw
    /// files in six fractions, no experiments; parameters.txt with its user and machine names replaced), and an excerpt of
    /// MaxQuant 1.5.1.2's summary.txt from PXD036532 (experiments, so experiment rows). The older mqpar.xml layout and
    /// several parameter groups are tested with synthetic files.
    /// </summary>
    [TestFixture]
    [ExcludeFromCodeCoverage]
    internal class TestMaxQuantSettings
    {
        private static string Fixture(string name) =>
            Path.Combine(TestContext.CurrentContext.TestDirectory, "FileReadingTests", "ExternalFileTypes", "MaxQuantSettings", name);

        private string _outputDirectory;

        [OneTimeSetUp]
        public void OneTimeSetUp()
        {
            _outputDirectory = Path.Combine(TestContext.CurrentContext.TestDirectory, "MaxQuantSettingsTests");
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

        [Test]
        public void ASummaryWithoutExperimentsHasRawFilesAndATotal()
        {
            var summary = MaxQuantSummary.Read(Fixture("MaxQuant2.1.0.0_PXD064681_summary.txt"));

            Assert.That(summary.Columns, Has.Count.EqualTo(51));
            Assert.That(summary.HasExperimentColumn, Is.False);
            Assert.That(summary.Experiments, Is.Empty);
            Assert.That(summary.RawFiles.Select(r => r.Name), Is.EqualTo(Enumerable.Range(38, 6).Select(n => $"221102_P-470-VL_0{n}")));
            Assert.That(summary.RawFiles.Select(r => r.Fraction), Is.EqualTo(new int?[] { 1, 2, 3, 4, 5, 6 }));

            var first = summary.RawFiles[0];
            Assert.That(first.Experiment, Is.Null); // no Experiment column: absent, not blank
            Assert.That(first.Enzyme, Is.EqualTo("Trypsin/P"));
            Assert.That(first.EnzymeMode, Is.EqualTo("Specific"));
            Assert.That(first.VariableModifications, Is.EqualTo(new[] { "Oxidation (M)", "Acetyl (Protein N-term)" }));
            Assert.That(first.FixedModifications, Is.EqualTo(new[] { "Preomics-NHS" }));
            Assert.That(first.Multiplicity, Is.EqualTo(1));
            Assert.That(first.MaxMissedCleavages, Is.EqualTo(2));
            Assert.That(first.Labels, Has.Count.EqualTo(1));
            Assert.That(first.Labels[0], Is.Empty);
            Assert.That(first["MS/MS"], Is.EqualTo("34513"));
            Assert.That(first["ms/ms"], Is.EqualTo("34513"));
            Assert.That(first["No such column"], Is.Null);

            Assert.That(summary.Total!.Name, Is.EqualTo("Total"));
            Assert.That(summary.Total["MS/MS"], Is.EqualTo("213369"));
            Assert.That(summary.Total.Enzyme, Is.Null);
            Assert.That(summary.Total.Fraction, Is.Null);
        }

        /// <summary>With experiments set, MaxQuant adds one row per experiment, whose Raw file is the experiment's name.</summary>
        [Test]
        public void ExperimentRowsAreToldApartFromRawFiles()
        {
            var summary = MaxQuantSummary.Read(Fixture("MaxQuant1.5.1.2_PXD036532_summary.txt"));

            Assert.That(summary.HasExperimentColumn, Is.True);
            Assert.That(summary.RawFiles.Select(r => (r.Name, r.Experiment)),
                Is.EqualTo(new[] { ("1806_AT_U_103_20180626160204", "103"), ("1806_AT_U_104", "104"), ("1806_AT_U_105", "105") }));
            Assert.That(summary.Experiments.Select(r => (r.Name, r.Experiment)), Is.EqualTo(new[] { ("103", ""), ("104", ""), ("105", "") }));
            Assert.That(summary.Total, Is.Not.Null);
            // MaxQuant 1.5 writes no Fraction and no Fixed modifications column
            Assert.That(summary.RawFiles.Select(r => r.Fraction), Is.All.Null);
            Assert.That(summary.RawFiles[0].FixedModifications, Is.Empty);
            Assert.That(summary.RawFiles[0].VariableModifications, Is.EqualTo(new[] { "Acetyl (Protein N-term)", "Oxidation (M)", "Hydroxyproline" }));
        }

        /// <summary>
        /// MaxQuant 1.2's Protease (Enzyme from 1.4), two label channels, a byte-order mark, fraction 32767 as written, and a
        /// raw file whose experiment is blank, which stays a raw file. SYNTHETIC: no CC0 deposit is that old.
        /// </summary>
        [Test]
        public void OlderColumnsLabelsAndBlankExperimentsRead()
        {
            string path = Write("old_summary.txt",
                "\uFEFFRaw file\tExperiment\tFraction\tProtease\tVariable modifications\tMultiplicity\tLabels0\tLabels1\r\n" +
                "run1\tA\t32767\tTrypsin/P\tOxidation (M)\t2\t\tDimethLys4;DimethNter4\r\n" +
                "run2\t\t32767\tTrypsin/P\tOxidation (M)\t2\t\tDimethLys4;DimethNter4\r\n" +
                "A\t\r\n"); // an experiment row shorter than the header: its missing cells read as blank

            var summary = MaxQuantSummary.Read(path);

            Assert.That(summary.RawFiles.Select(r => r.Name), Is.EqualTo(new[] { "run1", "run2" }));
            Assert.That(summary.RawFiles[1].Experiment, Is.Empty); // blank, but a raw file: no earlier row names an experiment "run2"
            Assert.That(summary.Experiments.Single().Name, Is.EqualTo("A"));
            Assert.That(summary.Experiments.Single()["Labels1"], Is.Empty);
            Assert.That(summary.Total, Is.Null);
            var first = summary.RawFiles[0];
            Assert.That(first.Enzyme, Is.EqualTo("Trypsin/P"));
            Assert.That(first.EnzymeMode, Is.Null);
            Assert.That(first.Fraction, Is.EqualTo(32767));
            Assert.That(first.Labels.Select(set => set.ToArray()), Is.EqualTo(new[] { Array.Empty<string>(), new[] { "DimethLys4", "DimethNter4" } }));
        }

        [Test]
        public void ParametersAreAListOfPairsBecauseKeysRepeat()
        {
            var parameters = MaxQuantParameters.Read(Fixture("MaxQuant2.1.0.0_PXD064681_parameters.txt"));

            Assert.That(parameters.Version, Is.EqualTo("2.1.0.0"));
            Assert.That(parameters["version"], Is.EqualTo("2.1.0.0"));
            Assert.That(parameters.Entries, Has.Count.EqualTo(113));
            Assert.That(parameters.All("Include contaminants"), Has.Count.EqualTo(2));
            Assert.That(parameters["User name"], Is.EqualTo("user"));
            Assert.That(parameters["No such parameter"], Is.Null);
            // MaxQuant 2.1 keeps its fixed modifications in summary.txt and mqpar.xml, not here
            Assert.That(parameters.FixedModifications, Is.Empty);
        }

        [Test]
        public void OlderParametersListFixedModificationsAndKeepATabInAValue()
        {
            string path = Write("old_parameters.txt",
                "Parameter\tValue\r\nVersion\t1.5.1.2\r\nFixed modifications\tCarbamidomethyl (C);NEM (C)\r\nOdd\ta\tb\r\nEmpty\r\n");

            var parameters = MaxQuantParameters.Read(path);

            Assert.That(parameters.FixedModifications, Is.EqualTo(new[] { "Carbamidomethyl (C)", "NEM (C)" }));
            Assert.That(parameters["Odd"], Is.EqualTo("a\tb"));
            Assert.That(parameters["Empty"], Is.Empty);
        }

        [Test]
        public void ARunConfigurationGivesEachRawFileAndItsGroup()
        {
            var configuration = MaxQuantRunConfiguration.Read(Fixture("MaxQuant2.1.0.0_PXD064681_mqpar.xml"));

            Assert.That(configuration.Version, Is.EqualTo("2.1.0.0"));
            Assert.That(configuration.FixedModifications, Is.Empty);
            Assert.That(configuration.RawFiles, Has.Count.EqualTo(6));
            Assert.That(configuration.RawFiles[0], Is.EqualTo(new MaxQuantRawFileSettings(@"D:\ProteomicsFacility\221102_P-470-VL_038.raw", "", 1, 0)));
            Assert.That(configuration.RawFiles.Select(r => r.Fraction), Is.EqualTo(new int?[] { 1, 2, 3, 4, 5, 6 }));

            var group = configuration.ParameterGroups.Single();
            Assert.That(group.Enzymes, Is.EqualTo(new[] { "Trypsin/P" }));
            Assert.That(group.EnzymeMode, Is.EqualTo(0));
            Assert.That(group.FixedModifications, Is.EqualTo(new[] { "Preomics-NHS" }));
            Assert.That(group.VariableModifications, Is.EqualTo(new[] { "Oxidation (M)", "Acetyl (Protein N-term)" }));
            Assert.That(group.Multiplicity, Is.EqualTo(1));
            Assert.That(group.MaxMissedCleavages, Is.EqualTo(2));
            Assert.That(group.LcmsRunType, Is.EqualTo("Reporter ion MS3"));
            Assert.That(group.Labels.Single(), Is.Empty);
            Assert.That(group.IsobaricLabels, Has.Count.EqualTo(16));
            Assert.That(group.IsobaricLabels[0], Is.EqualTo(new MaxQuantIsobaricLabel("TMTpro16plex-Lys126C", "TMTpro16plex-Nter126C")));
        }

        /// <summary>
        /// MaxQuant up to 1.6.1 keeps the fixed modifications at the top; one search can hold several parameter groups, here a
        /// label-free one and a SILAC one. Fractions of 32767 and blank experiments are kept as written. SYNTHETIC, in the
        /// layout of MaxQuant 1.5's mqpar.xml.
        /// </summary>
        [Test]
        public void AnOlderRunConfigurationWithTwoGroupsReads()
        {
            string path = Write("old_mqpar.xml",
                "\uFEFF<?xml version=\"1.0\" encoding=\"utf-8\"?>\n<MaxQuantParams>\n" +
                "<fixedModifications><string>Carbamidomethyl (C)</string></fixedModifications>\n" +
                "<filePaths><string>D:\\runs\\a.raw</string><string>D:\\runs\\b.raw</string></filePaths>\n" +
                "<experiments><string>A</string><string /></experiments>\n" +
                "<fractions><short>32767</short><short>32767</short></fractions>\n" +
                "<paramGroupIndices><int>0</int><int>1</int></paramGroupIndices>\n" +
                "<parameterGroups>\n" +
                "<parameterGroup><multiplicity>1</multiplicity><enzymes><string>Trypsin/P</string></enzymes><labelMods><string /></labelMods>" +
                "<lcmsRunType>Standard</lcmsRunType></parameterGroup>\n" +
                "<parameterGroup><multiplicity>2</multiplicity><enzymes><string>LysC/P</string></enzymes><labelMods><string /><string>Arg10;Lys8</string></labelMods>" +
                "<fixedModifications /></parameterGroup>\n" +
                "</parameterGroups>\n</MaxQuantParams>\n");

            var configuration = MaxQuantRunConfiguration.Read(path);

            Assert.That(configuration.Version, Is.Null);
            Assert.That(configuration.FixedModifications, Is.EqualTo(new[] { "Carbamidomethyl (C)" }));
            Assert.That(configuration.RawFiles, Is.EqualTo(new[]
            {
                new MaxQuantRawFileSettings(@"D:\runs\a.raw", "A", 32767, 0),
                new MaxQuantRawFileSettings(@"D:\runs\b.raw", "", 32767, 1),
            }));
            var (labelFree, silac) = (configuration.ParameterGroups[0], configuration.ParameterGroups[1]);
            Assert.That(labelFree.FixedModifications, Is.EqualTo(new[] { "Carbamidomethyl (C)" })); // none of its own: the top-level list
            Assert.That(silac.FixedModifications, Is.Empty); // an empty list of its own
            Assert.That(silac.Multiplicity, Is.EqualTo(2));
            Assert.That(silac.Labels.Select(set => set.ToArray()), Is.EqualTo(new[] { Array.Empty<string>(), new[] { "Arg10", "Lys8" } }));
            Assert.That(silac.LcmsRunType, Is.Null);
            Assert.That(silac.IsobaricLabels, Is.Empty);
            Assert.That(labelFree.EnzymeMode, Is.Null);
        }

        [Test]
        public void ARunConfigurationWithNoRawFileListsReadsItsTopLevel()
        {
            string path = Write("oldest_mqpar.xml", "<MaxQuantParams><fixedModifications><string>Carbamidomethyl (C)</string></fixedModifications></MaxQuantParams>");

            var configuration = MaxQuantRunConfiguration.Read(path);

            Assert.That(configuration.RawFiles, Is.Empty);
            Assert.That(configuration.ParameterGroups, Is.Empty);
            Assert.That(configuration.FixedModifications, Is.EqualTo(new[] { "Carbamidomethyl (C)" }));
        }

        [Test]
        public void RawFilesWithoutTheOtherListsHaveNoExperimentFractionOrGroup()
        {
            string path = Write("paths_only_mqpar.xml", "<MaxQuantParams><filePaths><string>a.raw</string></filePaths></MaxQuantParams>");

            Assert.That(MaxQuantRunConfiguration.Read(path).RawFiles.Single(), Is.EqualTo(new MaxQuantRawFileSettings("a.raw", null, null, null)));
        }

        [TestCase("<Other />", "its root is <Other>")]
        [TestCase("not xml", "Could not read MaxQuant mqpar.xml")]
        [TestCase("<MaxQuantParams><filePaths><string>a</string><string>b</string></filePaths><fractions><short>1</short></fractions></MaxQuantParams>",
            "lists 2 raw files but 1 fractions")]
        public void AFileThatIsNotARunConfigurationIsRefused(string text, string message)
        {
            string path = Write($"bad_mqpar_{text.Length}.xml", text);

            var e = Assert.Throws<MzLibException>(() => MaxQuantRunConfiguration.Read(path));
            Assert.That(e!.Message, Does.Contain(message).And.Contain(path));
        }

        [Test]
        public void TextSettingsFilesRefuseWhatTheyCannotRead()
        {
            string empty = Write("empty_summary.txt", "\r\n");
            Assert.That(Assert.Throws<MzLibException>(() => MaxQuantSummary.Read(empty))!.Message, Does.Contain("is empty"));

            string noRawFile = Write("no_raw_file_summary.txt", "Experiment\tEnzyme\r\nA\tTrypsin/P\r\n");
            Assert.That(Assert.Throws<MzLibException>(() => MaxQuantSummary.Read(noRawFile))!.Message, Does.Contain("has no Raw file column"));

            string notParameters = Write("not_parameters.txt", "Raw file\tExperiment\r\nrun1\tA\r\n");
            Assert.That(Assert.Throws<MzLibException>(() => MaxQuantParameters.Read(notParameters))!.Message,
                Does.Contain("does not start with a Parameter / Value header"));

            string locked = Write("locked_summary.txt", File.ReadAllText(Fixture("MaxQuant2.1.0.0_PXD064681_summary.txt")));
            using (new FileStream(locked, FileMode.Open, FileAccess.ReadWrite, FileShare.None))
            {
                Assert.That(Assert.Throws<MzLibException>(() => MaxQuantSummary.Read(locked))!.Message,
                    Does.Contain("Could not read MaxQuant summary.txt").And.Contain(locked));
            }
        }

        [Test]
        public void AMissingFileThrowsFileNotFound()
        {
            Assert.Throws<FileNotFoundException>(() => MaxQuantSummary.Read(Fixture("no_summary.txt")));
            Assert.Throws<FileNotFoundException>(() => MaxQuantParameters.Read(Fixture("no_parameters.txt")));
            Assert.Throws<FileNotFoundException>(() => MaxQuantRunConfiguration.Read(Fixture("no_mqpar.xml")));
        }
    }
}
