using MassSpectrometry;
using NUnit.Framework;
using Readers;
using System;
using System.Collections.Generic;
using System.Diagnostics.CodeAnalysis;
using System.IO;
using System.IO.Compression;
using System.Linq;
using System.Text;
using System.Threading;
using System.Xml.Linq;
using UsefulProteomicsDatabases;

namespace Test.FileReadingTests;

/// <summary>
/// <see cref="PrideDepositPackage"/>: a finished search's files into a PRIDE deposit, as the training-mode trials' package
/// was built by hand (2026-11-16 to 11-18) and accepted by PRIDE's portal. The spectra are <c>small.RAW</c>; the mzIDs,
/// SDRF and analysis folder are written here, laid out as MetaMorpheus writes them.
/// </summary>
[TestFixture]
[ExcludeFromCodeCoverage]
public class PrideDepositPackageTests
{
    private const string MzidNamespace = "http://psidev.info/psi/pi/mzIdentML/1.1";
    private static string smallRaw;
    private static List<string> nativeIds;
    private string work;
    private string inputs;

    [OneTimeSetUp]
    public static void LoadTheRawFileOnce()
    {
        smallRaw = Path.Combine(TestContext.CurrentContext.TestDirectory, "DataFiles", "small.RAW");
        nativeIds = MsDataFileReader.GetDataFile(smallRaw).LoadAllStaticData().GetAllScansList()
            .Where(s => s.MsnOrder > 1).Select(s => s.NativeId).Take(3).ToList();
        Assert.That(nativeIds, Has.Count.EqualTo(3));
    }

    [SetUp]
    public void SetUp()
    {
        work = Path.Combine(TestContext.CurrentContext.WorkDirectory, "PrideDeposit", Guid.NewGuid().ToString("N"));
        inputs = Path.Combine(work, "inputs");
        Directory.CreateDirectory(inputs);
    }

    [TearDown]
    public void TearDown()
    {
        if (Directory.Exists(work)) Directory.Delete(work, recursive: true);
    }

    // ---- fixtures ----------------------------------------------------------------------------------------------------

    private string Input(string relative, string text)
    {
        string path = Path.Combine(inputs, relative);
        Directory.CreateDirectory(Path.GetDirectoryName(path)!);
        File.WriteAllText(path, text);
        return path;
    }

    private string CopyRaw(string name = "small.RAW")
    {
        string path = Path.Combine(inputs, name);
        File.Copy(smallRaw, path, overwrite: true);
        return path;
    }

    private string GzipFasta(string name = "yeast.fasta.gz")
    {
        string path = Path.Combine(inputs, name);
        using var gzip = new GZipStream(File.Create(path), CompressionLevel.Fastest);
        gzip.Write(Encoding.ASCII.GetBytes(">sp|P00001|TEST_YEAST test\nPEPTIDEK\n"));
        return path;
    }

    /// <summary>An mzID as MetaMorpheus 1.1.14 writes one: full local paths in both locations.</summary>
    private static string MzidText(string spectraLocation, string formatAccession, string formatName, string databaseLocation,
        IEnumerable<string> spectrumIds) =>
        $@"<?xml version=""1.0"" encoding=""utf-8""?>
<MzIdentML xmlns:xsi=""http://www.w3.org/2001/XMLSchema-instance"" id="""" version=""1.1.0"" xmlns=""{MzidNamespace}"">
  <cvList>
    <cv id=""PSI-MS"" fullName=""PSI-MS"" uri=""https://example.org/psi-ms.obo"" />
  </cvList>
  <!-- a comment survives -->
  <?mzlib-test this processing instruction survives?>
  <DataCollection>
    <Inputs>
      <SourceFile id=""SF_0"" location=""C:\Users\someone\out\search.pepXML"">
        <FileFormat>
          <cvParam accession=""MS:1001421"" cvRef=""PSI-MS"" name=""pepXML format"" />
        </FileFormat>
      </SourceFile>
      <SearchDatabase id=""SDB_0"" location=""{databaseLocation}"">
        <DatabaseName>
          <cvParam accession=""MS:1001073"" cvRef=""PSI-MS"" name=""database type amino acid"" />
        </DatabaseName>
      </SearchDatabase>
      <SpectraData id=""SD_0"" name=""small"" location=""{spectraLocation}"">
        <FileFormat>
          <cvParam accession=""{formatAccession}"" cvRef=""PSI-MS"" name=""{formatName}"" />
        </FileFormat>
        <SpectrumIDFormat>
          <cvParam accession=""MS:1000768"" cvRef=""PSI-MS"" name=""Thermo nativeID format"" />
        </SpectrumIDFormat>
      </SpectraData>
    </Inputs>
    <AnalysisData>
      <SpectrumIdentificationList id=""SIL_0"">{string.Concat(spectrumIds.Select((id, i) => $@"
        <SpectrumIdentificationResult id=""SIR_{i}"" spectrumID=""{id}"" spectraData_ref=""SD_0"" />"))}
      </SpectrumIdentificationList>
    </AnalysisData>
  </DataCollection>
</MzIdentML>
";

    private string RawMzid(IEnumerable<string> ids = null, string name = "small.mzID", string raw = "small.RAW",
        string database = "yeast.fasta.gz") =>
        Input(name, MzidText($@"C:\Users\someone\data\{raw}", "MS:1000563", "Thermo RAW format", $@"C:\Users\someone\db\{database}",
            ids ?? nativeIds));

    private const string SdrfHeader =
        "source name\tcharacteristics[organism]\tcharacteristics[organism part]\tcharacteristics[disease]\tassay name\t"
        + "comment[proteomics data acquisition method]\tcomment[label]\tcomment[instrument]\tcomment[modification parameters]\t"
        + "comment[modification parameters]\tcomment[data file]\tcomment[software]";

    private string Sdrf(string dataFile = "small.RAW", string version = "1.1.15") =>
        Input("experiment.sdrf.tsv", SdrfHeader + "\n"
            + "sample 1\tSaccharomyces cerevisiae\tnot available\tnormal\trun 1\tNT=Data-dependent acquisition;AC=PRIDE:0000627\t"
            + "NT=label free sample;AC=MS:1002038\tNT=Q Exactive HF Orbitrap\tNT=Carbamidomethyl;AC=UNIMOD:4;TA=C;MT=Fixed\t"
            + $"NT=Oxidation;AC=UNIMOD:35;TA=M;MT=Variable\t{dataFile}\tNT=MetaMorpheus;AC=MS:1002826;VV={version}\n");

    /// <summary>A MetaMorpheus output folder: tables, prose with local paths, settings, and the raw copy a failed calibration leaves.</summary>
    private string OutputFolder()
    {
        string folder = Path.Combine(inputs, "search_out");
        Input(@"search_out\Task2SearchTask\AllPSMs.psmtsv", "File Name\tScan Number\nsmall\t1\n");
        Input(@"search_out\Task2SearchTask\results.txt", "All target PSMs within 1% FDR: 3\n");
        Input(@"search_out\Task2SearchTask\AutoGeneratedManuscriptProse.txt",
            "The data analysis was performed using MetaMorpheus.\nSpectra files: \n\tC:\\Users\\someone\\data\\small.RAW\n");
        Input(@"search_out\Task Settings\Task2SearchTaskconfig.toml", "TaskType = \"Search\"\n");
        Directory.CreateDirectory(Path.Combine(folder, "Task1CalibrationTask"));
        File.Copy(smallRaw, Path.Combine(folder, "Task1CalibrationTask", "small.RAW"), overwrite: true);
        return folder;
    }

    private PrideDepositInputs RawSearch()
    {
        var given = new PrideDepositInputs
        {
            SdrfFile = Sdrf(),
            ReadmeText = "A test deposit.",
            Title = "A MetaMorpheus search of a small yeast Thermo run, for mzLib's tests",
            Description = "Written by mzLib's tests: a MetaMorpheus-shaped search of small.RAW, packaged for PRIDE.",
            DataProcessingProtocol = "Searched with MetaMorpheus. Spectra files: C:\\Users\\someone\\data\\small.RAW",
        };
        given.RawFiles.Add(CopyRaw());
        given.MzIdentMLFiles.Add(RawMzid());
        given.DatabaseFiles.Add(GzipFasta());
        given.AnalysisFolders.Add(OutputFolder());
        given.Keywords.Add("MetaMorpheus");
        given.ExperimentTypes.Add("Bottom-up proteomics");
        return given;
    }

    private string Package => Path.Combine(work, "package");

    private static string[] Rules(IEnumerable<PrideSubmissionFinding> findings, PrideCheckSeverity severity) =>
        findings.Where(f => f.Severity == severity).Select(f => f.RuleId).ToArray();

    // ---- the whole build ---------------------------------------------------------------------------------------------

    [Test]
    public void ARawSearchBecomesTheTrialsPackage()
    {
        var result = PrideDepositPackage.Build(RawSearch(), Package);

        Assert.That(result.PackageFolder, Is.EqualTo(Path.GetFullPath(Package)));
        Assert.That(Directory.GetFiles(Package).Select(Path.GetFileName), Is.EquivalentTo(new[]
        {
            "small.raw", "small.mzML", "small.mzid", "yeast.fasta", "experiment.sdrf.tsv", "analysis_results.zip", "checksum.txt",
        }));
        Assert.That(Directory.GetDirectories(work).Select(Path.GetFileName), Is.EquivalentTo(new[] { "inputs", "package" }),
            "the staging folder is gone");
        Assert.That(result.HasErrors, Is.False, string.Join("\n", result.Findings) + "\n" + result.Check);

        var categories = result.Files.ToDictionary(f => f.Name, f => f.Category);
        Assert.That(categories["small.raw"], Is.EqualTo(PrideFileCategory.Raw));
        Assert.That(categories["small.mzML"], Is.EqualTo(PrideFileCategory.Peak));
        Assert.That(categories["small.mzid"], Is.EqualTo(PrideFileCategory.Standard));
        Assert.That(categories["yeast.fasta"], Is.EqualTo(PrideFileCategory.Fasta));
        Assert.That(categories["experiment.sdrf.tsv"], Is.EqualTo(PrideFileCategory.Metadata));
        Assert.That(categories["analysis_results.zip"], Is.EqualTo(PrideFileCategory.Analysis));
        Assert.That(result.Files[^1].Name, Is.EqualTo("checksum.txt"), "the checksums go up last");

        // What the packager reports: the renames, the raw copy kept out of the zip, the local paths, the SDRF's blank tissue.
        Assert.That(Rules(result.Findings, PrideCheckSeverity.Warning), Is.EquivalentTo(new[]
            { "mzlib.deposit.local_paths", "mzlib.deposit.sdrf_not_available" }));
        Assert.That(Rules(result.Findings, PrideCheckSeverity.Info), Is.EquivalentTo(new[]
        {
            "mzlib.deposit.renamed", "mzlib.deposit.renamed", "mzlib.deposit.sdrf_data_file_renamed", "mzlib.deposit.left_out_of_archive",
        }));

        // Every SHA-1 in checksum.txt is right: the check re-reads every file.
        var recheck = PrideSubmissionCheck.Check(Package);
        Assert.That(recheck.Findings.Where(f => f.RuleId == "mzlib.checksum"), Is.Empty, recheck.ToString());
        Assert.That(File.ReadAllText(Path.Combine(Package, "checksum.txt")),
            Does.Contain("yeast.fasta\t" + PrideSubmissionCheck.Sha1Hex(Path.Combine(Package, "yeast.fasta")) + "\n"));
    }

    [Test]
    public void TheMzidPointsAtTheDepositedFilesAndKeepsEverythingElse()
    {
        PrideDepositPackage.Build(RawSearch(), Package);
        string written = File.ReadAllText(Path.Combine(Package, "small.mzid"));
        Assert.That(written, Does.Not.Contain("Users"), "no local path is deposited");
        Assert.That(written, Does.Contain("<!-- a comment survives -->").And.Contain("<?mzlib-test this processing instruction survives?>"));

        // The input, with exactly the four changes made by hand, is the output: the source file loses its folder too.
        XNamespace ns = MzidNamespace;
        var expected = XDocument.Parse(File.ReadAllText(Path.Combine(inputs, "small.mzID")));
        expected.Descendants(ns + "SpectraData").Single().SetAttributeValue("location", "small.mzML");
        var format = expected.Descendants(ns + "SpectraData").Single().Element(ns + "FileFormat")!.Element(ns + "cvParam")!;
        format.SetAttributeValue("accession", "MS:1000584");
        format.SetAttributeValue("name", "mzML format");
        expected.Descendants(ns + "SearchDatabase").Single().SetAttributeValue("location", "yeast.fasta");
        expected.Descendants(ns + "SourceFile").Single().SetAttributeValue("location", "search.pepXML");
        Assert.That(XNode.DeepEquals(expected.Root, XDocument.Parse(written).Root), Is.True, written);
    }

    [Test]
    public void TheMzmlNamesTheDepositedRawFileNotItsFolder()
    {
        PrideDepositPackage.Build(RawSearch(), Package);
        string mzml = File.ReadAllText(Path.Combine(Package, "small.mzML"));
        Assert.That(mzml, Does.Not.Contain("Users").And.Not.Contain("inputs"), "the reader recorded the raw file's local folder");
        XNamespace ns = "http://psi.hupo.org/ms/mzml";
        var source = XDocument.Parse(mzml).Descendants(ns + "sourceFile").Single();
        Assert.That((string)source.Attribute("name"), Is.EqualTo("small.raw"));
        Assert.That((string)source.Attribute("location"), Is.EqualTo("."));
        Assert.That(XDocument.Parse(mzml).Root!.Name.LocalName, Is.EqualTo("indexedmzML"));
    }

    [Test]
    public void TheSdrfNamesTheRenamedRawFile()
    {
        PrideDepositPackage.Build(RawSearch(), Package);
        string[] lines = File.ReadAllLines(Path.Combine(Package, "experiment.sdrf.tsv"));
        Assert.That(lines[1].Split('\t')[10], Is.EqualTo("small.raw"));
        Assert.That(lines[0], Is.EqualTo(SdrfHeader), "nothing else changes");
    }

    [Test]
    public void AnSdrfThatNeedsNoChangeIsCopiedByteForByte()
    {
        var given = RawSearch();
        given.RawFiles[0] = CopyRaw("other.raw");
        given.MzIdentMLFiles.Clear();
        PrideDepositPackage.Build(given, Package);
        Assert.That(File.ReadAllBytes(Path.Combine(Package, "experiment.sdrf.tsv")), Is.EqualTo(File.ReadAllBytes(given.SdrfFile!)));
    }

    [Test]
    public void TheArchiveHoldsTheTablesAndTheReadmeButNoSpectraAndNothingDepositedOnItsOwn()
    {
        var given = RawSearch();
        given.MzIdentMLFiles[0] = Path.Combine(given.AnalysisFolders[0], "Task2SearchTask", "small.mzID");
        File.Move(Path.Combine(inputs, "small.mzID"), given.MzIdentMLFiles[0]);
        var result = PrideDepositPackage.Build(given, Package);

        using var zip = ZipFile.OpenRead(Path.Combine(Package, "analysis_results.zip"));
        Assert.That(zip.Entries.Select(e => e.FullName), Is.EquivalentTo(new[]
        {
            "README.txt",
            "search_out/Task2SearchTask/AllPSMs.psmtsv",
            "search_out/Task2SearchTask/results.txt",
            "search_out/Task2SearchTask/AutoGeneratedManuscriptProse.txt",
            "search_out/Task Settings/Task2SearchTaskconfig.toml",
        }));
        Assert.That(result.Findings.Single(f => f.RuleId == "mzlib.deposit.left_out_of_archive").Message,
            Does.Contain("search_out/Task1CalibrationTask/small.RAW"));
        Assert.That(result.Findings.Single(f => f.RuleId == "mzlib.deposit.local_paths").Message,
            Does.Contain("search_out/Task2SearchTask/AutoGeneratedManuscriptProse.txt"));
    }

    [Test]
    public void APackageBuiltInsideTheOutputFolderDoesNotArchiveItself()
    {
        var given = RawSearch();
        string inside = Path.Combine(given.AnalysisFolders[0], "PRIDE deposit");
        var result = PrideDepositPackage.Build(given, inside);
        Assert.That(result.HasErrors, Is.False);
        using var zip = ZipFile.OpenRead(Path.Combine(inside, "analysis_results.zip"));
        Assert.That(zip.Entries.Select(e => e.FullName), Has.None.Contains("PRIDE deposit"));
    }

    [TestCase("analysis_results.zip", true)]
    [TestCase("analysis_results.zip", false)]
    [TestCase("first_search.zip", true)]
    [TestCase(null, true)]
    public void AnEarlierPackageInTheOutputFolderIsLeftOutAndNamed(string earlierArchive, bool secondInsideToo)
    {
        // The first build, into the output folder; with no archive name, a package PRIDE wants an analysis file for.
        var given = RawSearch();
        string output = given.AnalysisFolders[0];
        if (earlierArchive == null)
        {
            given.AnalysisFolders.Clear();
            given.ReadmeText = null;
        }
        else given.AnalysisArchiveName = earlierArchive;
        string earlier = Path.Combine(output, "PRIDE deposit");
        PrideDepositPackage.Build(given, earlier);
        Assert.That(File.Exists(Path.Combine(earlier, earlierArchive ?? "analysis_results.zip")), Is.EqualTo(earlierArchive != null));

        given = RawSearch();
        string second = secondInsideToo ? Path.Combine(output, "PRIDE deposit 2") : Package;
        var result = PrideDepositPackage.Build(given, second);

        using (var zip = ZipFile.OpenRead(Path.Combine(second, "analysis_results.zip")))
            Assert.That(zip.Entries.Select(e => e.FullName), Is.EquivalentTo(new[]
            {
                "README.txt",
                "search_out/Task2SearchTask/AllPSMs.psmtsv",
                "search_out/Task2SearchTask/results.txt",
                "search_out/Task2SearchTask/AutoGeneratedManuscriptProse.txt",
                "search_out/Task Settings/Task2SearchTaskconfig.toml",
            }));
        Assert.That(result.HasErrors, Is.False, string.Join("\n", result.Findings) + "\n" + result.Check);
        var finding = result.Findings.Single(f => f.RuleId == "mzlib.deposit.earlier_package_left_out");
        Assert.That(finding.Severity, Is.EqualTo(PrideCheckSeverity.Warning));
        Assert.That(finding.FileName, Is.EqualTo("search_out/PRIDE deposit"));
        Assert.That(finding.Message, Does.Contain("'search_out/PRIDE deposit'").And.Contain("experiment.sdrf.tsv"));
        Assert.That(result.PortalSheet, Does.Contain(finding.Message), "the user reads the sheet, not the findings");
        Assert.That(result.Findings.Single(f => f.RuleId == "mzlib.deposit.left_out_of_archive").Message,
            Does.StartWith("1 spectra file ").And.Not.Contain("PRIDE deposit"));
    }

    [Test]
    public void OnlyTheFilesAnEarlierPackageListsAreLeftOut()
    {
        // The earlier package as its user changed it: the raw file deleted for space, a file of their own put beside it.
        var given = RawSearch();
        string earlier = Path.Combine(given.AnalysisFolders[0], "PRIDE deposit");
        PrideDepositPackage.Build(given, earlier);
        File.Delete(Path.Combine(earlier, "small.raw"));
        Input(@"search_out\PRIDE deposit\notes.txt", "mine");
        var result = PrideDepositPackage.Build(RawSearch(), Package);

        using var zip = ZipFile.OpenRead(Path.Combine(Package, "analysis_results.zip"));
        Assert.That(zip.Entries.Select(e => e.FullName).Where(n => n.Contains("PRIDE deposit")),
            Is.EqualTo(new[] { "search_out/PRIDE deposit/notes.txt" }));
        Assert.That(Rules(result.Findings, PrideCheckSeverity.Warning), Does.Contain("mzlib.deposit.earlier_package_left_out"));
    }

    private const string AnySha1 = "da39a3ee5e6b4b0d3255bfef95601890afd80709";

    [TestCase("proteins.tsv\t" + AnySha1 + "\nanalysis_results.zip\t" + AnySha1 + "\n", TestName = "AFolderWithChecksumsOfItsOwnIsArchived(its tables)")]
    [TestCase("SHA1 (analysis_results.zip) = " + AnySha1 + "\n", TestName = "AFolderWithChecksumsOfItsOwnIsArchived(another form)")]
    [TestCase("analysis_results.zip\t0123456789abcdef0123456789abcdef\n", TestName = "AFolderWithChecksumsOfItsOwnIsArchived(MD5s)")]
    [TestCase("run9.raw\t" + AnySha1 + "\n", TestName = "AFolderWithChecksumsOfItsOwnIsArchived(raw files only)")]
    [TestCase("moved.mzid\t" + AnySha1 + "\n", TestName = "AFolderWithChecksumsOfItsOwnIsArchived(of files elsewhere)")]
    [TestCase("", TestName = "AFolderWithChecksumsOfItsOwnIsArchived(empty)")]
    public void AFolderWithChecksumsOfItsOwnIsArchived(string checksums)
    {
        var given = RawSearch();
        Input(@"search_out\Mine\checksum.txt", checksums);
        Input(@"search_out\Mine\proteins.tsv", "protein\n");
        Input(@"search_out\Mine\analysis_results.zip", "a zip of the user's");
        Input(@"search_out\Mine\run9.raw", "spectra");
        var result = PrideDepositPackage.Build(given, Package);

        using var zip = ZipFile.OpenRead(Path.Combine(Package, "analysis_results.zip"));
        Assert.That(zip.Entries.Select(e => e.FullName).Where(n => n.StartsWith("search_out/Mine/")), Is.EquivalentTo(new[]
            { "search_out/Mine/checksum.txt", "search_out/Mine/proteins.tsv", "search_out/Mine/analysis_results.zip" }));
        Assert.That(result.Findings.Select(f => f.RuleId), Has.None.EqualTo("mzlib.deposit.earlier_package_left_out"));
    }

    // ---- spectra -----------------------------------------------------------------------------------------------------

    [Test]
    public void ASpectrumTheMzmlDoesNotHaveIsAnError()
    {
        var given = RawSearch();
        given.MzIdentMLFiles[0] = RawMzid(nativeIds.Append("controllerType=0 controllerNumber=1 scan=99999"), name: "other.mzID");
        var result = PrideDepositPackage.Build(given, Package);
        Assert.That(result.HasErrors, Is.True);
        var error = result.Findings.Single(f => f.Severity == PrideCheckSeverity.Error);
        Assert.That(error.RuleId, Is.EqualTo("mzlib.deposit.spectrum_ids"));
        Assert.That(error.Message, Does.Contain("1 of its 4 spectra").And.Contain("scan=99999"));
    }

    [Test]
    public void APeakListTheSearchReadIsDepositedAsItIs()
    {
        // A calibrated mzML, as MetaMorpheus's calibration writes one, which the search then read.
        string calibrated = Path.Combine(inputs, "small-calib.mzML");
        MsDataFileReader.GetDataFile(smallRaw).LoadAllStaticData().ExportAsMzML(calibrated, writeIndexed: true);

        var given = RawSearch();
        given.PeakListFiles.Add(calibrated);
        given.MzIdentMLFiles[0] = Input("small-calib.mzID",
            MzidText(@"C:\Users\someone\out\Task1CalibrationTask\small-calib.mzML", "MS:1000584", "mzML format", "yeast.fasta.gz", nativeIds));
        var result = PrideDepositPackage.Build(given, Package);

        Assert.That(result.HasErrors, Is.False, string.Join("\n", result.Findings));
        Assert.That(Directory.GetFiles(Package).Select(Path.GetFileName), Does.Contain("small-calib.mzML").And.Not.Contain("small.mzML"),
            "no second peak list is written");
        Assert.That(File.ReadAllBytes(Path.Combine(Package, "small-calib.mzML")), Is.EqualTo(File.ReadAllBytes(calibrated)));
        var mzid = XDocument.Load(Path.Combine(Package, "small-calib.mzid"));
        XNamespace ns = MzidNamespace;
        Assert.That((string)mzid.Descendants(ns + "SpectraData").Single().Attribute("location"), Is.EqualTo("small-calib.mzML"));
        Assert.That((string)mzid.Descendants(ns + "SpectraData").Single().Element(ns + "FileFormat")!.Element(ns + "cvParam")!.Attribute("accession"), Is.EqualTo("MS:1000584"));
    }

    [Test]
    public void WithPeakListsOffARawSearchsMzidIsLeftOut()
    {
        var given = RawSearch();
        given.WritePeakListsForRawFiles = false;
        var result = PrideDepositPackage.Build(given, Package);
        Assert.That(Directory.GetFiles(Package).Select(Path.GetFileName), Does.Not.Contain("small.mzid").And.Not.Contain("small.mzML"));
        var finding = result.Findings.Single(f => f.RuleId == "mzlib.deposit.mzid_left_out");
        Assert.That(finding.Message, Does.Contain("peak lists for raw files are turned off"));
        Assert.That(Rules(result.Check.Findings, PrideCheckSeverity.Warning), Does.Contain("files.standard_format"));
    }

    [TestCase("run2.wiff", "run2.wiff")]
    [TestCase("run2.d.zip", "run2.d")]          // a Bruker folder: the search read it, PRIDE takes it zipped
    [TestCase("run2.d.tar.gz", "run2.d")]
    [TestCase("run2.d.7z", "run2.d")]
    [TestCase("run2.raw.zip", "run2.raw")]      // a Waters folder, or a Thermo file zipped
    [TestCase("run2.mzML.gz", "run2.mzML")]
    public void AnMzidOfAnotherVendorFormatIsLeftOut(string deposited, string searched)
    {
        var given = RawSearch();
        given.RawFiles.Add(Input(deposited, "not really spectra"));
        given.MzIdentMLFiles.Add(RawMzid(name: "run2.mzID", raw: searched));
        var result = PrideDepositPackage.Build(given, Package);
        Assert.That(File.Exists(Path.Combine(Package, deposited)), Is.True, "the raw file still goes in");
        Assert.That(File.Exists(Path.Combine(Package, "run2.mzid")), Is.False);
        string message = result.Findings.Single(f => f.RuleId == "mzlib.deposit.mzid_left_out").Message;
        Assert.That(message, Does.Contain($"'{searched}'").And.Contain("only Thermo .raw").And.Not.Contain("not in the deposit"));
        if (deposited != searched) Assert.That(message, Does.Contain($"'{deposited}'"), "the name the deposit holds it by");
    }

    [Test]
    public void AnMzidNamingSpectraNotGivenIsLeftOut()
    {
        var given = RawSearch();
        given.MzIdentMLFiles.Add(RawMzid(name: "missing.mzID", raw: "missing.wiff"));
        given.RawFiles.Add(Input("missing.wiff.scan", "a .wiff's companion, not the .wiff"));
        var result = PrideDepositPackage.Build(given, Package);
        Assert.That(File.Exists(Path.Combine(Package, "missing.mzid")), Is.False);
        Assert.That(result.Findings.Single(f => f.RuleId == "mzlib.deposit.mzid_left_out").Message,
            Does.Contain("'missing.wiff', which is not in the deposit"));
    }

    // ---- databases ---------------------------------------------------------------------------------------------------

    [Test]
    public void AnXmlDatabaseGoesIntoTheArchiveAndThePackageHasNoFasta()
    {
        var given = RawSearch();
        given.DatabaseFiles[0] = Input("GPTMD.xml", "<uniprot/>");
        given.MzIdentMLFiles[0] = RawMzid(database: "GPTMD.xml");
        var result = PrideDepositPackage.Build(given, Package);

        using (var zip = ZipFile.OpenRead(Path.Combine(Package, "analysis_results.zip")))
            Assert.That(zip.Entries.Select(e => e.FullName), Does.Contain("Databases/GPTMD.xml"));
        XNamespace ns = MzidNamespace;
        Assert.That((string)XDocument.Load(Path.Combine(Package, "small.mzid")).Descendants(ns + "SearchDatabase").Single().Attribute("location"),
            Is.EqualTo("Databases/GPTMD.xml"));
        Assert.That(Rules(result.Findings, PrideCheckSeverity.Warning), Does.Contain("mzlib.deposit.no_fasta"));
        Assert.That(Rules(result.Check.Findings, PrideCheckSeverity.Error), Is.EqualTo(new[] { "files.fasta_database" }));
    }

    [Test]
    public void AnUngzippedFastaIsCopied()
    {
        var given = RawSearch();
        given.DatabaseFiles[0] = Input("yeast.FASTA", ">p\nPEPTIDE\n");
        given.MzIdentMLFiles[0] = RawMzid(database: "yeast.FASTA");
        PrideDepositPackage.Build(given, Package);
        Assert.That(File.ReadAllText(Path.Combine(Package, "yeast.fasta")), Is.EqualTo(">p\nPEPTIDE\n"));
    }

    // ---- the SDRF ----------------------------------------------------------------------------------------------------

    [Test]
    public void ADevelopmentBuildsSdrfAndAMissingDataFileAreWarnings()
    {
        var given = RawSearch();
        given.SdrfFile = Sdrf(dataFile: "other.raw", version: "Not a release version.");
        var result = PrideDepositPackage.Build(given, Package);
        var warnings = Rules(result.Findings, PrideCheckSeverity.Warning);
        Assert.That(warnings, Does.Contain("mzlib.deposit.sdrf_not_a_release"));
        Assert.That(result.Findings.Single(f => f.RuleId == "mzlib.deposit.sdrf_data_file").Message, Does.Contain("'other.raw'."));
    }

    /// <summary>The cells of the one sample row of the deposited SDRF.</summary>
    private string[] DepositedSdrfRow() => File.ReadAllLines(Path.Combine(Package, "experiment.sdrf.tsv"))[1].Split('\t');

    [TestCase("run1.d.zip", "run1.d")]          // a Bruker folder, as PRIDE takes it
    [TestCase("run1.d.tar.gz", "run1.d")]
    [TestCase("run1.d.7z", "run1.d")]
    [TestCase("run1.d.zip", "Run1.d")]          // Windows gives both one file; PRIDE's names are case-sensitive
    [TestCase("run1.raw.zip", "run1.raw")]      // a Waters folder, or a Thermo file zipped
    [TestCase("run1.mzML.gz", "run1.mzML")]     // PRIDE files a gzipped mzML as Raw
    public void TheSdrfNamesCompressedRawDataByTheNameTheDepositHoldsItBy(string deposited, string searched)
    {
        var given = RawSearch();
        given.RawFiles.Add(Input(deposited, "not really spectra"));
        given.SdrfFile = Sdrf(dataFile: searched);
        byte[] searchsOwn = File.ReadAllBytes(given.SdrfFile);
        var result = PrideDepositPackage.Build(given, Package);

        string[] expected = File.ReadAllLines(given.SdrfFile)[1].Split('\t');
        expected[10] = deposited;
        Assert.That(DepositedSdrfRow(), Is.EqualTo(expected), "the data-file cell, and nothing else");
        Assert.That(File.ReadAllBytes(given.SdrfFile), Is.EqualTo(searchsOwn), "the search's own SDRF is not touched");
        Assert.That(result.Findings.Single(f => f.RuleId == "mzlib.deposit.sdrf_data_file_renamed").Message,
            Does.Contain($"'{searched}' is '{deposited}'"));
        Assert.That(result.Findings.Where(f => f.RuleId == "mzlib.deposit.sdrf_data_file"), Is.Empty, "the deposit holds every file it names");
    }

    [Test]
    public void AnSdrfOfARenamedAndACompressedRunNamesBothAsDeposited()
    {
        var given = RawSearch();
        given.RawFiles.Add(Input("run1.d.zip", "not really spectra"));
        string[] lines = File.ReadAllLines(given.SdrfFile!);
        string second = lines[1].Replace("sample 1", "sample 2").Replace("run 1", "run 2").Replace("small.RAW", "run1.d");
        File.WriteAllText(given.SdrfFile, string.Join("\n", lines[0], lines[1], second) + "\n");
        var result = PrideDepositPackage.Build(given, Package);

        Assert.That(File.ReadAllLines(Path.Combine(Package, "experiment.sdrf.tsv")).Skip(1).Select(l => l.Split('\t')[10]),
            Is.EqualTo(new[] { "small.raw", "run1.d.zip" }));
        Assert.That(result.Findings.Single(f => f.RuleId == "mzlib.deposit.sdrf_data_file_renamed").Message,
            Does.Contain("'small.RAW' is 'small.raw', 'run1.d' is 'run1.d.zip'"));
    }

    [Test]
    public void AnSdrfNamingAFileTheDepositHoldsKeepsItsNameBesideACompressedCopy()
    {
        var given = RawSearch();
        given.PeakListFiles.Add(Input("run1.mzML", "not really spectra"));
        given.RawFiles.Add(Input("run1.mzML.gz", "not really spectra"));
        given.SdrfFile = Sdrf(dataFile: "run1.mzML");
        PrideDepositPackage.Build(given, Package);
        Assert.That(File.ReadAllBytes(Path.Combine(Package, "experiment.sdrf.tsv")), Is.EqualTo(File.ReadAllBytes(given.SdrfFile)));
    }

    [Test]
    public void AnSdrfNamingARunTheDepositHoldsCompressedTwiceIsLeftAndWarnedOf()
    {
        var given = RawSearch();
        given.RawFiles.Add(Input("run1.d.zip", "not really spectra"));
        given.RawFiles.Add(Input("run1.d.7z", "not really spectra"));
        given.SdrfFile = Sdrf(dataFile: "run1.d");
        var result = PrideDepositPackage.Build(given, Package);
        Assert.That(DepositedSdrfRow()[10], Is.EqualTo("run1.d"), "nothing says which of the two it is");
        Assert.That(result.Findings.Single(f => f.RuleId == "mzlib.deposit.sdrf_data_file").Message,
            Does.Contain("'run1.d' (it holds 'run1.d.zip' and 'run1.d.7z')"));
    }

    // ---- refusals ----------------------------------------------------------------------------------------------------

    [Test]
    public void ItNeverBuildsOverAPackage()
    {
        Directory.CreateDirectory(Package);
        File.WriteAllText(Path.Combine(Package, "keep.txt"), "mine");
        Assert.Throws<IOException>(() => PrideDepositPackage.Build(RawSearch(), Package));
        Assert.That(Directory.GetFiles(Package).Select(Path.GetFileName), Is.EqualTo(new[] { "keep.txt" }));
    }

    [Test]
    public void AnEmptyPackageFolderIsUsed()
    {
        Directory.CreateDirectory(Package);
        Assert.That(PrideDepositPackage.Build(RawSearch(), Package).HasErrors, Is.False);
    }

    [Test]
    public void ACancelledBuildLeavesNothing()
    {
        var given = RawSearch();
        using var cancelled = new CancellationTokenSource();
        cancelled.Cancel();
        Assert.Catch<OperationCanceledException>(() => PrideDepositPackage.Build(given, Package, cancelled.Token));
        Assert.That(Directory.GetDirectories(work).Select(Path.GetFileName), Is.EqualTo(new[] { "inputs" }));
    }

    [Test]
    public void InputsPrideWouldNotFileAsTheirRoleAreRefusedBeforeAnythingIsWritten()
    {
        var notRaw = RawSearch();
        notRaw.RawFiles.Add(Input("notes.txt", "x"));
        Assert.That(Assert.Throws<ArgumentException>(() => PrideDepositPackage.Build(notRaw, Package))!.Message,
            Does.Contain("'notes.txt' was given as a raw file"));

        var badSdrf = RawSearch();
        File.Move(badSdrf.SdrfFile!, badSdrf.SdrfFile = Path.Combine(inputs, "design.tsv"));
        Assert.Throws<ArgumentException>(() => PrideDepositPackage.Build(badSdrf, Package));

        var twice = RawSearch();
        Directory.CreateDirectory(Path.Combine(inputs, "b"));
        File.Copy(twice.RawFiles[0], Path.Combine(inputs, "b", "small.RAW"));
        twice.RawFiles.Add(Path.Combine(inputs, "b", "small.RAW"));
        Assert.Throws<ArgumentException>(() => PrideDepositPackage.Build(twice, Package));

        var badArchive = RawSearch();
        badArchive.AnalysisArchiveName = "results.txt";
        Assert.Throws<ArgumentException>(() => PrideDepositPackage.Build(badArchive, Package));
        badArchive.AnalysisArchiveName = "results.raw.zip";
        Assert.Throws<ArgumentException>(() => PrideDepositPackage.Build(badArchive, Package), "PRIDE files that name as Raw");

        var missing = RawSearch();
        missing.PeakListFiles.Add(Path.Combine(inputs, "gone.mzML"));
        Assert.Throws<FileNotFoundException>(() => PrideDepositPackage.Build(missing, Package));

        // A folder exists, but a deposit takes files: a vendor's raw folder is told the name PRIDE files its zip by.
        foreach (string name in new[] { "run1.d", "run1.d" + Path.DirectorySeparatorChar, "waters.raw" })
        {
            var folder = RawSearch();
            folder.RawFiles.Add(Path.Combine(inputs, name));
            Directory.CreateDirectory(folder.RawFiles[^1]);
            string plain = name.TrimEnd(Path.DirectorySeparatorChar);
            Assert.That(Assert.Throws<ArgumentException>(() => PrideDepositPackage.Build(folder, Package))!.Message,
                Does.Contain($"'{plain}' is a folder").And.Contain($"zip it as '{plain}.zip'"));
        }
        var sdrfFolder = RawSearch();
        sdrfFolder.SdrfFile = Path.Combine(inputs, "folder.sdrf.tsv");
        Directory.CreateDirectory(sdrfFolder.SdrfFile);
        Assert.That(Assert.Throws<ArgumentException>(() => PrideDepositPackage.Build(sdrfFolder, Package))!.Message,
            Does.Contain("'folder.sdrf.tsv' is a folder").And.Not.Contain("zip it"));

        var noFolder = RawSearch();
        noFolder.AnalysisFolders.Add(Path.Combine(inputs, "nowhere"));
        Assert.Throws<DirectoryNotFoundException>(() => PrideDepositPackage.Build(noFolder, Package));

        Assert.That(Directory.Exists(Package), Is.False);
        Assert.That(Directory.GetDirectories(work).Select(Path.GetFileName), Is.EqualTo(new[] { "inputs" }));
    }

    // ---- the portal sheet --------------------------------------------------------------------------------------------

    [Test]
    public void ThePortalSheetGivesEachBoxFromTheInputsAndTheSdrf()
    {
        var result = PrideDepositPackage.Build(RawSearch(), Package);
        string sheet = result.PortalSheet;

        Assert.That(sheet, Does.Not.Contain("someone").And.Not.Contain(@"C:\"), "the data processing text loses its local folders");
        Assert.That(sheet, Does.Contain("Spectra files: small.RAW"));
        Assert.That(sheet, Does.Contain("choose **MetaMorpheus**"));
        Assert.That(sheet, Does.Contain("`Saccharomyces cerevisiae`"));
        Assert.That(sheet, Does.Contain("| Tissue | the SDRF does not say"));
        Assert.That(sheet, Does.Contain("`normal`"));
        Assert.That(sheet, Does.Contain("`Carbamidomethyl` (UNIMOD:4); `Oxidation` (UNIMOD:35)"));
        Assert.That(sheet, Does.Contain("`Label free` (PRIDE:0000312)"));
        Assert.That(sheet, Does.Contain("Bottom-up proteomics").And.Contain("Data-dependent acquisition"));
        Assert.That(sheet, Does.Contain("A MetaMorpheus search of a small yeast Thermo run"));
        Assert.That(sheet, Does.Contain("_(not given: write your own)_"), "no sample processing protocol was given");
        Assert.That(sheet, Does.Contain("**Warning**: The SDRF says 'not available' in 1 characteristics[organism part] cell."));

        // The SDRF is offered under Analysis and Spectral Library too: the sheet says to leave it unticked there.
        Assert.That(sheet, Does.Match(@"\| Analysis \| [^\n]*\| \*\*`experiment.sdrf.tsv`\*\* \|"));
        Assert.That(sheet, Does.Match(@"\| Spectral Library \| none \| \*\*`experiment.sdrf.tsv`\*\* \|"));
        Assert.That(sheet, Does.Match(@"\| Metadata \| `experiment.sdrf.tsv` \|  \|"));
        foreach (var file in result.Files) Assert.That(sheet, Does.Contain($"| `{file.Name}` |"));
    }

    [Test]
    public void WithoutAnSdrfTheSheetSaysItCannotChoose()
    {
        var given = RawSearch();
        given.SdrfFile = null;
        var result = PrideDepositPackage.Build(given, Package);
        Assert.That(result.PortalSheet, Does.Contain("The deposit has no SDRF"));
        Assert.That(result.PortalSheet, Does.Contain("choose **your analysis software**"));
        Assert.That(Rules(result.Check.Findings, PrideCheckSeverity.Warning), Does.Contain("files.sdrf.tsv"));
    }

    // ---- pieces ------------------------------------------------------------------------------------------------------

    [TestCase(@"Spectra files: C:\Users\someone\New folder\small.RAW", "Spectra files: small.RAW")]
    [TestCase("\tF:\\data\\a.raw and D:\\db\\b.fasta.gz", "\ta.raw and b.fasta.gz")]
    [TestCase(@"\\server\share\runs\a.raw", "a.raw")]
    [TestCase("file:///F:/ClaudeTestBuilds/x/a.raw", "file:///a.raw")]
    [TestCase("/home/someone/runs/a.raw", "a.raw")]
    [TestCase("see https://github.com/smith-chem-wisc/MetaMorpheus/blob/master/README.md", "see https://github.com/smith-chem-wisc/MetaMorpheus/blob/master/README.md")]
    [TestCase("Downloaded on: 11/16/2026 18:25:41", "Downloaded on: 11/16/2026 18:25:41")]
    [TestCase("ratio 1/2", "ratio 1/2")]
    public void LocalFoldersAreCutToTheFileName(string text, string expected)
    {
        Assert.That(LocalPaths.Strip(text), Is.EqualTo(expected));
        Assert.That(LocalPaths.Contains(text), Is.EqualTo(text != expected));
    }

    [TestCase(@"C:\Users\someone\small.RAW", "small.RAW")]
    [TestCase("/home/someone/small.raw", "small.raw")]
    [TestCase("file:///C:/data/small%20run.raw", "small run.raw")]
    [TestCase("small.raw", "small.raw")]
    [TestCase("", "")]
    public void TheFileNameOfALocation(string location, string expected)
    {
        Assert.That(LocalPaths.FileNameOf(location), Is.EqualTo(expected));
    }

    [Test]
    public void AnMgfsSpectraAreItsBlocksInOrder()
    {
        string mgf = Input("x.mgf", "BEGIN IONS\nSCANS=7\n100 1\nEND IONS\n\nbegin ions\nEND IONS\nBEGIN IONS\nEND IONS\n");
        Assert.That(MzIdentMLRepointer.ReadMgfSpectrumIds(mgf, CancellationToken.None), Is.EquivalentTo(new[] { "index=0", "index=1", "index=2" }));
    }

    [Test]
    public void AnMgfPeakListsSpectraAreCheckedByPosition()
    {
        var given = RawSearch();
        string mgf = Input("small.mgf", "BEGIN IONS\nSCANS=7\n100 1\nEND IONS\nBEGIN IONS\nSCANS=9\n100 1\nEND IONS\n");
        given.PeakListFiles.Add(mgf);
        given.MzIdentMLFiles[0] = Input("small_mgf.mzID",
            MzidText(@"C:\Users\someone\small.mgf", "MS:1001062", "Mascot MGF format", "yeast.fasta.gz", new[] { "index=0", "index=1" }));
        var result = PrideDepositPackage.Build(given, Package);
        Assert.That(result.HasErrors, Is.False, string.Join("\n", result.Findings));
        Assert.That(File.Exists(Path.Combine(Package, "small.mzML")), Is.False, "the raw file is named by no mzID");

        Directory.Delete(Package, recursive: true);
        given.MzIdentMLFiles[0] = Input("small_mgf.mzID",
            MzidText(@"C:\Users\someone\small.mgf", "MS:1001062", "Mascot MGF format", "yeast.fasta.gz", new[] { "index=0", "index=2" }));
        var off = PrideDepositPackage.Build(given, Package);
        Assert.That(off.Findings.Single(f => f.Severity == PrideCheckSeverity.Error).Message, Does.Contain("'index=2'"));
    }

    [Test]
    public void WithNothingToArchiveThereIsNoArchiveAndPrideWantsAnAnalysisFile()
    {
        var given = RawSearch();
        given.AnalysisFolders.Clear();
        given.ReadmeText = null;
        var result = PrideDepositPackage.Build(given, Package);
        Assert.That(File.Exists(Path.Combine(Package, "analysis_results.zip")), Is.False);
        Assert.That(result.Check.Findings.Where(f => f.Severity == PrideCheckSeverity.Error).Select(f => f.RuleId),
            Is.EquivalentTo(new[] { "files.analysis_files", "gen_analysis_file_count" }));
    }

    [Test]
    public void TwoAnalysisFoldersOfOneNameAreRefusedAndLeaveNothing()
    {
        var given = RawSearch();
        Input(@"elsewhere\search_out\Task2SearchTask\results.txt", "other");
        given.AnalysisFolders.Add(Path.Combine(inputs, "elsewhere", "search_out"));
        Assert.That(Assert.Throws<ArgumentException>(() => PrideDepositPackage.Build(given, Package))!.Message,
            Does.Contain("'search_out/Task2SearchTask/results.txt'"));
        Assert.That(Directory.GetDirectories(work).Select(Path.GetFileName), Is.EqualTo(new[] { "inputs" }));
    }

    [Test]
    public void ThePortalSheetOfAnIsobaricSearchWithBlanks()
    {
        var given = RawSearch();
        given.SdrfFile = Input("tmt.sdrf.tsv",
            "source name\tcharacteristics[organism]\tcharacteristics[organism part]\tcomment[label]\tcomment[data file]\n"
            + "s1\tHomo sapiens\tnot applicable\tNT=TMT126;AC=MS:1002616\tsmall.RAW\n"
            + "s2\tHomo sapiens\tnot applicable\tNT=TMT127N;AC=MS:1002617\tsmall.RAW\n"
            + "s3\tHomo sapiens\tnot applicable\tiTRAQ114\tsmall.RAW\n");
        given.Title = "Too short";
        given.Keywords.Clear();
        given.ExperimentTypes.Clear();
        given.DataProcessingProtocol = null;
        string sheet = PrideDepositPackage.Build(given, Package).PortalSheet;

        Assert.That(sheet, Does.Contain("_It is 9 characters: the portal takes 30 to 500 characters._"));
        Assert.That(sheet, Does.Contain("_(none given: add your own)_"));
        Assert.That(sheet, Does.Contain("| Tissue | **Not applicable** |"));
        Assert.That(sheet, Does.Contain("the SDRF names none: choose **No PTMs**"));
        Assert.That(sheet.Split("`TMT` (PRIDE:0000314)").Length - 1, Is.EqualTo(1), "one method for every TMT channel");
        Assert.That(sheet, Does.Contain("`iTRAQ114` (the SDRF's label; find PRIDE's method for it)"));
        Assert.That(sheet, Does.Contain("**Experiment type**: 0 entries.").And.Contain("_(none given: choose, e.g., Bottom-up proteomics)_"));
        Assert.That(sheet, Does.Contain("**Data processing protocol** (50 to 5000 characters)\n\n_(not given: write your own)_"));
    }

    [Test]
    public void AnErrorInThePackageSaysToBuildItAgain()
    {
        var given = RawSearch();
        given.MzIdentMLFiles[0] = RawMzid(nativeIds.Append("controllerType=0 controllerNumber=1 scan=99999"));
        string sheet = PrideDepositPackage.Build(given, Package).PortalSheet;
        Assert.That(sheet, Does.Contain("**Error**: 'small.mzid' cites 1 of its 4 spectra"));
        Assert.That(sheet, Does.Contain("fix it and build the package again"));
    }
}
