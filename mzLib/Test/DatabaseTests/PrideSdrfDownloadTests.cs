using NUnit.Framework;
using System;
using System.Collections.Generic;
using System.Diagnostics.CodeAnalysis;
using System.IO;
using System.Linq;
using System.Net;
using System.Net.Http;
using System.Security.Cryptography;
using System.Text;
using System.Threading;
using System.Threading.Tasks;
using MzLibUtil;
using UsefulProteomicsDatabases;

namespace Test.DatabaseTests;

/// <summary>Finding and fetching a project's SDRFs (<see cref="PrideArchiveClient.DownloadSdrfFilesAsync"/>), offline.</summary>
[TestFixture]
[ExcludeFromCodeCoverage]
public class PrideSdrfDownloadTests
{
    private const string Accession = "PXD073954";
    private const string Submitted = "HEK_RiboTag_SDRF.tsv";
    private const string Community = "PXD073954_community_annotated.sdrf.tsv";
    private const string Root = "https://ftp.pride.ebi.ac.uk/pride/data/archive/2026/02/PXD073954/";

    private string _dir;

    [SetUp]
    public void SetUp() => _dir = Path.Combine(Path.GetTempPath(), "PrideSdrfDownloadTests", Guid.NewGuid().ToString("N"));

    [TearDown]
    public void TearDown()
    {
        if (Directory.Exists(_dir))
            Directory.Delete(_dir, recursive: true);
    }

    /// <summary>A PRIDE project: its manifest, checksum list, FTP folder and files. PXD073954's names and categories are real.</summary>
    private sealed class Project : HttpMessageHandler
    {
        public (string Name, string Category)[] Manifest = { ("run1.raw", "RAW"), (Submitted, "OTHER"), (Community, "EXPERIMENTAL DESIGN") };
        public string[] Checksums = { "run1.raw", Submitted, Community };
        public string[] FtpFolder = { "run1.raw", Submitted, Community };
        public bool Exists = true;
        public Func<string, string> Content = name => "source name\t" + name;
        public string Recorded(string name) => "source name\t" + name;
        public List<string> Requests { get; } = new();
        public IEnumerable<string> Downloads => Requests.Where(u => u.StartsWith(Root) && u != Root).Select(u => u[Root.Length..]);

        protected override Task<HttpResponseMessage> SendAsync(HttpRequestMessage request, CancellationToken cancellationToken)
        {
            string uri = request.RequestUri.AbsoluteUri;
            Requests.Add(uri);
            string body;
            if (uri.Contains("/files/checksum/"))
                body = !Exists || Checksums.Length == 0 ? "" : PrideArchiveClient.ChecksumHeader + "\n" + string.Concat(Checksums.Select(Row));
            else if (uri.Contains("/files?"))
                body = "[" + string.Join(",", Manifest.Select(f =>
                    $$"""{"fileName":"{{f.Name}}","fileCategory":{"value":"{{f.Category}}"},"publicFileLocations":[{"accession":"PRIDE:0000469","value":"{{Root.Replace("https", "ftp")}}{{f.Name}}"}]}""")) + "]";
            else if (uri == Root)
                body = "<html><head><title>Index of /pride</title></head><body><table>\n" + string.Concat(FtpFolder.Select(n =>
                    $"""<tr><td><a href="{n}">{n}</a></td><td align="right">2026-02-20 04:56  </td><td align="right">8.0K</td></tr>""" + "\n")) + "</table></body></html>";
            else if (uri.StartsWith(Root))
                body = Content(uri[Root.Length..]);
            else if (Exists)
                body = $$"""{"accession":"{{Accession}}","publicationDate":"2026-02-20"}""";
            else
                return Task.FromResult(new HttpResponseMessage(HttpStatusCode.NotFound) { Content = new StringContent("") });
            return Task.FromResult(new HttpResponseMessage(HttpStatusCode.OK) { Content = new StringContent(body, Encoding.UTF8, "text/plain") });
        }

        private string Row(string name)
        {
            byte[] bytes = Encoding.UTF8.GetBytes(Recorded(name));
            return $"{name}\t{Convert.ToHexString(MD5.HashData(bytes)).ToLowerInvariant()}\t{bytes.Length}\n";
        }
    }

    private static PrideArchiveClient ClientFor(Project project) => new(new HttpClient(project)) { MaxRetries = 0 };

    // ---- which files ------------------------------------------------------------

    // names and categories seen in PRIDE on 2026-12-22
    [TestCase("HEK_RiboTag_SDRF.tsv", "OTHER", true)]
    [TestCase("sample_description.sdrf.txt", "OTHER", true)]
    [TestCase("sdrf.csv", "OTHER", true)]
    [TestCase("SDRF.xlsx", "OTHER", true)]
    [TestCase("Sample-file.sdrf", "OTHER", true)]
    [TestCase("PXD000001_community_annotated.sdrf.tsv", "EXPERIMENTAL DESIGN", true)]
    [TestCase("design.docx", "Experimental Design", true)]
    [TestCase("sdrf_openms_design_msstats_in.csv.gz", "OTHER", false)]
    [TestCase("sdrf_openms_design_openms.mzTab", "OTHER", false)]
    [TestCase("SDRF_generation.zip", "OTHER", false)]
    [TestCase("run1.raw", "RAW", false)]
    [TestCase("proteins.tsv", "SEARCH", false)]
    [TestCase(null, null, false)]
    public void IsSdrf_ByCategoryOrName(string name, string category, bool expected)
    {
        var file = new PrideArchiveFile { FileName = name, FileCategory = category == null ? null : new CvParam("PRIDE", "", "", category) };

        Assert.That(file.IsSdrf(), Is.EqualTo(expected));
        Assert.That(new[] { null, file }.WhereSdrf().Count(), Is.EqualTo(expected ? 1 : 0));
    }

    [TestCase("PXD000001_community_annotated.sdrf.tsv", true)]
    [TestCase("sdrf.tsv", false)]
    [TestCase("PXD082224.sdrf.tsv", false)]
    [TestCase(null, false)]
    public void IsCommunityAnnotatedSdrf_ByName(string name, bool expected) =>
        Assert.That(new PrideArchiveFile { FileName = name }.IsCommunityAnnotatedSdrf(), Is.EqualTo(expected));

    [Test]
    public void Extensions_Null_Throw()
    {
        Assert.Throws<ArgumentNullException>(() => ((PrideArchiveFile)null).IsSdrf());
        Assert.Throws<ArgumentNullException>(() => ((PrideArchiveFile)null).IsCommunityAnnotatedSdrf());
        Assert.Throws<ArgumentNullException>(() => ((IEnumerable<PrideArchiveFile>)null).WhereSdrf());
    }

    // ---- fetching -----------------------------------------------------------------

    [Test]
    public async Task Download_SubmittersAndPrides_BothFetchedVerifiedAndToldApart()
    {
        var project = new Project();
        using var client = ClientFor(project);

        IReadOnlyList<PrideSdrfDownload> sdrfs = await client.DownloadSdrfFilesAsync(Accession, _dir);

        Assert.That(sdrfs.Select(s => (s.File.FileName, s.IsCommunityAnnotated, s.IsMd5Verified)),
            Is.EqualTo(new[] { (Submitted, false, true), (Community, true, true) }));
        Assert.That(sdrfs.Select(s => File.ReadAllText(s.Path)), Is.EqualTo(new[] { project.Recorded(Submitted), project.Recorded(Community) }));
        Assert.That(project.Downloads, Is.EqualTo(new[] { Submitted, Community }));
        Assert.That(project.Requests, Does.Not.Contain(Root), "the FTP folder is read only for an SDRF the manifest omits");
    }

    [Test]
    public async Task Download_NoSdrf_IsEmptyAndWritesNothing()
    {
        var project = new Project { Manifest = new[] { ("run1.raw", "RAW") }, Checksums = new[] { "run1.raw" } };
        using var client = ClientFor(project);

        Assert.That(await client.DownloadSdrfFilesAsync(Accession, _dir), Is.Empty);
        Assert.That(Directory.Exists(_dir), Is.False);
    }

    [Test]
    public void Download_UnknownAccession_ThrowsRatherThanFindingNone()
    {
        var project = new Project { Exists = false, Manifest = Array.Empty<(string, string)>() };
        using var client = ClientFor(project);

        Assert.ThrowsAsync<MzLibException>(() => client.DownloadSdrfFilesAsync(Accession, _dir));
    }

    [Test]
    public async Task Download_NoChecksumRow_IsFetchedAndSaidToBeUnverified()
    {
        var project = new Project { Checksums = new[] { "run1.raw", Submitted } };
        using var client = ClientFor(project);

        IReadOnlyList<PrideSdrfDownload> sdrfs = await client.DownloadSdrfFilesAsync(Accession, _dir);

        Assert.That(sdrfs.Select(s => s.IsMd5Verified), Is.EqualTo(new[] { true, false }));
        Assert.That(File.Exists(sdrfs[1].Path));
    }

    [Test]
    public void Download_WrongMd5AtTheRightSize_ThrowsNamingTheFileAndKeepsNothing()
    {
        var project = new Project();
        project.Content = name => project.Recorded(name).Replace("source", "SOURCE");
        using var client = ClientFor(project);

        var e = Assert.ThrowsAsync<MzLibException>(() => client.DownloadSdrfFilesAsync(Accession, _dir));

        Assert.That(e.Message, Does.Contain(Submitted));
        Assert.That(File.Exists(Path.Combine(_dir, Submitted)), Is.False);
    }

    [Test]
    public async Task Download_WithoutOverwrite_RefetchesOnlyTheRewrittenFile()
    {
        var project = new Project();
        using var client = ClientFor(project);
        Directory.CreateDirectory(_dir);
        File.WriteAllText(Path.Combine(_dir, Submitted), project.Recorded(Submitted));
        File.WriteAllText(Path.Combine(_dir, Community), project.Recorded(Community).Replace("source", "SOURCE")); // same size

        IReadOnlyList<PrideSdrfDownload> sdrfs = await client.DownloadSdrfFilesAsync(Accession, _dir, overwrite: false);

        Assert.That(project.Downloads, Is.EqualTo(new[] { Community }));
        Assert.That(File.ReadAllText(sdrfs[1].Path), Is.EqualTo(project.Recorded(Community)));
        Assert.That(sdrfs.Select(s => s.IsMd5Verified), Is.All.True);
    }

    [Test]
    public async Task Download_SdrfTheManifestOmits_IsFetchedFromTheFtpFolder()
    {
        var project = new Project { Manifest = new[] { ("run1.raw", "RAW"), (Community, "EXPERIMENTAL DESIGN") } };
        using var client = ClientFor(project);

        IReadOnlyList<PrideSdrfDownload> sdrfs = await client.DownloadSdrfFilesAsync(Accession, _dir);

        Assert.That(sdrfs.Select(s => (s.File.FileName, s.IsMd5Verified)), Is.EqualTo(new[] { (Community, true), (Submitted, true) }));
        Assert.That(File.ReadAllText(sdrfs[1].Path), Is.EqualTo(project.Recorded(Submitted)));
        Assert.That(sdrfs[1].File.FileSizeBytes, Is.EqualTo(project.Recorded(Submitted).Length));
    }

    [Test]
    public async Task Download_ChecksumRowForAFileThatIsNowhere_IsPassedOver()
    {
        var project = new Project { Manifest = new[] { (Community, "EXPERIMENTAL DESIGN") }, FtpFolder = new[] { Community } };
        using var client = ClientFor(project);

        IReadOnlyList<PrideSdrfDownload> sdrfs = await client.DownloadSdrfFilesAsync(Accession, _dir);

        Assert.That(sdrfs.Select(s => s.File.FileName), Is.EqualTo(new[] { Community }));
    }

    [TestCase(" ", "x")]
    [TestCase(null, "x")]
    [TestCase(Accession, " ")]
    [TestCase(Accession, null)]
    public void Download_BlankArgument_ThrowsWithoutARequest(string accession, string directory)
    {
        var project = new Project();
        using var client = ClientFor(project);

        Assert.ThrowsAsync<ArgumentException>(() => client.DownloadSdrfFilesAsync(accession, directory));
        Assert.That(project.Requests, Is.Empty);
    }

    [Test]
    public void Download_Cancelled_Throws()
    {
        using var client = ClientFor(new Project());

        Assert.ThrowsAsync<OperationCanceledException>(() => client.DownloadSdrfFilesAsync(Accession, _dir, cancellationToken: new CancellationToken(true)));
    }
}

/// <summary>
/// Live canary: PXD073954 has a submitter's SDRF that PRIDE files as OTHER, and PRIDE's own (27 KB together on 2026-12-22).
/// It goes red if PRIDE renames its annotations or stops recording MD5s. A PRIDE outage skips it.
/// </summary>
[TestFixture]
[Category("ExternalService")]
[Category("Pride")]
[ExcludeFromCodeCoverage]
public class PrideSdrfDownloadLiveTests
{
    [Test]
    public Task Download_Live_GetsBothSdrfsVerified() =>
        ExternalServiceTestHelper.RunAsync("PRIDE", async () =>
        {
            string dir = Path.Combine(Path.GetTempPath(), "PrideSdrfDownloadLiveTests", Guid.NewGuid().ToString("N"));
            try
            {
                using var client = new PrideArchiveClient { MaxRetries = 0 };

                IReadOnlyList<PrideSdrfDownload> sdrfs = await client.DownloadSdrfFilesAsync("PXD073954", dir);

                Assert.That(sdrfs.Select(s => (s.File.FileName, s.IsCommunityAnnotated)), Is.EquivalentTo(new[]
                {
                    ("HEK_RiboTag_SDRF.tsv", false), ("PXD073954_community_annotated.sdrf.tsv", true)
                }));
                Assert.That(sdrfs, Has.All.Matches<PrideSdrfDownload>(s => s.IsMd5Verified && File.ReadAllText(s.Path).StartsWith("source name")));
            }
            finally
            {
                if (Directory.Exists(dir))
                    Directory.Delete(dir, recursive: true);
            }
        });
}
