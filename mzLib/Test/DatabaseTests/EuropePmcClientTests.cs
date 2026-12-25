using System;
using System.Collections.Generic;
using System.Diagnostics.CodeAnalysis;
using System.IO;
using System.IO.Compression;
using System.Linq;
using System.Net;
using System.Net.Http;
using System.Text;
using System.Threading;
using System.Threading.Tasks;
using MzLibUtil;
using NUnit.Framework;
using UsefulProteomicsDatabases;

namespace Test.DatabaseTests
{
    /// <summary>
    /// The Europe PMC client, offline against captured payloads (the PRIDE client's test convention), plus one live
    /// canary that skips on an outage.
    /// </summary>
    [TestFixture]
    [ExcludeFromCodeCoverage]
    public class EuropePmcClientTests
    {
        private sealed class StubHandler : HttpMessageHandler
        {
            private readonly Func<HttpRequestMessage, HttpResponseMessage> _responder;
            public List<string> RequestedUris { get; } = new();

            public StubHandler(Func<HttpRequestMessage, HttpResponseMessage> responder) => _responder = responder;

            protected override Task<HttpResponseMessage> SendAsync(HttpRequestMessage request, CancellationToken cancellationToken)
            {
                lock (RequestedUris)
                    RequestedUris.Add(request.RequestUri!.ToString());
                return Task.FromResult(_responder(request));
            }
        }

        private static HttpResponseMessage Text(string body, HttpStatusCode status = HttpStatusCode.OK, string type = "application/json") =>
            new(status) { Content = new StringContent(body, Encoding.UTF8, type) };

        private static HttpResponseMessage Bytes(byte[] body) =>
            new(HttpStatusCode.OK) { Content = new ByteArrayContent(body) };

        // Captured live on 2026-09-26 from search?query=EXT_ID:31836719 AND SRC:MED&resultType=lite, trimmed.
        private const string Hit = """
            {"version":"6.9","hitCount":1,"resultList":{"result":[{"id":"31836719","source":"MED","pmid":"31836719","pmcid":"PMC6910996",
            "fullTextIdList":{"fullTextId":["PMC6910996"]},"doi":"10.1038/s41597-019-0317-x",
            "title":"Engaging a community to enable disease-centric data sharing with the NF Data Portal.",
            "journalTitle":"Sci Data","pubYear":"2019","isOpenAccess":"Y","inEPMC":"Y","inPMC":"Y","hasSuppl":"N"}]}}
            """;

        // Captured live on 2026-09-26: a search with no match.
        private const string NoHit = """{"version":"6.9","hitCount":0,"resultList":{"result":[]}}""";

        // Captured live on 2026-09-26 from PMC3650345/supplementaryFiles: Europe PMC's "none" is a 200 with this body.
        private const string NoSupplement = """<?xml version="1.0" encoding="UTF-8" standalone="yes"?><ns4:errorBean xmlns:ns4="http://webservice.cdb.ebi.ac.uk/"><errCode>0</errCode><errMsg>Article with id PMC3650345 is not open access one</errMsg></ns4:errorBean>""";

        private static string TempDir()
        {
            string d = Path.Combine(TestContext.CurrentContext.WorkDirectory, "EuropePmc_" + Guid.NewGuid().ToString("N"));
            Directory.CreateDirectory(d);
            return d;
        }

        private static byte[] Zip()
        {
            using var ms = new MemoryStream();
            using (var zip = new ZipArchive(ms, ZipArchiveMode.Create, leaveOpen: true))
                using (var w = new StreamWriter(zip.CreateEntry("mmc1.csv").Open())) w.Write("Sample,Sex\nA,female\n");
            return ms.ToArray();
        }

        [Test]
        public async Task APubMedIdFindsTheArticleAndWhetherItsTextIsOpen()
        {
            var handler = new StubHandler(_ => Text(Hit));
            using var client = new EuropePmcClient(new HttpClient(handler));

            var (found, article) = await client.TryFindArticleAsync(pubMedId: 31836719, doi: "");

            Assert.That(found, Is.True);
            Assert.That((article.PubMedId, article.PmcId, article.Doi), Is.EqualTo(("31836719", "PMC6910996", "10.1038/s41597-019-0317-x")));
            Assert.That(article.IsOpenAccess, Is.True);
            Assert.That(article.HasFullText, Is.True);
            Assert.That(handler.RequestedUris.Single(), Does.Contain("EXT_ID%3A31836719"));
        }

        [Test]
        public async Task ADoiIsTriedWhenThereIsNoPubMedIdAndNoMatchIsAValue()
        {
            var handler = new StubHandler(_ => Text(NoHit));
            using var client = new EuropePmcClient(new HttpClient(handler));

            var (found, article) = await client.TryFindArticleAsync(pubMedId: 0, doi: "10.1097/HC9.0000000000000795");

            Assert.That(found, Is.False);
            Assert.That(article, Is.Null);
            Assert.That(Uri.UnescapeDataString(handler.RequestedUris.Single()), Does.Contain("DOI:\"10.1097/HC9.0000000000000795\""), "no PubMed id, so the DOI is searched");
        }

        [Test]
        public void NothingToSearchForIsAnArgumentErrorBeforeAnyRequest()
        {
            var handler = new StubHandler(_ => Text(Hit));
            using var client = new EuropePmcClient(new HttpClient(handler));

            Assert.ThrowsAsync<ArgumentException>(() => client.TryFindArticleAsync(0, " "));
            Assert.That(handler.RequestedUris, Is.Empty);
        }

        [TestCase(HttpStatusCode.ServiceUnavailable, typeof(HttpRequestException))]
        [TestCase(HttpStatusCode.TooManyRequests, typeof(HttpRequestException))]
        [TestCase(HttpStatusCode.Forbidden, typeof(MzLibException))]
        public void AnOutageIsATransportFailureAndAnyOtherRefusalIsNot(HttpStatusCode status, Type expected)
        {
            using var client = new EuropePmcClient(new HttpClient(new StubHandler(_ => Text("{}", status)))) { MaxRetries = 0 };

            var e = Assert.CatchAsync(() => client.TryFindArticleAsync(31836719, ""));
            Assert.That(e, Is.TypeOf(expected));
            Assert.That(e!.Message, Does.Not.Contain("http"), "no URL in the message (mzLib #1350)");
        }

        [Test]
        public async Task TheFullTextIsSavedAndReusedAndNotRequestedWhenClosed()
        {
            string dir = TempDir();
            var handler = new StubHandler(_ => Text("<?xml version=\"1.0\"?><article><body><sec><title>Methods</title></sec></body></article>", type: "application/xml"));
            using var client = new EuropePmcClient(new HttpClient(handler));
            var article = new EuropePmcArticle { PubMedId = "31836719", PmcId = "PMC6910996", IsOpenAccess = true, HasFullText = true };

            var (found, path) = await client.TryDownloadFullTextXmlAsync(article, dir);
            var (again, samePath) = await client.TryDownloadFullTextXmlAsync(article, dir);

            Assert.That((found, again), Is.EqualTo((true, true)));
            Assert.That(Path.GetFileName(path), Is.EqualTo("PMC6910996.xml"));
            Assert.That(samePath, Is.EqualTo(path));
            Assert.That(handler.RequestedUris, Has.Count.EqualTo(1), "the second call reuses the file on disk");

            // Europe PMC answers a closed article's full text with HTTP 500, which would read as an outage: never ask.
            var closed = new EuropePmcArticle { PubMedId = "1", PmcId = "", HasFullText = false };
            Assert.That((await client.TryDownloadFullTextXmlAsync(closed, dir)).Found, Is.False);
            Assert.That(handler.RequestedUris, Has.Count.EqualTo(1));
        }

        [Test]
        public async Task SupplementsAreSavedOnlyWhenTheyAreAZip()
        {
            string dir = TempDir();
            var article = new EuropePmcArticle { PmcId = "PMC3650345", HasFullText = true };

            using (var none = new EuropePmcClient(new HttpClient(new StubHandler(_ => Text(NoSupplement, type: "application/xml")))))
            {
                var (found, _) = await none.TryDownloadSupplementaryFilesAsync(article, dir);
                Assert.That(found, Is.False);
                Assert.That(Directory.GetFiles(dir), Is.Empty, "an error page is never cached");
            }

            using var some = new EuropePmcClient(new HttpClient(new StubHandler(_ => Bytes(Zip()))));
            var (ok, path) = await some.TryDownloadSupplementaryFilesAsync(article, dir);
            Assert.That(ok, Is.True);
            Assert.That(Path.GetFileName(path), Is.EqualTo("PMC3650345_supplementary.zip"));
            using var zip = ZipFile.OpenRead(path);
            Assert.That(zip.Entries.Single().Name, Is.EqualTo("mmc1.csv"));
        }

        [Test]
        public async Task APrideReferenceIsResolvedThroughItsPubMedIdOrDoi()
        {
            var handler = new StubHandler(_ => Text(Hit));
            using var client = new EuropePmcClient(new HttpClient(handler));
            var reference = new PrideReference { PubmedId = 31836719, Doi = "10.1038/s41597-019-0317-x" };

            var (found, article) = await client.TryFindArticleAsync(reference);

            Assert.That(found, Is.True);
            Assert.That(article.PmcId, Is.EqualTo("PMC6910996"));
        }

        /// <summary>Delivers a few bytes and then goes silent, honouring only cancellation (PrideArchiveDownloadTests' StallingStream).</summary>
        private sealed class StallingStream : Stream
        {
            private int _bytesBeforeStall;
            public StallingStream(int bytesBeforeStall) => _bytesBeforeStall = bytesBeforeStall;

            public override async ValueTask<int> ReadAsync(Memory<byte> buffer, CancellationToken cancellationToken = default)
            {
                if (_bytesBeforeStall > 0)
                {
                    int n = Math.Min(buffer.Length, _bytesBeforeStall);
                    buffer.Span.Slice(0, n).Fill((byte)'<');
                    _bytesBeforeStall -= n;
                    return n;
                }
                await Task.Delay(Timeout.Infinite, cancellationToken).ConfigureAwait(false);
                return 0;
            }

            public override int Read(byte[] buffer, int offset, int count) => ReadAsync(buffer.AsMemory(offset, count)).AsTask().GetAwaiter().GetResult();
            public override bool CanRead => true;
            public override bool CanSeek => false;
            public override bool CanWrite => false;
            public override long Length => throw new NotSupportedException();
            public override long Position { get => throw new NotSupportedException(); set => throw new NotSupportedException(); }
            public override void Flush() { }
            public override long Seek(long offset, SeekOrigin origin) => throw new NotSupportedException();
            public override void SetLength(long value) => throw new NotSupportedException();
            public override void Write(byte[] buffer, int offset, int count) => throw new NotSupportedException();
        }

        private static readonly EuropePmcArticle Open = new() { PmcId = "PMC6910996", HasFullText = true };

        [TestCase("<html>Service temporarily down</html>")]
        [TestCase("""{"version":"6.9","hitCount":0}""")]
        public void ASearchAnswerThatIsNotAResultListIsAContractFailure(string body)
        {
            using var client = new EuropePmcClient(new HttpClient(new StubHandler(_ => Text(body))));

            Assert.ThrowsAsync<MzLibException>(() => client.TryFindArticleAsync(31836719, ""));
        }

        [Test]
        public async Task AnArticleIsHeldInFullTextOnlyWhenEuropePmcSaysSo()
        {
            // Not in Europe PMC, with a PMCID Europe PMC does not list: no full text, so nothing is ever requested.
            const string notHeld = """{"resultList":{"result":[{"pmid":"1","pmcid":"PMC1","inEPMC":"N","fullTextIdList":{"fullTextId":["PMC9"]}}]}}""";
            // Open access and listed without the inEPMC flag: held.
            const string listed = """{"resultList":{"result":[{"pmid":"2","pmcid":"PMC2","isOpenAccess":"Y","inEPMC":"N","fullTextIdList":{"fullTextId":["PMC2"]}}]}}""";
            // Held in Europe PMC but not open access: its full text is a 500, so it is not held for this client.
            const string closed = """{"resultList":{"result":[{"pmid":"3","pmcid":"PMC3","isOpenAccess":"N","inEPMC":"Y","fullTextIdList":{"fullTextId":["PMC3"]}}]}}""";
            // No identifiers at all: every string is empty, never null.
            const string bare = """{"resultList":{"result":[{"source":"MED"}]}}""";

            async Task<EuropePmcArticle> Find(string body)
            {
                using var client = new EuropePmcClient(new HttpClient(new StubHandler(_ => Text(body))));
                return (await client.TryFindArticleAsync(1, "")).Article;
            }

            Assert.That((await Find(notHeld)).HasFullText, Is.False);
            Assert.That((await Find(listed)).HasFullText, Is.True);
            Assert.That((await Find(closed)).HasFullText, Is.False);
            var b = await Find(bare);
            Assert.That((b.PubMedId, b.PmcId, b.Doi, b.Title, b.HasFullText, b.IsOpenAccess), Is.EqualTo(("", "", "", "", false, false)));
        }

        // Captured live on 2026-09-28 from search?query=EXT_ID:23408684 AND SRC:MED&resultType=lite, trimmed: a closed
        // article Europe PMC still marks inEPMC and lists -- its fullTextXML answers HTTP 500.
        private const string ClosedHit = """
            {"version":"6.9","hitCount":1,"resultList":{"result":[{"id":"23408684","source":"MED","pmid":"23408684","pmcid":"PMC3650345",
            "fullTextIdList":{"fullTextId":["PMC3650345"]},"doi":"10.1074/mcp.m112.023986","journalTitle":"Mol Cell Proteomics",
            "isOpenAccess":"N","inEPMC":"Y","inPMC":"Y"}]}}
            """;

        [Test]
        public async Task AClosedArticleThatEuropePmcListsHasNoFullTextAndIsNeverAsked()
        {
            string dir = TempDir();
            var handler = new StubHandler(r => r.RequestUri!.AbsolutePath.EndsWith("/search")
                ? Text(ClosedHit)
                : Text("", HttpStatusCode.InternalServerError));
            using var client = new EuropePmcClient(new HttpClient(handler));

            var (found, article) = await client.TryFindArticleAsync(23408684, "");
            Assert.That(found, Is.True);
            Assert.That((article.PmcId, article.IsOpenAccess, article.HasFullText), Is.EqualTo(("PMC3650345", false, false)));

            Assert.That((await client.TryDownloadFullTextXmlAsync(article, dir)).Found, Is.False);
            Assert.That((await client.TryDownloadSupplementaryFilesAsync(article, dir)).Found, Is.False);
            Assert.That(handler.RequestedUris, Has.Count.EqualTo(1), "only the search: a closed article's full text is a 500");
        }

        /// <summary>Waits for the request's own token, as a server that never answers does.</summary>
        private sealed class HangingHandler : HttpMessageHandler
        {
            protected override async Task<HttpResponseMessage> SendAsync(HttpRequestMessage request, CancellationToken cancellationToken)
            {
                await Task.Delay(Timeout.Infinite, cancellationToken).ConfigureAwait(false);
                return null!;
            }
        }

        [Test]
        public void AServerTimeoutIsAnOutageAndACallerCancellationIsNot()
        {
            using var client = new EuropePmcClient(new HttpClient(new HangingHandler()) { Timeout = TimeSpan.FromMilliseconds(200) }) { MaxRetries = 0 };

            var search = Assert.ThrowsAsync<HttpRequestException>(() => client.TryFindArticleAsync(31836719, ""));
            Assert.That(search!.Message, Does.Contain("search").And.Not.Contain("http"));
            var download = Assert.ThrowsAsync<HttpRequestException>(() => client.TryDownloadFullTextXmlAsync(Open, TempDir()));
            Assert.That(download!.Message, Does.Contain("full text").And.Not.Contain("http"));

            using var patient = new EuropePmcClient(new HttpClient(new HangingHandler()) { Timeout = TimeSpan.FromSeconds(30) });
            using var cts = new CancellationTokenSource(TimeSpan.FromMilliseconds(200));
            var e = Assert.CatchAsync(() => patient.TryFindArticleAsync(31836719, "", cts.Token));
            Assert.That(e, Is.InstanceOf<OperationCanceledException>());
        }

        [Test]
        public void AnInjectedClientCancellingPendingRequestsStaysACancellation()
        {
            // The caller cancels through its own HttpClient and leaves the token untouched; only HttpClient.Timeout
            // is an outage (pride 016, as #1350's PrideArchiveClient).
            using var http = new HttpClient(new HangingHandler()) { Timeout = TimeSpan.FromSeconds(30) };
            using var client = new EuropePmcClient(http);

            var search = client.TryFindArticleAsync(31836719, "");
            var download = client.TryDownloadFullTextXmlAsync(Open, TempDir());
            Thread.Sleep(200);
            http.CancelPendingRequests();

            Assert.That(Assert.CatchAsync(() => search), Is.InstanceOf<OperationCanceledException>());
            Assert.That(Assert.CatchAsync(() => download), Is.InstanceOf<OperationCanceledException>());
        }

        /// <summary>Delivers a few bytes and then drops the connection.</summary>
        private sealed class DroppingStream : Stream
        {
            private bool _sent;
            public override ValueTask<int> ReadAsync(Memory<byte> buffer, CancellationToken cancellationToken = default)
            {
                if (_sent) throw new HttpIOException(HttpRequestError.ResponseEnded);
                _sent = true;
                buffer.Span[0] = (byte)'<';
                return ValueTask.FromResult(1);
            }

            public override int Read(byte[] buffer, int offset, int count) => ReadAsync(buffer.AsMemory(offset, count)).AsTask().GetAwaiter().GetResult();
            public override bool CanRead => true;
            public override bool CanSeek => false;
            public override bool CanWrite => false;
            public override long Length => throw new NotSupportedException();
            public override long Position { get => throw new NotSupportedException(); set => throw new NotSupportedException(); }
            public override void Flush() { }
            public override long Seek(long offset, SeekOrigin origin) => throw new NotSupportedException();
            public override void SetLength(long value) => throw new NotSupportedException();
            public override void Write(byte[] buffer, int offset, int count) => throw new NotSupportedException();
        }

        [Test]
        public void AConnectionDroppedMidBodyIsAnOutageAndLeavesNoFile()
        {
            string dir = TempDir();
            var handler = new StubHandler(_ => new HttpResponseMessage(HttpStatusCode.OK) { Content = new StreamContent(new DroppingStream()) });
            using var client = new EuropePmcClient(new HttpClient(handler)) { MaxRetries = 0 };

            var e = Assert.ThrowsAsync<HttpRequestException>(() => client.TryDownloadFullTextXmlAsync(Open, dir));

            Assert.That(e!.InnerException, Is.InstanceOf<IOException>());
            Assert.That(e.Message, Does.Contain("full text").And.Not.Contain("http"));
            Assert.That(Directory.GetFiles(dir), Is.Empty);
        }

        [Test]
        public async Task AFullTextThatIsMissingIsAValueAndOneThatIsNotXmlIsAFailure()
        {
            string dir = TempDir();

            using (var missing = new EuropePmcClient(new HttpClient(new StubHandler(_ => Text("", HttpStatusCode.NotFound)))))
                Assert.That((await missing.TryDownloadFullTextXmlAsync(Open, dir)).Found, Is.False);

            foreach (var notXml in new[] { "{\"error\":true}", "   " })
            {
                using var client = new EuropePmcClient(new HttpClient(new StubHandler(_ => Text(notXml))));
                Assert.ThrowsAsync<MzLibException>(() => client.TryDownloadFullTextXmlAsync(Open, dir), notXml);
            }
            Assert.That(Directory.GetFiles(dir), Is.Empty, "nothing that failed is written");
        }

        [Test]
        public async Task AFullTextWithAByteOrderMarkIsXmlAndOverwriteFetchesItAgain()
        {
            string dir = TempDir();
            byte[] withBom = new byte[] { 0xEF, 0xBB, 0xBF }.Concat(Encoding.UTF8.GetBytes("\n <article/>")).ToArray();
            var handler = new StubHandler(_ => Bytes(withBom));
            using var client = new EuropePmcClient(new HttpClient(handler));

            var (found, path) = await client.TryDownloadFullTextXmlAsync(Open, dir);
            await client.TryDownloadFullTextXmlAsync(Open, dir, overwrite: true);

            Assert.That(found, Is.True);
            Assert.That(File.ReadAllBytes(path), Is.EqualTo(withBom));
            Assert.That(handler.RequestedUris, Has.Count.EqualTo(2), "overwrite ignores the file on disk");
        }

        [TestCase(new byte[0])]
        [TestCase(new byte[] { (byte)'P', (byte)'K', 3 })]
        [TestCase(new byte[] { (byte)'P', (byte)'X', 3, 4 })]
        [TestCase(new byte[] { (byte)'<', (byte)'K', 3, 4 })]
        public void AnAnswerThatIsNeitherAZipNorAMessageIsAFailureAndNotNoSupplements(byte[] body)
        {
            string dir = TempDir();
            using var client = new EuropePmcClient(new HttpClient(new StubHandler(_ => Bytes(body))));

            var e = Assert.ThrowsAsync<MzLibException>(() => client.TryDownloadSupplementaryFilesAsync(Open, dir));

            Assert.That(e!.Message, Does.Contain("PMC6910996 supplementary files").And.Contain("something else"));
            Assert.That(Directory.GetFiles(dir), Is.Empty);
        }

        private const string Beans = " xmlns:slx=\"http://www.scholix.org\" xmlns:ns4=\"http://webservice.cdb.ebi.ac.uk/\"";

        // Captured live on 2026-12-22, one of each kind, every one a 200: what a paper with no supplements gets (11 of 11), an
        // unknown PMCID, and an article that is not open.
        private const string EmptyBean = "<?xml version=\"1.0\" encoding=\"UTF-8\" standalone=\"yes\"?><ns4:fullTextXMLBean" + Beans + "/>";
        private const string SilentError = "<?xml version=\"1.0\" encoding=\"UTF-8\" standalone=\"yes\"?><ns4:errorBean" + Beans + "><errCode>0</errCode></ns4:errorBean>";

        private static string ErrorSaying(string message) =>
            "<?xml version=\"1.0\" encoding=\"UTF-8\" standalone=\"yes\"?><ns4:errorBean" + Beans + "><errCode>0</errCode><errMsg>" + message + "</errMsg></ns4:errorBean>";

        private static IEnumerable<string> ThereIsNone() => new[] { EmptyBean, SilentError, ErrorSaying("Article with id PMC6910996 is not open access one") };

        [TestCaseSource(nameof(ThereIsNone))]
        public async Task AMessageThatThereIsNoneIsAValueForEitherDownload(string message)
        {
            string dir = TempDir();
            var handler = new StubHandler(_ => Text(message, type: "application/xml"));
            using var client = new EuropePmcClient(new HttpClient(handler));

            Assert.That((await client.TryDownloadSupplementaryFilesAsync(Open, dir)), Is.EqualTo((false, (string)null!)));
            Assert.That((await client.TryDownloadFullTextXmlAsync(Open, dir)), Is.EqualTo((false, (string)null!)), "a message is never saved as an article");
            Assert.That(Directory.GetFiles(dir), Is.Empty);
            Assert.That(handler.RequestedUris, Has.Count.EqualTo(2), "an answer is not retried");
        }

        [Test]
        public async Task AFailureReportedInsideA200IsRetriedAndNotTakenForNoSupplements()
        {
            // Captured live on 2026-12-22 for a paper that has supplements.
            string dir = TempDir();
            int n = 0;
            var handler = new StubHandler(_ => ++n == 1 ? Text(ErrorSaying("Failed: HTTP error code: 429"), type: "application/xml") : Bytes(Zip()));
            using var client = new EuropePmcClient(new HttpClient(handler)) { RetryDelay = (_, _) => Task.CompletedTask };

            var (found, path) = await client.TryDownloadSupplementaryFilesAsync(Open, dir);

            Assert.That(found, Is.True);
            Assert.That(File.ReadAllBytes(path)[0], Is.EqualTo((byte)'P'));
            Assert.That(Directory.GetFiles(dir), Is.EqualTo(new[] { path }));
        }

        [TestCase("Failed: HTTP error code: 429", HttpStatusCode.TooManyRequests)]
        [TestCase("Failed: HTTP error code: 503", HttpStatusCode.ServiceUnavailable)]
        public void AFailureReportedInsideA200ThatPersistsIsAnOutage(string message, HttpStatusCode status)
        {
            var handler = new StubHandler(_ => Text(ErrorSaying(message), type: "application/xml"));
            using var client = new EuropePmcClient(new HttpClient(handler)) { MaxRetries = 2, RetryDelay = (_, _) => Task.CompletedTask };

            var e = Assert.ThrowsAsync<HttpRequestException>(() => client.TryDownloadSupplementaryFilesAsync(Open, TempDir()));

            Assert.That(e!.StatusCode, Is.EqualTo(status));
            Assert.That(ServiceFailure.IsTransient(e), Is.True);
            Assert.That(e.Message, Does.Contain(message));
            Assert.That(handler.RequestedUris, Has.Count.EqualTo(3));
        }

        [TestCase("Failed: HTTP error code: 403")]
        [TestCase("Something new")]
        public void AnyOtherMessageIsAFailureThatNamesIt(string message)
        {
            var handler = new StubHandler(_ => Text(ErrorSaying(message), type: "application/xml"));
            using var client = new EuropePmcClient(new HttpClient(handler));

            var e = Assert.ThrowsAsync<MzLibException>(() => client.TryDownloadSupplementaryFilesAsync(Open, TempDir()));

            Assert.That(e!.Message, Does.Contain(message));
            Assert.That(handler.RequestedUris, Has.Count.EqualTo(1));
        }

        [Test]
        public void ABeanWithContentNotSeenBeforeIsAFailure()
        {
            string body = EmptyBean.Replace("/>", "><new>1</new></ns4:fullTextXMLBean>");
            using var client = new EuropePmcClient(new HttpClient(new StubHandler(_ => Text(body, type: "application/xml"))));

            Assert.ThrowsAsync<MzLibException>(() => client.TryDownloadSupplementaryFilesAsync(Open, TempDir()));
        }

        [Test]
        public async Task ALongArticleAndAnArticleWithADoctypeAreSavedAsTheyCame()
        {
            string dir = TempDir();
            foreach (string body in new[]
            {
                "<!DOCTYPE article PUBLIC \"-//NLM//DTD JATS\" \"JATS-archivearticle1.dtd\"><article><body/></article>",
                "<article>" + new string('x', 20_000) + "</article>"
            })
            {
                using var client = new EuropePmcClient(new HttpClient(new StubHandler(_ => Text(body, type: "application/xml"))));
                var (found, path) = await client.TryDownloadFullTextXmlAsync(Open, dir, overwrite: true);
                Assert.That(found, Is.True);
                Assert.That(File.ReadAllText(path), Is.EqualTo(body));
            }
        }

        [Test]
        public async Task AMissingSupplementIsAValue()
        {
            using var client = new EuropePmcClient(new HttpClient(new StubHandler(_ => Text("", HttpStatusCode.NotFound))));

            Assert.That((await client.TryDownloadSupplementaryFilesAsync(Open, TempDir())).Found, Is.False);
        }

        [Test]
        public async Task APassingOutageIsRetriedForTheSearchAndForADownload()
        {
            int n = 0;
            var handler = new StubHandler(_ => ++n % 2 == 1 ? Text("", HttpStatusCode.InternalServerError) : Text(n == 2 ? Hit : "<article/>"));
            var waits = new List<TimeSpan>();
            using var client = new EuropePmcClient(new HttpClient(handler)) { RetryDelay = (wait, _) => { waits.Add(wait); return Task.CompletedTask; } };

            var (found, article) = await client.TryFindArticleAsync(31836719, "");
            Assert.That((await client.TryDownloadFullTextXmlAsync(article, TempDir())).Found, Is.True);

            Assert.That(client.MaxRetries, Is.EqualTo(3));
            Assert.That(waits, Is.EqualTo(new[] { TimeSpan.FromSeconds(5), TimeSpan.FromSeconds(5) }));
        }

        [Test]
        public void ARefusedDownloadIsNotAnOutageAndIsNotRetried()
        {
            var handler = new StubHandler(_ => Text("", HttpStatusCode.Forbidden));
            using var client = new EuropePmcClient(new HttpClient(handler));

            var e = Assert.ThrowsAsync<MzLibException>(() => client.TryDownloadFullTextXmlAsync(Open, TempDir()));

            Assert.That(e!.Message, Does.Contain("failed with status 403").And.Contain("PMC6910996 full text").And.Not.Contain("http"));
            Assert.That(handler.RequestedUris, Has.Count.EqualTo(1));
        }

        [Test]
        public async Task TwoDownloadsOfOnePaperAtOnceDoNotCollide()
        {
            string dir = TempDir();
            byte[] zip = Zip();
            for (int round = 0; round < 40; round++) // finishing at the same moment is a matter of chance
            {
                using var bothStarted = new Barrier(2);
                var handler = new StubHandler(_ => new HttpResponseMessage(HttpStatusCode.OK) { Content = new StreamContent(new MeetingStream(zip, bothStarted)) });
                using var client = new EuropePmcClient(new HttpClient(handler)) { MaxRetries = 0 };

                var results = await Task.WhenAll(Enumerable.Range(0, 2).Select(_ => Task.Run(() => client.TryDownloadSupplementaryFilesAsync(Open, dir, overwrite: true))));

                Assert.That(results.Select(r => r.Found), Is.All.True);
                Assert.That(File.ReadAllBytes(results[0].Path), Is.EqualTo(zip));
                Assert.That(Directory.GetFiles(dir), Has.Length.EqualTo(1));
            }
        }

        /// <summary>Gives its first byte only once the other download has its temporary file open too.</summary>
        private sealed class MeetingStream(byte[] bytes, Barrier meet) : MemoryStream(bytes)
        {
            private bool _met;

            public override ValueTask<int> ReadAsync(Memory<byte> buffer, CancellationToken cancellationToken = default)
            {
                if (!_met)
                    meet.SignalAndWait(TimeSpan.FromSeconds(10));
                _met = true;
                return new ValueTask<int>(base.Read(buffer.Span));
            }
        }

        // ---- finding the paper ---------------------------------------------------

        private static string[] Queries(StubHandler handler) =>
            handler.RequestedUris.Select(u => Uri.UnescapeDataString(u.Split("query=")[1])).ToArray();

        [Test]
        public async Task ADoiIsSearchedWhenThePubMedIdFindsNothing()
        {
            var handler = new StubHandler(r => Text(r.RequestUri!.ToString().Contains("EXT_ID") ? NoHit : Hit));
            using var client = new EuropePmcClient(new HttpClient(handler));

            var (found, article) = await client.TryFindArticleAsync(99, "10.1038/s41597-019-0317-x");

            Assert.That((found, article.PmcId), Is.EqualTo((true, "PMC6910996")));
            Assert.That(Queries(handler), Is.EqualTo(new[] { "EXT_ID:99 AND SRC:MED", "DOI:\"10.1038/s41597-019-0317-x\"" }));
        }

        [Test]
        public async Task ADoiIsNotSearchedWhenThePubMedIdFindsThePaper_NorWhenThereIsNone()
        {
            var handler = new StubHandler(_ => Text(Hit));
            using (var client = new EuropePmcClient(new HttpClient(handler)))
                await client.TryFindArticleAsync(31836719, "10.1038/s41597-019-0317-x");
            Assert.That(Queries(handler), Has.Length.EqualTo(1));

            handler = new StubHandler(_ => Text(NoHit));
            using (var client = new EuropePmcClient(new HttpClient(handler)))
                Assert.That((await client.TryFindArticleAsync(99, "")).Found, Is.False);
            Assert.That(Queries(handler), Has.Length.EqualTo(1));
        }

        [TestCase("https://doi.org/10.1038/x")]
        [TestCase("http://dx.doi.org/10.1038/x")]
        [TestCase(" HTTPS://DOI.ORG/10.1038/x ")]
        [TestCase("doi:10.1038/x")]
        [TestCase("DOI: 10.1038/x")]
        [TestCase("10.1038/x")]
        public async Task ADoiIsSearchedBareHoweverItIsWritten(string doi)
        {
            var handler = new StubHandler(_ => Text(Hit));
            using var client = new EuropePmcClient(new HttpClient(handler));

            await client.TryFindArticleAsync(0, doi);

            Assert.That(Queries(handler), Is.EqualTo(new[] { "DOI:\"10.1038/x\"" }));
        }

        [Test]
        public void ADoiThatIsOnlyAPrefixIsNoDoi()
        {
            using var client = new EuropePmcClient(new HttpClient(new StubHandler(_ => Text(Hit))));
            Assert.ThrowsAsync<ArgumentException>(() => client.TryFindArticleAsync(0, "https://doi.org/"));
        }

        [Test]
        public async Task AHitWithAPmcIdIsPreferredToOneWithout()
        {
            const string both = """{"resultList":{"result":[{"pmid":"1","title":"first"},{"pmid":"1","pmcid":"PMC2","title":"second"}]}}""";
            using var client = new EuropePmcClient(new HttpClient(new StubHandler(_ => Text(both))));
            Assert.That((await client.TryFindArticleAsync(1, "")).Article.PmcId, Is.EqualTo("PMC2"));

            using var none = new EuropePmcClient(new HttpClient(new StubHandler(_ => Text(both.Replace("\"pmcid\":\"PMC2\",", "")))));
            Assert.That((await none.TryFindArticleAsync(1, "")).Article.Title, Is.EqualTo("first"));
        }

        [Test]
        public async Task TheAbstractIsGivenAsEuropePmcWritesIt()
        {
            const string text = "<h4>Background</h4>About 10<sup>6</sup> cells.";
            var handler = new StubHandler(_ => Text(Hit.Replace("\"journalTitle\"", "\"abstractText\":\"" + text + "\",\"journalTitle\"")));
            using (var client = new EuropePmcClient(new HttpClient(handler)))
                Assert.That((await client.TryFindArticleAsync(31836719, "")).Article.Abstract, Is.EqualTo(text));
            Assert.That(handler.RequestedUris.Single(), Does.Contain("resultType=core"), "the shorter answer has no abstract");

            using var without = new EuropePmcClient(new HttpClient(new StubHandler(_ => Text(Hit))));
            Assert.That((await without.TryFindArticleAsync(31836719, "")).Article.Abstract, Is.Empty);
        }

        [Test]
        public async Task SupplementsOnDiskAreReusedAndAClosedArticleIsNeverAsked()
        {
            string dir = TempDir();
            var handler = new StubHandler(_ => Bytes(Zip()));
            using var client = new EuropePmcClient(new HttpClient(handler));

            await client.TryDownloadSupplementaryFilesAsync(Open, dir);
            var (again, _) = await client.TryDownloadSupplementaryFilesAsync(Open, dir);
            var (closed, _) = await client.TryDownloadSupplementaryFilesAsync(new EuropePmcArticle { PmcId = "PMC1" }, dir);
            var (noId, _) = await client.TryDownloadSupplementaryFilesAsync(new EuropePmcArticle { HasFullText = true }, dir);

            Assert.That((again, closed, noId), Is.EqualTo((true, false, false)));
            Assert.That(handler.RequestedUris, Has.Count.EqualTo(1));
        }

        [TestCase("PMC1/../../x")]
        [TestCase("PMC1\\x")]
        [TestCase("PMC1\n")]
        [TestCase("31836719")]
        [TestCase("..")]
        public void APmcIdThatIsAPathIsRefusedBeforeAnyRequest(string pmcId)
        {
            var handler = new StubHandler(_ => Bytes(Zip()));
            using var client = new EuropePmcClient(new HttpClient(handler));
            var article = new EuropePmcArticle { PmcId = pmcId, HasFullText = true };

            Assert.ThrowsAsync<ArgumentException>(() => client.TryDownloadSupplementaryFilesAsync(article, TempDir()));
            Assert.That(handler.RequestedUris, Is.Empty);
        }

        [Test]
        public void MalformedArgumentsThrow()
        {
            Assert.Throws<ArgumentNullException>(() => new EuropePmcClient(null!));
            using var client = new EuropePmcClient(new HttpClient(new StubHandler(_ => Bytes(Zip()))));
            Assert.ThrowsAsync<ArgumentNullException>(() => client.TryFindArticleAsync((PrideReference)null!));
            Assert.ThrowsAsync<ArgumentNullException>(() => client.TryDownloadFullTextXmlAsync(null!, TempDir()));
            Assert.ThrowsAsync<ArgumentException>(() => client.TryDownloadFullTextXmlAsync(Open, " "));
        }

        [Test]
        public async Task ASuppliedBaseAddressIsKept()
        {
            var handler = new StubHandler(_ => Text(Hit));
            using var client = new EuropePmcClient(new HttpClient(handler) { BaseAddress = new Uri("http://mirror.example/rest/") });

            await client.TryFindArticleAsync(31836719, "");

            Assert.That(handler.RequestedUris.Single(), Does.StartWith("http://mirror.example/rest/search"));
        }

        [Test]
        public void ABodyThatStallsIsAnOutageAndLeavesNoFile()
        {
            string dir = TempDir();
            var handler = new StubHandler(_ => new HttpResponseMessage(HttpStatusCode.OK) { Content = new StreamContent(new StallingStream(4)) });
            using var client = new EuropePmcClient(new HttpClient(handler)) { BodyStallTimeout = TimeSpan.FromMilliseconds(200), MaxRetries = 0 };

            var e = Assert.ThrowsAsync<HttpRequestException>(() => client.TryDownloadFullTextXmlAsync(Open, dir));

            Assert.That(e!.Message, Does.Contain("delivered nothing"));
            Assert.That(Directory.GetFiles(dir), Is.Empty);
        }

        [Test]
        public void ACallerCancellingDuringTheBodyStaysACancellation()
        {
            var handler = new StubHandler(_ => new HttpResponseMessage(HttpStatusCode.OK) { Content = new StreamContent(new StallingStream(4)) });
            using var client = new EuropePmcClient(new HttpClient(handler)) { BodyStallTimeout = TimeSpan.FromSeconds(30) };
            using var cts = new CancellationTokenSource(TimeSpan.FromMilliseconds(200));

            Assert.CatchAsync<OperationCanceledException>(() => client.TryDownloadFullTextXmlAsync(Open, TempDir(), cancellationToken: cts.Token));
        }

        [Test]
        public void TheDefaultClientDisposesOnceAndASuppliedHttpClientIsLeftOpen()
        {
            var own = new EuropePmcClient();
            Assert.That(own.BodyStallTimeout, Is.EqualTo(TimeSpan.FromMinutes(2)));
            own.Dispose();
            Assert.That(() => own.Dispose(), Throws.Nothing, "idempotent");

            var http = new HttpClient(new StubHandler(_ => Text(Hit)));
            new EuropePmcClient(http).Dispose();
            Assert.That(() => http.GetAsync("http://x/").GetAwaiter().GetResult(), Throws.Nothing, "the caller's HttpClient is not disposed");
        }
    }

    [TestFixture]
    [Category("ExternalService")]
    [Category("EuropePmc")]
    [ExcludeFromCodeCoverage]
    public class EuropePmcClientLiveTests
    {
        [Test]
        public async Task ALivePubMedIdResolvesToAnOpenAccessArticle()
        {
            await ExternalServiceTestHelper.RunAsync("Europe PMC", async () =>
            {
                using var client = new EuropePmcClient { MaxRetries = 0 };
                var (found, article) = await client.TryFindArticleAsync(31836719, "");
                Assert.That(found, Is.True);
                Assert.That(article.PmcId, Is.EqualTo("PMC6910996"));
                Assert.That(article.HasFullText, Is.True);

                // A closed paper: its abstract is all Europe PMC can give.
                (_, EuropePmcArticle closed) = await client.TryFindArticleAsync(33296138, "");
                Assert.That(closed.Abstract, Is.Not.Empty);
            });
        }

        /// <summary>Europe PMC's answer for "none" is a message inside a 200. If its form changes, the client must be taught the new one.</summary>
        [Test]
        public async Task ALivePaperWithNoSupplementsSaysSoInAWayTheClientKnows()
        {
            string dir = Path.Combine(TestContext.CurrentContext.WorkDirectory, "EuropePmcLive_" + Guid.NewGuid().ToString("N"));
            await ExternalServiceTestHelper.RunAsync("Europe PMC", async () =>
            {
                using var client = new EuropePmcClient { MaxRetries = 0 };
                var article = new EuropePmcArticle { PmcId = "PMC6910996", HasFullText = true };
                Assert.That((await client.TryDownloadSupplementaryFilesAsync(article, dir)).Found, Is.False);
            });
        }
    }
}
