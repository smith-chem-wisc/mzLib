using MzLibUtil;
using NUnit.Framework;
using System;
using System.Collections.Generic;
using System.Diagnostics.CodeAnalysis;
using System.IO;
using System.Linq;
using System.Net;
using System.Net.Http;
using System.Net.Http.Headers;
using System.Text;
using System.Threading;
using System.Threading.Tasks;
using UsefulProteomicsDatabases;

namespace Test.DatabaseTests;

/// <summary>
/// Part of a PRIDE file read into memory by one range request. Offline: <see cref="RangeServer"/> answers as PRIDE's HTTPS
/// host was measured to on 2026-12-22, and backoffs are recorded instead of slept through.
/// </summary>
[TestFixture]
[ExcludeFromCodeCoverage]
public class PrideFilePartTests
{
    private const string Url = "ftp://ftp.pride.ebi.ac.uk/pride/data/archive/2020/03/PXD000001/run1.mzTab";
    private const string EbiErrorText = "<Error><Code>ConnectionClosedException</Code><Message>Premature end</Message></Error>";

    private static readonly byte[] Content = Encoding.ASCII.GetBytes(string.Concat(Enumerable.Range(0, 1000).Select(i => $"MTD\tline {i}\n")));

    /// <summary>
    /// A range that runs past the end is shortened to the file's last byte; one that starts at or past the end gets a
    /// <c>416</c> with no <c>Content-Range</c>.
    /// </summary>
    private sealed class RangeServer(byte[] file) : HttpMessageHandler
    {
        public List<string> Ranges { get; } = new();

        /// <summary>Answers the Nth request (1-based) in place of the file, when it returns non-null.</summary>
        public Func<int, HttpResponseMessage> Before { get; init; }

        protected override Task<HttpResponseMessage> SendAsync(HttpRequestMessage request, CancellationToken cancellationToken)
        {
            Ranges.Add(request.Headers.Range?.ToString());
            if (Before?.Invoke(Ranges.Count) is HttpResponseMessage scripted)
                return Task.FromResult(scripted);

            RangeItemHeaderValue item = request.Headers.Range!.Ranges.Single();
            long from = item.From!.Value;
            if (from >= file.Length)
                return Task.FromResult(new HttpResponseMessage(HttpStatusCode.RequestedRangeNotSatisfiable));
            return Task.FromResult(Part(file, from, Math.Min(item.To!.Value, file.Length - 1)));
        }
    }

    private static HttpResponseMessage Part(byte[] file, long from, long to) => new(HttpStatusCode.PartialContent)
    {
        Content = new ByteArrayContent(file[(int)from..((int)to + 1)]) { Headers = { ContentRange = new ContentRangeHeaderValue(from, to, file.Length) } }
    };

    /// <summary>A body that ends in a dropped connection after its bytes.</summary>
    private sealed class DroppingStream(byte[] bytes) : MemoryStream(bytes)
    {
        public override async ValueTask<int> ReadAsync(Memory<byte> buffer, CancellationToken cancellationToken = default)
        {
            int read = await base.ReadAsync(buffer, cancellationToken);
            return read > 0 ? read : throw new IOException("The response ended prematurely.");
        }
    }

    private List<double> _waits;

    [SetUp]
    public void SetUp() => _waits = new List<double>();

    private PrideArchiveClient ClientOver(HttpMessageHandler server) => new(new HttpClient(server))
    {
        RetryDelay = (wait, _) => { _waits.Add(wait.TotalSeconds); return Task.CompletedTask; }
    };

    private static PrideArchiveFile MakeFile(string url = Url, string name = "run1.mzTab", string location = PrideArchiveExtensions.FtpLocationAccession) => new()
    {
        FileName = name,
        FileSizeBytes = 99, // not the real length, as PRIDE's listed size of a .gz often is not
        PublicFileLocations = { new CvParam("PRIDE", location, "location", url) }
    };

    [TestCase(0, 100, 100, false)]
    [TestCase(5000, 1, 1, false)]
    [TestCase(200, 65_536, -1, true)]
    public async Task APart_HoldsTheBytesAtItsOffset(long offset, int maxBytes, int expected, bool reachesEnd)
    {
        var server = new RangeServer(Content);
        using var client = ClientOver(server);

        PrideFilePart part = await client.ReadFilePartAsync(MakeFile(), offset, maxBytes);

        int length = expected < 0 ? Content.Length - (int)offset : expected;
        Assert.That(part.Bytes, Is.EqualTo(Content.AsSpan((int)offset, length).ToArray()));
        Assert.That((part.Offset, part.FileLength, part.ReachesEnd), Is.EqualTo((offset, (long)Content.Length, reachesEnd)));
        Assert.That(server.Ranges, Is.EqualTo(new[] { $"bytes={offset}-{offset + maxBytes - 1}" }));
    }

    [TestCase(0)]
    [TestCase(1)]
    public async Task APartThatEndsAtTheLastByte_ReachesTheEnd(int beyond)
    {
        using var client = ClientOver(new RangeServer(Content));

        PrideFilePart part = await client.ReadFilePartAsync(MakeFile(), Content.Length - 10, 10 + beyond);

        Assert.That(part.Bytes, Is.EqualTo(Content[^10..]));
        Assert.That(part.ReachesEnd, Is.True);
    }

    [Test]
    public void AnOffsetAtOrPastTheEnd_IsRefusedAtOnce_WithoutTheUrl()
    {
        foreach (long offset in new[] { Content.Length, Content.Length + 1L, long.MaxValue })
        {
            var server = new RangeServer(Content);
            using var client = ClientOver(server);

            var exception = Assert.ThrowsAsync<ArgumentOutOfRangeException>(() => client.ReadFilePartAsync(MakeFile(Url + "?token=SECRET"), offset, int.MaxValue));

            Assert.That(exception!.ParamName, Is.EqualTo("offset"));
            Assert.That(exception.ToString(), Does.Contain("'run1.mzTab' from ftp.pride.ebi.ac.uk").And.Not.Contain("SECRET"));
            Assert.That(server.Ranges, Has.Count.EqualTo(1), "asking again cannot help");
        }
    }

    [Test]
    public async Task AnEmptyFile_GivesAnEmptyPart_WhicheverWayTheServerSaysSo([Values] bool as416)
    {
        var server = new RangeServer(Array.Empty<byte>())
        {
            Before = _ => as416 ? null : new HttpResponseMessage(HttpStatusCode.OK) { Content = new ByteArrayContent(Array.Empty<byte>()) }
        };
        using var client = ClientOver(server);

        PrideFilePart part = await client.ReadFilePartAsync(MakeFile(), 0, 100);

        Assert.That(part.Bytes, Is.Empty);
        Assert.That((part.Offset, part.FileLength, part.ReachesEnd), Is.EqualTo((0L, 0L, true)));
    }

    [Test]
    public async Task ADroppedConnection_IsAskedForAgain()
    {
        var server = new RangeServer(Content)
        {
            Before = n =>
            {
                if (n > 2)
                    return null;
                var dropped = new HttpResponseMessage(HttpStatusCode.PartialContent) { Content = new StreamContent(new DroppingStream(Content[..40])) };
                dropped.Content.Headers.ContentRange = new ContentRangeHeaderValue(0, 99, Content.Length);
                return dropped;
            }
        };
        using var client = ClientOver(server);

        PrideFilePart part = await client.ReadFilePartAsync(MakeFile(), 0, 100);

        Assert.That(part.Bytes, Is.EqualTo(Content[..100]));
        Assert.That(_waits, Is.EqualTo(new[] { 5.0, 20 }));
    }

    [Test]
    public async Task EbisErrorTextInThePart_IsAskedForAgain()
    {
        byte[] damaged = (byte[])Content.Clone();
        Encoding.ASCII.GetBytes(EbiErrorText).CopyTo(damaged, 1050);
        using var client = ClientOver(new RangeServer(Content) { Before = n => n == 1 ? Part(damaged, 1000, 1999) : null });

        PrideFilePart part = await client.ReadFilePartAsync(MakeFile(), 1000, 1000);

        Assert.That(part.Bytes, Is.EqualTo(Content[1000..2000]));
        Assert.That(_waits, Is.EqualTo(new[] { 5.0 }));
    }

    [Test]
    public void EbisErrorTextEveryTime_NamesItsByteInTheFile_WithoutTheUrl()
    {
        byte[] damaged = (byte[])Content.Clone();
        Encoding.ASCII.GetBytes(EbiErrorText).CopyTo(damaged, 1050);
        var server = new RangeServer(damaged);
        using var client = ClientOver(server);

        var exception = Assert.ThrowsAsync<MzLibException>(() => client.ReadFilePartAsync(MakeFile(Url + "?token=SECRET"), 1000, 1000));

        Assert.That(exception!.Message, Does.Contain("at byte 1050,").And.Contain("'run1.mzTab' from ftp.pride.ebi.ac.uk"));
        Assert.That(exception.ToString(), Does.Not.Contain("SECRET"));
        Assert.That(server.Ranges, Has.Count.EqualTo(4));
    }

    [Test]
    public void AShortenedAnswerThatStopsBeforeTheEnd_IsNotThePart()
    {
        var server = new RangeServer(Content) { Before = _ => Part(Content, 0, 49) };
        using var client = ClientOver(server);

        var exception = Assert.ThrowsAsync<MzLibException>(() => client.ReadFilePartAsync(MakeFile(), 0, 100));

        Assert.That(exception!.Message, Does.Contain("bytes 0-99").And.Contain("held bytes 0-49"));
        Assert.That(server.Ranges, Has.Count.EqualTo(4));
    }

    [Test]
    public void AShortenedAnswer_StaysDamage_ForACallerThatDidNotAllowIt()
    {
        // The zip reader knows the range lies inside the file, so an answer cut at the end is not what it asked for.
        var engine = new DownloadEngine(new HttpClient(new RangeServer(Content)), "PRIDE");

        Assert.ThrowsAsync<ContentMismatchException>(() => engine.ReadRangeOnceAsync("https://ftp.pride.ebi.ac.uk/a.zip", "'a.zip'",
            0, Content.Length, null, null, CancellationToken.None));
    }

    [Test]
    public void AServerThatIgnoresRanges_IsRefusedAtOnce()
    {
        var server = new RangeServer(Content) { Before = _ => new HttpResponseMessage(HttpStatusCode.OK) { Content = new ByteArrayContent(Content) } };
        using var client = ClientOver(server);

        var exception = Assert.ThrowsAsync<MzLibException>(() => client.ReadFilePartAsync(MakeFile(), 0, 100));

        Assert.That(exception!.Message, Does.Contain("the server ignores byte ranges"));
        Assert.That(server.Ranges, Has.Count.EqualTo(1));
    }

    [TestCase(HttpStatusCode.NotFound, 1)]
    [TestCase(HttpStatusCode.ServiceUnavailable, 4)]
    public void AFailureStatus_KeepsItsNumber(HttpStatusCode status, int requests)
    {
        var server = new RangeServer(Content) { Before = _ => new HttpResponseMessage(status) };
        using var client = ClientOver(server);

        var exception = Assert.ThrowsAsync<HttpRequestException>(() => client.ReadFilePartAsync(MakeFile(), 0, 100));

        Assert.That(exception!.StatusCode, Is.EqualTo(status));
        Assert.That(exception.Message, Does.Contain($"failed with status {(int)status}"));
        Assert.That(server.Ranges, Has.Count.EqualTo(requests));
        Assert.That(ServiceFailure.IsTransient(exception), Is.EqualTo(requests > 1));
    }

    [Test]
    public void BadArguments_AreRefusedBeforeAnyRequest()
    {
        var server = new RangeServer(Content);
        using var client = ClientOver(server);

        Assert.Multiple(() =>
        {
            Assert.ThrowsAsync<ArgumentNullException>(() => client.ReadFilePartAsync(null, 0, 1));
            Assert.ThrowsAsync<ArgumentException>(() => client.ReadFilePartAsync(MakeFile(name: " "), 0, 1));
            Assert.That(Assert.ThrowsAsync<ArgumentOutOfRangeException>(() => client.ReadFilePartAsync(MakeFile(), -1, 1))!.ParamName, Is.EqualTo("offset"));
            Assert.That(Assert.ThrowsAsync<ArgumentOutOfRangeException>(() => client.ReadFilePartAsync(MakeFile(), 0, 0))!.ParamName, Is.EqualTo("maxBytes"));
            Assert.ThrowsAsync<NotSupportedException>(() => client.ReadFilePartAsync(new PrideArchiveFile { FileName = "run1.mzTab" }, 0, 1));
            Assert.CatchAsync<OperationCanceledException>(() => client.ReadFilePartAsync(MakeFile(), 0, 1, new CancellationToken(canceled: true)));
        });
        Assert.That(server.Ranges, Is.Empty);
    }
}

/// <summary>
/// The same against PRIDE. An EBI outage SKIPS (<see cref="ExternalServiceTestHelper.RunAsync"/>); wrong bytes FAIL. Reads a few
/// bytes of PXD009815's 22.8 GB zip (public since 2020).
/// </summary>
[TestFixture]
[Category("ExternalService")]
[Category("Pride")]
[ExcludeFromCodeCoverage]
public class PrideFilePartLiveTests
{
    [Test]
    public Task ReadFilePartAsync_Live22GBFile_ReadsItsStartAndItsEnd() =>
        ExternalServiceTestHelper.RunAsync("PRIDE", async () =>
        {
            // one attempt: a PRIDE outage skips at once, not after the 5/20/60 s retry backoffs
            using var client = new PrideArchiveClient { MaxRetries = 0 };
            var file = new PrideArchiveFile
            {
                FileName = "mzdb_files.zip",
                PublicFileLocations =
                {
                    new CvParam("PRIDE", PrideArchiveExtensions.FtpLocationAccession, "FTP Protocol",
                        "ftp://ftp.pride.ebi.ac.uk/pride/data/archive/2020/03/PXD009815/mzdb_files.zip")
                }
            };

            PrideFilePart start = await client.ReadFilePartAsync(file, 0, 64);
            Assert.That(start.Bytes, Has.Length.EqualTo(64));
            Assert.That(start.Bytes[..4], Is.EqualTo("PK\u0003\u0004"u8.ToArray()), "a zip starts with a local header");
            Assert.That(start.FileLength, Is.GreaterThan(uint.MaxValue));
            Assert.That(start.ReachesEnd, Is.False);

            PrideFilePart end = await client.ReadFilePartAsync(file, start.FileLength - 22, 1000);
            Assert.That(end.Bytes, Has.Length.EqualTo(22));
            Assert.That(end.Bytes[..4], Is.EqualTo("PK\u0005\u0006"u8.ToArray()), "a zip with no comment ends with a 22-byte end record");
            Assert.That(end.ReachesEnd, Is.True);

            // Not Assert.ThrowsAsync: that would turn an outage here into a failure, where RunAsync skips.
            try
            {
                await client.ReadFilePartAsync(file, start.FileLength, 1);
                Assert.Fail("PRIDE answered a read past the end of the file.");
            }
            catch (ArgumentOutOfRangeException)
            {
            }
        });
}
