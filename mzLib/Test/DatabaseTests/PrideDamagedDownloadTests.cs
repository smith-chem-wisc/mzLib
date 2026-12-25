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
using System.Security.Cryptography;
using System.Text;
using System.Threading;
using System.Threading.Tasks;
using UsefulProteomicsDatabases;

namespace Test.DatabaseTests;

/// <summary>
/// Large PRIDE downloads that EBI damages or drops: the good part is kept, and the retries last while the file grows.
/// </summary>
[TestFixture]
[ExcludeFromCodeCoverage]
public class PrideDamagedDownloadTests
{
    private const int Mb = 1 << 20;
    private const string Url = "https://ftp.pride.ebi.ac.uk/pride/data/archive/2018/10/PXD010820/run1.raw";

    private static readonly byte[] EbiErrorText = Encoding.ASCII.GetBytes(
        "<Error><Code>ConnectionClosedException</Code><Message>Premature end of Content-Length delimited message body " +
        "(expected: 2,284,117,933; received: 25,692,421)</Message><ErrorMessage/><RequestId/></Error>");

    /// <summary>
    /// Serves one file with ranges, as PRIDE's HTTPS host does. At each fault position it writes EBI's text over the file's
    /// bytes, or drops the connection. A fault happens once, unless it is permanent.
    /// </summary>
    private sealed class EbiServer(byte[] file) : HttpMessageHandler
    {
        private readonly List<int> _texts = new();
        private readonly List<int> _drops = new();

        public bool Permanent { get; init; }
        public bool SendsValidator { get; init; } = true;
        public List<long?> RequestedFrom { get; } = new();
        public List<bool> SentIfRange { get; } = new();

        public EbiServer WithTexts(params int[] at) { _texts.AddRange(at); return this; }
        public EbiServer WithDrops(params int[] at) { _drops.AddRange(at); return this; }

        protected override Task<HttpResponseMessage> SendAsync(HttpRequestMessage request, CancellationToken cancellationToken)
        {
            long? asked = request.Headers.Range?.Ranges.Single().From;
            RequestedFrom.Add(asked);
            SentIfRange.Add(request.Headers.IfRange != null);
            int from = (int)(asked ?? 0);

            var response = new HttpResponseMessage(asked == null ? HttpStatusCode.OK : HttpStatusCode.PartialContent)
            {
                Content = new StreamContent(new Body(this, file, from))
            };
            response.Content.Headers.ContentLength = file.Length - from;
            if (asked != null)
                response.Content.Headers.ContentRange = new ContentRangeHeaderValue(from, file.Length - 1, file.Length);
            if (SendsValidator)
                response.Headers.ETag = EntityTagHeaderValue.Parse("\"v1\"");
            return Task.FromResult(response);
        }

        private sealed class Body(EbiServer server, byte[] file, int from) : Stream
        {
            private int _at = from;

            // Taken when the request is made, so a text is served whole however the reads split it.
            private readonly int[] _texts = server._texts.Where(t => t >= from).ToArray();

            public override ValueTask<int> ReadAsync(Memory<byte> buffer, CancellationToken cancellationToken = default)
            {
                int drop = server._drops.Where(d => d >= _at).DefaultIfEmpty(int.MaxValue).Min();
                if (drop == _at)
                {
                    if (!server.Permanent)
                        server._drops.Remove(drop);
                    throw new IOException("The response ended prematurely.");
                }

                int count = Math.Min(buffer.Length, Math.Min(file.Length, drop) - _at);
                file.AsSpan(_at, count).CopyTo(buffer.Span);
                foreach (int text in _texts)
                {
                    int start = Math.Max(text, _at), end = Math.Min(text + EbiErrorText.Length, _at + count);
                    if (start >= end)
                        continue;
                    EbiErrorText.AsSpan(start - text, end - start).CopyTo(buffer.Span[(start - _at)..]);
                    if (!server.Permanent)
                        server._texts.Remove(text);
                }
                _at += count;
                return ValueTask.FromResult(count);
            }

            public override bool CanRead => true;
            public override bool CanSeek => false;
            public override bool CanWrite => false;
            public override long Length => throw new NotSupportedException();
            public override long Position { get => throw new NotSupportedException(); set => throw new NotSupportedException(); }
            public override void Flush() { }
            public override int Read(byte[] buffer, int offset, int count) => throw new NotSupportedException();
            public override long Seek(long offset, SeekOrigin origin) => throw new NotSupportedException();
            public override void SetLength(long value) => throw new NotSupportedException();
            public override void Write(byte[] buffer, int offset, int count) => throw new NotSupportedException();
        }
    }

    /// <summary>A file with no '&lt;' in it, whose bytes differ from place to place, so a part joined at the wrong offset shows.</summary>
    private static byte[] RawBytes(int length)
    {
        var bytes = new byte[length];
        new Random(7).NextBytes(bytes);
        for (int i = 0; i < length; i++)
            if (bytes[i] == (byte)'<')
                bytes[i] = 0;
        return bytes;
    }

    private static string Md5Of(byte[] bytes) => Convert.ToHexString(MD5.HashData(bytes)).ToLowerInvariant();
    private static PrideFileChecksum RowFor(byte[] file) => new("run1.raw", Md5Of(file), file.Length);

    private static readonly PrideArchiveFile File1 = new()
    {
        FileName = "run1.raw",
        PublicFileLocations = new List<CvParam> { new("PRIDE", "PRIDE:0000000", "location", Url) }
    };

    private string _dir;
    private List<double> _waits;
    private string Destination => Path.Combine(_dir, "run1.raw");
    private string PartialPath => Destination + ".partial";
    private string ValidatorPath => PartialPath + PrideArchiveClient.ValidatorSuffix;

    [SetUp]
    public void SetUp()
    {
        _dir = Path.Combine(Path.GetTempPath(), "PrideDamagedDownloadTests", Guid.NewGuid().ToString("N"));
        Directory.CreateDirectory(_dir);
        _waits = new List<double>();
    }

    [TearDown]
    public void TearDown() => Directory.Delete(_dir, recursive: true);

    private PrideArchiveClient ClientOver(EbiServer server) => new(new HttpClient(server))
    {
        RetryDelay = (wait, _) => { _waits.Add(wait.TotalSeconds); return Task.CompletedTask; }
    };

    private void AssertFinished(byte[] file) => Assert.Multiple(() =>
    {
        Assert.That(Md5Of(File.ReadAllBytes(Destination)), Is.EqualTo(Md5Of(file)));
        Assert.That(Directory.GetFiles(_dir), Has.Length.EqualTo(1), "no .partial or validator is left");
    });

    [TestCase(false)]
    [TestCase(true)]
    public async Task MoreErrorTextsThanRetries_EachIsCutOffAndTheFileFinishes(bool verifyMd5)
    {
        // Six of the 23 damaged copies on record hold more than three texts. Four attempts from zero never got through one.
        byte[] file = RawBytes(105 * Mb);
        int[] texts = { 17 * Mb, 34 * Mb + 1, 51 * Mb + 80_000, 68 * Mb, 85 * Mb, 102 * Mb };
        var server = new EbiServer(file).WithTexts(texts);
        using var client = ClientOver(server);

        await client.DownloadFileAsync(File1, _dir, RowFor(file), verifyMd5: verifyMd5);

        AssertFinished(file);
        Assert.Multiple(() =>
        {
            Assert.That(server.RequestedFrom, Has.Count.EqualTo(texts.Length + 1));
            Assert.That(server.RequestedFrom[0], Is.Null);
            for (int i = 0; i < texts.Length; i++)
                Assert.That(server.RequestedFrom[i + 1], Is.InRange(texts[i] - 81_920, texts[i]), $"resumed at text {i}");
            Assert.That(server.SentIfRange.Skip(1), Is.All.True);
            Assert.That(_waits, Is.All.EqualTo(5), "each attempt got further, so the waits start over");
        });
    }

    [Test]
    public async Task MoreDropsThanRetries_WithNoChecksum_TheFileFinishes()
    {
        byte[] file = RawBytes(90 * Mb);
        var server = new EbiServer(file).WithDrops(17 * Mb, 34 * Mb, 51 * Mb, 68 * Mb, 85 * Mb);
        using var client = ClientOver(server);

        await client.DownloadFileAsync(File1, _dir);

        AssertFinished(file);
        Assert.That(server.RequestedFrom, Is.EqualTo(new long?[] { null, 17 * Mb, 34 * Mb, 51 * Mb, 68 * Mb, 85 * Mb }));
    }

    [Test]
    public async Task SmallSteps_RunOutOfRetries_AndTheNextCallResumesTheGoodPart()
    {
        byte[] file = RawBytes(6 * Mb);
        var server = new EbiServer(file).WithTexts(1 * Mb, 2 * Mb, 3 * Mb, 4 * Mb);
        using var client = ClientOver(server);

        var exception = Assert.ThrowsAsync<MzLibException>(() => client.DownloadFileAsync(File1, _dir, RowFor(file)));

        byte[] kept = File.ReadAllBytes(PartialPath);
        Assert.Multiple(() =>
        {
            Assert.That(exception!.Message, Does.Contain($"at byte {4 * Mb},"));
            Assert.That(_waits, Is.EqualTo(new[] { 5.0, 20, 60 }));
            Assert.That(kept.Length, Is.InRange(4 * Mb - 81_920, 4 * Mb));
            Assert.That(kept.AsSpan().SequenceEqual(file.AsSpan(0, kept.Length)), "only good bytes are kept");
            Assert.That(File.Exists(Destination), Is.False);
        });

        await client.DownloadFileAsync(File1, _dir, RowFor(file));

        Assert.That(server.RequestedFrom.Last(), Is.EqualTo(kept.Length));
        AssertFinished(file);
    }

    [Test]
    public void ATextThatIsAlwaysThere_IsGivenUpAfterFourAttemptsAtIt()
    {
        // A file whose own bytes hold the text, or damage in PRIDE's copy: only the first attempt gets further.
        byte[] file = RawBytes(20 * Mb);
        var server = new EbiServer(file) { Permanent = true }.WithTexts(17 * Mb);
        using var client = ClientOver(server);

        var exception = Assert.ThrowsAsync<MzLibException>(() => client.DownloadFileAsync(File1, _dir, RowFor(file)));

        Assert.That(exception!.Message, Does.Contain($"at byte {17 * Mb},"));
        Assert.That(server.RequestedFrom, Has.Count.EqualTo(4));
        Assert.That(_waits, Is.EqualTo(new[] { 5.0, 20, 60 }));
    }

    [Test]
    public void WithNothingToResumeBy_EveryAttemptStartsOver_AndCountsAsARetry()
    {
        byte[] file = RawBytes(40 * Mb);
        var server = new EbiServer(file) { Permanent = true, SendsValidator = false }.WithTexts(17 * Mb);
        using var client = ClientOver(server);

        Assert.ThrowsAsync<MzLibException>(() => client.DownloadFileAsync(File1, _dir, RowFor(file)));

        Assert.That(server.RequestedFrom, Is.EqualTo(new long?[] { null, null, null, null }));
        Assert.That(Directory.GetFiles(_dir), Is.Empty);
    }

    [Test]
    public void DropsWithNothingToResumeBy_CountAsRetriesHoweverFarTheyGot()
    {
        byte[] file = RawBytes(90 * Mb);
        var server = new EbiServer(file) { SendsValidator = false }.WithDrops(17 * Mb, 34 * Mb, 51 * Mb, 68 * Mb);
        using var client = ClientOver(server);

        var exception = Assert.ThrowsAsync<HttpRequestException>(() => client.DownloadFileAsync(File1, _dir));

        Assert.That(server.RequestedFrom, Is.EqualTo(new long?[] { null, null, null, null }));
        Assert.That(ServiceFailure.IsTransient(exception), Is.True);
    }

    [Test]
    public async Task WithNoValidatorButTheMd5Asked_TheCutPartIsResumed()
    {
        byte[] file = RawBytes(3 * Mb);
        var server = new EbiServer(file) { SendsValidator = false }.WithTexts(2 * Mb);
        using var client = ClientOver(server);

        await client.DownloadFileAsync(File1, _dir, RowFor(file), verifyMd5: true);

        AssertFinished(file);
        Assert.That(server.RequestedFrom[1], Is.InRange(2 * Mb - 81_920, 2 * Mb));
        Assert.That(server.SentIfRange[1], Is.False);
    }

    [Test]
    public async Task AJoinedFile_HasItsMd5CheckedUnasked_AndAWrongOneStartsOver()
    {
        // The connection dropped inside EBI's text in an earlier call, so eight of its bytes ended the .partial. The rest arrives
        // clean: the size is right and no whole text is there to find. Only the MD5 can tell.
        byte[] file = RawBytes(1 * Mb);
        byte[] start = file[..500_000];
        EbiErrorText.AsSpan(0, 8).CopyTo(start.AsSpan(start.Length - 8));
        File.WriteAllBytes(PartialPath, start);
        File.WriteAllText(ValidatorPath, "\"v1\"");
        var server = new EbiServer(file);
        using var client = ClientOver(server);

        await client.DownloadFileAsync(File1, _dir, RowFor(file), verifyMd5: false);

        AssertFinished(file);
        Assert.That(server.RequestedFrom, Is.EqualTo(new long?[] { 500_000, null }));
    }

    [Test]
    public async Task AFileFromOneTransfer_IsNotMd5CheckedUnasked()
    {
        byte[] file = RawBytes(1000);
        using var client = ClientOver(new EbiServer(file));

        await client.DownloadFileAsync(File1, _dir, new PrideFileChecksum("run1.raw", new string('0', 32), file.Length));

        AssertFinished(file);
    }

    [Test]
    public async Task AWholeDamagedPartialFromAnEarlierCall_IsCutAndResumed()
    {
        byte[] file = RawBytes(1 * Mb);
        byte[] damaged = (byte[])file.Clone();
        EbiErrorText.CopyTo(damaged, 700_000);
        File.WriteAllBytes(PartialPath, damaged);
        File.WriteAllText(ValidatorPath, "\"v1\"");
        var server = new EbiServer(file);
        using var client = ClientOver(server);

        await client.DownloadFileAsync(File1, _dir, RowFor(file));

        AssertFinished(file);
        Assert.That(server.RequestedFrom, Is.EqualTo(new long?[] { 700_000 }));
    }

    [Test]
    public void OneAttemptAllowed_StaysOneAttempt_AndKeepsTheGoodPart()
    {
        byte[] file = RawBytes(20 * Mb);
        var server = new EbiServer(file).WithTexts(17 * Mb);
        using var client = new PrideArchiveClient(new HttpClient(server)) { MaxRetries = 0 };

        Assert.ThrowsAsync<MzLibException>(() => client.DownloadFileAsync(File1, _dir, RowFor(file)));

        Assert.That(server.RequestedFrom, Has.Count.EqualTo(1));
        Assert.That(new FileInfo(PartialPath).Length, Is.InRange(17 * Mb - 81_920, 17 * Mb));
        Assert.That(File.ReadAllText(ValidatorPath), Is.EqualTo("\"v1\""));
    }

    [Test]
    public async Task UnderAPolicy_TheNextHttpsTryResumesTheGoodPart()
    {
        byte[] file = RawBytes(3 * Mb);
        var server = new EbiServer(file).WithTexts(2 * Mb);
        using var client = ClientOver(server);

        await client.DownloadFileWithPolicyAsync(File1, _dir, RowFor(file), new PrideDownloadPolicy { Attempts = 2 });

        AssertFinished(file);
        Assert.That(server.RequestedFrom[1], Is.InRange(2 * Mb - 81_920, 2 * Mb));
    }
}
