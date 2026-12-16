using MzLibUtil;
using NUnit.Framework;
using System;
using System.Collections.Concurrent;
using System.Collections.Generic;
using System.Diagnostics.CodeAnalysis;
using System.Globalization;
using System.IO;
using System.Linq;
using System.Net;
using System.Net.Http;
using System.Net.Security;
using System.Net.Sockets;
using System.Security.Authentication;
using System.Security.Cryptography;
using System.Security.Cryptography.X509Certificates;
using System.Text;
using System.Threading;
using System.Threading.Tasks;
using UsefulProteomicsDatabases;

namespace Test.DatabaseTests;

/// <summary>
/// <see cref="PrideDepositUploader"/> offline: the FTP server is a scripted <see cref="IPrideDropConnection"/> that answers
/// as PRIDE's did in the three trial deposits (2026-11-17 and 11-18), and backoffs are recorded, not slept through.
/// </summary>
[TestFixture]
[ExcludeFromCodeCoverage]
public class PrideDepositUploaderTests
{
    private const string Host = "drop.example.org";
    private const string User = "pride-drop-Q7Z";
    private const string Password = "S3cret-Pa55";
    private const string Folder = "1-20260101-000000-42";

    private string _work;
    private string _package;
    private Drop _drop;
    private List<TimeSpan> _waits;

    [SetUp]
    public void SetUp()
    {
        _work = Path.Combine(TestContext.CurrentContext.WorkDirectory, "PrideUpload", Guid.NewGuid().ToString("N"));
        _package = Path.Combine(_work, "package");
        Directory.CreateDirectory(_package);
        _drop = new Drop();
        _waits = new List<TimeSpan>();
        WritePackage();
    }

    [TearDown]
    public void TearDown()
    {
        if (Directory.Exists(_work)) Directory.Delete(_work, recursive: true);
    }

    // ---- fixtures ----------------------------------------------------------------------------------------------------

    private static byte[] Bytes(int length, int seed)
    {
        var bytes = new byte[length];
        new Random(seed).NextBytes(bytes);
        return bytes;
    }

    /// <summary>A package: a raw file of several blocks, a table and a FASTA, and their checksums. The seed is the content.</summary>
    private void WritePackage(int seed = 1, int rawLength = 1_000_000)
    {
        File.WriteAllBytes(Path.Combine(_package, "run1.raw"), Bytes(rawLength, seed));
        File.WriteAllBytes(Path.Combine(_package, "analysis_results.zip"), Bytes(5000, 7));
        File.WriteAllText(Path.Combine(_package, "yeast.fasta"), ">p\nPEPTIDE\n");
        WriteChecksums();
    }

    private void WriteChecksums() =>
        File.WriteAllText(Path.Combine(_package, "checksum.txt"), string.Concat(Directory.GetFiles(_package).Select(Path.GetFileName)
            .Where(n => n != "checksum.txt").OrderBy(n => n, StringComparer.Ordinal)
            .Select(n => n + "\t" + PrideSubmissionCheck.Sha1Hex(Path.Combine(_package, n)) + "\n")));

    private static PrideDepositLogin Login(string folder = "/" + Folder) => new(User, Password, folder, Host);

    private PrideDepositUploader Uploader(int retries = 3, PrideDepositLogin login = null, TimeSpan? stall = null) =>
        new(login ?? Login(), _drop.ConnectAsync)
        {
            MaxRetries = retries,
            RetryDelay = (wait, _) => { _waits.Add(wait); return Task.CompletedTask; },
            StallTimeout = stall ?? TimeSpan.FromSeconds(30),
        };

    private void AssertTheServerHasThePackage()
    {
        foreach (string path in Directory.GetFiles(_package))
            Assert.That(_drop.Files.TryGetValue(Path.GetFileName(path), out byte[] held) && held.AsSpan().SequenceEqual(File.ReadAllBytes(path)),
                Is.True, $"{Path.GetFileName(path)} is on the server byte for byte");
    }

    private string RecordPath => _package + ".upload";

    /// <summary>One ticket's folder on a server that behaves as PRIDE's did, and fails as told.</summary>
    private sealed class Drop
    {
        public readonly Dictionary<string, byte[]> Files = new(StringComparer.Ordinal);
        public readonly List<string> Log = new();
        public string FolderPath = "/" + Folder;
        public int Connections;

        /// <summary>The transport fails once this many more bytes were stored; null never.</summary>
        public long? DropAfter;

        /// <summary>How many times a transfer drops after <see cref="DropAfter"/> bytes.</summary>
        public int DropTimes = 1;

        /// <summary>The transfer's closing reply, when it is not "226 Transfer complete.".</summary>
        public MassiveFtpReply? Closing;

        /// <summary>What the server writes of a file it then says it accepted: all of it, unless told otherwise.</summary>
        public Func<string, byte[], byte[]> Keeps = (_, bytes) => bytes;

        /// <summary>The connection fails after the file was stored and before the closing reply arrives, this many times.</summary>
        public int LoseClosingOf;
        public string LoseClosingName;

        public Func<CancellationToken, Task> OnWrite = _ => Task.CompletedTask;
        public readonly Queue<Func<Exception>> ConnectFailures = new();
        public Func<Exception> ConnectAlways;
        public Func<string, MassiveFtpReply?> Answer = _ => null;
        public Action BeforeStore = () => { };

        public Task<IPrideDropConnection> ConnectAsync(CancellationToken cancellationToken)
        {
            cancellationToken.ThrowIfCancellationRequested();
            Connections++;
            Log.Add("CONNECT");
            if (ConnectFailures.Count > 0) throw ConnectFailures.Dequeue()();
            if (ConnectAlways != null) throw ConnectAlways();
            return Task.FromResult<IPrideDropConnection>(new Connection(this));
        }

        private sealed class Connection(Drop server) : IPrideDropConnection
        {
            private bool _inFolder;

            public Task<MassiveFtpReply> ExecuteAsync(string command, CancellationToken cancellationToken)
            {
                cancellationToken.ThrowIfCancellationRequested();
                server.Log.Add(command);
                if (server.Answer(command) is MassiveFtpReply told) return Task.FromResult(told);
                string argument = command[(command.IndexOf(' ') + 1)..];
                if (command.StartsWith("CWD ", StringComparison.Ordinal))
                {
                    _inFolder = argument == server.FolderPath;
                    return Task.FromResult(_inFolder ? new MassiveFtpReply(250, "Directory successfully changed.") : new(550, "Failed to change directory."));
                }
                Assert.That(_inFolder, Is.True, $"'{command}' was sent outside the ticket's folder");
                return Task.FromResult(server.Files.TryGetValue(argument, out byte[] held)
                    ? new MassiveFtpReply(213, held.Length.ToString(CultureInfo.InvariantCulture))
                    : new(550, "Could not get file size."));
            }

            public Task<IReadOnlyList<string>> ListNamesAsync(CancellationToken cancellationToken)
            {
                Assert.That(_inFolder, Is.True, "a listing outside the ticket's folder");
                server.Log.Add("NLST");
                return Task.FromResult<IReadOnlyList<string>>(server.Files.Keys.ToList());
            }

            public async Task StoreAsync(string name, long offset, Func<Stream, Task> writeContent, CancellationToken cancellationToken)
            {
                Assert.That(_inFolder, Is.True, "a file stored outside the ticket's folder");
                server.BeforeStore();
                server.Log.Add($"STOR {name} @{offset}");
                // As vsftpd does: without REST the old file is emptied first, with it the bytes go on from there.
                byte[] kept = offset > 0 ? server.Files[name][..(int)offset] : Array.Empty<byte>();
                var sink = new Sink(server);
                try
                {
                    await writeContent(sink);
                }
                finally
                {
                    server.Files[name] = kept.Concat(sink.ToArray()).ToArray(); // a server keeps what it was sent
                }
                if (name == server.LoseClosingName && server.LoseClosingOf-- > 0)
                    throw new MassiveFtpTransportException("The FTP server sent no closing reply to the upload.", null);
                if (server.Closing is MassiveFtpReply closing && !closing.IsPositive)
                    throw new MassiveFtpReplyException(closing.Code, closing.Message);
                server.Files[name] = server.Keeps(name, server.Files[name]);
            }

            public void Dispose() => server.Log.Add("CLOSE");
        }

        private sealed class Sink(Drop server) : MemoryStream
        {
            public override async ValueTask WriteAsync(ReadOnlyMemory<byte> buffer, CancellationToken cancellationToken = default)
            {
                await server.OnWrite(cancellationToken);
                cancellationToken.ThrowIfCancellationRequested();
                if (server.DropAfter is long left && server.DropTimes > 0 && Length + buffer.Length > left)
                {
                    Write(buffer.Span[..(int)(left - Length)]);
                    server.DropTimes--;
                    throw new MassiveFtpTransportException("The FTP data connection failed: connection reset", new SocketException(10054));
                }
                Write(buffer.Span);
            }
        }
    }

    private sealed class Reports : IProgress<PrideDepositUploadProgress>
    {
        public readonly List<PrideDepositUploadProgress> All = new();
        public void Report(PrideDepositUploadProgress value) => All.Add(value);
    }

    // ---- a whole upload ----------------------------------------------------------------------------------------------

    [Test]
    public async Task EveryFileIsSentSmallestFirstAndTheChecksumsLast()
    {
        PrideDepositUploadResult result = await Uploader().UploadAsync(_package);

        AssertTheServerHasThePackage();
        string[] order = { "yeast.fasta", "analysis_results.zip", "run1.raw", "checksum.txt" };
        Assert.That(_drop.Log.Where(l => l.StartsWith("STOR")), Is.EqualTo(order.Select(n => $"STOR {n} @0")));
        Assert.That(result.Files.Select(f => f.Name), Is.EqualTo(order));
        Assert.That(result.Files.All(f => f.BytesSent == f.Length && f.Length == new FileInfo(Path.Combine(_package, f.Name)).Length), Is.True);
        Assert.That(result.OtherFiles, Is.Empty);
        Assert.That(_drop.Connections, Is.EqualTo(1));
        Assert.That(_drop.Log.Take(3), Is.EqualTo(new[] { "CONNECT", "CWD /" + Folder, "NLST" }));
        Assert.That(_drop.Log[^1], Is.EqualTo("CLOSE"), "the connection is closed inside the call");
        Assert.That(Directory.GetFiles(_package), Has.Length.EqualTo(4), "nothing is written into the package");
    }

    [Test]
    public async Task ProgressRisesToTheWholePackage()
    {
        var reports = new Reports();
        await Uploader().UploadAsync(_package, reports);

        long total = Directory.GetFiles(_package).Sum(p => new FileInfo(p).Length);
        Assert.That(reports.All.Select(r => r.TotalBytes), Is.Ordered);
        Assert.That(reports.All.All(r => r.TotalLength == total && r.FileBytes <= r.FileLength), Is.True);
        Assert.That(reports.All[^1], Is.EqualTo(new PrideDepositUploadProgress("checksum.txt",
            new FileInfo(Path.Combine(_package, "checksum.txt")).Length, new FileInfo(Path.Combine(_package, "checksum.txt")).Length, total, total)));
        Assert.That(reports.All.Count(r => r.FileName == "run1.raw"), Is.GreaterThan(3), "a large file reports as it goes");
    }

    [Test]
    public async Task FilesThatAreNotThePackagesAreNamedAndLeftAlone()
    {
        _drop.Files["old_search.zip"] = Bytes(10, 3);
        PrideDepositUploadResult result = await Uploader().UploadAsync(_package);
        Assert.That(result.OtherFiles, Is.EqualTo(new[] { "old_search.zip" }));
        Assert.That(_drop.Files["old_search.zip"], Is.EqualTo(Bytes(10, 3)));
    }

    [Test]
    public async Task AnEmptyFileIsSentToo()
    {
        File.WriteAllBytes(Path.Combine(_package, "empty.mgf"), Array.Empty<byte>());
        WriteChecksums();
        await Uploader().UploadAsync(_package);
        AssertTheServerHasThePackage();
        Assert.That(_drop.Log, Does.Contain("STOR empty.mgf @0"));
    }

    // ---- carrying on -------------------------------------------------------------------------------------------------

    [Test]
    public async Task UploadingAgainSendsNothing()
    {
        await Uploader().UploadAsync(_package);
        _drop.Log.Clear();
        var reports = new Reports();
        PrideDepositUploadResult again = await Uploader().UploadAsync(_package, reports);

        Assert.That(_drop.Log.Where(l => l.StartsWith("STOR")), Is.Empty);
        Assert.That(again.Files.Select(f => f.BytesSent), Is.All.EqualTo(0));
        Assert.That(again.OtherFiles, Is.Empty);
        Assert.That(reports.All[^1].TotalBytes, Is.EqualTo(reports.All[^1].TotalLength), "what was already there counts as done");
    }

    [Test]
    public async Task AFailedUploadIsCarriedOnByTheNextCallFromWhereTheServerHasIt()
    {
        _drop.DropAfter = 600_000;
        var e = Assert.ThrowsAsync<HttpRequestException>(async () => await Uploader(retries: 0).UploadAsync(_package));
        Assert.That(ServiceFailure.IsTransient(e), Is.True);
        Assert.That(_drop.Files["run1.raw"], Has.Length.EqualTo(600_000));

        _drop.Log.Clear();
        PrideDepositUploadResult result = await Uploader().UploadAsync(_package);
        Assert.That(_drop.Log.Where(l => l.StartsWith("STOR")), Is.EqualTo(new[] { "STOR run1.raw @600000", "STOR checksum.txt @0" }));
        Assert.That(result.Files.Single(f => f.Name == "run1.raw").BytesSent, Is.EqualTo(400_000));
        AssertTheServerHasThePackage();
    }

    [Test]
    public async Task ACancelledUploadStaysCancelledAndIsCarriedOn()
    {
        using var stop = new CancellationTokenSource();
        int blocks = 0;
        _drop.OnWrite = _ => { if (++blocks == 5) stop.Cancel(); return Task.CompletedTask; };
        Assert.CatchAsync<OperationCanceledException>(async () => await Uploader().UploadAsync(_package, null, stop.Token));
        Assert.That(_waits, Is.Empty, "a cancellation is not retried");
        int held = _drop.Files["run1.raw"].Length;
        Assert.That(held, Is.InRange(1, 999_999));

        _drop.OnWrite = _ => Task.CompletedTask;
        _drop.Log.Clear();
        await Uploader().UploadAsync(_package);
        Assert.That(_drop.Log, Does.Contain($"STOR run1.raw @{held}"));
        AssertTheServerHasThePackage();
    }

    [Test]
    public async Task APackageBuiltAgainIsNotSplicedOntoTheOldOnesBytes()
    {
        _drop.DropAfter = 600_000;
        Assert.ThrowsAsync<HttpRequestException>(async () => await Uploader(retries: 0).UploadAsync(_package));

        WritePackage(seed: 2); // the same names and sizes, another raw file
        _drop.Log.Clear();
        await Uploader().UploadAsync(_package);
        Assert.That(_drop.Log, Does.Contain("STOR run1.raw @0"));
        AssertTheServerHasThePackage();
    }

    [Test]
    public async Task AFileOfTheRightSizeIsNotTakenAsSentWithoutARecordOfIt()
    {
        _drop.Files["run1.raw"] = Bytes(1_000_000, 99); // the right name and size, put there by something else
        await Uploader().UploadAsync(_package);
        AssertTheServerHasThePackage();
    }

    [TestCase(400_000)]
    [TestCase(1_000_000)]
    public async Task AConnectionLostBeforeTheOldFileWasEmptiedIsNotCarriedOnFrom(int oldLength)
    {
        // The old package's file is still there when the new one's upload is noted, and the connection goes before the
        // server empties it. The size then left on the server is the old file's, not a part of the new one.
        _drop.Files["run1.raw"] = Bytes(oldLength, 99);
        int stores = 0;
        _drop.BeforeStore = () => { if (++stores == 3) throw new MassiveFtpTransportException("The FTP connection failed: reset", null); };
        Assert.ThrowsAsync<HttpRequestException>(async () => await Uploader(retries: 0).UploadAsync(_package));
        Assert.That(_drop.Files["run1.raw"], Is.EqualTo(Bytes(oldLength, 99)));

        await Uploader().UploadAsync(_package);
        AssertTheServerHasThePackage();
    }

    [Test]
    public async Task AnotherTicketsRecordIsNotUsed()
    {
        await Uploader().UploadAsync(_package);
        _drop.FolderPath = "/another-ticket";
        _drop.Files["run1.raw"] = Bytes(1_000_000, 99);
        await Uploader(login: Login("another-ticket")).UploadAsync(_package);
        AssertTheServerHasThePackage();
    }

    [Test]
    public async Task AFileGoneFromTheServerIsSentAgain()
    {
        await Uploader().UploadAsync(_package);
        _drop.Files.Remove("run1.raw");
        _drop.Files["yeast.fasta"] = _drop.Files["yeast.fasta"][..4]; // and one cut short since
        await Uploader().UploadAsync(_package);
        AssertTheServerHasThePackage();
    }

    [Test]
    public void TwoUploadsOfOnePackageCannotRunAtOnce()
    {
        using var other = new FileStream(RecordPath, FileMode.OpenOrCreate, FileAccess.ReadWrite, FileShare.None);
        Assert.ThrowsAsync<IOException>(async () => await Uploader().UploadAsync(_package));
        Assert.That(_drop.Connections, Is.EqualTo(0));
    }

    // ---- retries -----------------------------------------------------------------------------------------------------

    [Test]
    public async Task ADroppedTransferIsRetriedFromWhereTheServerHasIt()
    {
        _drop.DropAfter = 300_000;
        PrideDepositUploadResult result = await Uploader().UploadAsync(_package);
        Assert.That(_drop.Log.Where(l => l.StartsWith("STOR run1.raw")), Is.EqualTo(new[] { "STOR run1.raw @0", "STOR run1.raw @300000" }));
        Assert.That(_drop.Connections, Is.EqualTo(2), "a failed connection is not used again");
        Assert.That(_waits, Is.EqualTo(new[] { TimeSpan.FromSeconds(5) }));
        Assert.That(result.Files, Has.Count.EqualTo(4));
        AssertTheServerHasThePackage();
    }

    [Test]
    public async Task RetriesAreCountedAgainWhileTheFileMovesOn()
    {
        _drop.DropAfter = 100_000;
        _drop.DropTimes = 8; // more than the 3 retries, each 100 kB further on
        await Uploader().UploadAsync(_package);
        Assert.That(_waits, Has.Count.EqualTo(8));
        Assert.That(_waits.Skip(1), Is.All.EqualTo(TimeSpan.FromSeconds(5)), "the wait starts over too");
        AssertTheServerHasThePackage();
    }

    [Test]
    public void AServerThatTakesNothingIsGivenUpOn()
    {
        _drop.DropAfter = 0;
        _drop.DropTimes = int.MaxValue;
        var e = Assert.ThrowsAsync<HttpRequestException>(async () => await Uploader().UploadAsync(_package));
        Assert.That(ServiceFailure.IsTransient(e), Is.True);
        Assert.That(_waits, Is.EqualTo(new[] { 5, 20, 60 }.Select(s => TimeSpan.FromSeconds(s))));
    }

    [Test]
    public void AServerThatGoesDownAfterTheFileMovedOnIsGivenUpOn()
    {
        _drop.DropAfter = 300_000;
        _drop.DropTimes = 2;
        _drop.BeforeStore = () =>
        {
            if (_drop.Files.TryGetValue("run1.raw", out byte[] held) && held.Length == 300_000)
                _drop.ConnectAlways = () => new MassiveFtpTransportException("The FTP connection failed: refused", null);
        };
        using var tooLong = new CancellationTokenSource(TimeSpan.FromSeconds(30));
        var e = Assert.ThrowsAsync<HttpRequestException>(async () => await Uploader().UploadAsync(_package, null, tooLong.Token));
        Assert.That(ServiceFailure.IsTransient(e), Is.True);
        Assert.That(_drop.Connections, Is.InRange(4, 6), "not retried for ever on the strength of the last move");
    }

    [Test]
    public async Task AFailedConnectionIsRetried()
    {
        _drop.ConnectFailures.Enqueue(() => new MassiveFtpTransportException("The FTP connection failed: timed out", null));
        _drop.ConnectFailures.Enqueue(() => new MassiveFtpReplyException(421, "Too many connections."));
        await Uploader().UploadAsync(_package);
        Assert.That(_waits, Is.EqualTo(new[] { TimeSpan.FromSeconds(5), TimeSpan.FromSeconds(20) }));
        AssertTheServerHasThePackage();
    }

    [Test]
    public void ASilentServerIsAnOutageNotACancellation()
    {
        _drop.OnWrite = token => Task.Delay(Timeout.Infinite, token);
        var e = Assert.ThrowsAsync<HttpRequestException>(async () => await Uploader(retries: 0, stall: TimeSpan.FromMilliseconds(200)).UploadAsync(_package));
        Assert.That(ServiceFailure.IsTransient(e), Is.True);
        Assert.That(e.Message, Does.Contain("took nothing of 'yeast.fasta'"));
    }

    [Test]
    public async Task AFileTheServerAcceptedButDoesNotHoldIsSentAgainFromTheStart()
    {
        int kept = 0;
        _drop.Keeps = (name, bytes) => name == "run1.raw" && kept++ == 0 ? bytes[..999_000] : bytes;
        await Uploader().UploadAsync(_package);
        Assert.That(_drop.Log.Where(l => l.StartsWith("STOR run1.raw")), Is.EqualTo(new[] { "STOR run1.raw @0", "STOR run1.raw @0" }));
        AssertTheServerHasThePackage();

        _drop = new Drop { Keeps = (_, bytes) => bytes[..(bytes.Length / 2)] };
        File.Delete(RecordPath);
        var e = Assert.ThrowsAsync<HttpRequestException>(async () => await Uploader().UploadAsync(_package));
        Assert.That(e.Message, Does.Contain("holds 5 of its 11 bytes"));
        Assert.That(ServiceFailure.IsTransient(e), Is.True);
    }

    [Test]
    public async Task AFileWhoseAcceptanceWasNeverHeardIsAskedAboutNotSentAgain()
    {
        // A home router can drop the idle control connection during a transfer of hours: the server has the whole file,
        // and its 226 goes nowhere.
        _drop.LoseClosingName = "run1.raw";
        _drop.LoseClosingOf = 1;
        PrideDepositUploadResult result = await Uploader().UploadAsync(_package);
        Assert.That(_drop.Log.Where(l => l.StartsWith("STOR run1.raw")), Is.EqualTo(new[] { "STOR run1.raw @0", "STOR run1.raw @999999" }));
        Assert.That(result.Files.Single(f => f.Name == "run1.raw").BytesSent, Is.EqualTo(1_000_001));
        AssertTheServerHasThePackage();
    }

    // ---- refusals ----------------------------------------------------------------------------------------------------

    [TestCase(552, false)] // storage full: waiting 85 s will not help
    [TestCase(553, false)]
    [TestCase(452, true)]
    [TestCase(426, true)]
    public void AClosingReplyDecidesWhetherToTryAgain(int code, bool transient)
    {
        _drop.Closing = new MassiveFtpReply(code, "No.");
        Exception e = Assert.CatchAsync(async () => await Uploader().UploadAsync(_package));
        Assert.That(e, transient ? Is.InstanceOf<HttpRequestException>() : Is.InstanceOf<MzLibException>());
        Assert.That(ServiceFailure.IsTransient(e), Is.EqualTo(transient));
        // The first try moved the file on, so the retries are counted from the second.
        Assert.That(_waits.Select(w => w.TotalSeconds), Is.EqualTo(transient ? new double[] { 5, 5, 20, 60 } : Array.Empty<double>()));
        Assert.That(e!.Message, Does.Contain(code.ToString()).And.Contain("'yeast.fasta'"));
    }

    [Test]
    public void ADeletedTicketIsNotRetried()
    {
        _drop.FolderPath = "/gone";
        var e = Assert.ThrowsAsync<MzLibException>(async () => await Uploader().UploadAsync(_package));
        Assert.That(e.Message, Does.Contain("Deleting a ticket"));
        Assert.That(_drop.Log, Is.EqualTo(new[] { "CONNECT", "CWD /" + Folder, "CLOSE" }));
    }

    [Test]
    public void ARefusedLoginOrCertificateIsNotRetried()
    {
        _drop.ConnectAlways = () => new MassiveFtpReplyException(530, "Login incorrect.");
        Assert.That(Assert.ThrowsAsync<MzLibException>(async () => await Uploader().UploadAsync(_package)).Message, Does.Contain("refused the login"));
        _drop.ConnectAlways = () => new AuthenticationException("The FTP server's TLS was refused: RemoteCertificateNameMismatch");
        Assert.That(Assert.ThrowsAsync<MzLibException>(async () => await Uploader().UploadAsync(_package)).Message, Does.Contain("TLS"));
        Assert.That(_drop.Connections, Is.EqualTo(2));
    }

    [Test]
    public void ASizeThatIsNotOneIsABrokenContract()
    {
        _drop.Answer = c => c.StartsWith("SIZE") ? new MassiveFtpReply(213, "lots") : null;
        Assert.That(Assert.ThrowsAsync<MzLibException>(async () => await Uploader().UploadAsync(_package)).Message, Does.Contain("not a size"));
        _drop.Answer = c => c.StartsWith("SIZE") ? new MassiveFtpReply(450, "Busy.") : null;
        Assert.ThrowsAsync<HttpRequestException>(async () => await Uploader().UploadAsync(_package));
        _drop.Answer = c => c.StartsWith("CWD") ? new MassiveFtpReply(421, "Timeout.") : null;
        Assert.ThrowsAsync<HttpRequestException>(async () => await Uploader().UploadAsync(_package));
    }

    [Test]
    public void AFailureToReadAPackageFileIsTheCallersDiskNotAnOutage()
    {
        _drop.OnWrite = _ => throw new IOException("the local disk");
        var e = Assert.ThrowsAsync<IOException>(async () => await Uploader().UploadAsync(_package));
        Assert.That(e.Message, Is.EqualTo("the local disk"));
        Assert.That(_waits, Is.Empty);
    }

    [Test]
    public void AFileThatChangesDuringTheUploadIsRefused()
    {
        _drop.OnWrite = _ => { File.AppendAllText(Path.Combine(_package, "run1.raw"), "more"); return Task.CompletedTask; };
        Assert.That(Assert.ThrowsAsync<MzLibException>(async () => await Uploader().UploadAsync(_package)).Message, Does.Contain("'run1.raw' changed"));
    }

    // ---- the package, before anything is sent ------------------------------------------------------------------------

    [TestCase("no checksums", "checksum.txt")]
    [TestCase("a changed file", "'run1.raw' does not have the SHA-1")]
    [TestCase("a file not listed", "does not list 'extra.mgf'")]
    [TestCase("a file missing", "'yeast.fasta', which is not in the folder")]
    [TestCase("a folder", "'run2.d' is a folder")]
    public void AFolderThatIsNotAWholePackageIsRefusedBeforeConnecting(string what, string says)
    {
        switch (what)
        {
            case "no checksums": File.Delete(Path.Combine(_package, "checksum.txt")); break;
            case "a changed file": File.WriteAllBytes(Path.Combine(_package, "run1.raw"), Bytes(1_000_000, 5)); break;
            case "a file not listed": File.WriteAllText(Path.Combine(_package, "extra.mgf"), "x"); break;
            case "a file missing": File.Delete(Path.Combine(_package, "yeast.fasta")); break;
            case "a folder": Directory.CreateDirectory(Path.Combine(_package, "run2.d")); break;
        }
        var e = Assert.ThrowsAsync<ArgumentException>(async () => await Uploader().UploadAsync(_package));
        Assert.That(e.Message, Does.Contain(says));
        Assert.That(_drop.Connections, Is.EqualTo(0));
        Assert.That(File.Exists(RecordPath), Is.False);
    }

    [Test]
    public void NoPackageIsRefused()
    {
        Assert.ThrowsAsync<DirectoryNotFoundException>(async () => await Uploader().UploadAsync(Path.Combine(_work, "nowhere")));
        Assert.ThrowsAsync<ArgumentException>(async () => await Uploader().UploadAsync(" "));
        Assert.Throws<ArgumentNullException>(() => _ = new PrideDepositUploader(null));
    }

    [Test]
    public async Task APackageThatBreaksOnlyPridesRulesIsStillSent()
    {
        // A GPTMD search's XML database leaves the deposit with no FASTA, which PRIDE's generic profile calls an error.
        File.Delete(Path.Combine(_package, "yeast.fasta"));
        WriteChecksums();
        Assert.That(PrideSubmissionCheck.Check(_package).HasErrors, Is.True);
        await Uploader().UploadAsync(_package);
        AssertTheServerHasThePackage();
    }

    // ---- the login ---------------------------------------------------------------------------------------------------

    [TestCase("")]
    [TestCase(null)]
    [TestCase("/")]
    [TestCase("..")]
    [TestCase("/..")]
    [TestCase("a/b")]
    [TestCase("/nfs/ftp/private/drop//ticket")]
    [TestCase("ticket\r\nDELE x")]
    [TestCase("tic ket")]
    public void AFolderThatIsNotOneTicketsFolderIsRefused(string folder)
    {
        var e = Assert.Throws<ArgumentException>(() => Login(folder));
        if (!string.IsNullOrEmpty(folder) && folder.Length > 3) Assert.That(e!.Message, Does.Not.Contain(folder));
    }

    [TestCase("/" + Folder)]
    [TestCase(Folder)]
    [TestCase("  /" + Folder + "/ \r\n")] // as pasted from the email
    public void AFoldersSlashesAndSurroundingSpaceDoNotMatter(string folder) =>
        Assert.That(Login(folder).FolderName, Is.EqualTo(Folder));

    [Test]
    public void ALoginThatCouldNotBeSentIsRefusedWithoutRepeatingIt()
    {
        Assert.Multiple(() =>
        {
            Assert.That(Assert.Throws<ArgumentException>(() => _ = new PrideDepositLogin(User, Password + "\n", Folder))!.Message,
                Does.Contain("password").And.Not.Contain(Password));
            Assert.That(Assert.Throws<ArgumentException>(() => _ = new PrideDepositLogin("pride\r\ndrop", Password, Folder))!.Message, Does.Contain("user name"));
            Assert.Throws<ArgumentException>(() => _ = new PrideDepositLogin(" ", Password, Folder));
            Assert.Throws<ArgumentException>(() => _ = new PrideDepositLogin(User, null, Folder));
            Assert.Throws<ArgumentException>(() => _ = new PrideDepositLogin(User, Password, Folder, "not a host"));
            Assert.Throws<ArgumentException>(() => _ = new PrideDepositLogin(User, Password, Folder, ""));
            Assert.Throws<ArgumentException>(() => _ = new PrideDepositLogin(User, Password, Folder, Host, 0));
            var standard = new PrideDepositLogin(User, Password, Folder);
            Assert.That((standard.Host, standard.Port), Is.EqualTo(("ftp-private.ebi.ac.uk", 21)));
        });
    }

    private static readonly string[] Secrets = { Host, User, Password, Folder };

    private static void AssertNamesNothingOfTheLogin(string text, string where)
    {
        foreach (string secret in Secrets)
            Assert.That(text, Does.Not.Contain(secret).IgnoreCase, where);
    }

    [Test]
    public void ALoginCannotBeReadBackOrPrinted()
    {
        AssertNamesNothingOfTheLogin(Login().ToString(), "ToString");
        Assert.That(typeof(PrideDepositLogin).GetProperties(), Is.Empty, "no public property");
        AssertNamesNothingOfTheLogin(Newtonsoft.Json.JsonConvert.SerializeObject(Login()), "serialized");
    }

    [Test]
    public async Task NoFailureNamesTheServerTheAccountThePasswordOrTheFolder()
    {
        // Every reply and socket error here repeats the whole login, as a server may.
        string echo = $"user {User} pass {Password} in /{Folder} on {Host.ToUpperInvariant()}:21";
        var failures = new Dictionary<string, Action<Drop>>
        {
            ["connect: transport"] = d => d.ConnectAlways = () => new MassiveFtpTransportException(echo, new IOException(echo)),
            ["connect: login"] = d => d.ConnectAlways = () => new MassiveFtpReplyException(530, echo, new IOException(echo)),
            ["connect: busy"] = d => d.ConnectAlways = () => new MassiveFtpReplyException(421, echo),
            ["connect: refused"] = d => d.ConnectAlways = () => new MassiveFtpReplyException(500, echo),
            ["connect: TLS"] = d => d.ConnectAlways = () => new AuthenticationException(echo, new IOException(echo)),
            ["folder gone"] = d => d.Answer = c => c.StartsWith("CWD") ? new MassiveFtpReply(550, echo) : null,
            ["folder refused"] = d => d.Answer = c => c.StartsWith("CWD") ? new MassiveFtpReply(501, echo) : null,
            ["size: busy"] = d => d.Answer = c => c.StartsWith("SIZE") ? new MassiveFtpReply(450, echo) : null,
            ["size: refused"] = d => d.Answer = c => c.StartsWith("SIZE") ? new MassiveFtpReply(500, echo) : null,
            ["size: unreadable"] = d => d.Answer = c => c.StartsWith("SIZE") ? new MassiveFtpReply(213, echo) : null,
            ["store: full"] = d => d.Closing = new MassiveFtpReply(552, echo),
            ["store: busy"] = d => d.Closing = new MassiveFtpReply(452, echo),
            ["store: transport"] = d => d.BeforeStore = () => throw new MassiveFtpTransportException(echo, new IOException(echo)),
            ["store: TLS"] = d => d.BeforeStore = () => throw new AuthenticationException(echo),
            ["store: stalled"] = d => d.OnWrite = token => Task.Delay(Timeout.Infinite, token),
            ["store: cut short"] = d => d.Keeps = (_, _) => Array.Empty<byte>(),
        };
        foreach ((string what, Action<Drop> fail) in failures)
        {
            _drop = new Drop();
            fail(_drop);
            Exception e = Assert.CatchAsync(async () => await Uploader(stall: TimeSpan.FromMilliseconds(50)).UploadAsync(_package), what);
            Assert.That(e, Is.InstanceOf<HttpRequestException>().Or.InstanceOf<MzLibException>(), what);
            AssertNamesNothingOfTheLogin(e!.ToString(), what);
            Assert.That(e.InnerException, Is.Null, what + ": ToString would print it");
        }

        _drop = new Drop();
        await Uploader().UploadAsync(_package);
        AssertNamesNothingOfTheLogin(File.ReadAllText(RecordPath), "the record beside the package");
    }
}

/// <summary>
/// The FluentFTP side of <see cref="PrideDepositUploader"/>: a local FTPS server, with TLS on both connections, that answers
/// in the words PRIDE's server used in the trials.
/// </summary>
[TestFixture]
[ExcludeFromCodeCoverage]
public class PrideDropConnectionTests
{
    private static X509Certificate2 _certificate;
    private string _work;
    private string _package;

    [OneTimeSetUp]
    public static void MakeACertificate()
    {
        using RSA rsa = RSA.Create(2048);
        var request = new CertificateRequest("CN=localhost", rsa, HashAlgorithmName.SHA256, RSASignaturePadding.Pkcs1);
        using X509Certificate2 ephemeral = request.CreateSelfSigned(DateTimeOffset.UtcNow.AddDays(-1), DateTimeOffset.UtcNow.AddDays(1));
        _certificate = X509CertificateLoader.LoadPkcs12(ephemeral.Export(X509ContentType.Pfx), null);
    }

    [OneTimeTearDown]
    public static void DropTheCertificate() => _certificate?.Dispose();

    [SetUp]
    public void SetUp()
    {
        _work = Path.Combine(TestContext.CurrentContext.WorkDirectory, "PrideDrop", Guid.NewGuid().ToString("N"));
        _package = Path.Combine(_work, "package");
        Directory.CreateDirectory(_package);
    }

    [TearDown]
    public void TearDown()
    {
        if (Directory.Exists(_work)) Directory.Delete(_work, recursive: true);
    }

    /// <summary>A small FTPS server with one folder, "/ticket", that keeps what it is sent.</summary>
    private sealed class Server : IDisposable
    {
        private readonly TcpListener _listener = new(IPAddress.Loopback, 0);
        private readonly CancellationTokenSource _stop = new();

        public readonly ConcurrentDictionary<string, byte[]> Files = new(StringComparer.Ordinal);
        public readonly ConcurrentQueue<string> Commands = new();
        public bool Tls = true;

        /// <summary>Whether the server says it takes UTF-8 names. PRIDE's does; vsftpd as it is installed does not, and takes them.</summary>
        public bool SaysUtf8 = true;
        public string Login = "230 Login successful.";
        public string Listed = "226 Directory send OK.";

        /// <summary>The reply that ends a transfer; null is a server that says nothing more.</summary>
        public string Closing = "226 Transfer complete.";

        /// <summary>The server stops a transfer after this many bytes, and says <see cref="Stopped"/>; -1 takes nothing and stays silent.</summary>
        public int? StopAfter;
        public string Stopped = "426 Failure reading network stream.";

        public Server() { _listener.Start(); _ = AcceptAsync(); }

        public int Port => ((IPEndPoint)_listener.LocalEndpoint).Port;

        private async Task AcceptAsync()
        {
            try
            {
                while (true)
                {
                    TcpClient client = await _listener.AcceptTcpClientAsync(_stop.Token);
                    _ = Task.Run(async () =>
                    {
                        using (client)
                        {
                            try { await ServeAsync(client.GetStream()); }
                            catch (Exception) { /* the client hanging up mid-command is what several tests expect */ }
                        }
                    });
                }
            }
            catch (Exception) { /* stopped */ }
        }

        private async Task ServeAsync(Stream control)
        {
            TcpListener passive = null;
            long offset = 0;
            bool inFolder = false;
            async Task Say(string line) => await control.WriteAsync(Encoding.UTF8.GetBytes(line + "\r\n"));
            async Task<Stream> DataAsync(TcpClient client)
            {
                var tls = new SslStream(client.GetStream());
                await tls.AuthenticateAsServerAsync(_certificate);
                return tls;
            }

            await Say("220 Welcome to the test drop");
            while (true)
            {
                string line = await ReadLineAsync(control);
                if (line.Length == 0) return;
                Commands.Enqueue(line);
                string verb = line.Split(' ')[0].ToUpperInvariant(), argument = line[Math.Min(line.Length, verb.Length + 1)..];
                switch (verb)
                {
                    case "AUTH" when Tls:
                        await Say("234 Proceed with negotiation.");
                        var secured = new SslStream(control);
                        await secured.AuthenticateAsServerAsync(_certificate);
                        control = secured;
                        break;
                    case "USER": await Say("331 Please specify the password."); break;
                    case "PASS": await Say(Login); break;
                    case "PBSZ": await Say("200 PBSZ set to 0."); break;
                    case "PROT": await Say("200 PROT now Private."); break;
                    case "FEAT": await Say($"211-Features:\r\n EPSV\r\n MDTM\r\n PASV\r\n REST STREAM\r\n SIZE\r\n{(SaysUtf8 ? " UTF8\r\n" : "")}211 End"); break;
                    case "OPTS": await Say(SaysUtf8 ? "200 Always in UTF8 mode." : "501 Option not understood."); break;
                    case "SYST": await Say("215 UNIX Type: L8"); break;
                    case "TYPE": await Say("200 Switching to Binary mode."); break;
                    case "PWD": await Say("257 \"/\" is the current directory"); break;
                    case "CWD":
                        inFolder = argument == "/ticket";
                        await Say(inFolder ? "250 Directory successfully changed." : "550 Failed to change directory.");
                        break;
                    case "SIZE": await Say(Files.TryGetValue(argument, out byte[] sized) ? $"213 {sized.Length}" : "550 Could not get file size."); break;
                    case "REST": offset = long.Parse(argument); await Say($"350 Restart position accepted ({offset})."); break;
                    case "EPSV":
                        passive?.Stop();
                        passive = new TcpListener(IPAddress.Loopback, 0);
                        passive.Start();
                        await Say($"229 Entering Extended Passive Mode (|||{((IPEndPoint)passive.LocalEndpoint).Port}|)");
                        break;
                    case "NLST":
                    {
                        using TcpClient client = await passive!.AcceptTcpClientAsync();
                        await Say("150 Here comes the directory listing.");
                        await using (Stream data = await DataAsync(client))
                            await data.WriteAsync(Encoding.UTF8.GetBytes(string.Concat(Files.Keys.Select(n => n + "\r\n"))));
                        if (Listed != null) await Say(Listed);
                        break;
                    }
                    case "STOR" when !inFolder: await Say("553 Could not create file."); break;
                    case "STOR":
                    {
                        using TcpClient client = await passive!.AcceptTcpClientAsync();
                        await Say("150 Ok to send data.");
                        using var held = new MemoryStream();
                        if (offset > 0) held.Write(Files[argument].AsSpan(0, (int)offset));
                        offset = 0;
                        Stream data = await DataAsync(client);
                        if (StopAfter == -1) await Task.Delay(Timeout.Infinite, _stop.Token);
                        var buffer = new byte[1 << 16];
                        int read;
                        long taken = 0;
                        bool stopped = false;
                        while ((read = await data.ReadAsync(buffer)) > 0)
                        {
                            held.Write(buffer, 0, read);
                            taken += read;
                            if (taken >= StopAfter)
                            {
                                stopped = true;
                                client.Client.LingerState = new LingerOption(true, 0);
                                break;
                            }
                        }
                        Files[argument] = held.ToArray();
                        client.Close();
                        if ((stopped ? Stopped : Closing) is string reply) await Say(reply);
                        break;
                    }
                    default: await Say("500 Unknown command."); break;
                }
            }
        }

        private static async Task<string> ReadLineAsync(Stream stream)
        {
            var line = new List<byte>();
            byte[] one = new byte[1];
            while (await stream.ReadAsync(one) == 1 && one[0] != '\n')
                if (one[0] != '\r') line.Add(one[0]);
            return Encoding.UTF8.GetString(line.ToArray());
        }

        public void Dispose() { _stop.Cancel(); _listener.Stop(); }
    }

    private static PrideDepositLogin Login(Server server, string folder = "ticket") => new("account", "secret", folder, "127.0.0.1", server.Port);

    /// <summary>The uploader over the real connection. Only the certificate check differs: it knows the test server's.</summary>
    private static PrideDepositUploader Uploader(Server server, string folder = "ticket", TimeSpan? stall = null, TimeSpan? command = null)
    {
        PrideDepositLogin login = Login(server, folder);
        return new PrideDepositUploader(login, token =>
        {
            PrideDropConnection.Client client = PrideDropConnection.CreateClient(login, command ?? TimeSpan.FromSeconds(10));
            client.ValidateCertificate += (_, e) => e.Accept = e.Certificate.GetCertHashString() == _certificate.GetCertHashString();
            return PrideDropConnection.ConnectAsync(client, token);
        })
        {
            MaxRetries = 0, StallTimeout = stall ?? TimeSpan.FromSeconds(20),
        };
    }

    private void WritePackage(params (string Name, byte[] Content)[] files)
    {
        foreach ((string name, byte[] content) in files) File.WriteAllBytes(Path.Combine(_package, name), content);
        File.WriteAllText(Path.Combine(_package, "checksum.txt"),
            string.Concat(files.Select(f => f.Name + "\t" + PrideSubmissionCheck.Sha1Hex(Path.Combine(_package, f.Name)) + "\n")));
    }

    private static byte[] Bytes(int length)
    {
        var bytes = new byte[length];
        new Random(4).NextBytes(bytes);
        return bytes;
    }

    private void AssertTheServerHasThePackage(Server server)
    {
        foreach (string path in Directory.GetFiles(_package))
            Assert.That(server.Files.GetValueOrDefault(Path.GetFileName(path))?.AsSpan().SequenceEqual(File.ReadAllBytes(path)), Is.True, Path.GetFileName(path));
    }

    [TestCase(true)]
    [TestCase(false)]
    public async Task APackageGoesUpOverTlsAndIsCarriedOnWithRest(bool serverSaysUtf8)
    {
        using var server = new Server { SaysUtf8 = serverSaysUtf8 };
        // Names FluentFTP's own upload methods would store under another: "%20" decoded, ";" dropped.
        WritePackage(("run1.raw", Bytes(3_000_000)), ("a%20b;c.mgf", Bytes(10)), ("größe.mgf", Bytes(20)));
        server.StopAfter = 1_000_000;
        Assert.ThrowsAsync<HttpRequestException>(async () => await Uploader(server).UploadAsync(_package));
        int held = server.Files["run1.raw"].Length;
        Assert.That(held, Is.InRange(1_000_000, 2_999_999));

        server.StopAfter = null;
        server.Files["stray.txt"] = Bytes(1);
        PrideDepositUploadResult result = await Uploader(server).UploadAsync(_package);

        AssertTheServerHasThePackage(server);
        Assert.That(result.OtherFiles, Is.EqualTo(new[] { "stray.txt" }));
        string[] commands = server.Commands.ToArray();
        Assert.That(commands[0], Is.EqualTo("AUTH TLS"), "nothing is sent before TLS");
        Assert.That(commands, Does.Contain("PROT P").And.Contain("TYPE I").And.Contain("STOR a%20b;c.mgf"));
        int rest = Array.IndexOf(commands, $"REST {held}");
        Assert.That(rest, Is.GreaterThan(0));
        Assert.That(commands[rest + 1], Is.EqualTo("STOR run1.raw"), "REST counts for the very next command");
        Assert.That(commands.Where(c => c.StartsWith("LIST") || c.StartsWith("DELE") || c.StartsWith("MLSD") || c.StartsWith("APPE")), Is.Empty);
    }

    [TestCase("552 Insufficient storage.", typeof(MzLibException))]
    [TestCase("452 Insufficient storage.", typeof(HttpRequestException))]
    [TestCase(null, typeof(HttpRequestException))]
    public void AfterTheWholeFileTheClosingReplyDecides(string closing, Type expected)
    {
        using var server = new Server { Closing = closing };
        WritePackage(("a.mgf", Bytes(10)));
        Exception e = Assert.CatchAsync(async () => await Uploader(server, command: TimeSpan.FromSeconds(2)).UploadAsync(_package));
        Assert.That(e, Is.TypeOf(expected), e?.ToString());
        Assert.That(e!.Message, Does.Contain(closing?[..3] ?? "Timed out"));
    }

    [TestCase("550 Permission denied.", typeof(MzLibException))]
    [TestCase("426 Failure writing network stream.", typeof(HttpRequestException))]
    [TestCase(null, typeof(HttpRequestException))]
    public void AListingThatWasNotWholeIsNotTakenForOne(string listed, Type expected)
    {
        // FluentFTP returns the names it has read, or none, with no exception.
        using var server = new Server { Listed = listed };
        server.Files["stray.txt"] = Bytes(1);
        WritePackage(("a.mgf", Bytes(10)));
        Exception e = Assert.CatchAsync(async () => await Uploader(server, command: TimeSpan.FromSeconds(2)).UploadAsync(_package));
        Assert.That(e, Is.TypeOf(expected), e?.ToString());
        Assert.That(server.Files.Keys, Is.EqualTo(new[] { "stray.txt" }), "nothing was sent");
    }

    [Test]
    public void AServerThatStopsATransferIsAskedWhy()
    {
        // All the client's write sees is a broken connection; the reason is on the control connection.
        using var server = new Server { StopAfter = 100_000, Stopped = "552 Insufficient storage." };
        WritePackage(("run1.raw", Bytes(20_000_000)));
        var e = Assert.ThrowsAsync<MzLibException>(async () => await Uploader(server).UploadAsync(_package));
        Assert.That(e.Message, Does.Contain("552").And.Contain("'run1.raw'"));
    }

    [Test]
    public void AServerThatStopsReadingDoesNotHangTheUpload()
    {
        using var server = new Server { StopAfter = -1 };
        WritePackage(("run1.raw", Bytes(50_000_000)));
        Task upload = Uploader(server, stall: TimeSpan.FromSeconds(1)).UploadAsync(_package);
        Assert.That(Task.WaitAny(new[] { upload }, TimeSpan.FromSeconds(40)), Is.EqualTo(0), "the stalled upload never returned");
        Assert.That(upload.Exception?.InnerException, Is.InstanceOf<HttpRequestException>().With.Message.Contains("took nothing"));
    }

    [Test]
    public void TheLoginIsNotSentToAServerWhoseCertificateFails()
    {
        // The uploader as callers get it, with no test certificate known to it.
        using var server = new Server();
        WritePackage(("a.mgf", Bytes(10)));
        var e = Assert.ThrowsAsync<MzLibException>(async () => await new PrideDepositUploader(Login(server)).UploadAsync(_package));
        Assert.That(e.Message, Does.Contain("TLS"));
        Assert.That(server.Commands, Is.EqualTo(new[] { "AUTH TLS" }));
    }

    [Test]
    public void TheLoginIsNotSentToAServerWithoutTls()
    {
        using var server = new Server { Tls = false };
        WritePackage(("a.mgf", Bytes(10)));
        Assert.ThrowsAsync<MzLibException>(async () => await Uploader(server).UploadAsync(_package));
        Assert.That(server.Commands.Where(c => c.StartsWith("USER") || c.StartsWith("PASS")), Is.Empty);
    }

    [Test]
    public void ARefusedLoginAndAMissingFolderSaySo()
    {
        WritePackage(("a.mgf", Bytes(10)));
        using (var server = new Server { Login = "530 Login incorrect." })
            Assert.That(Assert.ThrowsAsync<MzLibException>(async () => await Uploader(server).UploadAsync(_package)).Message, Does.Contain("refused the login"));
        using (var server = new Server())
        {
            Assert.That(Assert.ThrowsAsync<MzLibException>(async () => await Uploader(server, "deleted").UploadAsync(_package)).Message, Does.Contain("Deleting a ticket"));
            Assert.That(server.Files, Is.Empty);
        }
    }

    [Test]
    public void TheClientNeverReconnectsOnItsOwnAndAcceptsOnlyACleanCertificate()
    {
        using var server = new Server();
        using PrideDropConnection.Client client = PrideDropConnection.CreateClient(Login(server), TimeSpan.FromSeconds(100));
        Assert.Multiple(() =>
        {
            Assert.That(client.Config.SelfConnectMode, Is.EqualTo(FluentFTP.FtpSelfConnectMode.Never));
            Assert.That(client.Config.EncryptionMode, Is.EqualTo(FluentFTP.FtpEncryptionMode.Explicit));
            Assert.That(client.Config.DataConnectionEncryption, Is.True);
            Assert.That(client.Config.ValidateAnyCertificate, Is.False);
            Assert.That(client.ValidateCertificateHandlerExists, Is.True);
            Assert.That(client.Config.LogPassword || client.Config.LogUserName || client.Config.LogHost, Is.False);
        });
    }

    [Test]
    public async Task TheWriteStreamOnlyWrites()
    {
        var kept = new MemoryStream();
        var stream = new PrideDropWriteStream(kept);
        stream.Write(new byte[] { 0, 1, 2 }, 1, 2);
        await stream.WriteAsync(new byte[] { 3, 4 }, 0, 1, CancellationToken.None);
        stream.Flush();
        kept.Dispose();
        Assert.Multiple(() =>
        {
            Assert.That(kept.ToArray(), Is.EqualTo(new byte[] { 1, 2, 3 }));
            Assert.That(stream.CanWrite && !stream.CanRead && !stream.CanSeek, Is.True);
            Assert.Throws<MassiveFtpTransportException>(() => stream.Write(new byte[1], 0, 1), "a write to a closed connection");
            Assert.Throws<NotSupportedException>(() => _ = stream.Length);
            Assert.Throws<NotSupportedException>(() => _ = stream.Position);
            Assert.Throws<NotSupportedException>(() => stream.Position = 1);
            Assert.Throws<NotSupportedException>(() => stream.Seek(0, SeekOrigin.Begin));
            Assert.Throws<NotSupportedException>(() => stream.SetLength(1));
            Assert.Throws<NotSupportedException>(() => _ = stream.Read(new byte[1], 0, 1));
        });
    }
}
