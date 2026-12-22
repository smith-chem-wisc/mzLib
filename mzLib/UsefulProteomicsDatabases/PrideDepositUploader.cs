using System;
using System.Collections.Generic;
using System.Globalization;
using System.IO;
using System.Linq;
using System.Net.Http;
using System.Security.Authentication;
using System.Threading;
using System.Threading.Tasks;
using MzLibUtil;

namespace UsefulProteomicsDatabases
{
    /// <summary>
    /// Uploads a PRIDE deposit (the folder <c>Readers.PrideDepositPackage.Build</c> makes) to a submission ticket's folder
    /// on PRIDE's FTP server, over explicit FTPS. The user then finishes the submission in PRIDE's portal.
    /// </summary>
    /// <remarks>
    /// <para><b>What is sent:</b> every file of the folder, smallest first and <c>checksum.txt</c> last. Before connecting,
    /// the folder is checked to be flat and to hold exactly the files its <c>checksum.txt</c> lists, with their SHA-1s.
    /// PRIDE's own rules are not applied again: <see cref="PrideSubmissionCheck"/> reports on those, and a deposit may go
    /// ahead with one of them broken.</para>
    /// <para><b>Stopping and carrying on:</b> PRIDE's server took about 0.4 MB/s in three trials (2026-11-17 and 11-18), so a
    /// 10 GB deposit takes hours. A call that was cancelled, or failed, is carried on by calling again with the same folder
    /// and login: files already there are not sent again, and one cut short continues where the server has it. That is
    /// decided from a record kept beside the package ("&lt;package&gt;.upload"), by content and not by size, so a package
    /// that was built again is sent again.</para>
    /// <para><b>Failures</b> follow the download clients' contract:
    /// <list type="bullet">
    /// <item>an outage (no answer, a dropped or stalled connection, a 4xx FTP reply) is an <see cref="HttpRequestException"/>,
    /// even over FTP. It is retried after 5, 20 and 60 s, and the count starts again whenever the server has more of the
    /// file than at the last try. Once the retries are spent, <see cref="ServiceFailure.IsTransient"/> says so;</item>
    /// <item>PRIDE's server refusing (the login, a folder that is not there, a 5xx reply such as 552, storage full), or a
    /// certificate that fails validation, is an <see cref="MzLibException"/>, never retried.</item>
    /// </list>
    /// No message carries the server's name, the account, the password or the folder: the server's own words are kept, with
    /// those replaced by "***", and no inner exception is attached.</para>
    /// </remarks>
    public sealed class PrideDepositUploader
    {
        private const string Server = "PRIDE's submission server";
        private const int BufferSize = 1 << 18;

        private readonly PrideDepositLogin _login;
        private readonly Func<CancellationToken, Task<IPrideDropConnection>> _connect;

        /// <summary>Creates an uploader for one submission ticket.</summary>
        /// <param name="login">The login PRIDE emailed for the ticket. Must not be null.</param>
        public PrideDepositUploader(PrideDepositLogin login)
            : this(login, null)
        {
        }

        /// <summary>Creates an uploader whose connections come from <paramref name="connect"/>: the offline tests' seam.</summary>
        internal PrideDepositUploader(PrideDepositLogin login, Func<CancellationToken, Task<IPrideDropConnection>> connect)
        {
            _login = login ?? throw new ArgumentNullException(nameof(login));
            // Read when the connection is made, not now: an object initializer runs after this constructor.
            _connect = connect ?? (token => PrideDropConnection.ConnectAsync(_login, CommandTimeout, token));
        }

        /// <summary>
        /// How long the server may take no bytes before the transfer is abandoned and retried (two minutes, as for
        /// downloads). It bounds silence, not duration.
        /// </summary>
        public TimeSpan StallTimeout { get; init; } = TimeSpan.FromMinutes(2);

        /// <summary>How long a command's reply, or a connection, may take. 100 s, as for MassIVE.</summary>
        internal TimeSpan CommandTimeout { get; init; } = TimeSpan.FromSeconds(100);

        /// <summary>How many times in a row a transient failure is retried while the file does not move on.</summary>
        internal int MaxRetries { get; init; } = DownloadEngine.RetryBackoff.Length;

        /// <summary>Waits out a backoff. Tests replace it to record the schedule instead of sleeping through it.</summary>
        internal Func<TimeSpan, CancellationToken, Task> RetryDelay { get; init; } = Task.Delay;

        /// <summary>One file to send.</summary>
        private sealed record Planned(string Name, string Path, long Length, string Sha1);

        /// <summary>
        /// Uploads the package, or the rest of it, and returns once the server has accepted every file at its full size.
        /// </summary>
        /// <param name="packageFolder">The deposit, as <c>PrideDepositPackage.Build</c> made it.</param>
        /// <param name="progress">Told after every block sent, and for every file already there. May be null.</param>
        /// <param name="cancellationToken">Stops the upload. Calling again carries on from there.</param>
        /// <returns>Each file and how many of its bytes this call sent, and any files in the ticket's folder that the package does not have.</returns>
        /// <exception cref="DirectoryNotFoundException">The package folder does not exist.</exception>
        /// <exception cref="ArgumentException">The folder is not a whole package: it holds a folder, or its files are not the ones <c>checksum.txt</c> lists. Nothing was sent.</exception>
        /// <exception cref="MzLibException">PRIDE's server refused the login, the folder or a file, or its certificate failed validation.</exception>
        /// <exception cref="HttpRequestException">PRIDE's server failed transiently on every attempt.</exception>
        /// <exception cref="IOException">A package file could not be read, the record beside the package could not be written, or another upload of this package is running.</exception>
        /// <exception cref="OperationCanceledException">The upload was cancelled via <paramref name="cancellationToken"/>.</exception>
        public async Task<PrideDepositUploadResult> UploadAsync(string packageFolder,
            IProgress<PrideDepositUploadProgress> progress = null, CancellationToken cancellationToken = default)
        {
            if (string.IsNullOrWhiteSpace(packageFolder))
                throw new ArgumentException("A package folder is required.", nameof(packageFolder));

            // Every file is read through for its SHA-1, which must not hold up a caller's UI thread.
            List<Planned> files = await Task.Run(() => Plan(packageFolder, cancellationToken), cancellationToken).ConfigureAwait(false);
            using PrideUploadRecord record = PrideUploadRecord.Open(packageFolder, _login.DestinationId());
            using var session = new Session(this);

            IReadOnlyList<string> names = null;
            await WithRetryAsync(async () => names = await session.UseAsync(drop => drop.ListNamesAsync(cancellationToken),
                "the listing of the ticket's folder", cancellationToken).ConfigureAwait(false), () => false, cancellationToken).ConfigureAwait(false);

            long total = files.Sum(f => f.Length), before = 0;
            var uploaded = new List<PrideDepositUploadedFile>();
            foreach (Planned file in files)
            {
                long sent = await UploadFileAsync(session, record, file, before, total, progress, cancellationToken).ConfigureAwait(false);
                uploaded.Add(new PrideDepositUploadedFile(file.Name, file.Length, sent));
                before += file.Length;
            }

            var own = files.Select(f => f.Name).ToHashSet(StringComparer.Ordinal);
            return new PrideDepositUploadResult(uploaded, names.Where(n => !own.Contains(n)).ToList());
        }

        /// <summary>Checks that the folder is a whole package, and returns its files in the order they are sent.</summary>
        private static List<Planned> Plan(string packageFolder, CancellationToken cancellationToken)
        {
            PrideSubmissionReport report = PrideSubmissionCheck.Check(packageFolder, null, cancellationToken);
            PrideSubmissionFinding wrong = report.Findings.FirstOrDefault(f => f.RuleId is "mzlib.checksum" or "mzlib.flat_folder");
            if (wrong != null)
                throw new ArgumentException(
                    $"The package is not whole, so nothing was sent: {wrong.Message} Build it again with PrideDepositPackage.Build.", nameof(packageFolder));

            string checksums = Path.Combine(packageFolder, PrideSubmissionCheck.ChecksumFileName);
            Dictionary<string, string> sha1 = File.ReadLines(checksums).Where(l => l.Length > 0).Select(l => l.Split('\t'))
                .ToDictionary(p => p[0], p => p[1].ToLowerInvariant(), StringComparer.Ordinal);
            sha1[PrideSubmissionCheck.ChecksumFileName] = PrideSubmissionCheck.Sha1Hex(checksums, cancellationToken);

            string unsendable = sha1.Keys.FirstOrDefault(n => n.Any(char.IsControl));
            if (unsendable != null)
                throw new ArgumentException("A file name in the package holds a control character, which FTP cannot send.", nameof(packageFolder));

            return sha1.Select(f => (Name: f.Key, Path: Path.Combine(packageFolder, f.Key), Sha1: f.Value))
                .Select(f => new Planned(f.Name, f.Path, new FileInfo(f.Path).Length, f.Sha1))
                .OrderBy(f => f.Name == PrideSubmissionCheck.ChecksumFileName ? 1 : 0).ThenBy(f => f.Length).ThenBy(f => f.Name, StringComparer.Ordinal)
                .ToList();
        }

        /// <summary>Sends one file, or the rest of it, and returns how many bytes that took.</summary>
        private async Task<long> UploadFileAsync(Session session, PrideUploadRecord record, Planned file, long before, long total,
            IProgress<PrideDepositUploadProgress> progress, CancellationToken cancellationToken)
        {
            long sent = 0, furthest = 0;
            bool movedOn = false;
            void Report(long held) => progress?.Report(new PrideDepositUploadProgress(file.Name, held, file.Length, before + held, total));

            async Task<bool> SendAsync(IPrideDropConnection drop)
            {
                long? size = await SizeAsync(drop, file.Name, cancellationToken).ConfigureAwait(false);
                long held = record.BytesHeld(file.Name, file.Sha1, file.Length, size);
                movedOn = held > furthest;
                furthest = Math.Max(furthest, held);

                if (held < file.Length || size != file.Length)
                {
                    if (held == 0)
                        record.Start(file.Name, file.Sha1, size);

                    using (var local = new FileStream(file.Path, FileMode.Open, FileAccess.Read, FileShare.Read))
                    {
                        if (local.Length != file.Length)
                            throw new MzLibException($"'{file.Name}' changed while the package was being uploaded.");
                        local.Position = held;
                        await drop.StoreAsync(file.Name, held, async data =>
                        {
                            var buffer = new byte[BufferSize];
                            int read;
                            while ((read = await local.ReadAsync(buffer.AsMemory(), cancellationToken).ConfigureAwait(false)) > 0)
                            {
                                await WriteUntilStalledAsync(data, buffer.AsMemory(0, read), file.Name, cancellationToken).ConfigureAwait(false);
                                held += read;
                                sent += read;
                                Report(held);
                            }
                        }, cancellationToken).ConfigureAwait(false);
                    }

                    size = await SizeAsync(drop, file.Name, cancellationToken).ConfigureAwait(false);
                    if (size != file.Length)
                    {
                        record.Forget(file.Name); // not to be carried on from: the next attempt sends it all
                        throw new HttpRequestException(
                            $"{Server} accepted '{file.Name}' but holds {size?.ToString(CultureInfo.InvariantCulture) ?? "none"} of its {file.Length} bytes.");
                    }
                }
                record.Finish(file.Name, file.Sha1);
                return true;
            }

            await WithRetryAsync(() =>
            {
                movedOn = false; // also when the attempt never gets as far as the file, because the server is down
                return session.UseAsync(SendAsync, $"the upload of '{file.Name}'", cancellationToken);
            }, () => movedOn, cancellationToken).ConfigureAwait(false);

            Report(file.Length);
            return sent;
        }

        /// <summary>The server's <c>SIZE</c> of a file in the ticket's folder, or null when it has none.</summary>
        private async Task<long?> SizeAsync(IPrideDropConnection drop, string name, CancellationToken cancellationToken)
        {
            MassiveFtpReply reply = await drop.ExecuteAsync("SIZE " + name, cancellationToken).ConfigureAwait(false);
            if (reply.Code == 550)
                return null;
            if (!reply.IsPositive)
                throw new MassiveFtpReplyException(reply.Code, reply.Message);
            if (!long.TryParse(reply.Message.Trim(), NumberStyles.None, CultureInfo.InvariantCulture, out long size))
                throw new MzLibException($"{Server} answered SIZE for '{name}' with something that is not a size: '{_login.Redact(reply.Message)}'.");
            return size;
        }

        /// <summary>Writes one block, giving up when the server takes nothing for <see cref="StallTimeout"/>.</summary>
        private async Task WriteUntilStalledAsync(Stream data, ReadOnlyMemory<byte> block, string name, CancellationToken cancellationToken)
        {
            using var stall = new CancellationTokenSource(StallTimeout);
            using var linked = CancellationTokenSource.CreateLinkedTokenSource(cancellationToken, stall.Token);
            try
            {
                await data.WriteAsync(block, linked.Token).ConfigureAwait(false);
            }
            catch (OperationCanceledException) when (stall.IsCancellationRequested && !cancellationToken.IsCancellationRequested)
            {
                throw new HttpRequestException($"{Server} took nothing of '{name}' for {StallTimeout}.");
            }
        }

        /// <summary>
        /// Runs <paramref name="attempt"/>, retrying it while it fails transiently: at most <see cref="MaxRetries"/> times in a
        /// row, counted again from zero whenever <paramref name="movedOn"/> says the last attempt found more on the server.
        /// </summary>
        /// <remarks>
        /// Not <see cref="DownloadEngine.WithRetryAsync{T}"/>, whose budget covers a whole file: a connection that drops once an
        /// hour would use it up on a file that takes a night, while every attempt moves the file on.
        /// </remarks>
        private async Task WithRetryAsync(Func<Task> attempt, Func<bool> movedOn, CancellationToken cancellationToken)
        {
            for (int retry = 0; ; retry++)
            {
                try
                {
                    await attempt().ConfigureAwait(false);
                    return;
                }
                catch (HttpRequestException e)
                {
                    if (movedOn())
                        retry = 0;
                    if (retry >= MaxRetries)
                    {
                        ServiceFailure.MarkTransient(e);
                        throw;
                    }
                    await RetryDelay(DownloadEngine.RetryBackoff[Math.Min(retry, DownloadEngine.RetryBackoff.Length - 1)], cancellationToken).ConfigureAwait(false);
                }
            }
        }

        /// <summary>
        /// The call's one connection, in the ticket's folder. Opened when first needed, and dropped after any failure, since a
        /// failed transfer leaves the control connection in a state nothing can vouch for.
        /// </summary>
        private sealed class Session(PrideDepositUploader uploader) : IDisposable
        {
            private IPrideDropConnection _drop;

            internal async Task<T> UseAsync<T>(Func<IPrideDropConnection, Task<T>> operation, string described, CancellationToken cancellationToken)
            {
                try
                {
                    if (_drop == null)
                    {
                        _drop = await uploader._connect(cancellationToken).ConfigureAwait(false);
                        await uploader.EnterFolderAsync(_drop, cancellationToken).ConfigureAwait(false);
                    }
                    return await operation(_drop).ConfigureAwait(false);
                }
                catch (Exception e)
                {
                    bool connected = _drop != null;
                    Dispose();
                    if (uploader.Map(e, connected, described) is Exception mapped)
                        throw mapped;
                    throw;
                }
            }

            public void Dispose()
            {
                IPrideDropConnection drop = _drop;
                _drop = null;
                try { drop?.Dispose(); }
                catch (Exception) { /* closing a failed connection must not replace the failure that closed it */ }
            }
        }

        /// <summary>Goes to the ticket's folder. "/" is never listed or written to: it belongs to every ticket of the account.</summary>
        private async Task EnterFolderAsync(IPrideDropConnection drop, CancellationToken cancellationToken)
        {
            MassiveFtpReply reply = await drop.ExecuteAsync("CWD /" + _login.FolderName, cancellationToken).ConfigureAwait(false);
            if (reply.Code == 550)
                throw new MzLibException(
                    $"{Server} has no such folder for this login. Deleting a ticket in PRIDE's portal deletes its folder, and PRIDE may "
                    + "delete one after 14 days; otherwise, check that the folder was copied whole from PRIDE's email.");
            if (!reply.IsPositive)
                throw new MassiveFtpReplyException(reply.Code, reply.Message);
        }

        /// <summary>The contract's exception for a failure of the connection, with nothing of the login in it; null for any other failure.</summary>
        private Exception Map(Exception exception, bool connected, string described) => exception switch
        {
            MassiveFtpReplyException { Code: 530 } when !connected => new MzLibException(
                $"{Server} refused the login (530). Copy the user name and the password again from PRIDE's email."),
            MassiveFtpReplyException { IsTransient: true } reply => new HttpRequestException(
                $"{Server} answered {reply.Code}, FTP's 'try again later', to {described}: {_login.Redact(reply.Message)}"),
            MassiveFtpReplyException reply => new MzLibException(
                $"{Server} refused {described} with {reply.Code}: {_login.Redact(reply.Message)}"),
            AuthenticationException => new MzLibException(
                $"{Server} failed the TLS check during {described}: {_login.Redact(exception.Message)}"),
            MassiveFtpTransportException => new HttpRequestException(
                $"The connection to {Server} failed during {described}: {_login.Redact(exception.Message)}"),
            _ => null,
        };
    }

    /// <summary>How far an upload has come, told after every block sent.</summary>
    /// <param name="FileName">The file being sent.</param>
    /// <param name="FileBytes">How many of its bytes are sent, those of an earlier call included.</param>
    /// <param name="FileLength">Its size.</param>
    /// <param name="TotalBytes">How many of the package's bytes are sent, those of an earlier call included.</param>
    /// <param name="TotalLength">The package's size.</param>
    public sealed record PrideDepositUploadProgress(string FileName, long FileBytes, long FileLength, long TotalBytes, long TotalLength);

    /// <summary>One uploaded file.</summary>
    /// <param name="Name">Its name, on the server as in the package.</param>
    /// <param name="Length">Its size, which the server confirmed.</param>
    /// <param name="BytesSent">How many bytes this call sent for it, those sent twice after a failure included: 0 when an earlier call had sent it all.</param>
    public sealed record PrideDepositUploadedFile(string Name, long Length, long BytesSent);

    /// <summary>What <see cref="PrideDepositUploader.UploadAsync"/> did.</summary>
    /// <param name="Files">The package's files, in the order they were sent. The server has every one.</param>
    /// <param name="OtherFiles">
    /// Names that were already in the ticket's folder and are not the package's, such as those of an earlier package. They
    /// would become part of the deposit. mzLib never deletes one: remove them in PRIDE's portal, or with an FTP client.
    /// </param>
    public sealed record PrideDepositUploadResult(IReadOnlyList<PrideDepositUploadedFile> Files, IReadOnlyList<string> OtherFiles);
}
