using System;
using System.Collections.Generic;
using System.Globalization;
using System.IO;
using System.Linq;
using System.Security.Authentication;
using System.Text;
using System.Threading;
using System.Threading.Tasks;
using FluentFTP;

namespace UsefulProteomicsDatabases
{
    /// <summary>
    /// The FTP operations <see cref="PrideDepositUploader"/> needs, behind one seam so offline tests can stand in for the
    /// server. One connection, used by one operation at a time.
    /// </summary>
    /// <remarks>
    /// It fails in the three ways <see cref="IMassiveFtpConnection"/> does, with the same exceptions: a negative reply, a
    /// failed TLS handshake or certificate, and a transport failure.
    /// </remarks>
    internal interface IPrideDropConnection : IDisposable
    {
        /// <summary>Sends a command that opens no data connection (<c>CWD</c>, <c>SIZE</c>) and returns its reply, negative or not.</summary>
        Task<MassiveFtpReply> ExecuteAsync(string command, CancellationToken cancellationToken);

        /// <summary>The names in the current folder (<c>NLST</c>: the server has no <c>MLSD</c>).</summary>
        Task<IReadOnlyList<string>> ListNamesAsync(CancellationToken cancellationToken);

        /// <summary>
        /// Stores a file in the current folder (<c>STOR</c>), or, with a positive <paramref name="offset"/>, the rest of it
        /// from there (<c>REST</c>). <paramref name="writeContent"/> writes the bytes; its own failures (a local disk error, a
        /// cancellation) pass through unchanged. Returns only once the server's closing reply says it has the file.
        /// </summary>
        Task StoreAsync(string name, long offset, Func<Stream, Task> writeContent, CancellationToken cancellationToken);
    }

    /// <summary>The <see cref="IPrideDropConnection"/> over FluentFTP, with MassIVE's connection settings and failure mapping.</summary>
    internal sealed class PrideDropConnection : IPrideDropConnection
    {
        /// <summary>
        /// How long to wait, after a failed transfer, for the data connection to close and for the server to say why. A server
        /// that has gone down says nothing, and closing a stalled TLS connection can wait on it for ever.
        /// </summary>
        private static readonly TimeSpan AfterFailure = TimeSpan.FromSeconds(5);

        private readonly Client _client;
        private readonly FluentFtpConnection _commands;

        private PrideDropConnection(Client client)
        {
            _client = client;
            _commands = new FluentFtpConnection(client);
        }

        /// <summary>FluentFTP's client, with its <c>REST</c> and <c>STOR</c> step opened up.</summary>
        /// <remarks>
        /// Not its upload methods: <c>OpenWrite</c> rewrites the name it is given (it decodes "%20" and drops ";"), so a file
        /// could be stored under another name than <c>checksum.txt</c> lists, and <c>UploadStream</c> returns a status where
        /// it should throw and resumes with <c>APPE</c>, which was never tried on PRIDE's server (FluentFTP 55.1.0).
        /// </remarks>
        internal sealed class Client(string host, string userName, string password, int port, FtpConfig config)
            : AsyncFtpClient(host, userName, password, port, config)
        {
            internal Task<FtpDataStream> OpenStoreAsync(string name, long offset, CancellationToken cancellationToken) =>
                OpenDataStreamAsync("STOR " + name, offset, cancellationToken);
        }

        /// <summary>The client, before it connects. Internal so a test can pin its settings, or add its own server's certificate.</summary>
        internal static Client CreateClient(PrideDepositLogin login, TimeSpan commandTimeout)
        {
            FtpConfig config = FluentFtpConnection.CreateConfig(commandTimeout, commandTimeout);
            // FluentFTP must not reconnect on its own: a new connection starts outside the ticket's folder.
            config.SelfConnectMode = FtpSelfConnectMode.Never;
            config.SslSessionLength = 0;
            // Closing must not wait for a server that has stopped answering.
            config.DisconnectWithQuit = false;

            // FluentFTP sends ASCII unless the server advertises UTF-8, and then "größe.raw" is stored as "gr??e.raw", with
            // nothing to show it: SIZE asks for the same wrong name (vsftpd 3.0.5, 2026-12-16).
            var client = new Client(login.Host, login.UserName, login.Password, login.Port, config) { Encoding = Encoding.UTF8 };
            client.ValidateCertificate += (_, e) => e.Accept = FluentFtpConnection.AcceptCertificate(e.PolicyErrors);
            return client;
        }

        /// <summary>Connects with explicit TLS, checks the certificate, and only then logs in.</summary>
        internal static Task<IPrideDropConnection> ConnectAsync(PrideDepositLogin login, TimeSpan commandTimeout, CancellationToken cancellationToken) =>
            ConnectAsync(CreateClient(login, commandTimeout), cancellationToken);

        /// <summary>Connects <paramref name="client"/>, which it then owns.</summary>
        internal static async Task<IPrideDropConnection> ConnectAsync(Client client, CancellationToken cancellationToken)
        {
            try
            {
                await client.Connect(cancellationToken).ConfigureAwait(false);
                var connection = new PrideDropConnection(client);
                MassiveFtpReply binary = await connection.ExecuteAsync("TYPE I", cancellationToken).ConfigureAwait(false);
                if (!binary.IsPositive)
                    throw new MassiveFtpReplyException(binary.Code, binary.Message);
                return connection;
            }
            catch (Exception e) when (FluentFtpConnection.Translate(e) is Exception translated)
            {
                client.Dispose();
                throw translated;
            }
            catch
            {
                client.Dispose();
                throw;
            }
        }

        public Task<MassiveFtpReply> ExecuteAsync(string command, CancellationToken cancellationToken) =>
            _commands.ExecuteAsync(command, cancellationToken);

        public async Task<IReadOnlyList<string>> ListNamesAsync(CancellationToken cancellationToken)
        {
            List<string> lines;
            try
            {
                lines = await _client.ExecuteDownloadText("NLST", cancellationToken).ConfigureAwait(false);
            }
            catch (Exception e) when (FluentFtpConnection.Translate(e) is Exception translated)
            {
                throw translated;
            }

            // As for MassIVE's LIST: FluentFTP returns the lines it has when the transfer breaks, so only the closing reply
            // says they are all of them. Some servers answer 550 for an empty folder; this one was just entered.
            FtpReply closing = _client.LastReply;
            if (closing.Code == "550")
                return Array.Empty<string>();
            ThrowUnlessClosed(closing, "the listing");
            return lines.Select(l => l?.TrimEnd('\r', '\n'))
                .Where(l => !string.IsNullOrEmpty(l) && l != MassiveFtpListing.FluentFtpCaptureHeader).ToList();
        }

        public async Task StoreAsync(string name, long offset, Func<Stream, Task> writeContent, CancellationToken cancellationToken)
        {
            FtpDataStream data;
            try
            {
                data = await _client.OpenStoreAsync(name, offset, cancellationToken).ConfigureAwait(false);
            }
            catch (Exception e) when (FluentFtpConnection.Translate(e) is Exception translated)
            {
                throw translated;
            }

            try
            {
                await writeContent(new PrideDropWriteStream(data)).ConfigureAwait(false);
            }
            catch (MassiveFtpTransportException)
            {
                // A server that stops a transfer (its disk is full) closes the data connection, which is all the write
                // sees, and says why on the control connection.
                await CloseWithinAsync(data).ConfigureAwait(false);
                if (await ReadRefusalAsync(cancellationToken).ConfigureAwait(false) is MassiveFtpReplyException refusal)
                    throw refusal;
                throw;
            }
            catch
            {
                await CloseWithinAsync(data).ConfigureAwait(false);
                throw;
            }

            FtpReply closing;
            try
            {
                await data.DisposeAsync().ConfigureAwait(false);
                // FluentFTP does not read the transfer's closing reply: LastReply is still the opening 150 here, and a 552
                // would be taken for success, or for the answer to the next command.
                closing = await _client.GetReply(cancellationToken).ConfigureAwait(false);
            }
            catch (Exception e) when (FluentFtpConnection.Translate(e) is Exception translated)
            {
                throw translated;
            }
            ThrowUnlessClosed(closing, "the upload");
        }

        /// <summary>Throws unless <paramref name="closing"/> is the transfer's positive closing reply.</summary>
        private static void ThrowUnlessClosed(FtpReply closing, string transfer)
        {
            int code = CodeOf(closing);
            if (code is >= 200 and < 300)
                return;
            if (code is >= 400 and < 600)
                throw new MassiveFtpReplyException(code, closing.Message ?? string.Empty);
            throw new MassiveFtpTransportException($"The FTP server sent no closing reply to {transfer}.", null);
        }

        private static int CodeOf(FtpReply reply) =>
            int.TryParse(reply.Code, NumberStyles.None, CultureInfo.InvariantCulture, out int code) ? code : 0;

        /// <summary>The negative reply the server gave for a transfer it stopped, or null when it gave none in time.</summary>
        private async Task<MassiveFtpReplyException> ReadRefusalAsync(CancellationToken cancellationToken)
        {
            using var window = CancellationTokenSource.CreateLinkedTokenSource(cancellationToken);
            window.CancelAfter(AfterFailure);
            try
            {
                FtpReply reply = await _client.GetReply(window.Token).ConfigureAwait(false);
                int code = CodeOf(reply);
                return code is >= 400 and < 600 ? new MassiveFtpReplyException(code, reply.Message ?? string.Empty) : null;
            }
            catch (Exception) { return null; /* the failed write is the failure to report */ }
        }

        /// <summary>Closes a data connection whose transfer failed, without waiting long or replacing the failure.</summary>
        private static async Task CloseWithinAsync(FtpDataStream data)
        {
            Task closing = Task.Run(async () =>
            {
                try { await data.DisposeAsync().ConfigureAwait(false); }
                catch (Exception) { /* the transfer's own failure is the one to report */ }
            });
            await Task.WhenAny(closing, Task.Delay(AfterFailure)).ConfigureAwait(false);
        }

        public void Dispose() => _client.Dispose();
    }

    /// <summary>
    /// A file being written over FTP: every failure of a write becomes a <see cref="MassiveFtpTransportException"/>, so it
    /// cannot be mistaken for a failure to read the local file, which is a plain <see cref="IOException"/>.
    /// </summary>
    internal sealed class PrideDropWriteStream(Stream inner) : Stream
    {
        public override bool CanRead => false;
        public override bool CanSeek => false;
        public override bool CanWrite => true;
        public override long Length => throw new NotSupportedException();
        public override long Position { get => throw new NotSupportedException(); set => throw new NotSupportedException(); }

        public override async ValueTask WriteAsync(ReadOnlyMemory<byte> buffer, CancellationToken cancellationToken = default)
        {
            try { await inner.WriteAsync(buffer, cancellationToken).ConfigureAwait(false); }
            catch (Exception e) when (FluentFtpConnection.Translate(e) is Exception translated) { throw AsTransport(translated); }
        }

        public override Task WriteAsync(byte[] buffer, int offset, int count, CancellationToken cancellationToken) =>
            WriteAsync(buffer.AsMemory(offset, count), cancellationToken).AsTask();

        public override void Write(byte[] buffer, int offset, int count)
        {
            try { inner.Write(buffer, offset, count); }
            catch (Exception e) when (FluentFtpConnection.Translate(e) is Exception translated) { throw AsTransport(translated); }
        }

        private static Exception AsTransport(Exception translated) =>
            translated as MassiveFtpTransportException
            ?? new MassiveFtpTransportException($"The FTP data connection failed: {translated.Message}", translated);

        public override void Flush() { }
        public override int Read(byte[] buffer, int offset, int count) => throw new NotSupportedException();
        public override long Seek(long offset, SeekOrigin origin) => throw new NotSupportedException();
        public override void SetLength(long value) => throw new NotSupportedException();
    }
}
