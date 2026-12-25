using System;
using System.Net;
using System.Net.Http;
using System.Threading;
using System.Threading.Tasks;
using MzLibUtil;

namespace UsefulProteomicsDatabases
{
    public sealed partial class PrideArchiveClient
    {
        /// <summary>
        /// Reads part of a file in a PRIDE project into memory, without downloading the rest: up to
        /// <paramref name="maxBytes"/> bytes from <paramref name="offset"/>, by one HTTP range request.
        /// </summary>
        /// <remarks>
        /// Offset 0 reads the start of a file, such as an mzTab's metadata or a table's column names. The start of a
        /// <c>.gz</c> file inflates as far as it goes. For the files inside a zip, use <see cref="DownloadZipEntriesAsync"/>.
        /// <para>
        /// A part cannot be checked against PRIDE's MD5, which covers the whole file. It is checked for its length, and for
        /// the error text EBI's storage has written into files (<c>&lt;Error&gt;&lt;Code&gt;</c>); either is asked for again,
        /// within the retry budget of a transient failure. Error text that the edge of the part cuts through can be missed.
        /// </para>
        /// <para>
        /// Each call stands alone: a file PRIDE replaces between two calls gives parts of two versions, and only a changed
        /// <see cref="PrideFilePart.FileLength"/> can show it. Retries, timeouts and the stall deadline are those of
        /// <see cref="DownloadFileAsync(PrideArchiveFile, string, bool, CancellationToken)"/>.
        /// </para>
        /// </remarks>
        /// <param name="file">The file, e.g. from <see cref="GetProjectFilesAsync"/>. Must not be null and must have a file name.</param>
        /// <param name="offset">The first byte to read, counted from 0.</param>
        /// <param name="maxBytes">The most bytes to read. Fewer come back only when the file ends first.</param>
        /// <param name="cancellationToken">Cancels the read.</param>
        /// <returns>The bytes, where they lie, and the file's length. Never null; an empty file read from 0 gives an empty part.</returns>
        /// <exception cref="ArgumentNullException"><paramref name="file"/> is null.</exception>
        /// <exception cref="ArgumentException"><paramref name="file"/> has no file name.</exception>
        /// <exception cref="ArgumentOutOfRangeException"><paramref name="offset"/> is negative, or at or past the end of a file that is not empty; or <paramref name="maxBytes"/> is not positive.</exception>
        /// <exception cref="NotSupportedException">The file has no HTTPS-reachable location (e.g. Aspera-only).</exception>
        /// <exception cref="HttpRequestException">A request returned a non-success status code (carried in <see cref="HttpRequestException.StatusCode"/>; the message says "failed with status NNN"), PRIDE did not answer within the client's timeout, or a body dropped or stalled. A transient one is thrown only after its retries are spent. The message names the file and host, never the URL.</exception>
        /// <exception cref="MzLibException">PRIDE answered with the whole file (the server ignores ranges); or, on every attempt, the answer held other bytes than those asked for, or EBI's error text.</exception>
        /// <exception cref="OperationCanceledException"><paramref name="cancellationToken"/> was cancelled.</exception>
        public async Task<PrideFilePart> ReadFilePartAsync(PrideArchiveFile file, long offset, int maxBytes, CancellationToken cancellationToken = default)
        {
            if (file == null)
                throw new ArgumentNullException(nameof(file));
            if (string.IsNullOrWhiteSpace(file.FileName))
                throw new ArgumentException("The PRIDE file has no file name.", nameof(file));
            ArgumentOutOfRangeException.ThrowIfNegative(offset);
            ArgumentOutOfRangeException.ThrowIfNegativeOrZero(maxBytes);
            cancellationToken.ThrowIfCancellationRequested();

            string url = file.GetHttpsDownloadUrl(); // throws NotSupportedException if unreachable over HTTPS
            string described = DownloadEngine.DescribeDownload(url, file.FileName);
            long last = offset > long.MaxValue - maxBytes ? long.MaxValue : offset + maxBytes - 1;
            try
            {
                return await _engine.WithRetryAsync(async () =>
                {
                    DownloadEngine.RangeBytes read = await _engine.ReadRangeOnceAsync(url, described, offset, last, null, null,
                        cancellationToken, upToEnd: true).ConfigureAwait(false);
                    int errorAt = read.Bytes.AsSpan().IndexOf(DownloadDigest.ServerErrorMarker);
                    if (errorAt >= 0)
                        throw new ContentMismatchException(
                            $"The PRIDE answer for part of {described} holds an error message from the server at byte {offset + errorAt}, in place of the file's own bytes.");
                    return new PrideFilePart(read.Bytes, offset, read.Total);
                }, _engine.HostOf(url), cancellationToken).ConfigureAwait(false);
            }
            catch (HttpRequestException e) when (e.StatusCode == HttpStatusCode.RequestedRangeNotSatisfiable)
            {
                // No byte of the file lies at the offset. At 0, that means the file has none.
                if (offset == 0)
                    return new PrideFilePart(Array.Empty<byte>(), 0, 0);
                throw new ArgumentOutOfRangeException(nameof(offset), offset, $"The offset is at or past the end of {described}.");
            }
            catch (ContentMismatchException e)
            {
                // Every attempt came back wrong, so this is no longer an outage worth waiting out.
                throw new MzLibException(e.Message, e);
            }
        }
    }
}
