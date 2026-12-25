using System;
using System.Collections.Generic;
using System.Linq;
using System.Net.Http;
using System.Threading;
using System.Threading.Tasks;
using MzLibUtil;

namespace UsefulProteomicsDatabases
{
    /// <summary>One SDRF fetched by <see cref="PrideArchiveClient.DownloadSdrfFilesAsync"/>.</summary>
    /// <param name="File">The file's manifest record.</param>
    /// <param name="Path">Where it was written.</param>
    /// <param name="IsMd5Verified">
    /// True when the file matches the MD5 PRIDE recorded for it. False when PRIDE has no MD5 for it, so it could not be
    /// checked; that does not make it wrong. A file that fails its MD5 is never returned.
    /// </param>
    public sealed record PrideSdrfDownload(PrideArchiveFile File, string Path, bool IsMd5Verified)
    {
        /// <summary>Whether PRIDE added it after submission, by its name: see <see cref="PrideArchiveExtensions.IsCommunityAnnotatedSdrf"/>.</summary>
        public bool IsCommunityAnnotated => File.IsCommunityAnnotatedSdrf();
    }

    public sealed partial class PrideArchiveClient
    {
        /// <summary>
        /// Downloads every SDRF of a project (<see cref="PrideArchiveExtensions.IsSdrf"/>), each checked against PRIDE's MD5.
        /// </summary>
        /// <remarks>
        /// A project often has two: the submitter's, and the one PRIDE added
        /// (<see cref="PrideSdrfDownload.IsCommunityAnnotated"/>). Both are returned, because which to believe is the
        /// caller's decision. Nothing is parsed, and a file that only has "sdrf" in its name is returned too.
        /// <c>Readers.SdrfDocument</c> opens any text without complaint, so check the result with <c>Readers.SdrfValidator</c>:
        /// PXD073954's <c>HEK_RiboTag_SDRF.tsv</c> is comma-separated, and so reads as one column.
        /// <para>
        /// PRIDE rewrites its own SDRFs in place, under the same name and dates. With <paramref name="overwrite"/> false, a
        /// file already there is kept only if it still matches PRIDE's current MD5, so calling again picks up a rewritten one.
        /// </para>
        /// <para>
        /// The files come from <see cref="GetProjectFilesAsync"/>, which omits some deposited files. An SDRF it omits is found
        /// through PRIDE's checksum list and fetched from the FTP folder; its <see cref="PrideSdrfDownload.File"/> then has only a
        /// name, a size and a location. None was omitted in the 144 projects compared on 2026-12-22.
        /// </para>
        /// </remarks>
        /// <param name="accession">The PRIDE project accession, e.g. "PXD012345".</param>
        /// <param name="destinationDirectory">The directory to write into; created if there is an SDRF to write.</param>
        /// <param name="overwrite">When true (the default) existing files are replaced; when false, see the remarks.</param>
        /// <param name="cancellationToken">Cancels between and during requests.</param>
        /// <returns>One entry per SDRF, in manifest order, then any the manifest omits. Empty when the project has none. Never null.</returns>
        /// <exception cref="ArgumentException">The accession or destination directory is blank.</exception>
        /// <exception cref="NotSupportedException">An SDRF has no HTTPS-reachable location.</exception>
        /// <exception cref="HttpRequestException">A request returned a non-success status or did not answer, after the retries for a transient failure.</exception>
        /// <exception cref="MzLibException">No project has that accession; PRIDE's checksum list could not be read; or an SDRF failed its MD5 on every attempt.</exception>
        /// <exception cref="OperationCanceledException"><paramref name="cancellationToken"/> was cancelled.</exception>
        public async Task<IReadOnlyList<PrideSdrfDownload>> DownloadSdrfFilesAsync(string accession, string destinationDirectory,
            bool overwrite = true, CancellationToken cancellationToken = default)
        {
            if (string.IsNullOrWhiteSpace(destinationDirectory))
                throw new ArgumentException("A destination directory is required.", nameof(destinationDirectory));

            List<PrideArchiveFile> files = await GetProjectFilesAsync(accession, cancellationToken: cancellationToken).ConfigureAwait(false);

            // This also refuses an accession PRIDE does not know, for which the manifest is just empty: a typo must not
            // read as a project without an SDRF.
            IReadOnlyDictionary<string, PrideFileChecksum> checksums =
                await GetFileChecksumsAsync(accession, cancellationToken).ConfigureAwait(false);

            List<PrideArchiveFile> sdrfs = files.WhereSdrf().ToList();
            sdrfs.AddRange(await FindUnlistedSdrfsAsync(accession, files, checksums, cancellationToken).ConfigureAwait(false));

            IReadOnlyList<string> paths = await DownloadCheckedAsync(destinationDirectory, sdrfs, checksums, overwrite,
                verifyMd5: true, cancellationToken).ConfigureAwait(false);
            return sdrfs.Zip(paths, (file, path) => new PrideSdrfDownload(file, path, checksums.ContainsKey(file.FileName))).ToList();
        }

        /// <summary>
        /// The SDRFs the checksum list has and the manifest does not. PRIDE's manifest omits some deposited files (five of
        /// PXD000001's), and only the FTP folder says where those are. It is read only when there is one to find.
        /// </summary>
        private async Task<IEnumerable<PrideArchiveFile>> FindUnlistedSdrfsAsync(string accession, List<PrideArchiveFile> files,
            IReadOnlyDictionary<string, PrideFileChecksum> checksums, CancellationToken cancellationToken)
        {
            var listed = files.Select(f => f.FileName).ToHashSet(StringComparer.Ordinal);
            var unlisted = checksums.Keys.Where(name => !listed.Contains(name) && new PrideArchiveFile { FileName = name }.IsSdrf()).ToHashSet(StringComparer.Ordinal);
            if (unlisted.Count == 0)
                return Enumerable.Empty<PrideArchiveFile>();

            // The checksum list is of the project's root, so a file of the same name in a folder is another file.
            List<PrideFtpFile> tree = await GetProjectFilesFromFtpAsync(accession, cancellationToken).ConfigureAwait(false);
            return tree.Where(f => unlisted.Contains(f.RelativePath)).Select(f => new PrideArchiveFile
            {
                FileName = f.FileName,
                FileSizeBytes = checksums[f.FileName].SizeBytes,
                PublicFileLocations = { new CvParam("PRIDE", PrideArchiveExtensions.FtpLocationAccession, "FTP Protocol", f.Url) }
            });
        }
    }
}
