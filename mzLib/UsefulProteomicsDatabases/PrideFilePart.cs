namespace UsefulProteomicsDatabases
{
    /// <summary>
    /// Part of a file in the PRIDE Archive, read by
    /// <see cref="PrideArchiveClient.ReadFilePartAsync(PrideArchiveFile, long, int, System.Threading.CancellationToken)"/>.
    /// </summary>
    public sealed class PrideFilePart
    {
        internal PrideFilePart(byte[] bytes, long offset, long fileLength)
        {
            Bytes = bytes;
            Offset = offset;
            FileLength = fileLength;
        }

        /// <summary>The bytes read. Never null; shorter than asked for when the file ends first, and empty for an empty file.</summary>
        public byte[] Bytes { get; }

        /// <summary>Where in the file the first of <see cref="Bytes"/> lies.</summary>
        public long Offset { get; }

        /// <summary>
        /// The whole file's length, as the server holding it reports it. <see cref="PrideArchiveFile.FileSizeBytes"/> can
        /// differ: for a <c>.gz</c> file PRIDE often lists a larger one.
        /// </summary>
        public long FileLength { get; }

        /// <summary>Whether <see cref="Bytes"/> runs to the end of the file.</summary>
        public bool ReachesEnd => Offset + Bytes.Length == FileLength;
    }
}
