using System;
using System.Collections.Generic;
using System.Globalization;
using System.IO;
using System.Linq;
using System.Text;

namespace UsefulProteomicsDatabases
{
    /// <summary>
    /// What <see cref="PrideDepositUploader"/> has sent of a package to one destination, kept in a text file beside the
    /// package ("&lt;package&gt;.upload"), so a later call knows whose bytes the server holds.
    /// </summary>
    /// <remarks>
    /// The server tells a file's size and nothing about its content. A package built again keeps its file names, so "the
    /// server has the first 2 GB of run1.raw" does not say of which run1.raw: resumed on size alone, the deposit could hold
    /// a splice of two versions. So a file is resumed, or taken as sent, only when this record holds its SHA-1.
    /// <para>
    /// It is never put inside the package, where it would be uploaded, and it names no account, folder or server: the
    /// destination is a hash. The file stays open, and locked, for the whole upload, so two uploads of one package cannot
    /// run at once.
    /// </para>
    /// </remarks>
    internal sealed class PrideUploadRecord : IDisposable
    {
        /// <summary>What the package folder's name gains.</summary>
        internal const string Suffix = ".upload";

        private const string Heading = "mzLib PRIDE upload 1";
        private const string Done = "done";
        private const string Started = "started";

        private readonly FileStream _file;
        private readonly string _destinationId;

        // By file name: its SHA-1, and either Done or the size the server's file had before this content was started.
        private readonly Dictionary<string, Entry> _entries = new(StringComparer.Ordinal);

        private sealed record Entry(string Sha1, bool IsDone, long? SizeBefore);

        private PrideUploadRecord(FileStream file, string destinationId)
        {
            _file = file;
            _destinationId = destinationId;
        }

        /// <summary>Opens the record beside <paramref name="packageFolder"/>; one for another destination, or that cannot be read, counts as empty.</summary>
        /// <exception cref="IOException">Another upload of the package is running.</exception>
        internal static PrideUploadRecord Open(string packageFolder, string destinationId)
        {
            string path = Path.TrimEndingDirectorySeparator(Path.GetFullPath(packageFolder)) + Suffix;
            var record = new PrideUploadRecord(new FileStream(path, FileMode.OpenOrCreate, FileAccess.ReadWrite, FileShare.None), destinationId);
            record.Read();
            return record;
        }

        private void Read()
        {
            using var reader = new StreamReader(_file, Encoding.UTF8, detectEncodingFromByteOrderMarks: false, leaveOpen: true);
            if (reader.ReadLine() != Heading + "\t" + _destinationId)
                return;
            while (reader.ReadLine() is string line)
            {
                string[] parts = line.Split('\t');
                if (parts.Length != 4)
                    continue;
                long? before = long.TryParse(parts[3], NumberStyles.None, CultureInfo.InvariantCulture, out long size) ? size : null;
                if (parts[2] is Done or Started)
                    _entries[parts[0]] = new Entry(parts[1], parts[2] == Done, before);
            }
        }

        /// <summary>
        /// How many of the file's bytes the server already holds, given the size it reports (null for no such file): the
        /// offset to carry on from, the whole length when nothing is left to send, or 0 to send it from the start.
        /// </summary>
        /// <remarks>
        /// A file the server holds in full but never said it accepted (its closing reply was negative, or was lost with the
        /// connection) is carried on from its last byte, so that it does say so.
        /// </remarks>
        internal long BytesHeld(string name, string sha1, long length, long? sizeOnServer)
        {
            if (sizeOnServer is not long size || size > length || !_entries.TryGetValue(name, out Entry entry) || entry.Sha1 != sha1)
                return 0;
            if (entry.IsDone)
                return size == length ? length : 0;
            // Still the size it had before this content was started: the connection may have gone before the server emptied
            // the old file, so these may be the old file's bytes.
            return size == entry.SizeBefore ? 0 : Math.Min(size, Math.Max(0, length - 1));
        }

        /// <summary>Notes, before the first byte is sent, that the server's file is about to become this content.</summary>
        internal void Start(string name, string sha1, long? sizeBefore) => Set(name, new Entry(sha1, IsDone: false, sizeBefore));

        /// <summary>Notes that the server has accepted the whole file.</summary>
        internal void Finish(string name, string sha1) => Set(name, new Entry(sha1, IsDone: true, null));

        /// <summary>Forgets a file whose bytes on the server are not to be trusted.</summary>
        internal void Forget(string name)
        {
            if (_entries.Remove(name))
                Write();
        }

        private void Set(string name, Entry entry)
        {
            _entries[name] = entry;
            Write();
        }

        private void Write()
        {
            var text = new StringBuilder(Heading).Append('\t').Append(_destinationId).Append('\n');
            foreach ((string name, Entry entry) in _entries.OrderBy(e => e.Key, StringComparer.Ordinal))
                text.Append(name).Append('\t').Append(entry.Sha1).Append('\t').Append(entry.IsDone ? Done : Started).Append('\t')
                    .Append(entry.SizeBefore?.ToString(CultureInfo.InvariantCulture) ?? "-").Append('\n');

            byte[] bytes = Encoding.UTF8.GetBytes(text.ToString());
            _file.Position = 0;
            _file.Write(bytes);
            _file.SetLength(bytes.Length);
            _file.Flush(flushToDisk: true);
        }

        public void Dispose() => _file.Dispose();
    }
}
