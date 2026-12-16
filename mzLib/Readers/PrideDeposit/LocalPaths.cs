using System.Text.RegularExpressions;

namespace Readers
{
    /// <summary>
    /// Absolute local paths in text, which a public deposit should not carry: a Windows path under <c>C:\Users\</c> names
    /// the user's account. MetaMorpheus's prose and settings name every spectra file and database by its full path.
    /// </summary>
    internal static class LocalPaths
    {
        // The folders of a path, up to its last separator, so that replacing a match leaves the file name: "C:\a b\c\x.raw"
        // gives "x.raw". A drive path (with either separator), a UNC path, or a POSIX path whose first separator follows no
        // word character, colon or slash (so neither a URL's "https://host/a/" nor a date's "11/16/2026" matches). A folder
        // name holds no colon, so a second path on the same line starts a match of its own.
        private static readonly Regex Folders = new(
            @"(?:\b[A-Za-z]:\\|\\\\[^\\\s]+\\)(?:[^\\\r\n\t""<>|:]*\\)*|\b[A-Za-z]:/(?:[^/\r\n\t""<>|:]*/)*|(?<![\w:/.~-])/(?:[^/\s""'<>]+/)+",
            RegexOptions.CultureInvariant);

        /// <summary>The text with every absolute path cut down to its file name.</summary>
        public static string Strip(string text) => string.IsNullOrEmpty(text) ? text : Folders.Replace(text, "");

        /// <summary>True when the text holds an absolute local path.</summary>
        public static bool Contains(string text) => !string.IsNullOrEmpty(text) && Folders.IsMatch(text);

        /// <summary>
        /// The file name at the end of a location an mzID or mzML may give: a bare name, a Windows or POSIX path, or a
        /// <c>file:</c> URI.
        /// </summary>
        public static string FileNameOf(string location)
        {
            if (string.IsNullOrEmpty(location)) return "";
            string path = location;
            if (location.StartsWith("file:", StringComparison.OrdinalIgnoreCase)
                && Uri.TryCreate(location, UriKind.Absolute, out var uri))
                path = Uri.UnescapeDataString(uri.AbsolutePath);
            int cut = path.LastIndexOfAny(new[] { '/', '\\' });
            return cut >= 0 ? path.Substring(cut + 1) : path;
        }
    }
}
