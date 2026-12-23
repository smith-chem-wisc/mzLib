using System;
using System.Linq;
using System.Security.Cryptography;
using System.Text;
using System.Text.RegularExpressions;

namespace UsefulProteomicsDatabases
{
    /// <summary>
    /// The FTP login PRIDE emails for one submission ticket: the account, its password and the ticket's folder.
    /// </summary>
    /// <remarks>
    /// A class and not a record, and with nothing public that reads a value back, because a record's <c>ToString</c> prints
    /// every property: the login then cannot reach a log, an exception message or a serialized settings file by accident.
    /// PRIDE gives every ticket of an account the same password (2026-11-17), so a leaked one opens all of them.
    /// </remarks>
    public sealed class PrideDepositLogin
    {
        /// <summary>The server PRIDE's submission emails name.</summary>
        public const string DefaultHost = "ftp-private.ebi.ac.uk";

        /// <summary>The FTP control port: explicit FTPS starts in the clear on 21 and upgrades with <c>AUTH TLS</c>.</summary>
        public const int DefaultPort = 21;

        // One folder name, as PRIDE's email gives it ("/1-2026..."), with or without its slashes.
        private static readonly Regex OneFolder = new(@"\A/?(?<name>[A-Za-z0-9_][A-Za-z0-9_.-]*)/?\z", RegexOptions.CultureInvariant);

        /// <summary>The login, as PRIDE's email gives it.</summary>
        /// <param name="userName">The account, e.g. "pride-drop-001".</param>
        /// <param name="password">The account's password.</param>
        /// <param name="folder">
        /// The ticket's folder: one folder name, with or without its leading "/". Not the longer "Remote folder" path the
        /// submission page shows, which is the server's own and not the one the login sees.
        /// </param>
        /// <param name="host">The server; <see cref="DefaultHost"/> unless the email names another.</param>
        /// <param name="port">The port; <see cref="DefaultPort"/> unless the email names another.</param>
        /// <exception cref="ArgumentException">A value is blank or holds a line break, the folder is not one folder name, or the host or port cannot be one. The message never repeats the value.</exception>
        public PrideDepositLogin(string userName, string password, string folder, string host = DefaultHost, int port = DefaultPort)
        {
            UserName = Checked(userName?.Trim(), "user name", nameof(userName));
            Password = Checked(password, "password", nameof(password));

            Match match = OneFolder.Match(folder?.Trim() ?? string.Empty);
            if (!match.Success)
                throw new ArgumentException(
                    "The folder must be the ticket's folder as PRIDE's email gives it: one folder name, such as '/1-20260101-...'.", nameof(folder));
            FolderName = match.Groups["name"].Value;

            Host = host?.Trim();
            if (string.IsNullOrEmpty(Host) || Uri.CheckHostName(Host) == UriHostNameType.Unknown)
                throw new ArgumentException("The host is not a server name.", nameof(host));
            if (port is < 1 or > 65535)
                throw new ArgumentException("The port must be between 1 and 65535.", nameof(port));
            Port = port;
        }

        internal string Host { get; }
        internal int Port { get; }
        internal string UserName { get; }
        internal string Password { get; }

        /// <summary>The ticket's folder, without slashes.</summary>
        internal string FolderName { get; }

        /// <summary>Says what this is, and none of its values.</summary>
        public override string ToString() => "a PRIDE submission login";

        // A line break would end the FTP command it is sent in and start another.
        private static string Checked(string value, string what, string parameter)
        {
            if (string.IsNullOrEmpty(value))
                throw new ArgumentException($"The {what} is empty.", parameter);
            if (value.Any(char.IsControl))
                throw new ArgumentException($"The {what} holds a line break or another control character: copy it again from PRIDE's email.", parameter);
            return value;
        }

        /// <summary>
        /// <paramref name="text"/> with every value of this login replaced by "***". A server's reply, or a socket error, can
        /// repeat the account, the folder or the host, and exception messages end up in logs and pasted issues.
        /// </summary>
        internal string Redact(string text)
        {
            if (string.IsNullOrEmpty(text))
                return string.Empty;
            foreach (string secret in new[] { Password, UserName, FolderName, Host }.OrderByDescending(s => s.Length))
                text = text.Replace(secret, "***", StringComparison.OrdinalIgnoreCase);
            return text;
        }

        /// <summary>
        /// A hash that tells one destination (server, account and folder) from another without naming it, for the record kept
        /// beside a package.
        /// </summary>
        internal string DestinationId() =>
            Convert.ToHexStringLower(SHA256.HashData(Encoding.UTF8.GetBytes($"{Host.ToLowerInvariant()}\n{Port}\n{UserName}\n{FolderName}")));
    }
}
