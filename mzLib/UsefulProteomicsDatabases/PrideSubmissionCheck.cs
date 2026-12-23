using System;
using System.Collections.Generic;
using System.Formats.Tar;
using System.IO;
using System.IO.Compression;
using System.Linq;
using System.Security.Cryptography;
using System.Threading;
using System.Xml;
using Newtonsoft.Json.Linq;

namespace UsefulProteomicsDatabases
{
    /// <summary>What <see cref="PrideSubmissionCheck.Check"/> applies, and how.</summary>
    public sealed class PrideSubmissionCheckOptions
    {
        /// <summary>The rules to apply; <see cref="PrideSubmissionRules.Pinned"/> by default.</summary>
        public PrideSubmissionRules Rules { get; init; }

        /// <summary>The tool profile; <see cref="PrideSubmissionRules.GenericProfileId"/> by default.</summary>
        public string ProfileId { get; init; } = PrideSubmissionRules.GenericProfileId;

        /// <summary>
        /// The condition flags the submission declares in the portal, e.g. "library_search" or "metaproteomics". They turn
        /// conditional entries on and change some severities. None by default.
        /// </summary>
        public IReadOnlyCollection<string> ConditionFlags { get; init; } = Array.Empty<string>();

        /// <summary>
        /// Whether to re-read every file to check <c>checksum.txt</c>'s SHA-1s. True by default; a caller that has just
        /// written the checksums from the same bytes can skip the second read.
        /// </summary>
        public bool VerifyChecksums { get; init; } = true;
    }

    /// <summary>
    /// The pre-flight check of a PRIDE submission folder: the files, as PRIDE's published rules
    /// (<see cref="PrideSubmissionRules"/>) will read them, before anything is uploaded.
    /// </summary>
    /// <remarks>
    /// <para>It follows the rules' own algorithm: each file is filed under the first profile entry whose name pattern it
    /// matches (case-sensitively, as on PRIDE's Linux servers), or as Other; an analysis archive's members are filed the
    /// same way by their base names; then the raw files' signatures, the content checks, the missing entries and the
    /// cross-file counts.</para>
    /// <para>What it does not do is reported, never skipped silently: a content check, raw-format check or cross-file rule
    /// of a kind it does not implement (header fingerprints, Bruker folder contents, column references) gives an
    /// <see cref="PrideCheckSeverity.Info"/> finding saying so. The generic profile, the one PRIDE applies to MetaMorpheus,
    /// needs none of them for Thermo or mzML data.</para>
    /// <para>Two checks are mzLib's own: <c>checksum.txt</c> must list every file with its SHA-1 (PRIDE's portal looks for
    /// it, and files it as Other), and the folder must hold files only, because PRIDE's upload folder is flat.</para>
    /// </remarks>
    public static class PrideSubmissionCheck
    {
        /// <summary>The checksum file's name. PRIDE's portal files it as Other.</summary>
        public const string ChecksumFileName = "checksum.txt";

        /// <summary>
        /// Checks a submission folder. Reads only; writes nothing. Throws <see cref="DirectoryNotFoundException"/> when the
        /// folder does not exist, and <see cref="ArgumentException"/> for a profile the rules do not have.
        /// </summary>
        public static PrideSubmissionReport Check(string folder, PrideSubmissionCheckOptions options = null,
            CancellationToken cancellationToken = default)
        {
            if (folder is null) throw new ArgumentNullException(nameof(folder));
            if (!Directory.Exists(folder)) throw new DirectoryNotFoundException("The submission folder does not exist.");
            options ??= new PrideSubmissionCheckOptions();
            var rules = options.Rules ?? PrideSubmissionRules.Pinned;
            var profile = rules.GetProfile(options.ProfileId);
            var flags = new HashSet<string>(options.ConditionFlags ?? Array.Empty<string>(), StringComparer.Ordinal);

            var run = new CheckRun(rules, profile, flags, cancellationToken);
            run.Classify(folder);
            run.CheckRawFormats(folder);
            run.CheckContents();
            run.CheckPresence();
            run.CheckCrossFileRules();
            if (options.VerifyChecksums) run.CheckChecksums(folder);

            var findings = run.Findings.OrderByDescending(f => f.Severity).ToList(); // stable: errors first, rule order kept
            return new PrideSubmissionReport(rules.Version, profile.Id, run.Files, findings);
        }

        /// <summary>
        /// The category a file of this name is filed under by the rules' names alone, the first matching entry's, or
        /// <see cref="PrideFileCategory.Other"/>. <c>checksum.txt</c> is Other, as the portal files it.
        /// </summary>
        public static PrideFileCategory CategoryOf(string fileName, PrideSubmissionRules rules = null,
            string profileId = PrideSubmissionRules.GenericProfileId, IReadOnlyCollection<string> conditionFlags = null)
        {
            var profile = (rules ?? PrideSubmissionRules.Pinned).GetProfile(profileId);
            var flags = new HashSet<string>(conditionFlags ?? Array.Empty<string>(), StringComparer.Ordinal);
            return Match(profile, flags, fileName).Entry?.Category ?? PrideFileCategory.Other;
        }

        /// <summary>
        /// The name a file should have for the rules to recognise it, when it differs only in the case of its ending:
        /// "x.mzID" gives "x.mzid", "x.RAW" gives "x.raw". Null when the name already matches, or when no pattern of the
        /// form "{prefix}.ext" matches it in any case.
        /// </summary>
        public static string CaseFixedName(string fileName, PrideSubmissionRules rules = null,
            string profileId = PrideSubmissionRules.GenericProfileId)
        {
            if (string.IsNullOrEmpty(fileName)) return null;
            var profile = (rules ?? PrideSubmissionRules.Pinned).GetProfile(profileId);
            if (profile.Files.Any(e => e.MatchesByName(fileName))) return null;
            foreach (var entry in profile.Files)
            {
                foreach (var pattern in entry.Patterns)
                {
                    const string prefix = "{prefix}";
                    if (!pattern.StartsWith(prefix, StringComparison.Ordinal)) continue;
                    string ending = pattern.Substring(prefix.Length);
                    if (ending.Length == 0 || ending.IndexOfAny(new[] { '*', '?', '{' }) >= 0) continue;
                    if (fileName.Length > ending.Length && fileName.EndsWith(ending, StringComparison.OrdinalIgnoreCase))
                        return fileName.Substring(0, fileName.Length - ending.Length) + ending;
                }
            }
            return null;
        }

        private static (PrideFileRule Entry, List<PrideFileCategory> Offered) Match(PrideProfileRule profile,
            ISet<string> flags, string fileName)
        {
            if (fileName == ChecksumFileName) return (null, new List<PrideFileCategory> { PrideFileCategory.Other });

            // The rules' resolution order: a name pattern first; then (not implemented: no generic entry needs it) a
            // header fingerprint; then the extension alone, where an entry lists extensions instead of patterns.
            PrideFileRule first = null;
            var offered = new List<PrideFileCategory>();
            foreach (var entry in profile.Files)
            {
                if (!entry.MatchesByName(fileName)) continue;

                // An entry whose condition is off still makes the portal offer the file in its category's dialog (the
                // SDRF under Spectral Library, trial 2), but it does not file the file there.
                if (first == null && entry.IsActive(flags)) first = entry;
                if (!offered.Contains(entry.Category)) offered.Add(entry.Category);
            }
            if (first == null)
            {
                first = profile.Files.Where(e => e.PatternRegexes.Count == 0 && e.IsActive(flags))
                    .Where(e => e.Extensions.Any(x => fileName.EndsWith(x, StringComparison.Ordinal)))
                    .OrderBy(e => e.Status == "mandatory" ? 0 : 1)
                    .FirstOrDefault();
                if (first != null && !offered.Contains(first.Category)) offered.Add(first.Category);
            }
            if (offered.Count == 0) offered.Add(PrideFileCategory.Other);
            return (first, offered);
        }

        /// <summary>
        /// Signatures mzLib also accepts for a raw format, where PRIDE's published one is wrong. PRIDE's rules (2.4.7) give
        /// a Thermo .raw the OLE2 signature D0CF11E0A1B11AE1 at offset 0. Thermo files start 01 A1 then "Finnigan" in
        /// UTF-16LE; an OLE2 container, when a file has one, sits a few KB in. That held for all ten Thermo files checked,
        /// from an LTQ FT to an Orbitrap Exploris: the six in mzLib's tests, three full-size runs, and the
        /// trials' Q Exactive HF file, which PRIDE's portal accepted (2026-11-17 and 11-18). Read literally, the rule
        /// rejects them all. Reported as PRIDE-Archive/pride-resources#119; drop this entry once PRIDE's rule is fixed.
        /// </summary>
        internal static readonly IReadOnlyDictionary<string, string[]> CorrectedSignatures = new Dictionary<string, string[]>
        {
            ["thermo"] = new[] { "01A1460069006E006E006900670061006E00" },
        };

        internal static bool IsArchive(string fileName) =>
            fileName.EndsWith(".zip", StringComparison.OrdinalIgnoreCase)
            || fileName.EndsWith(".tar.gz", StringComparison.OrdinalIgnoreCase);

        private sealed class CheckRun
        {
            private readonly PrideSubmissionRules rules;
            private readonly PrideProfileRule profile;
            private readonly ISet<string> flags;
            private readonly CancellationToken token;
            private readonly Dictionary<PrideSubmissionFile, PrideFileRule> entryOf = new();

            public CheckRun(PrideSubmissionRules rules, PrideProfileRule profile, ISet<string> flags, CancellationToken token)
            {
                this.rules = rules;
                this.profile = profile;
                this.flags = flags;
                this.token = token;
            }

            public List<PrideSubmissionFile> Files { get; } = new();
            public List<PrideSubmissionFinding> Findings { get; } = new();

            private void Add(PrideCheckSeverity severity, string rule, string file, string message) =>
                Findings.Add(new PrideSubmissionFinding(severity, rule, file, message));

            public void Classify(string folder)
            {
                foreach (string dir in Directory.GetDirectories(folder).Select(Path.GetFileName).OrderBy(n => n, StringComparer.Ordinal))
                    Add(PrideCheckSeverity.Error, "mzlib.flat_folder", dir,
                        $"'{dir}' is a folder. PRIDE's upload folder takes files only: zip a folder (a Bruker .d, for one) first.");

                var members = new List<PrideSubmissionFile>();
                foreach (var path in Directory.GetFiles(folder).OrderBy(p => Path.GetFileName(p), StringComparer.Ordinal))
                {
                    token.ThrowIfCancellationRequested();
                    string name = Path.GetFileName(path);
                    long length = new FileInfo(path).Length;
                    var (entry, offered) = Match(profile, flags, name);

                    foreach (string rejected in rules.RejectedCompressionFormats)
                        if (name.EndsWith("." + rejected, StringComparison.OrdinalIgnoreCase))
                            Add(PrideCheckSeverity.Error, "compression.rejected_formats", name,
                                $"'{name}' is a {rejected} archive, a format PRIDE rejects. Use zip or tar.gz.");

                    var category = entry?.Category ?? PrideFileCategory.Other;
                    if (entry == null && IsArchive(name))
                    {
                        // The rules have no pattern for an analysis archive: they say the tool's output goes in one, and
                        // that the files inside it are filed by the same profile. The portal filed ours as Analysis.
                        category = PrideFileCategory.Analysis;
                        offered = new List<PrideFileCategory> { PrideFileCategory.Analysis };
                        members.AddRange(ReadMembers(path, name));
                        if (rules.RecommendedMaxArchiveSizeGb is double gb && length > gb * 1e9)
                            Add(PrideCheckSeverity.Warning, "compression.recommended_max_archive_size_gb", name,
                                $"'{name}' is {length / 1e9:0.#} GB, over the {gb} GB PRIDE recommends for one archive.");
                    }
                    else if (entry == null && name != ChecksumFileName)
                    {
                        Add(PrideCheckSeverity.Info, "file_classification.unmatched_file", name,
                            $"'{name}' matches no file in PRIDE's '{profile.Id}' profile, so it will be filed as Other."
                            + CaseHint(name));
                    }

                    var file = new PrideSubmissionFile
                    {
                        Name = name, Category = category, Entry = entry?.Name, OfferedUnder = offered, Length = length,
                    };
                    Files.Add(file);
                    if (entry != null) entryOf[file] = entry;
                }
                Files.AddRange(members);
            }

            private string CaseHint(string name)
            {
                string fixedName = CaseFixedName(name, rules, profile.Id);
                return fixedName == null ? "" : $" PRIDE matches names case-sensitively: '{fixedName}' would match.";
            }

            private List<PrideSubmissionFile> ReadMembers(string path, string archiveName)
            {
                var members = new List<PrideSubmissionFile>();
                var found = new List<(string Name, long Length)>();
                try
                {
                    if (archiveName.EndsWith(".zip", StringComparison.OrdinalIgnoreCase))
                    {
                        using var zip = ZipFile.OpenRead(path);
                        foreach (var e in zip.Entries)
                            if (e.Name.Length > 0) found.Add((e.Name, e.Length));
                    }
                    else
                    {
                        using var stream = File.OpenRead(path);
                        using var gzip = new GZipStream(stream, CompressionMode.Decompress);
                        using var tar = new TarReader(gzip);
                        while (tar.GetNextEntry() is { } e)
                            if (e.EntryType is TarEntryType.RegularFile or TarEntryType.V7RegularFile)
                                found.Add((Path.GetFileName(e.Name), e.Length));
                    }
                }
                catch (Exception e) when (e is InvalidDataException or IOException or FormatException)
                {
                    Add(PrideCheckSeverity.Error, "raw_data_validation.file_integrity", archiveName,
                        $"'{archiveName}' could not be read as an archive: {e.Message}");
                    return members;
                }

                foreach (var (name, length) in found)
                {
                    var (entry, offered) = Match(profile, flags, name);
                    var member = new PrideSubmissionFile
                    {
                        Name = name, ArchiveName = archiveName, Category = entry?.Category ?? PrideFileCategory.Other,
                        Entry = entry?.Name, OfferedUnder = offered, Length = length,
                    };
                    if (entry != null) entryOf[member] = entry;
                    else
                        Add(PrideCheckSeverity.Info, "file_classification.unmatched_file", name,
                            $"'{name}' in '{archiveName}' matches no file in PRIDE's '{profile.Id}' profile (filed as Other).");
                    members.Add(member);
                }
                return members;
            }

            public void CheckRawFormats(string folder)
            {
                foreach (var file in Files.Where(f => f.ArchiveName == null && f.Category == PrideFileCategory.Raw))
                {
                    token.ThrowIfCancellationRequested();
                    if (rules.MaxSingleRawFileSizeGb is double gb && file.Length > gb * 1e9)
                        Add(PrideCheckSeverity.Error, "limits.max_single_raw_file_size_gb", file.Name,
                            $"'{file.Name}' is over PRIDE's {gb} GB limit for one raw file.");

                    var format = rules.RawFormats
                        .SelectMany(f => f.Extensions.Select(x => (Format: f, Extension: x)))
                        .Where(p => file.Name.EndsWith(p.Extension, StringComparison.Ordinal))
                        .OrderByDescending(p => p.Extension.Length)
                        .Select(p => p.Format)
                        .FirstOrDefault();
                    if (format?.Verification == null) continue;

                    string path = Path.Combine(folder, file.Name);
                    string method = (string)format.Verification["method"];
                    switch (method)
                    {
                        case "magic_bytes":
                            CheckMagicBytes(path, file.Name, format);
                            break;
                        case "xml_root_element":
                            CheckXmlRoot(path, file.Name, format);
                            break;
                        default:
                            Add(PrideCheckSeverity.Info, "raw_formats." + format.Id, file.Name,
                                $"'{file.Name}': PRIDE checks a {format.Id} file by '{method}', which mzLib does not check.");
                            break;
                    }
                }
            }

            private void CheckMagicBytes(string path, string name, PrideRawFormatRule format)
            {
                var v = format.Verification;
                long offset = (long?)v["offset"] ?? 0;
                string expected = ((string)v["hex_value"] ?? "").ToUpperInvariant();
                var severity = Severity((string)v["severity_on_fail"], PrideCheckSeverity.Error);

                var accepted = new List<string> { expected };
                if (CorrectedSignatures.TryGetValue(format.Id, out var corrected)) accepted.AddRange(corrected);
                if (!accepted.Any(signature => StartsWith(path, offset, signature)))
                    Add(severity, "raw_formats." + format.Id, name,
                        $"'{name}' does not start with the {format.Id} signature PRIDE checks for, so it is not a real {format.Id} file or it is damaged.");
            }

            private static bool StartsWith(string path, long offset, string hex)
            {
                int length = hex.Length / 2;
                var buffer = new byte[length];
                using var stream = File.OpenRead(path);
                if (stream.Length < offset + length) return false;
                stream.Position = offset;
                return stream.ReadAtLeast(buffer, length, throwOnEndOfStream: false) == length
                    && Convert.ToHexString(buffer) == hex.ToUpperInvariant();
            }

            private void CheckXmlRoot(string path, string name, PrideRawFormatRule format)
            {
                var v = format.Verification;
                var accepted = PrideSubmissionRules.Strings(v["accepted_roots"]);
                string ns = (string)v["namespace"];
                var severity = Severity((string)v["severity_on_fail"], PrideCheckSeverity.Error);
                string root = null, rootNamespace = null;
                try
                {
                    using var stream = File.OpenRead(path);
                    using Stream content = name.EndsWith(".gz", StringComparison.OrdinalIgnoreCase)
                        ? new GZipStream(stream, CompressionMode.Decompress)
                        : stream;
                    using var xml = XmlReader.Create(content, new XmlReaderSettings
                    {
                        DtdProcessing = DtdProcessing.Prohibit, XmlResolver = null, IgnoreComments = true,
                    });
                    xml.MoveToContent();
                    root = xml.LocalName;
                    rootNamespace = xml.NamespaceURI;
                }
                catch (Exception e) when (e is XmlException or InvalidDataException or IOException)
                {
                    Add(severity, "raw_formats." + format.Id, name, $"'{name}' could not be read as {format.Id}: {e.Message}");
                    return;
                }
                if (!accepted.Contains(root) || (ns != null && rootNamespace != ns))
                    Add(severity, "raw_formats." + format.Id, name,
                        $"'{name}' has the root element '{root}' in '{rootNamespace}'; PRIDE wants one of {string.Join(", ", accepted)} in '{ns}'.");
            }

            public void CheckContents()
            {
                var unchecked_ = new HashSet<string>(StringComparer.Ordinal);
                foreach (var (file, entry) in entryOf.Select(p => (p.Key, p.Value)))
                {
                    var verification = entry.ContentVerification;
                    if (verification == null) continue;
                    string method = (string)verification["method"];
                    if (method == "file_not_empty")
                    {
                        if (file.Length == 0)
                            Add(Severity((string)verification["severity_on_empty"], PrideCheckSeverity.Error),
                                "files." + entry.Name, file.Name, $"'{file.Name}' is empty.");
                    }
                    else if (unchecked_.Add(entry.Name + "/" + method))
                    {
                        Add(PrideCheckSeverity.Info, "files." + entry.Name, file.Name,
                            $"PRIDE checks the contents of '{entry.Name}' files by '{method}', which mzLib does not check.");
                    }
                }
            }

            public void CheckPresence()
            {
                foreach (var entry in profile.Files)
                {
                    string status = entry.EffectiveStatus(flags);
                    if (status == null || entryOf.Values.Contains(entry)) continue;
                    var severity = status switch
                    {
                        "mandatory" => PrideCheckSeverity.Error,
                        "recommended" => PrideCheckSeverity.Warning,
                        _ => PrideCheckSeverity.Info,
                    };
                    string what = entry.Patterns.Count > 0
                        ? "looks for " + string.Join(", ", entry.Patterns)
                        : $"files one by its ending ({string.Join(", ", entry.Extensions)}) only when no name pattern took it first";
                    Add(severity, "files." + entry.Name, null,
                        $"No {entry.Name} file ({status}, {entry.Category}): PRIDE's '{profile.Id}' profile {what}.");
                }
            }

            public void CheckCrossFileRules()
            {
                foreach (var rule in profile.CrossFileRules)
                {
                    string id = (string)rule["id"] ?? "cross_file_rule";
                    string type = (string)rule["rule_type"];
                    var severity = Severity((string)rule["severity"], PrideCheckSeverity.Error);
                    foreach (var conditional in (rule["conditional_severity"] as JArray ?? new JArray()).Cast<JObject>())
                    {
                        if (flags.Contains((string)conditional["condition_flag"] ?? ""))
                        {
                            severity = Severity((string)conditional["severity"], severity);
                            break;
                        }
                    }

                    if (type == "file_count")
                    {
                        var category = PrideSubmissionRules.ParseCategory((string)rule["category"]);
                        int count = Files.Count(f => f.ArchiveName == null && f.Category == category);
                        int? min = (int?)rule["min"];
                        int? max = (int?)rule["max"];
                        if (min is int least && count < least)
                            Add(severity, id, null, $"{count} {category} files; PRIDE wants at least {least}. {(string)rule["description"]}".TrimEnd());
                        if (max is int most && count > most)
                            Add(severity, id, null, $"{count} {category} files; PRIDE allows at most {most}. {(string)rule["description"]}".TrimEnd());
                    }
                    else
                    {
                        var extensions = PrideSubmissionRules.Strings(rule["applies_to_extensions"]);
                        bool applies = extensions.Count == 0
                            || Files.Any(f => f.ArchiveName == null && extensions.Any(x => f.Name.EndsWith(x, StringComparison.Ordinal)));
                        if (applies)
                            Add(PrideCheckSeverity.Info, id, null,
                                $"PRIDE's rule '{id}' ({type}) is not checked by mzLib.");
                    }
                }
            }

            public void CheckChecksums(string folder)
            {
                const string rule = "mzlib.checksum";
                string path = Path.Combine(folder, ChecksumFileName);
                if (!File.Exists(path))
                {
                    Add(PrideCheckSeverity.Warning, rule, null,
                        $"No {ChecksumFileName}: PRIDE asks for one, listing each file's name and SHA-1, tab-separated.");
                    return;
                }

                var listed = new Dictionary<string, string>(StringComparer.Ordinal);
                int lineNumber = 0;
                foreach (string raw in File.ReadLines(path))
                {
                    lineNumber++;
                    string line = raw.TrimEnd('\r');
                    if (line.Length == 0) continue;
                    string[] parts = line.Split('\t');
                    if (parts.Length != 2 || parts[1].Length != 40 || !parts[1].All(Uri.IsHexDigit))
                    {
                        Add(PrideCheckSeverity.Error, rule, ChecksumFileName,
                            $"Line {lineNumber} of {ChecksumFileName} is not a file name, a tab and a 40-digit SHA-1.");
                        continue;
                    }
                    if (!listed.TryAdd(parts[0], parts[1].ToLowerInvariant()))
                        Add(PrideCheckSeverity.Error, rule, parts[0], $"{ChecksumFileName} lists '{parts[0]}' twice.");
                }

                foreach (var file in Files.Where(f => f.ArchiveName == null && f.Name != ChecksumFileName))
                {
                    token.ThrowIfCancellationRequested();
                    if (!listed.TryGetValue(file.Name, out string expected))
                    {
                        Add(PrideCheckSeverity.Error, rule, file.Name, $"{ChecksumFileName} does not list '{file.Name}'.");
                        continue;
                    }
                    if (Sha1Hex(Path.Combine(folder, file.Name), token) != expected)
                        Add(PrideCheckSeverity.Error, rule, file.Name,
                            $"'{file.Name}' does not have the SHA-1 {ChecksumFileName} gives it: changed since, or damaged.");
                }
                foreach (string name in listed.Keys.Where(n => !Files.Any(f => f.ArchiveName == null && f.Name == n)))
                    Add(PrideCheckSeverity.Error, rule, name, $"{ChecksumFileName} lists '{name}', which is not in the folder.");
            }

            private static PrideCheckSeverity Severity(string value, PrideCheckSeverity fallback) => value switch
            {
                "error" => PrideCheckSeverity.Error,
                "warning" => PrideCheckSeverity.Warning,
                "info" => PrideCheckSeverity.Info,
                _ => fallback,
            };
        }

        /// <summary>A file's SHA-1 in lower-case hex, the form PRIDE accepted in <c>checksum.txt</c>.</summary>
        public static string Sha1Hex(string path, CancellationToken cancellationToken = default)
        {
            using var stream = new FileStream(path, FileMode.Open, FileAccess.Read, FileShare.Read, 1 << 20);
            using var hash = IncrementalHash.CreateHash(HashAlgorithmName.SHA1);
            var buffer = new byte[1 << 20];
            int read;
            while ((read = stream.Read(buffer, 0, buffer.Length)) > 0)
            {
                cancellationToken.ThrowIfCancellationRequested();
                hash.AppendData(buffer, 0, read);
            }
            return Convert.ToHexStringLower(hash.GetHashAndReset());
        }
    }
}
