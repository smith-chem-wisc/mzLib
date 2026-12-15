using System;
using System.Collections.Generic;
using System.IO;
using System.Linq;
using System.Text;
using System.Text.RegularExpressions;
using MzLibUtil;
using Newtonsoft.Json;
using Newtonsoft.Json.Linq;

namespace UsefulProteomicsDatabases
{
    /// <summary>
    /// PRIDE's published rules for what a submission must hold, its <c>pride-submission-validation.yaml</c>
    /// (PRIDE-Archive/pride-resources): the file categories, each analysis tool's profile of files by name, the raw formats
    /// and their signatures, and the cross-file counts. <see cref="PrideSubmissionCheck"/> applies them to a folder before
    /// upload.
    /// </summary>
    /// <remarks>
    /// <para>The rules are <b>pinned</b>, as the vocabularies are: mzLib embeds one snapshot, converted from PRIDE's YAML
    /// to JSON when it was pinned, so the check needs no YAML library (<c>Resources/PROVENANCE.md</c> names the commit). A
    /// test fails when the JSON is not that YAML's conversion.</para>
    /// <para>PRIDE's web portal applies its own copy of these rules, and it can change them without notice. Choosing
    /// MetaMorpheus in the portal applied the <see cref="GenericProfileId">generic</see> profile (training-mode trial,
    /// 2026-11-17), which has no MetaMorpheus-specific rules.</para>
    /// </remarks>
    public sealed class PrideSubmissionRules
    {
        /// <summary>The profile PRIDE applies to a tool it has no profile for, MetaMorpheus among them: "Other Tools".</summary>
        public const string GenericProfileId = "generic";

        internal const string PinnedResourceName = "UsefulProteomicsDatabases.Resources.pride-submission-validation.json";

        private static readonly Lazy<PrideSubmissionRules> LazyPinned = new(() => Parse(ReadPinnedJson()));

        private readonly Dictionary<string, PrideProfileRule> profiles;

        private PrideSubmissionRules(string version, Dictionary<string, PrideProfileRule> profiles,
            IReadOnlyList<PrideRawFormatRule> rawFormats, IReadOnlyList<string> rejectedCompressionFormats,
            double? recommendedMaxArchiveSizeGb, double? maxSingleRawFileSizeGb)
        {
            Version = version;
            this.profiles = profiles;
            RawFormats = rawFormats;
            RejectedCompressionFormats = rejectedCompressionFormats;
            RecommendedMaxArchiveSizeGb = recommendedMaxArchiveSizeGb;
            MaxSingleRawFileSizeGb = maxSingleRawFileSizeGb;
        }

        /// <summary>The snapshot mzLib embeds (<c>Resources/PROVENANCE.md</c>).</summary>
        public static PrideSubmissionRules Pinned => LazyPinned.Value;

        /// <summary>The rules' own version, e.g. "2.4.7".</summary>
        public string Version { get; }

        /// <summary>The tool profiles, by id, in the rules' order.</summary>
        public IReadOnlyList<string> ProfileIds => profiles.Keys.ToList();

        internal IReadOnlyList<PrideRawFormatRule> RawFormats { get; }
        internal IReadOnlyList<string> RejectedCompressionFormats { get; }
        internal double? RecommendedMaxArchiveSizeGb { get; }
        internal double? MaxSingleRawFileSizeGb { get; }

        /// <summary>
        /// Reads rules from the JSON form of PRIDE's YAML, as embedded. Throws <see cref="MzLibException"/> when the text is
        /// not that shape.
        /// </summary>
        public static PrideSubmissionRules Parse(string json)
        {
            if (json is null) throw new ArgumentNullException(nameof(json));
            JObject root;
            try
            {
                root = JObject.Parse(json);
            }
            catch (JsonException e)
            {
                throw new MzLibException("PRIDE's submission rules are not valid JSON: " + e.Message, e);
            }

            string version = (string)root["version"] ?? throw Malformed("no version");

            var profiles = new Dictionary<string, PrideProfileRule>(StringComparer.Ordinal);
            foreach (JObject tool in Array(root, "tools").Cast<JObject>())
            {
                var profile = PrideProfileRule.Parse(tool);
                if (!profiles.TryAdd(profile.Id, profile)) throw Malformed($"two tool profiles named '{profile.Id}'");
            }

            var rawFormats = Array(root, "raw_formats").Cast<JObject>().Select(PrideRawFormatRule.Parse).ToList();
            var rejected = Strings(root["compression"]?["rejected_formats"]);
            double? archiveGb = (double?)root["compression"]?["recommended_max_archive_size_gb"];
            double? rawGb = (double?)root["limits"]?["max_single_raw_file_size_gb"];

            return new PrideSubmissionRules(version, profiles, rawFormats, rejected, archiveGb, rawGb);
        }

        /// <summary>The profile with this id. Throws <see cref="ArgumentException"/> for an id the rules do not have.</summary>
        internal PrideProfileRule GetProfile(string profileId)
        {
            if (profileId != null && profiles.TryGetValue(profileId, out var profile)) return profile;
            throw new ArgumentException(
                $"PRIDE's rules (version {Version}) have no profile '{profileId}'. They have: {string.Join(", ", profiles.Keys)}.",
                nameof(profileId));
        }

        internal static string ReadPinnedJson()
        {
            using var stream = typeof(PrideSubmissionRules).Assembly.GetManifestResourceStream(PinnedResourceName)
                ?? throw new MzLibException(
                    $"Could not find embedded resource '{PinnedResourceName}'. It should be declared as an " +
                    "EmbeddedResource in UsefulProteomicsDatabases.csproj.");
            using var reader = new StreamReader(stream, Encoding.UTF8);
            return reader.ReadToEnd();
        }

        internal static MzLibException Malformed(string what) =>
            new("PRIDE's submission rules are not in the expected shape: " + what + ".");

        internal static JArray Array(JToken parent, string key) =>
            parent[key] as JArray ?? throw Malformed($"no '{key}' list");

        internal static List<string> Strings(JToken token) =>
            token is JArray array ? array.Select(t => (string)t).Where(s => !string.IsNullOrEmpty(s)).ToList() : new List<string>();

        internal static PrideFileCategory ParseCategory(string value) => value switch
        {
            "RAW" => PrideFileCategory.Raw,
            "ANALYSIS" => PrideFileCategory.Analysis,
            "STANDARD" => PrideFileCategory.Standard,
            "PEAK" => PrideFileCategory.Peak,
            "SPECTRAL_LIBRARY" => PrideFileCategory.SpectralLibrary,
            "FASTA" => PrideFileCategory.Fasta,
            "METADATA" => PrideFileCategory.Metadata,
            "OTHER" => PrideFileCategory.Other,
            _ => throw Malformed($"unknown file category '{value}'"),
        };
    }

    /// <summary>One tool's profile: the files it names, and the counts across them.</summary>
    internal sealed class PrideProfileRule
    {
        public string Id { get; private init; }
        public string Name { get; private init; }
        public IReadOnlyList<PrideFileRule> Files { get; private init; }
        public IReadOnlyList<JObject> CrossFileRules { get; private init; }

        /// <summary>The archive name the profile recommends for the analysis files, e.g. "analysis_results.zip".</summary>
        public string RecommendedArchiveName { get; private init; }

        public static PrideProfileRule Parse(JObject tool)
        {
            string id = (string)tool["id"] ?? throw PrideSubmissionRules.Malformed("a tool profile without an id");
            return new PrideProfileRule
            {
                Id = id,
                Name = (string)tool["name"] ?? id,
                Files = (tool["files"] as JArray ?? new JArray()).Cast<JObject>().Select(PrideFileRule.Parse).ToList(),
                CrossFileRules = (tool["cross_file_rules"] as JArray ?? new JArray()).Cast<JObject>().ToList(),
                RecommendedArchiveName = (string)tool["compression"]?["recommended_name"],
            };
        }
    }

    /// <summary>One file entry of a profile: how a file is recognised, its category, and whether it must be there.</summary>
    internal sealed class PrideFileRule
    {
        public string Name { get; private init; }

        /// <summary>mandatory, recommended, optional (or not_required, through an override).</summary>
        public string Status { get; private init; }

        public PrideFileCategory Category { get; private init; }

        /// <summary>The patterns as PRIDE writes them, e.g. "{prefix}.mzid".</summary>
        public IReadOnlyList<string> Patterns { get; private init; }

        /// <summary>
        /// The patterns as anchored, case-sensitive regular expressions. PRIDE matches case-sensitively on Linux, where its
        /// portal runs, so "x.mzID" is not "{prefix}.mzid".
        /// </summary>
        public IReadOnlyList<Regex> PatternRegexes { get; private init; }

        /// <summary>The extensions of an entry recognised by extension alone (<c>possible_file_extensions</c>).</summary>
        public IReadOnlyList<string> Extensions { get; private init; }

        public bool Conditional { get; private init; }
        public string ConditionFlag { get; private init; }
        public IReadOnlyList<(string Flag, string Status)> Overrides { get; private init; }
        public JObject ContentVerification { get; private init; }

        public static PrideFileRule Parse(JObject entry)
        {
            string name = (string)entry["name"] ?? throw PrideSubmissionRules.Malformed("a file entry without a name");
            var patterns = PrideSubmissionRules.Strings(entry["filename_patterns"]);
            var extensions = PrideSubmissionRules.Strings(entry["possible_file_extensions"])
                .Concat(PrideSubmissionRules.Strings(entry["extensions"])).ToList();
            var overrides = (entry["conditional_override"] as JArray ?? new JArray()).Cast<JObject>()
                .Select(o => ((string)o["condition_flag"], (string)o["status"])).ToList();
            return new PrideFileRule
            {
                Name = name,
                Status = (string)entry["status"] ?? "optional",
                Category = PrideSubmissionRules.ParseCategory((string)entry["category"]
                    ?? throw PrideSubmissionRules.Malformed($"file entry '{name}' without a category")),
                Patterns = patterns,
                PatternRegexes = patterns.Select(ToRegex).ToList(),
                Extensions = extensions,
                Conditional = (bool?)entry["conditional"] ?? false,
                ConditionFlag = (string)entry["condition_flag"],
                Overrides = overrides,
                ContentVerification = entry["content_verification"] as JObject,
            };
        }

        /// <summary>
        /// Whether the entry applies, and with what status, given the submission's condition flags: a conditional entry
        /// applies only when its flag is set, and the first override whose flag is set replaces the status. Null when it
        /// does not apply.
        /// </summary>
        public string EffectiveStatus(ISet<string> flags)
        {
            if (Conditional && (ConditionFlag == null || !flags.Contains(ConditionFlag))) return null;
            string status = Status;
            foreach (var (flag, overridden) in Overrides)
            {
                if (flag != null && flags.Contains(flag))
                {
                    status = overridden;
                    break;
                }
            }
            return status == "not_required" ? null : status;
        }

        /// <summary>True for an entry that is not conditional, or whose condition flag the submission declares.</summary>
        public bool IsActive(ISet<string> flags) => !Conditional || (ConditionFlag != null && flags.Contains(ConditionFlag));

        /// <summary>True when a name matches one of the entry's patterns, or its name when it has none (PRIDE's rule).</summary>
        public bool MatchesByName(string fileName) =>
            PatternRegexes.Count > 0 ? PatternRegexes.Any(r => r.IsMatch(fileName)) : fileName == Name;

        /// <summary>
        /// PRIDE's glob: "{prefix}" is any leading text, including none; "*" is any text; "?" is one character.
        /// </summary>
        internal static Regex ToRegex(string pattern)
        {
            string escaped = Regex.Escape(pattern)
                .Replace(@"\{prefix}", ".*")
                .Replace(@"\*", ".*")
                .Replace(@"\?", ".");
            return new Regex("^" + escaped + "$", RegexOptions.CultureInvariant);
        }
    }

    /// <summary>One raw format: its extensions and how to confirm a file really is it.</summary>
    internal sealed class PrideRawFormatRule
    {
        public string Id { get; private init; }
        public PrideFileCategory Category { get; private init; }
        public IReadOnlyList<string> Extensions { get; private init; }
        public JObject Verification { get; private init; }

        public static PrideRawFormatRule Parse(JObject format) => new()
        {
            Id = (string)format["id"] ?? throw PrideSubmissionRules.Malformed("a raw format without an id"),
            Category = PrideSubmissionRules.ParseCategory((string)format["category"] ?? "RAW"),
            Extensions = PrideSubmissionRules.Strings(format["extensions"]),
            Verification = format["format_verification"] as JObject,
        };
    }
}
