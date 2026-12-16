using System;
using System.Collections.Generic;
using System.Linq;
using System.Text;

namespace UsefulProteomicsDatabases
{
    /// <summary>PRIDE's file categories, in the order its portal lists them.</summary>
    public enum PrideFileCategory
    {
        /// <summary>Instrument data: vendor files, or gzipped mzML.</summary>
        Raw,

        /// <summary>The analysis tool's own output, usually one archive.</summary>
        Analysis,

        /// <summary>PSI formats of the results: mzIdentML, mzTab.</summary>
        Standard,

        /// <summary>Peak lists: plain mzML, MGF.</summary>
        Peak,

        /// <summary>Spectral libraries.</summary>
        SpectralLibrary,

        /// <summary>The searched protein sequences, uncompressed FASTA.</summary>
        Fasta,

        /// <summary>The SDRF.</summary>
        Metadata,

        /// <summary>Everything else, and anything the rules do not recognise.</summary>
        Other
    }

    /// <summary>How much a finding matters, as PRIDE's rules grade it.</summary>
    public enum PrideCheckSeverity
    {
        /// <summary>A note; never stops a submission.</summary>
        Info,

        /// <summary>The submission can go ahead, but the issue should be looked at.</summary>
        Warning,

        /// <summary>The submission cannot go ahead.</summary>
        Error
    }

    /// <summary>
    /// One finding of <see cref="PrideSubmissionCheck"/>. <see cref="RuleId"/> is the id of PRIDE's rule (e.g.
    /// "gen_raw_file_count", or "files.raw_files" for a file entry), or an "mzlib." id for a check of mzLib's own.
    /// </summary>
    public sealed record PrideSubmissionFinding(PrideCheckSeverity Severity, string RuleId, string FileName, string Message)
    {
        public override string ToString() =>
            $"{Severity}: {Message} [{RuleId}]";
    }

    /// <summary>
    /// One file of a submission as PRIDE's rules read it. A member of an analysis archive has
    /// <see cref="ArchiveName"/> set and is named by its base name, as the portal lists it.
    /// </summary>
    public sealed record PrideSubmissionFile
    {
        /// <summary>The file's name; for an archive member, its base name.</summary>
        public string Name { get; init; }

        /// <summary>The archive the file is in, or null for a file of the submission itself.</summary>
        public string ArchiveName { get; init; }

        /// <summary>The category PRIDE files it under: the first profile entry whose pattern it matches.</summary>
        public PrideFileCategory Category { get; init; }

        /// <summary>The profile entry it matched, e.g. "raw_files", or null when it matched none.</summary>
        public string Entry { get; init; }

        /// <summary>
        /// Every category whose entries match the file's name. The portal offers the file in each of these categories'
        /// file dialogs, ticked only under <see cref="Category"/>: <c>experiment.sdrf.tsv</c> is also offered as Analysis
        /// and as Spectral Library, because ".tsv" matches both.
        /// </summary>
        public IReadOnlyList<PrideFileCategory> OfferedUnder { get; init; } = Array.Empty<PrideFileCategory>();

        /// <summary>Its size in bytes (uncompressed, for an archive member).</summary>
        public long Length { get; init; }
    }

    /// <summary>What <see cref="PrideSubmissionCheck"/> found: each file's category, and every finding.</summary>
    public sealed class PrideSubmissionReport
    {
        internal PrideSubmissionReport(string rulesVersion, string profileId, IReadOnlyList<PrideSubmissionFile> files,
            IReadOnlyList<PrideSubmissionFinding> findings)
        {
            RulesVersion = rulesVersion;
            ProfileId = profileId;
            Files = files;
            Findings = findings;
        }

        /// <summary>The version of PRIDE's rules applied, e.g. "2.4.7".</summary>
        public string RulesVersion { get; }

        /// <summary>The tool profile applied, e.g. "generic".</summary>
        public string ProfileId { get; }

        /// <summary>The submission's files, then the members of its analysis archives.</summary>
        public IReadOnlyList<PrideSubmissionFile> Files { get; }

        /// <summary>Every finding, errors first.</summary>
        public IReadOnlyList<PrideSubmissionFinding> Findings { get; }

        /// <summary>True when any finding is an <see cref="PrideCheckSeverity.Error"/>: PRIDE would not accept the submission.</summary>
        public bool HasErrors => Findings.Any(f => f.Severity == PrideCheckSeverity.Error);

        /// <summary>The findings, one per line, errors first.</summary>
        public override string ToString()
        {
            var text = new StringBuilder();
            text.Append("PRIDE rules ").Append(RulesVersion).Append(", profile ").Append(ProfileId).Append(": ")
                .Append(Count(Files.Count(f => f.ArchiveName == null), "file")).Append(", ")
                .Append(Count(Findings.Count(f => f.Severity == PrideCheckSeverity.Error), "error")).Append(", ")
                .Append(Count(Findings.Count(f => f.Severity == PrideCheckSeverity.Warning), "warning")).Append('.');
            foreach (var finding in Findings) text.AppendLine().Append(finding);
            return text.ToString();
        }

        private static string Count(int n, string noun) => n + " " + noun + (n == 1 ? "" : "s");
    }
}
