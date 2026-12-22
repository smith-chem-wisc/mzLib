using UsefulProteomicsDatabases;

namespace Readers
{
    /// <summary>One file of a built deposit: its name in the package, where it came from, and what was done to it.</summary>
    public sealed record PrideDepositFile
    {
        /// <summary>Its name in the package folder.</summary>
        public string Name { get; init; } = "";

        /// <summary>The category PRIDE's rules file it under.</summary>
        public PrideFileCategory Category { get; init; }

        /// <summary>
        /// The input it was made from, as given, or null for a file the packager wrote from nothing
        /// (<c>checksum.txt</c>). An archive names no single source.
        /// </summary>
        public string? Source { get; init; }

        /// <summary>What was done: "copied", "renamed from x.mzID", "converted from x.raw", "decompressed", "zipped".</summary>
        public string Action { get; init; } = "";

        /// <summary>Its SHA-1, lower-case hex, as <c>checksum.txt</c> gives it; null for <c>checksum.txt</c> itself.</summary>
        public string? Sha1 { get; init; }

        /// <summary>Its size in bytes.</summary>
        public long Length { get; init; }
    }

    /// <summary>
    /// What <see cref="PrideDepositPackage.Build"/> made: the package folder, its files, what the packager found, PRIDE's
    /// rules' verdict on the folder, and the portal sheet.
    /// </summary>
    public sealed class PrideDepositResult
    {
        internal PrideDepositResult(string packageFolder, IReadOnlyList<PrideDepositFile> files,
            IReadOnlyList<PrideSubmissionFinding> findings, PrideSubmissionReport check, string portalSheet)
        {
            PackageFolder = packageFolder;
            Files = files;
            Findings = findings;
            Check = check;
            PortalSheet = portalSheet;
        }

        /// <summary>The finished package: upload every file in it, and nothing else.</summary>
        public string PackageFolder { get; }

        /// <summary>The package's files, in upload order (largest last), then <c>checksum.txt</c>.</summary>
        public IReadOnlyList<PrideDepositFile> Files { get; }

        /// <summary>
        /// What the packager itself found, with "mzlib.deposit." rule ids: files left out and why, names changed to match
        /// PRIDE's rules, spectra the mzIDs cite that their peak list lacks, local folders in archived files, SDRF cells to
        /// fill. Errors first.
        /// </summary>
        public IReadOnlyList<PrideSubmissionFinding> Findings { get; }

        /// <summary>The pre-flight check of the finished folder against PRIDE's pinned rules.</summary>
        public PrideSubmissionReport Check { get; }

        /// <summary>
        /// The portal sheet, as Markdown: the text for each box of PRIDE's submission portal, in its order, with what the
        /// SDRF says about species, tissue, modifications and quantification. Kept out of the package: written there, it
        /// would be uploaded.
        /// </summary>
        public string PortalSheet { get; }

        /// <summary>True when the packager or the pre-flight check found an error: PRIDE would not accept the package as it is.</summary>
        public bool HasErrors => Check.HasErrors || Findings.Any(f => f.Severity == PrideCheckSeverity.Error);
    }
}
