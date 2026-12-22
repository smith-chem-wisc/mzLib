using System.IO.Compression;
using System.Security.Cryptography;
using MassSpectrometry;
using UsefulProteomicsDatabases;

namespace Readers
{
    /// <summary>
    /// Builds a PRIDE deposit from a finished search: a folder of exactly the files to upload to PRIDE's submission FTP
    /// folder, named and laid out as PRIDE's rules file them, with <c>checksum.txt</c>; then checks the folder against
    /// PRIDE's pinned rules (<see cref="PrideSubmissionCheck"/>) and writes the portal sheet, the text for each box of
    /// PRIDE's submission portal.
    /// </summary>
    /// <remarks>
    /// <para>What PRIDE's web portal does with a deposit was measured in three training-mode submissions (2026-11-17 and
    /// 11-18): it files each file by its name, ignores any <c>submission.px</c> (it writes its own), opens zips and files
    /// their members by name, and files a loose <c>.txt</c> as Analysis. So the package has no <c>.px</c>, the readme goes
    /// inside the archive, and every name is one PRIDE's rules match.</para>
    /// <para>Per input: a raw file is copied, its extension's case fixed to the rules' (<c>.RAW</c> is <c>.raw</c>), and a
    /// <c>.raw</c> an mzID names directly also gets an mzML peak list, because PRIDE cannot link identifications to
    /// spectra inside a vendor file. A peak list is copied. An mzID is copied as <c>.mzid</c> with its spectra and database
    /// locations pointed at the deposited files, and every spectrum it cites is checked against that peak list. A FASTA is
    /// deposited uncompressed. The SDRF is copied, with a data-file cell changed where the deposit holds its raw data under
    /// another name (<c>small.RAW</c> as <c>small.raw</c>, a Bruker <c>run1.d</c> as <c>run1.d.zip</c>). The analysis folders
    /// go into one zip, without the spectra files, the files deposited on their own and the files of a package built into
    /// them earlier.</para>
    /// <para>The package is built in a sibling folder and moved into place only when complete, so a failed build leaves no
    /// half package behind. It never builds over an existing package.</para>
    /// </remarks>
    public static class PrideDepositPackage
    {
        /// <summary>The file name PRIDE's portal files as Other; it holds each file's name and SHA-1.</summary>
        public const string ChecksumFileName = PrideSubmissionCheck.ChecksumFileName;

        /// <summary>
        /// Builds the deposit in <paramref name="packageFolder"/>, which must not exist or must be empty. Throws
        /// <see cref="ArgumentException"/> for inputs PRIDE's rules would not file as their role says (a raw file PRIDE does
        /// not know, a folder, an SDRF not named <c>*.sdrf.tsv</c>, two files of one name), <see cref="FileNotFoundException"/> or
        /// <see cref="DirectoryNotFoundException"/> for a missing input, and <see cref="IOException"/> when the package
        /// folder holds anything. What the package lacks or leaves out is reported in the result, not thrown.
        /// </summary>
        public static PrideDepositResult Build(PrideDepositInputs inputs, string packageFolder,
            CancellationToken cancellationToken = default)
        {
            ArgumentNullException.ThrowIfNull(inputs);
            ArgumentException.ThrowIfNullOrEmpty(packageFolder);
            string final = Path.GetFullPath(packageFolder).TrimEnd(Path.DirectorySeparatorChar, Path.AltDirectorySeparatorChar);
            if (File.Exists(final) || (Directory.Exists(final) && Directory.EnumerateFileSystemEntries(final).Any()))
                throw new IOException(
                    $"The package folder '{Path.GetFileName(final)}' already holds files; the packager never builds over a package.");

            var builder = new Builder(inputs, final, cancellationToken);
            builder.Plan();

            string staging = final + ".partial-" + Guid.NewGuid().ToString("N").Substring(0, 8);
            Directory.CreateDirectory(staging);
            try
            {
                var result = builder.Run(staging);
                if (Directory.Exists(final)) Directory.Delete(final);
                Directory.Move(staging, final);
                return result;
            }
            catch
            {
                try { Directory.Delete(staging, recursive: true); } catch (IOException) { } catch (UnauthorizedAccessException) { }
                throw;
            }
        }

        /// <summary>Extensions of spectra files, which never go into the analysis archive.</summary>
        private static readonly string[] SpectraExtensions =
        {
            ".raw", ".mzml", ".mzxml", ".mgf", ".mzml.gz", ".mgf.gz", ".wiff", ".wiff2", ".wiff.scan", ".baf", ".tdf", ".tdf_bin",
            ".tsf", ".tsf_bin", ".d.zip", ".raw.zip", ".msalign", ".ms2", ".dta", ".pkl",
        };

        /// <summary>What a compressed raw file or folder's name gains, in PRIDE's patterns: a Bruker run1.d is deposited as run1.d.zip.</summary>
        private static readonly string[] CompressedEndings = { ".zip", ".tar.gz", ".7z", ".gz" };

        /// <summary>Settings, logs and prose, which name local folders: scanned for them before they are archived.</summary>
        private static readonly string[] TextExtensions =
            { ".toml", ".txt", ".json", ".log", ".ini", ".cfg", ".params", ".yaml", ".yml", ".config" };

        private static bool HasAnyExtension(string name, IEnumerable<string> extensions) =>
            extensions.Any(x => name.EndsWith(x, StringComparison.OrdinalIgnoreCase));

        private enum Role { Raw, PeakList, Fasta, Sdrf }

        private sealed record Planned(Role Role, string Path, string DepositedName);

        private sealed class Builder
        {
            private readonly PrideDepositInputs inputs;
            private readonly string final;
            private readonly CancellationToken token;
            private readonly List<PrideSubmissionFinding> findings = new();
            private readonly List<PrideDepositFile> files = new();

            // Inputs deposited on their own, by their own file name (case-insensitive, as Windows file names are).
            private readonly Dictionary<string, Planned> byInputName = new(StringComparer.OrdinalIgnoreCase);
            private readonly List<(string Path, string DepositedName)> mzids = new();
            private readonly List<string> archivedDatabases = new();
            private readonly Dictionary<string, string> renamedRaws = new(StringComparer.Ordinal);
            private readonly HashSet<string> depositedNames = new(StringComparer.OrdinalIgnoreCase);
            private readonly HashSet<string> ownPaths = new(StringComparer.OrdinalIgnoreCase);

            // Raw files to write as mzML (by input name), and the spectrum IDs each mzML must hold (by deposited name).
            private readonly Dictionary<string, string> rawsToConvert = new(StringComparer.OrdinalIgnoreCase);
            private readonly Dictionary<string, List<(string Mzid, HashSet<string> Ids)>> citedByPeakList = new(StringComparer.OrdinalIgnoreCase);

            public Builder(PrideDepositInputs inputs, string final, CancellationToken token)
            {
                this.inputs = inputs;
                this.final = final;
                this.token = token;
            }

            private void Add(PrideCheckSeverity severity, string rule, string? file, string message) =>
                findings.Add(new PrideSubmissionFinding(severity, "mzlib.deposit." + rule, file, message));

            /// <summary>Checks every input and decides every deposited name, before anything is written.</summary>
            public void Plan()
            {
                foreach (string raw in inputs.RawFiles) PlanFile(Role.Raw, raw, PrideFileCategory.Raw, "raw file");
                foreach (string peak in inputs.PeakListFiles) PlanFile(Role.PeakList, peak, PrideFileCategory.Peak, "peak list");
                foreach (string db in inputs.DatabaseFiles)
                {
                    RequireFile(db);
                    string name = Path.GetFileName(db);
                    string plain = name.EndsWith(".gz", StringComparison.OrdinalIgnoreCase) ? name[..^3] : name;
                    if (plain.EndsWith(".fasta", StringComparison.OrdinalIgnoreCase) || plain.EndsWith(".fa", StringComparison.OrdinalIgnoreCase))
                    {
                        string deposited = PrideSubmissionCheck.CaseFixedName(plain) ?? plain;
                        Claim(deposited, db);
                        byInputName[name] = new Planned(Role.Fasta, db, deposited);
                    }
                    else
                    {
                        archivedDatabases.Add(db);
                        ownPaths.Add(Path.GetFullPath(db));
                    }
                }
                if (inputs.SdrfFile != null) PlanFile(Role.Sdrf, inputs.SdrfFile, PrideFileCategory.Metadata, "SDRF");
                foreach (string mzid in inputs.MzIdentMLFiles)
                {
                    RequireFile(mzid);
                    string name = Path.GetFileName(mzid);
                    if (!name.EndsWith(".mzid", StringComparison.OrdinalIgnoreCase))
                        throw new ArgumentException($"'{name}' is not an mzIdentML file name (*.mzid).", nameof(inputs));
                    string deposited = name[..^5] + ".mzid";
                    Claim(deposited, mzid);
                    mzids.Add((mzid, deposited));
                }
                foreach (string folder in inputs.AnalysisFolders)
                    if (!Directory.Exists(folder))
                        throw new DirectoryNotFoundException($"The analysis folder '{Path.GetFileName(folder.TrimEnd('\\', '/'))}' does not exist.");

                string archive = inputs.AnalysisArchiveName;
                if (string.IsNullOrEmpty(archive) || !archive.EndsWith(".zip", StringComparison.Ordinal)
                    || archive.IndexOfAny(Path.GetInvalidFileNameChars()) >= 0)
                    throw new ArgumentException($"The analysis archive's name must be a file name ending in .zip, not '{archive}'.", nameof(inputs));
                if (PrideSubmissionCheck.CategoryOf(archive) != PrideFileCategory.Other)
                    throw new ArgumentException($"'{archive}' is a name PRIDE files as {PrideSubmissionCheck.CategoryOf(archive)}, not as the analysis archive.", nameof(inputs));
                Claim(archive, null);
                Claim(ChecksumFileName, null);
            }

            private void PlanFile(Role role, string path, PrideFileCategory expected, string what)
            {
                RequireFile(path);
                string name = Path.GetFileName(path);
                string deposited = PrideSubmissionCheck.CaseFixedName(name) ?? name;
                var category = PrideSubmissionCheck.CategoryOf(deposited);
                if (category != expected)
                    throw new ArgumentException(
                        $"'{name}' was given as a {what}, but PRIDE's rules file a file of that name as {category}.", nameof(inputs));
                Claim(deposited, path);
                if (deposited != name)
                {
                    Add(PrideCheckSeverity.Info, "renamed", deposited,
                        $"'{name}' is deposited as '{deposited}', the name PRIDE's rules match (they are case-sensitive).");
                    if (role == Role.Raw) renamedRaws[name] = deposited;
                }
                if (!byInputName.TryAdd(name, new Planned(role, path, deposited)))
                    throw new ArgumentException($"Two inputs are named '{name}'.", nameof(inputs));
            }

            private void RequireFile(string path)
            {
                if (string.IsNullOrEmpty(path)) throw new ArgumentException("An input path is empty.", nameof(inputs));
                if (Directory.Exists(path))
                {
                    string folder = Path.GetFileName(path.TrimEnd('\\', '/'));
                    bool rawZipped = PrideSubmissionCheck.CategoryOf(folder + ".zip") == PrideFileCategory.Raw;
                    throw new ArgumentException($"The input '{folder}' is a folder, and a deposit takes files only"
                        + (rawZipped ? $": zip it as '{folder}.zip' first, and give that as a raw file." : "."), nameof(inputs));
                }
                if (!File.Exists(path)) throw new FileNotFoundException($"The input '{Path.GetFileName(path)}' does not exist.");
                ownPaths.Add(Path.GetFullPath(path));
            }

            private void Claim(string depositedName, string? source)
            {
                if (!depositedNames.Add(depositedName))
                    throw new ArgumentException(
                        $"Two files would be deposited as '{depositedName}'"
                        + (source == null ? "." : $" ('{Path.GetFileName(source)}' is one)."), nameof(inputs));
            }

            public PrideDepositResult Run(string staging)
            {
                foreach (var (path, deposited) in mzids) WriteMzid(staging, path, deposited);
                foreach (var (input, mzml) in rawsToConvert) WriteMzml(staging, byInputName[input], mzml);
                foreach (var planned in byInputName.Values.Where(p => p.Role != Role.Sdrf)) CopyInput(staging, planned);
                string? sdrfName = byInputName.Values.Where(p => p.Role == Role.Sdrf).Select(p => p.DepositedName).FirstOrDefault();
                foreach (var planned in byInputName.Values.Where(p => p.Role == Role.Sdrf)) WriteSdrf(staging, planned);
                var sdrf = SdrfFacts.Read(staging, sdrfName);
                if (sdrf != null) CheckSdrf(sdrf);
                CheckCitedSpectra(staging);
                WriteArchive(staging);
                WriteChecksums(staging);

                var check = PrideSubmissionCheck.Check(staging, new PrideSubmissionCheckOptions { VerifyChecksums = false }, token);
                var byName = check.Files.Where(f => f.ArchiveName == null).ToDictionary(f => f.Name, f => f.Category);
                var ordered = files
                    .Select(f => f with { Category = byName.TryGetValue(f.Name, out var c) ? c : PrideFileCategory.Other })
                    .OrderBy(f => f.Name == ChecksumFileName ? 1 : 0).ThenBy(f => f.Length).ThenBy(f => f.Name, StringComparer.Ordinal)
                    .ToList();
                var sortedFindings = findings.OrderByDescending(f => f.Severity).ToList();
                string sheet = PridePortalSheet.Write(inputs, ordered, sortedFindings, check, sdrf);
                return new PrideDepositResult(final, ordered, sortedFindings, check, sheet);
            }

            private void Record(string staging, string name, string? source, string action, string? sha1)
            {
                files.Add(new PrideDepositFile
                {
                    Name = name, Source = source, Action = action, Sha1 = sha1, Length = new FileInfo(Path.Combine(staging, name)).Length,
                });
            }

            // ---- mzIdentML ------------------------------------------------------------------------------------------

            private void WriteMzid(string staging, string path, string deposited)
            {
                token.ThrowIfCancellationRequested();
                string target = Path.Combine(staging, deposited);
                string? reason = null;
                var outcome = MzIdentMLRepointer.Rewrite(path, target, fileName => SpectraTargetOf(fileName, out reason),
                    DatabaseNameOf, token);
                string name = Path.GetFileName(path);
                if (outcome.LeftOutFor != null)
                {
                    File.Delete(target);
                    Add(PrideCheckSeverity.Warning, "mzid_left_out", name,
                        $"'{name}' is left out: it names the spectra file '{outcome.LeftOutFor}', {reason} PRIDE could not link its identifications to spectra.");
                    return;
                }

                foreach (var (id, fileName) in outcome.SpectraFileById)
                {
                    var target_ = SpectraTargetOf(fileName, out _)!;
                    if (!citedByPeakList.TryGetValue(target_.DepositedName, out var list))
                        citedByPeakList[target_.DepositedName] = list = new();
                    list.Add((deposited, outcome.SpectrumIdsBySpectraData.TryGetValue(id, out var ids) ? ids : new HashSet<string>()));
                }
                Record(staging, deposited, path, deposited == name ? "copied, locations repointed" : $"renamed from {name}, locations repointed",
                    PrideSubmissionCheck.Sha1Hex(target, token));
                if (deposited != name)
                    Add(PrideCheckSeverity.Info, "renamed", deposited,
                        $"'{name}' is deposited as '{deposited}', the name PRIDE's rules match (they are case-sensitive).");
            }

            /// <summary>Where the deposit carries a spectra file an mzID names, or null (with why) when it cannot.</summary>
            private MzIdentMLRepointer.SpectraTarget? SpectraTargetOf(string fileName, out string? reason)
            {
                reason = null;
                if (byInputName.TryGetValue(fileName, out var planned))
                {
                    if (planned.Role == Role.PeakList) return new(planned.DepositedName, AsMzml: false);
                    if (planned.Role == Role.Raw)
                    {
                        if (!planned.DepositedName.EndsWith(".raw", StringComparison.Ordinal))
                        {
                            reason = "a vendor format mzLib does not write as mzML for a deposit yet (only Thermo .raw), so";
                            return null;
                        }
                        if (!inputs.WritePeakListsForRawFiles)
                        {
                            reason = "a raw file, and mzML peak lists for raw files are turned off, so";
                            return null;
                        }
                        string mzml = planned.DepositedName[..^4] + ".mzML";
                        if (!rawsToConvert.ContainsKey(fileName))
                        {
                            Claim(mzml, planned.Path);
                            rawsToConvert[fileName] = mzml;
                        }
                        return new(mzml, AsMzml: true);
                    }
                }
                reason = CompressedRawsOf(fileName).FirstOrDefault() is { } held
                    ? $"which the deposit holds as '{held.DepositedName}', a form mzLib does not write as mzML for a deposit yet (only Thermo .raw), so"
                    : "which is not in the deposit (neither a raw file nor a peak list given), so";
                return null;
            }

            /// <summary>The raw inputs that are this spectra file or folder compressed (run1.d.zip for run1.d).</summary>
            private List<Planned> CompressedRawsOf(string fileName) =>
                CompressedEndings.Select(x => byInputName.GetValueOrDefault(fileName + x)).OfType<Planned>()
                    .Where(p => p.Role == Role.Raw).ToList();

            private string DatabaseNameOf(string fileName)
            {
                if (byInputName.TryGetValue(fileName, out var planned) && planned.Role == Role.Fasta) return planned.DepositedName;
                if (archivedDatabases.Any(d => string.Equals(Path.GetFileName(d), fileName, StringComparison.OrdinalIgnoreCase)))
                    return "Databases/" + fileName;
                return fileName;
            }

            // ---- spectra --------------------------------------------------------------------------------------------

            private void WriteMzml(string staging, Planned raw, string mzmlName)
            {
                token.ThrowIfCancellationRequested();
                MsDataFile data = MsDataFileReader.GetDataFile(raw.Path).LoadAllStaticData();

                // The reader records the raw file's folder as the mzML's source location, a local path that names the
                // user's account under C:\Users. In the deposit the raw file sits beside the mzML.
                var source = data.SourceFile;
                if (source != null)
                {
                    data.SourceFile = new SourceFile(source.NativeIdFormat, source.MassSpectrometerFileFormat, source.CheckSum,
                        source.FileChecksumType, new Uri(".", UriKind.Relative), source.Id, raw.DepositedName)
                    {
                        InstrumentModel = source.InstrumentModel,
                        InstrumentSerialNumber = source.InstrumentSerialNumber,
                        AcquisitionStartTime = source.AcquisitionStartTime,
                    };
                }

                string target = Path.Combine(staging, mzmlName);
                string partial = target + ".partial";
                data.ExportAsMzML(partial, writeIndexed: true);
                File.Move(partial, target);
                Record(staging, mzmlName, raw.Path, $"converted from {Path.GetFileName(raw.Path)}", PrideSubmissionCheck.Sha1Hex(target, token));
            }

            private void CheckCitedSpectra(string staging)
            {
                foreach (var (peakList, citations) in citedByPeakList)
                {
                    token.ThrowIfCancellationRequested();
                    string path = Path.Combine(staging, peakList);
                    HashSet<string> ids = peakList.EndsWith(".mgf", StringComparison.OrdinalIgnoreCase)
                        ? MzIdentMLRepointer.ReadMgfSpectrumIds(path, token)
                        : MzIdentMLRepointer.ReadMzmlSpectrumIds(path, token);
                    foreach (var (mzid, cited) in citations)
                    {
                        var missing = cited.Where(id => !ids.Contains(id)).OrderBy(id => id, StringComparer.Ordinal).ToList();
                        if (missing.Count == 0) continue;
                        Add(PrideCheckSeverity.Error, "spectrum_ids", mzid,
                            $"'{mzid}' cites {missing.Count} of its {cited.Count} spectra by IDs '{peakList}' does not have "
                            + $"(the first: '{missing[0]}'), so PRIDE cannot link them.");
                    }
                }
            }

            // ---- copies ---------------------------------------------------------------------------------------------

            private void CopyInput(string staging, Planned planned)
            {
                token.ThrowIfCancellationRequested();
                string name = Path.GetFileName(planned.Path);
                string target = Path.Combine(staging, planned.DepositedName);
                bool gzipped = planned.Role == Role.Fasta && name.EndsWith(".gz", StringComparison.OrdinalIgnoreCase);
                string sha1 = CopyAndHash(planned.Path, target, gzipped);
                string action = gzipped ? $"decompressed from {name}" : planned.DepositedName == name ? "copied" : $"renamed from {name}";
                Record(staging, planned.DepositedName, planned.Path, action, sha1);
            }

            /// <summary>Copies a file (decompressing a gzipped one) and returns the SHA-1 of what was written, in one read.</summary>
            private string CopyAndHash(string source, string target, bool gunzip)
            {
                string partial = target + ".partial";
                using (var hash = IncrementalHash.CreateHash(HashAlgorithmName.SHA1))
                {
                    using (var input = new FileStream(source, FileMode.Open, FileAccess.Read, FileShare.Read, 1 << 20))
                    using (Stream content = gunzip ? new GZipStream(input, CompressionMode.Decompress) : input)
                    using (var output = new FileStream(partial, FileMode.CreateNew, FileAccess.Write, FileShare.None, 1 << 20))
                    {
                        var buffer = new byte[1 << 20];
                        int read;
                        while ((read = content.Read(buffer, 0, buffer.Length)) > 0)
                        {
                            token.ThrowIfCancellationRequested();
                            hash.AppendData(buffer, 0, read);
                            output.Write(buffer, 0, read);
                        }
                    }
                    File.Move(partial, target);
                    return Convert.ToHexStringLower(hash.GetHashAndReset());
                }
            }

            private void WriteSdrf(string staging, Planned planned)
            {
                token.ThrowIfCancellationRequested();
                string name = Path.GetFileName(planned.Path);
                string target = Path.Combine(staging, planned.DepositedName);
                var document = new SdrfDocument(planned.Path);
                document.LoadResults();
                var renames = document.Results.SelectMany(r => r.All(SdrfFacts.DataFileColumn)).Distinct()
                    .Select(cell => (Cell: cell, Deposited: DepositedDataFileName(cell))).Where(r => r.Deposited != null)
                    .ToDictionary(r => r.Cell, r => r.Deposited!, StringComparer.Ordinal);
                if (renames.Count == 0)
                {
                    Record(staging, planned.DepositedName, planned.Path,
                        planned.DepositedName == name ? "copied" : $"renamed from {name}", CopyAndHash(planned.Path, target, false));
                    return;
                }

                document.Results = document.Results.Select(row =>
                {
                    var cells = row.Cells.ToList();
                    foreach (int i in document.Header.IndexesOf(SdrfFacts.DataFileColumn))
                    {
                        if (i < cells.Count && renames.TryGetValue(cells[i], out var deposited)) cells[i] = deposited;
                    }
                    return new SdrfRow(document.Header, cells);
                }).ToList();
                document.WriteResults(target, out _);
                Add(PrideCheckSeverity.Info, "sdrf_data_file_renamed", planned.DepositedName,
                    $"The SDRF's {SdrfFacts.DataFileColumn} now gives the names the deposit holds its raw data by: "
                    + string.Join(", ", renames.Take(5).Select(r => $"'{r.Key}' is '{r.Value}'")) + (renames.Count > 5 ? ", ..." : "") + ".");
                Record(staging, planned.DepositedName, planned.Path, "copied, data-file cells renamed", PrideSubmissionCheck.Sha1Hex(target, token));
            }

            /// <summary>
            /// The name the deposit holds an SDRF data-file cell's raw data by, when it is not the cell's own: a renamed raw
            /// file's, or a compressed one's (run1.d.zip for run1.d). Null leaves the cell alone: the deposit holds that very
            /// name, holds no such raw data, or holds it compressed twice, when nothing says which one the cell means.
            /// </summary>
            private string? DepositedDataFileName(string cell)
            {
                if (renamedRaws.TryGetValue(cell, out var renamed)) return renamed;
                if (depositedNames.Contains(cell)) return null;
                var held = CompressedRawsOf(cell);
                return held.Count == 1 ? held[0].DepositedName : null;
            }

            /// <summary>
            /// What the SDRF should not carry into a deposit as it is (sdrf 041): <c>not available</c> sample cells, which
            /// PRIDE's curators ask for; a development build's version; and data files the deposit does not hold.
            /// </summary>
            private void CheckSdrf(SdrfFacts sdrf)
            {
                if (sdrf.NotAvailableCells.Count > 0)
                    Add(PrideCheckSeverity.Warning, "sdrf_not_available", sdrf.FileName,
                        "The SDRF says 'not available' in "
                        + string.Join(", ", sdrf.NotAvailableCells.Select(c => $"{c.Count} {c.Column} cell{(c.Count == 1 ? "" : "s")}"))
                        + ". PRIDE's curators ask for what the samples were: give the search an input SDRF that says, and search again.");
                if (sdrf.SoftwareVersion != null && sdrf.SoftwareVersion.Contains("Not a release version", StringComparison.OrdinalIgnoreCase))
                    Add(PrideCheckSeverity.Warning, "sdrf_not_a_release", sdrf.FileName,
                        $"The SDRF was written by a development build of {sdrf.Software ?? "the software"} ('{sdrf.SoftwareVersion}'): "
                        + "deposit a search by a release, which readers can get and run.");
                var deposited = new HashSet<string>(files.Select(f => f.Name), StringComparer.Ordinal);
                var absent = sdrf.DataFiles.Where(n => !deposited.Contains(n)).ToList();
                string Named(string n)
                {
                    var held = CompressedRawsOf(n);
                    return $"'{n}'" + (held.Count > 0 ? $" (it holds {string.Join(" and ", held.Select(h => $"'{h.DepositedName}'"))})" : "");
                }
                if (absent.Count > 0)
                    Add(PrideCheckSeverity.Warning, "sdrf_data_file", sdrf.FileName,
                        $"The SDRF's {SdrfFacts.DataFileColumn} names {absent.Count} file{(absent.Count == 1 ? "" : "s")} the deposit "
                        + $"does not hold: {string.Join(", ", absent.Take(5).Select(Named))}{(absent.Count > 5 ? ", ..." : "")}.");
            }

            // ---- the analysis archive -------------------------------------------------------------------------------

            private void WriteArchive(string staging)
            {
                var entries = new List<(string Entry, string Path)>();
                string finalPrefix = final + Path.DirectorySeparatorChar;
                var leftOut = new List<string>();
                foreach (string folder in inputs.AnalysisFolders)
                {
                    string root = Path.GetFullPath(folder).TrimEnd(Path.DirectorySeparatorChar, Path.AltDirectorySeparatorChar);
                    string top = Path.GetFileName(root);
                    var paths = Directory.EnumerateFiles(root, "*", SearchOption.AllDirectories).Select(Path.GetFullPath)
                        .OrderBy(p => p, StringComparer.Ordinal).ToList();
                    var earlier = new HashSet<string>(StringComparer.OrdinalIgnoreCase);
                    foreach (string checksums in paths.Where(p => Path.GetFileName(p) == ChecksumFileName))
                    {
                        var listed = EarlierPackageFiles(checksums);
                        if (listed.Count == 0) continue;
                        earlier.Add(checksums);
                        earlier.UnionWith(listed);
                        string package = (top + "/" + Path.GetRelativePath(root, checksums).Replace('\\', '/'))[..^(ChecksumFileName.Length + 1)];
                        Add(PrideCheckSeverity.Warning, "earlier_package_left_out", package,
                            $"'{package}' holds an earlier package, so the files its {ChecksumFileName} lists are not archived: "
                            + string.Join(", ", listed.Take(5).Select(Path.GetFileName)) + (listed.Count > 5 ? ", ..." : "")
                            + ". If this deposit needs one of them, move it out of that folder and build the package again.");
                    }
                    foreach (string full in paths)
                    {
                        if (full.StartsWith(finalPrefix, StringComparison.OrdinalIgnoreCase)
                            || full.StartsWith(final + ".partial-", StringComparison.OrdinalIgnoreCase)
                            || earlier.Contains(full) || ownPaths.Contains(full))
                            continue;
                        string relative = Path.GetRelativePath(root, full).Replace('\\', '/');
                        if (HasAnyExtension(full, SpectraExtensions))
                        {
                            leftOut.Add(top + "/" + relative);
                            continue;
                        }
                        entries.Add((top + "/" + relative, full));
                    }
                }
                foreach (string db in archivedDatabases)
                    entries.Add(("Databases/" + Path.GetFileName(db), Path.GetFullPath(db)));

                if (leftOut.Count > 0)
                    Add(PrideCheckSeverity.Info, "left_out_of_archive", inputs.AnalysisArchiveName,
                        $"{Count(leftOut.Count, "spectra file")} in the analysis folders {(leftOut.Count == 1 ? "is" : "are")} not archived (spectra go under Raw or Peak): "
                        + string.Join(", ", leftOut.Take(5)) + (leftOut.Count > 5 ? ", ..." : "") + ".");
                if (archivedDatabases.Count > 0 && !byInputName.Values.Any(p => p.Role == Role.Fasta))
                    Add(PrideCheckSeverity.Warning, "no_fasta", inputs.AnalysisArchiveName,
                        $"The searched database ({string.Join(", ", archivedDatabases.Select(Path.GetFileName))}) is not FASTA, so it is "
                        + "in the archive under Databases/, and the deposit has no FASTA file, which PRIDE's rules ask for.");
                if (entries.Count == 0 && inputs.ReadmeText == null) return;

                var duplicate = entries.GroupBy(e => e.Entry, StringComparer.OrdinalIgnoreCase).FirstOrDefault(g => g.Count() > 1);
                if (duplicate != null)
                    throw new ArgumentException($"Two files would be archived as '{duplicate.Key}'.", nameof(inputs));

                var localPaths = new List<string>();
                string target = Path.Combine(staging, inputs.AnalysisArchiveName);
                string partial = target + ".partial";
                using (var stream = new FileStream(partial, FileMode.CreateNew, FileAccess.ReadWrite, FileShare.None, 1 << 20))
                using (var zip = new ZipArchive(stream, ZipArchiveMode.Create))
                {
                    if (inputs.ReadmeText != null)
                    {
                        using var writer = new StreamWriter(zip.CreateEntry("README.txt", CompressionLevel.Optimal).Open(), new System.Text.UTF8Encoding(false));
                        writer.Write(inputs.ReadmeText);
                    }
                    foreach (var (entry, path) in entries)
                    {
                        token.ThrowIfCancellationRequested();
                        if (HasAnyExtension(path, TextExtensions) && File.ReadLines(path).Any(LocalPaths.Contains))
                            localPaths.Add(entry);
                        var zipped = zip.CreateEntry(entry, CompressionLevel.Optimal);
                        zipped.LastWriteTime = File.GetLastWriteTime(path);
                        using var input = new FileStream(path, FileMode.Open, FileAccess.Read, FileShare.Read, 1 << 20);
                        using var output = zipped.Open();
                        input.CopyTo(output, 1 << 20);
                    }
                }
                File.Move(partial, target);
                if (localPaths.Count > 0)
                    Add(PrideCheckSeverity.Warning, "local_paths", inputs.AnalysisArchiveName,
                        $"{Count(localPaths.Count, "archived file")} {(localPaths.Count == 1 ? "names" : "name")} folders on this computer, which become public with the deposit "
                        + $"(a folder under Users names an account): {string.Join(", ", localPaths.Take(5))}{(localPaths.Count > 5 ? ", ..." : "")}.");
                Record(staging, inputs.AnalysisArchiveName, null,
                    $"zipped ({entries.Count + (inputs.ReadmeText != null ? 1 : 0)} files)", PrideSubmissionCheck.Sha1Hex(target, token));
            }

            /// <summary>
            /// The files of a package built earlier that its <c>checksum.txt</c> lists and that are still beside it, or none
            /// when the file is not a package's, whatever the package's archive was named. A package lists only files deposited
            /// on their own and the archive, and not only spectra; a <c>checksum.txt</c> of the user's own that lists result
            /// tables, or only raw files, is archived like any other file.
            /// </summary>
            private static List<string> EarlierPackageFiles(string checksums)
            {
                var none = new List<string>();
                var listed = new List<string>();
                bool onlySpectra = true;
                foreach (string line in File.ReadLines(checksums))
                {
                    string[] parts = line.Split('\t');
                    if (parts.Length != 2 || parts[1].Length != 40 || !parts[1].All(Uri.IsHexDigit)) return none;
                    var category = PrideSubmissionCheck.CategoryOf(parts[0]);
                    bool archive = category == PrideFileCategory.Other && parts[0].EndsWith(".zip", StringComparison.Ordinal);
                    if (!archive && category is PrideFileCategory.Analysis or PrideFileCategory.SpectralLibrary or PrideFileCategory.Other) return none;

                    string path = Path.Combine(Path.GetDirectoryName(checksums)!, parts[0]);
                    if (!File.Exists(path)) continue;
                    listed.Add(path);
                    onlySpectra &= category is PrideFileCategory.Raw or PrideFileCategory.Peak;
                }
                return onlySpectra ? none : listed;
            }

            private static string Count(int n, string noun) => n + " " + noun + (n == 1 ? "" : "s");

            private void WriteChecksums(string staging)
            {
                var lines = files.OrderBy(f => f.Name, StringComparer.Ordinal).Select(f => f.Name + "\t" + f.Sha1 + "\n");
                string target = Path.Combine(staging, ChecksumFileName);
                File.WriteAllText(target, string.Concat(lines), new System.Text.UTF8Encoding(false));
                Record(staging, ChecksumFileName, null, "written", null);
            }
        }
    }
}
