using System;
using System.Collections.Generic;
using System.Diagnostics.CodeAnalysis;
using System.IO;
using System.Linq;
using MassSpectrometry;
using MzLibUtil;
using NUnit.Framework;
using Omics;
using Omics.BioPolymerGroup;
using Omics.Modifications;
using Omics.SpectralMatch;
using ISpectralMatch = Omics.SpectralMatch.ISpectralMatch;
using Readers;
using Test.Omics;
using Test.Omics.BioPolymerGroupTests;

namespace Test.FileReadingTests.InternalFileReading
{
    /// <summary>
    /// The site-occupancy table (QuantProject's OCCTABLE): one format for DDA (<c>AllSiteOccupancy.tsv</c>) and DIA
    /// (<c>AllDiaSiteOccupancy.tsv</c>). DDA rows are built from the objects the protein-group occupancy cells are printed
    /// from, so the two must agree entry for entry; every row survives a write and a read; and a row whose state does not
    /// fit its numbers is refused.
    /// </summary>
    [TestFixture]
    [ExcludeFromCodeCoverage]
    public class TestSiteOccupancyFile
    {
        private static string Folder => Path.Combine(TestContext.CurrentContext.TestDirectory, "TestSiteOccupancyFile");

        /// <summary>The example table, written through the writer and committed for consumers' fixtures (DATAREPO-97).</summary>
        private static string ExamplePath => Path.Combine(TestContext.CurrentContext.TestDirectory,
            "FileReadingTests", "TestData", "SiteOccupancy", "Example_AllSiteOccupancy.tsv");

        [SetUp]
        public void SetUp() => Directory.CreateDirectory(Folder);

        [TearDown]
        public void TearDown() => Directory.Delete(Folder, true);

        private static Modification Mod(string id, string motif, string location)
        {
            ModificationMotif.TryGetMotif(motif, out var target);
            return new Modification(id, null, "Biological", null, target, location, null, 1.0);
        }

        private static readonly string[] Files = ["A-calib.mzML", "B-calib.mzML", "C-calib.mzML", "D-calib.mzML", "E-calib.mzML"];

        /// <summary>
        /// Group P1|P2|P3 searched as five files, one sample group each, opted in to covered-but-unmodified entries. P1 and
        /// P3 share ACDEF, seen with a phosphorylation on D (pos3) and a protein N-terminal acetylation (pos0); P3 also has
        /// a C-terminal amidation (pos10, its length + 1). P2 shares only GHIK, so the middle member has no sites. Per file:
        /// A quantifies phospho (123456.7, which G4 would round) and amidation, B quantifies the acetylation alone (a
        /// ceiling), C has phospho identified but unquantified beside a quantified covering form (a floor), D has phospho
        /// with no intensity anywhere (count only), E covers no site. The other modification at each covered site is a
        /// covered-zero, with an intensity entry in A, B and C and without one in D.
        /// </summary>
        private static BioPolymerGroup MultiStateGroup()
        {
            var p1 = new MockBioPolymer("ACDEFGHIK", "P1");
            var p2 = new MockBioPolymer("MNPQRGHIK", "P2");
            var p3 = new MockBioPolymer("ACDEFLMNR", "P3");
            var phospho = Mod("Phosphorylation", "D", "Anywhere.");
            var acetyl = Mod("Acetylation", "X", "N-terminal.");
            var amidation = Mod("Amidation", "X", "C-terminal.");

            var forms = new List<IBioPolymerWithSetMods>();
            IBioPolymerWithSetMods[] Forms(string fullSequence, string baseSequence, int start, Dictionary<int, Modification>? mods,
                params MockBioPolymer[] parents)
            {
                var made = parents.Select(p => (IBioPolymerWithSetMods)new MockBioPolymerWithSetMods(
                    baseSequence, fullSequence, p, start, start + baseSequence.Length - 1, mods)).ToArray();
                forms.AddRange(made);
                return made;
            }

            var unmodified = Forms("ACDEF", "ACDEF", 1, null, p1, p3);
            var phosphorylated = Forms("ACD[Phosphorylation]EF", "ACDEF", 1, new() { [4] = phospho }, p1, p3);
            var acetylated = Forms("[Acetylation]ACDEF", "ACDEF", 1, new() { [1] = acetyl }, p1, p3);
            var ghik = Forms("GHIK", "GHIK", 6, null, p1, p2);
            var lmnr = Forms("LMNR", "LMNR", 6, null, p3);
            var amidated = Forms("LMNR-[Amidation]", "LMNR", 6, new() { [6] = amidation }, p3);

            int scan = 0;
            ISpectralMatch Psm(string file, IBioPolymerWithSetMods[] identified, double? intensity)
            {
                var psm = new MockSpectralMatch(file, identified[0].FullSequence, identified[0].BaseSequence, 10, ++scan, identified);
                if (intensity.HasValue)
                    psm.Intensities = [intensity.Value];
                return psm;
            }

            var psms = new List<ISpectralMatch>
            {
                Psm(Files[0], phosphorylated, 123456.7), Psm(Files[0], unmodified, 300), Psm(Files[0], amidated, 50),
                Psm(Files[0], lmnr, 150), Psm(Files[0], ghik, 1000),
                Psm(Files[1], acetylated, 500), Psm(Files[1], ghik, 10),
                Psm(Files[2], phosphorylated, null), Psm(Files[2], unmodified, 1000),
                Psm(Files[3], phosphorylated, null),
                Psm(Files[4], ghik, 20),
            };

            var all = new HashSet<IBioPolymerWithSetMods>(forms);
            var group = new BioPolymerGroup(new HashSet<IBioPolymer> { p1, p2, p3 }, all, all)
            {
                AllPsmsBelowOnePercentFDR = [.. psms],
            };
            var samples = Files.Select((f, i) => (ISampleInfo)new SpectraFileInfo(f, "", i + 1, 0, 0)).ToList();
            group.SamplesForQuantification = samples;
            group.IntensitiesBySample = samples.ToDictionary(s => s, _ => 1.0);
            group.ReportSitesSeenModifiedInAnySampleGroup();
            group.PopulateSampleGroupResults();
            return group;
        }

        /// <summary>
        /// Checks the DDA rows against the protein-group table mzLib writes for the same groups: every entry of every
        /// non-blank <c>CountOccupancy_</c> cell, paired with its accession by position, has exactly one row, with the
        /// cell's counts, the <c>IntensityOccupancy_</c> cell's exact pair, the state v3.6's table reads from the two
        /// cells, and the residue at the position; and there is no other row.
        /// </summary>
        private static void AssertTableEqualsCells(IReadOnlyCollection<BioPolymerGroup> groups, List<SiteOccupancyFromTsv> rows)
        {
            var header = GroupTsv.Header([.. groups]).Split('\t');
            int entries = 0;
            foreach (var group in groups)
            {
                var cells = GroupTsv.RowInDataset(group, groups).Split('\t');
                var members = group.ListOfBioPolymersOrderedByAccession;
                var accessions = members.Select(m => m.Accession).ToList();
                for (int c = 0; c < header.Length; c++)
                {
                    if (!header[c].StartsWith("CountOccupancy_"))
                        continue;
                    string sample = header[c]["CountOccupancy_".Length..];
                    var count = ModificationOccupancyCell.Parse(cells[c]);
                    int ic = Array.IndexOf(header, "IntensityOccupancy_" + sample);
                    var intensity = ic < 0 ? ModificationOccupancyCell.Empty : ModificationOccupancyCell.Parse(cells[ic]);
                    if (count.Entities.Count == 0)
                        continue;
                    Assert.That(count.CanZipWith(accessions), $"{sample}: {cells[c]}");
                    Assert.That(intensity.Entities.Count == 0 || intensity.CanZipWith(accessions), $"{sample}: intensity cell");

                    for (int m = 0; m < members.Count; m++)
                        foreach (var site in count.Entities[m])
                        {
                            entries++;
                            var row = rows.Single(r => r.ProteinGroup == group.BioPolymerGroupName && r.Sample == sample
                                && r.ProteinAccession == accessions[m] && r.Position == site.Position
                                && r.Modification == site.ModificationIdWithMotif);
                            var exact = intensity.Entities.Count == 0 ? null : intensity.Entities[m]
                                .SingleOrDefault(s => s.Position == site.Position && s.ModificationIdWithMotif == site.ModificationIdWithMotif);
                            var state = site.Numerator == 0 ? SiteOccupancyState.CoveredZero
                                : exact is null ? SiteOccupancyState.CountOnly
                                : exact.Numerator == 0 ? SiteOccupancyState.Floor
                                : SiteOccupancyState.Quantified;
                            string sequence = members[m].BaseSequence;
                            string where = $"{accessions[m]} pos{site.Position} {site.ModificationIdWithMotif} in {sample}";

                            Assert.That(row.State, Is.EqualTo(state), where);
                            Assert.That((row.ModifiedEvidence, row.CoveringEvidence), Is.EqualTo(((int)site.Numerator, (int)site.Denominator)), where);
                            Assert.That(row.CoveringQuantity, Is.EqualTo(exact?.Denominator), where);
                            Assert.That(row.ModifiedQuantity ?? 0, Is.EqualTo(exact?.Numerator ?? 0), where);
                            Assert.That(row.Occupancy, Is.EqualTo(state == SiteOccupancyState.Quantified ? exact!.Numerator / exact.Denominator : (double?)null), where);
                            Assert.That(row.Residue, Is.EqualTo(site.Position >= 1 && site.Position <= sequence.Length ? sequence[site.Position - 1] : (char?)null), where);
                            Assert.That(row.EvidenceUnit, Is.EqualTo(SiteOccupancyEvidenceUnit.Psm), where);
                        }
                }
            }
            Assert.That(rows, Has.Count.EqualTo(entries), "one row per cell entry, and no row without one");
        }

        [Test]
        public void EveryDdaRowEqualsItsCellEntry()
        {
            var group = MultiStateGroup();
            var rows = SiteOccupancyFile.FromSampleGroups([group]).Results;

            AssertTableEqualsCells([group], rows);
            Assert.That(rows.Select(r => r.State).Distinct(), Is.EquivalentTo(new[]
            {
                SiteOccupancyState.Quantified, SiteOccupancyState.Floor, SiteOccupancyState.CountOnly, SiteOccupancyState.CoveredZero
            }), "the fixture holds every DDA state");
            Assert.That(rows.Where(r => r.ProteinAccession == "P2"), Is.Empty, "the middle member has no sites");
            Assert.That(rows.Select(r => (r.Position, r.Residue)).Distinct(), Is.EquivalentTo(new (int, char?)[] { (0, null), (3, 'D'), (10, null) }));
            Assert.That(rows.Single(r => r.Sample == "B-calib" && r.ProteinAccession == "P1" && r.State == SiteOccupancyState.Quantified).Ceiling, Is.True);
            Assert.That(rows.Where(r => r.Sample == "A-calib" && r.State == SiteOccupancyState.Quantified).Select(r => r.Ceiling), Is.All.False);
            Assert.That(rows.Where(r => r.Sample == "D-calib" && r.State == SiteOccupancyState.CoveredZero).Select(r => r.CoveringQuantity), Is.All.Null,
                "a covered-zero with no intensity entry");
            Assert.That(rows.Select(r => (r.Run, r.Grouping)).Distinct(), Is.EquivalentTo(new[] { "A-calib", "B-calib", "C-calib", "D-calib" }
                .Select(run => (run, SiteOccupancyGrouping.Run))), "each sample group is one run, named by its stem");
        }

        /// <summary>A value that G4 rounds survives the cell, the table, and a write and read, exactly.</summary>
        [Test]
        public void AnIntensityThatG4WouldRoundSurvivesTheTable()
        {
            var group = MultiStateGroup();
            var row = SiteOccupancyFile.FromSampleGroups([group]).Results
                .First(r => r.Sample == "A-calib" && r.Modification == "Phosphorylation on D");
            Assert.That(row.ModifiedQuantity, Is.EqualTo(123456.7));

            string path = Path.Combine(Folder, "AllSiteOccupancy.tsv");
            new SiteOccupancyFile(path, [row]).WriteResults(path);
            var read = new SiteOccupancyFile(path).Results.Single();
            Assert.That(read.ModifiedQuantity, Is.EqualTo(123456.7));
            Assert.That(read.Occupancy, Is.EqualTo(123456.7 / (123456.7 + 300)));
            Assert.That(File.ReadAllText(path), Does.Contain("\t123456.7\t"));
        }

        /// <summary>One protein with one phosphorylated PSM in each of <paramref name="files"/>, and no design yet.</summary>
        private static BioPolymerGroup OneProteinGroup(params string[] files)
        {
            var protein = new MockBioPolymer("ACDEFGHIK", "P00001");
            var form = new MockBioPolymerWithSetMods("ACDEF", "ACD[Phosphorylation]EF", protein, 1, 5,
                new() { [4] = Mod("Phosphorylation", "D", "Anywhere.") });
            var forms = new HashSet<IBioPolymerWithSetMods> { form };
            return new BioPolymerGroup(new HashSet<IBioPolymer> { protein }, forms, forms)
            {
                AllPsmsBelowOnePercentFDR = [.. files.Select((f, i) => (ISpectralMatch)new MockSpectralMatch(f, form.FullSequence, "ACDEF", 10, i, [form]))],
            };
        }

        /// <summary>
        /// Sample is the CountOccupancy_ column's suffix also when two files share a name, where the column's is widened by
        /// the folder: in the names of the whole table, though here each group was seen in one of the files only.
        /// </summary>
        [TestCase("no design")]
        [TestCase("label-free")]
        [TestCase("isobaric")]
        public void SampleIsTheCountColumnsSuffixWhenFilesShareAName(string design)
        {
            string[] files = ["/data/Rep1/sample.raw", "/data/Rep2/sample.raw"];
            var groups = files.Select(f => OneProteinGroup(f)).ToArray();
            foreach (var group in groups)
                group.SamplesForQuantification = design switch
                {
                    "label-free" => [.. files.Select((f, i) => (ISampleInfo)new SpectraFileInfo(f, "", i, 0, 0))],
                    "isobaric" => [.. files.SelectMany(f => new[] { ("126", 126.127), ("127N", 127.124) }.Select(c =>
                        (ISampleInfo)new IsobaricQuantSampleInfo(f, "Control", 1, 1, 0, 1, c.Item1, c.Item2, false)))],
                    _ => null,
                };

            var rows = SiteOccupancyFile.FromSampleGroups(groups).Results;
            var suffixes = GroupTsv.Header(groups).Split('\t').Where(h => h.StartsWith("CountOccupancy_"))
                .Select(h => h["CountOccupancy_".Length..]).ToList();
            Assert.That(suffixes, Is.EqualTo(new[] { "Rep1_sample", "Rep2_sample" }));
            Assert.That(rows.Select(r => r.Sample), Is.EqualTo(suffixes));
            Assert.That(rows.Select(r => r.Run), Is.All.EqualTo("sample"));
        }

        /// <summary>
        /// A sample group that pools runs (two fractions) has no Run, and says so in Grouping; one whose single file is
        /// its run names it. An isobaric file's channels share one count occupancy, so it is one row set per file,
        /// labelled by the file, not one per channel.
        /// </summary>
        [Test]
        public void RunAndSampleFollowWhatACountCellCovers()
        {
            var fractions = OneProteinGroup("f1.raw", "f2.raw", "single.raw");
            fractions.SamplesForQuantification =
            [
                new SpectraFileInfo("f1.raw", "Control", 0, 0, 0), new SpectraFileInfo("f2.raw", "Control", 0, 0, 1),
                new SpectraFileInfo("single.raw", "Control", 1, 0, 0),
            ];
            var pooled = SiteOccupancyFile.FromSampleGroups([fractions]).Results;
            Assert.That(pooled.Select(r => (r.Run, r.Grouping, r.ModifiedEvidence)), Is.EquivalentTo(new[]
            {
                ("", SiteOccupancyGrouping.SampleGroup, 2), ("single", SiteOccupancyGrouping.Run, 1),
            }));

            var plex = OneProteinGroup("plex.raw", "plex.raw");
            plex.SamplesForQuantification =
            [
                new IsobaricQuantSampleInfo("plex.raw", "Control", 1, 1, 0, 1, "126", 126.127, false),
                new IsobaricQuantSampleInfo("plex.raw", "Treated", 1, 1, 0, 1, "127N", 127.124, false),
            ];
            var channels = SiteOccupancyFile.FromSampleGroups([plex]).Results;
            Assert.That(channels.Select(r => (r.Sample, r.Run, r.Grouping, r.ModifiedEvidence)), Is.EqualTo(new[]
            {
                ("plex", "plex", SiteOccupancyGrouping.Run, 2),
            }));
        }

        /// <summary>DIA rows, which dia's MetaMorpheus PR computes, as v3.43 defines them: one of each state, a below-floor
        /// row whose floor is unknown, a ceiling, an isomer, and a row of a search that inferred no protein groups.</summary>
        private static List<SiteOccupancyFromTsv> DiaRows()
        {
            SiteOccupancyFromTsv Row(string run, int position, char? residue, string modification, SiteOccupancyState state,
                int modified, int covering, double? coveringQuantity) => new()
            {
                ProteinGroup = "P20001|P20002", ProteinAccession = "P20001", Position = position, Residue = residue,
                Modification = modification, Sample = run, Run = run, Grouping = SiteOccupancyGrouping.Run, State = state,
                CoveringQuantity = coveringQuantity, ModifiedEvidence = modified, CoveringEvidence = covering,
                EvidenceUnit = SiteOccupancyEvidenceUnit.Peptidoform, IsomerReported = false,
            };
            return
            [
                Row("dia_run1", 15, 'S', "Phosphorylation on S", SiteOccupancyState.Quantified, 1, 3, 1000000.25)
                    with { Occupancy = 250000.5 / 1000000.25, ModifiedQuantity = 250000.5, Ceiling = false },
                Row("dia_run1", 22, 'T', "Phosphorylation on T", SiteOccupancyState.Quantified, 2, 2, 420000)
                    with { Occupancy = 1, ModifiedQuantity = 420000, Ceiling = true, IsomerReported = true },
                Row("dia_run2", 15, 'S', "Phosphorylation on S", SiteOccupancyState.BelowFloor, 1, 2, 800000)
                    with { ModifiedFloor = 1200.5, OccupancyBound = 1200.5 / (1200.5 + 800000) },
                Row("dia_run2", 22, 'T', "Phosphorylation on T", SiteOccupancyState.BelowFloor, 1, 3, 600000),
                Row("dia_run2", 31, 'K', "N6-acetyllysine on K", SiteOccupancyState.IdentifiedOnly, 1, 2, 50000),
                Row("dia_run3", 0, null, "Acetylation on X", SiteOccupancyState.NotDetected, 0, 2, 900000),
                Row("dia_run3", 15, 'S', "Phosphorylation on S", SiteOccupancyState.Quantified, 1, 2, 500000)
                    with { ProteinGroup = "", Occupancy = 0.25, ModifiedQuantity = 125000, Ceiling = false },
            ];
        }

        private static List<SiteOccupancyFromTsv> ExampleRows() =>
            [.. SiteOccupancyFile.FromSampleGroups([MultiStateGroup()]).Results, .. DiaRows()];

        /// <summary>
        /// Write, then read: the same rows, typed values included. A blank stays blank and a 0 stays 0, and the committed
        /// example is exactly what the writer writes. It holds every DDA state and v3.43's four DIA states, a below-floor
        /// row with a blank bound, a ceiling, an isomer and a DIA row with no protein group. A path without the file type's
        /// ending gets it.
        /// </summary>
        [Test]
        public void EveryRowRoundTripsAndTheExampleIsWhatTheWriterWrites()
        {
            var rows = ExampleRows();
            string path = Path.Combine(Folder, "AllSiteOccupancy.tsv");
            new SiteOccupancyFile(path, rows).WriteResults(Path.Combine(Folder, "All"));

            var read = new SiteOccupancyFile(path);
            read.LoadResults();
            Assert.That(read.Results, Is.EqualTo(rows));
            var coveredZero = read.Results.First(r => r.State == SiteOccupancyState.CoveredZero && r.CoveringQuantity is null);
            Assert.That((coveredZero.ModifiedEvidence, coveredZero.Occupancy, coveredZero.ModifiedQuantity), Is.EqualTo((0, (double?)null, (double?)null)),
                "a 0 count stays 0, and an absent occupancy stays absent");

            Assert.That(File.ReadAllBytes(path), Is.EqualTo(File.ReadAllBytes(ExamplePath)),
                $"the committed example is stale: replace it with {path}");
            Assert.That(read.Results.Select(r => r.State).Distinct().Count(), Is.EqualTo(Enum.GetValues<SiteOccupancyState>().Length));
            Assert.That(read.Results.Any(r => r.State == SiteOccupancyState.BelowFloor && r.OccupancyBound is null));
            Assert.That(read.Results.Any(r => r.Ceiling == true) && read.Results.Any(r => r.IsomerReported == true));
            Assert.That(read.Results.Count(r => r.ProteinGroup == ""), Is.EqualTo(1));
        }

        [TestCase("AllSiteOccupancy.tsv")]
        [TestCase("AllDiaSiteOccupancy.tsv")]
        public void BothNamesAreThisFormat(string name)
        {
            Assert.That(Path.Combine("x", name).ParseFileType(), Is.EqualTo(SupportedFileType.SiteOccupancyTsv));
            Assert.That(FileReader.ReadResultFile(ExamplePath), Is.TypeOf<SiteOccupancyFile>());
        }

        /// <summary>
        /// A row whose state does not fit its numbers is refused, never read, and by the rule it breaks: each case changes
        /// one cell of a valid example row. covered_zero's occupancy is a bound, left blank (v3.44); not_detected's is never 0.
        /// </summary>
        [TestCase("below_floor", "peptidoform", "State", "7", "is not one this format names")]
        [TestCase("covered_zero", "psm", "Evidence Unit", "peptidoform", "is not a state of Peptidoform evidence")]
        [TestCase("not_detected", "peptidoform", "Evidence Unit", "psm", "is not a state of Psm evidence")]
        [TestCase("quantified", "psm", "Protein Accession", "", "Sample must not be blank")]
        [TestCase("quantified", "psm", "Modification", "", "Sample must not be blank")]
        [TestCase("quantified", "peptidoform", "Sample", "", "Sample must not be blank")]
        [TestCase("quantified", "psm", "Protein Group", "", "Protein Group may be blank on DIA rows only")]
        [TestCase("count_only", "psm", "Position", "0", "with no Residue at 0")]
        [TestCase("covered_zero", "psm", "Position", "-1", "Position must be 0 or more")]
        [TestCase("count_only", "psm", "Run", "", "Run is given exactly when Grouping is run")]
        [TestCase("quantified", "psm", "Covering Evidence", "0", "must be from 0 to Covering Evidence")]
        [TestCase("quantified", "psm", "Modified Evidence", "9", "must be from 0 to Covering Evidence")]
        [TestCase("covered_zero", "psm", "Modified Evidence", "-1", "must be from 0 to Covering Evidence")]
        [TestCase("floor", "psm", "Modified Evidence", "0", "Modified Evidence is 0 exactly")]
        [TestCase("not_detected", "peptidoform", "Modified Evidence", "1", "Modified Evidence is 0 exactly")]
        [TestCase("quantified", "psm", "Occupancy", "", "Occupancy is given exactly on quantified rows")]
        [TestCase("covered_zero", "psm", "Occupancy", "0", "Occupancy is given exactly on quantified rows")]
        [TestCase("not_detected", "peptidoform", "Occupancy", "0", "Occupancy is given exactly on quantified rows")]
        [TestCase("quantified", "psm", "Occupancy", "1.5", "Occupancy must be in (0, 1]")]
        [TestCase("quantified", "psm", "Modified Quantity", "", "Modified Quantity is given exactly on quantified rows")]
        [TestCase("floor", "psm", "Modified Quantity", "5", "Modified Quantity is given exactly on quantified rows")]
        [TestCase("quantified", "psm", "Ceiling", "", "Ceiling is given exactly on quantified rows")]
        [TestCase("floor", "psm", "Covering Quantity", "", "needs a Covering Quantity")]
        [TestCase("count_only", "psm", "Covering Quantity", "5", "a count_only row has no Covering Quantity")]
        [TestCase("identified_only", "peptidoform", "Modified Floor", "5", "are given on below_floor rows only")]
        [TestCase("identified_only", "peptidoform", "Occupancy Bound", "0.5", "are given on below_floor rows only")]
        [TestCase("below_floor", "peptidoform", "Modified Floor", "", "Occupancy Bound is given exactly when Modified Floor is")]
        [TestCase("quantified", "psm", "Modified Quantity", "0", "is finite and above 0")]
        [TestCase("quantified", "psm", "Covering Quantity", "NaN", "is finite and above 0")]
        [TestCase("quantified", "peptidoform", "Modified Quantity", "1000000.5", "Modified Quantity must not exceed Covering Quantity")]
        [TestCase("quantified", "peptidoform", "Occupancy", "0.3", "Occupancy must be Modified Quantity / Covering Quantity")]
        [TestCase("quantified", "peptidoform", "Ceiling", "true", "Ceiling must say whether")]
        [TestCase("quantified", "peptidoform", "Ceiling", "false", "Ceiling must say whether")]
        [TestCase("below_floor", "peptidoform", "Occupancy Bound", "0.5", "Occupancy Bound must be Modified Floor /")]
        [TestCase("count_only", "psm", "Isomer Reported", "false", "Isomer Reported is given exactly on DIA rows")]
        [TestCase("identified_only", "peptidoform", "Isomer Reported", "", "Isomer Reported is given exactly on DIA rows")]
        public void ARowWhoseStateDoesNotFitItsNumbersIsRefused(string state, string unit, string column, string value, string why)
        {
            var lines = File.ReadAllLines(ExamplePath);
            var header = lines[0].Split('\t');
            int stateColumn = Array.IndexOf(header, SiteOccupancyTsvHeader.State);
            int unitColumn = Array.IndexOf(header, SiteOccupancyTsvHeader.EvidenceUnit);
            int changed = Array.IndexOf(header, column);
            // The first valid row of that state and unit that the change alters.
            var fields = lines.Skip(1).Select(l => l.Split('\t'))
                .First(f => f[stateColumn] == state && f[unitColumn] == unit && f[changed] != value);
            fields[changed] = value;

            string path = Path.Combine(Folder, "AllSiteOccupancy.tsv");
            File.WriteAllLines(path, [lines[0], string.Join('\t', fields)]);
            Assert.That(() => new SiteOccupancyFile(path).LoadResults(), Throws.TypeOf<MzLibException>().With.Message.Contains(why));
        }

        /// <summary>Two sums of the same forms may differ by rounding, which is not a contradiction.</summary>
        [Test]
        public void SumsThatDifferByRoundingAgree()
        {
            var ceiling = DiaRows().First(r => r.Ceiling == true);
            Assert.That(SiteOccupancyFile.Inconsistency(ceiling with { ModifiedQuantity = Math.BitIncrement(420000.0) }), Is.Null);
            Assert.That(SiteOccupancyFile.Inconsistency(ceiling with { ModifiedQuantity = Math.BitDecrement(420000.0) }), Is.Null);
        }

        /// <summary>
        /// An occupancy cell cut at any length ends inside a site, so it reads as cut. It keeps only sites the whole cell
        /// has, and is never longer than the limit. The cell has several sites in a member, a member with none, and a last
        /// member.
        /// </summary>
        [Test]
        public void AnOccupancyCellCutAtAnyLengthReadsAsCut()
        {
            var group = MultiStateGroup();
            var column = BioPolymerGroupTsvSchema.For([group]).Single(c => c.Header == "CountOccupancy_A-calib");
            string whole = column.GetValue(group);
            var sites = ModificationOccupancyCell.Parse(whole).Sites.ToList();
            Assert.That(whole, Does.Contain(";").And.Contain("||"));

            int original = BioPolymerGroupTsvSchema.MaxStringLength;
            try
            {
                for (int limit = 1; limit < whole.Length; limit++)
                {
                    BioPolymerGroupTsvSchema.MaxStringLength = limit;
                    string text = column.GetValue(group);
                    var cut = ModificationOccupancyCell.Parse(text);
                    Assert.That(cut.IsTruncated, $"cut at {limit}: {text}");
                    Assert.That(text, Does.Not.Match(@"[;|\]]$"), "ends inside a site");
                    Assert.That(cut.Sites, Is.EqualTo(sites.Take(cut.Sites.Count())), text);
                    Assert.That(text.Length, Is.LessThanOrEqualTo(limit));
                }
            }
            finally
            {
                BioPolymerGroupTsvSchema.MaxStringLength = original;
            }
        }

        /// <summary>The writer refuses such a row too, before writing anything, and a file missing a column is refused.</summary>
        [Test]
        public void TheWriterRefusesARowTheReaderWouldAndAFileMissingAColumnIsRefused()
        {
            var row = DiaRows()[0] with { Occupancy = null };
            string path = Path.Combine(Folder, "AllDiaSiteOccupancy.tsv");
            Assert.That(() => new SiteOccupancyFile(path, [row]).WriteResults(path),
                Throws.TypeOf<MzLibException>().With.Message.Contains("Occupancy is given exactly on quantified rows"));
            Assert.That(File.Exists(path), Is.False);

            var lines = File.ReadAllLines(ExamplePath).Select(l => string.Join('\t', l.Split('\t').SkipLast(1)));
            File.WriteAllLines(path, lines);
            Assert.That(() => new SiteOccupancyFile(path).LoadResults(),
                Throws.TypeOf<MzLibException>().With.Message.Contains("is not a site-occupancy table"));
        }
    }
}
