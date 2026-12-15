using System;
using System.Collections.Generic;
using System.Diagnostics.CodeAnalysis;
using System.Globalization;
using System.IO;
using System.Linq;
using MassSpectrometry;
using NUnit.Framework;
using Quantification.Differential;

namespace Test.Quantification.Differential;

/// <summary>
/// The STAT1 runner on an isobaric table (MSstatsTMT's protein summary, REQ-QP-15 PLAN 6k, GR-35): two plexes of seven channels
/// (three A, three B, a pooled reference), several ions per protein, B = A + 1 in log2 for three proteins against 100
/// unchanged ones, each plex run at its own level. The polish sets the ions' levels aside, the reference channel is no
/// sample, and the effect is recovered after normalization, which needs the unchanged background to align on. Then, against R
/// (<c>ReferenceData/make_tmt_summary_fixtures.R</c>), a dataset with missing values, a plex a protein lacks, an outlying
/// ion and repeat injections. R is never run by these tests.
/// </summary>
[TestFixture]
[ExcludeFromCodeCoverage]
public class DifferentialAnalysisTmtTests
{
    private static readonly string[] Labels = { "126", "127N", "127C", "128N", "128C", "129N", "129C" };

    private static (IsobaricObservationTable Table, IReadOnlyList<AnalysisSample> Samples) Data(int seed)
    {
        var rng = new Random(seed);
        var design = new SampleExperimentalDesign();
        foreach (int plex in new[] { 1, 2 })
        {
            string file = $"plex{plex}";
            var channels = Labels.Select((label, i) => (ISampleInfo)new IsobaricQuantSampleInfo($@"C:\data\{file}.raw",
                i == 6 ? "pool" : i < 3 ? "A" : "B", 0, 0, 0, plex, label, 126 + i, isReferenceChannel: i == 6)
            { SampleName = i == 6 ? $"pool{plex}" : $"{(i < 3 ? "a" : "b")}{plex}_{i % 3}" }).ToArray();
            design.Add($@"C:\data\{file}.raw", channels);
        }
        var psms = new List<IsobaricPsm>();
        int scan = 0;
        var proteins = new[] { "P1", "P2", "P3" }.Concat(Enumerable.Range(1, 100).Select(i => $"BG{i:000}")).ToArray();
        foreach (string protein in proteins)
            for (int ion = 0; ion < 4; ion++)
                foreach (int plex in new[] { 1, 2 })
                {
                    double ionLevel = 10 + 6 * Level(protein, ion) + plex * 0.4; // each ion in each plex run at its own level
                    var values = Labels.Select((_, i) => i == 6 ? Math.Pow(2, ionLevel + 0.5)
                        : Math.Pow(2, ionLevel + (i >= 3 && protein.StartsWith('P') ? 1 : 0) + 0.05 * Gaussian(rng))).ToArray();
                    psms.Add(new IsobaricPsm($"plex{plex}", ++scan, $"{protein}ION{ion}", $"{protein}ION{ion}", 2,
                        new[] { protein }, values));
                }
        var groups = proteins.Select(g => new ProteinGroupInfo(g, 0, false, false));
        var table = IsobaricObservationTable.Build(design, psms, groups);
        return (table, AnalysisSample.FromExperimentalDesign(design));
    }

    /// <summary>A fixed level in [0, 1) per protein and ion, spread continuously as real intensities are.</summary>
    private static double Level(string protein, int ion) => new Random(protein.Aggregate(17, (h, c) => unchecked(h * 31 + c)) * 7 + ion).NextDouble(); // a fixed seed, never string.GetHashCode

    private static double Gaussian(Random rng) =>
        Math.Sqrt(-2 * Math.Log(1 - rng.NextDouble())) * Math.Cos(2 * Math.PI * rng.NextDouble());

    private static DifferentialAnalysisResult Run(int threads = 1, DifferentialSettings? settings = null)
    {
        var (table, samples) = Data(20261110);
        return DifferentialAnalysis.Run(new DifferentialRequest
        {
            IsobaricTable = table,
            Samples = samples,
            Spec = new DesignSpec { Factors = new[] { new FactorSpec(AnalysisSample.ConditionFactor, "A") } },
            Contrasts = new[] { DifferentialContrastRequest.Between(AnalysisSample.ConditionFactor, "B", "A") },
            ReporterAcquisition = "ms3_sps",
            Settings = settings ?? new DifferentialSettings(),
        }, threads);
    }

    /// <summary>
    /// The isobaric table's canonical sha256 (ruling 10): the same data rebuilt give the same hash, one changed cell another,
    /// and the runner records it as its first input, so the analysis id follows the data.
    /// </summary>
    [Test]
    public void TheIsobaricTableIsTheFirstInputAndItsHashFollowsTheData()
    {
        var (table, _) = Data(20261110);
        string hash = table.Sha256();
        Assert.That(Data(20261110).Table.Sha256(), Is.EqualTo(hash), "the same data, rebuilt");
        var changed = table.WithLog2((r, s) => r == 0 && s == table.SamplesOfPlex(table.Rows[0].Plex)[0]
            ? table.Log2Intensity(r, s) + 0.001 : table.Log2Intensity(r, s));
        Assert.That(changed.Sha256(), Is.Not.EqualTo(hash), "one cell different");

        string text = table.ToCanonicalText();
        Assert.That(text, Does.StartWith("observation_table\tisobaric\nsamples\t"));
        Assert.That(text, Does.Contain("\nion\tBG001ION0\tBG001ION0\tBG001\t2\t1\t0\tplex1\t"));
        Assert.That(text, Does.Contain("\nions_with_few_channels\t0\n"));

        var input = Run().Metadata.Inputs.First();
        Assert.That(input, Is.EqualTo(new DifferentialInput(DifferentialConstants.ObservationTableRole, "", hash)));
    }

    /// <summary>
    /// The report's diagnostics on an isobaric table: the sample matrix keys on the ion (sequence and charge), so the
    /// samples of the two plexes share every ion and each has a value on all 412 (103 proteins x 4 ions); the pooled
    /// reference channel is no sample. The mean-variance entry holds every fitted protein with the model's prior.
    /// </summary>
    [Test]
    public void TheDiagnosticsKeyIonsAcrossPlexesAndHoldEveryFittedProtein()
    {
        var result = Run();

        var matrix = result.Diagnostics.Samples.Single();
        Assert.That(matrix.QuantBasis, Is.Null);
        Assert.That(matrix.SampleIds, Has.Count.EqualTo(12));
        Assert.That(matrix.Values.Select(v => v.Count), Is.All.EqualTo(412));
        Assert.That(matrix.Values.SelectMany(v => v), Is.All.Not.NaN, "every sample of either plex has every ion");

        var fit = result.Diagnostics.Fits.Single();
        var fitted = result.Rows.Where(r => DifferentialStatus.IsFitted(r.Status)).Select(r => r.FeatureId).Distinct();
        Assert.That(fit.ModelUsed, Is.EqualTo(DifferentialConstants.ProteinSummary));
        Assert.That(fit.FeatureIds, Is.EquivalentTo(fitted));
        Assert.That(result.Metadata.Models.Single().Prior!.Trended, Is.True);
        Assert.That(fit.PriorVariance.Concat(fit.Log2PeptideValues!), Is.All.GreaterThan(0));
        Assert.That(fit.ResidualVariance, Is.All.GreaterThan(0));
    }

    /// <summary>
    /// The global shift (ruling 9c) on the raw table: every ion of every plex run is valued in all six sample channels, so
    /// all 824 count (103 proteins x 4 ions x 2 plexes), and with 100 of 103 proteins unchanged the median is near 0.
    /// </summary>
    [Test]
    public void TheGlobalShiftIsTakenPerIonWithinItsPlexRun()
    {
        var shift = Run().Metadata.Contrasts.Single().GlobalShift!.Single();

        Assert.That(shift.Peptides, Is.EqualTo(824));
        Assert.That(shift.Value, Is.EqualTo(0).Within(0.05));
        Assert.That(shift.QuantBasis, Is.Null);
    }

    [Test]
    public void TheProteinSummaryRecoversTheEffectAcrossPlexesWithTheReferenceLeftOut()
    {
        var result = Run();

        Assert.That(result.Rows, Has.Count.EqualTo(103));
        Assert.That(result.Rows.Where(r => r.FeatureId.StartsWith("BG")).Select(r => r.Log2Effect!.Value),
            Is.All.EqualTo(0).Within(0.1), "the unchanged background");
        foreach (var row in result.Rows.Where(r => r.FeatureId.StartsWith('P')))
        {
            Assert.That(row.Status, Is.EqualTo(DifferentialStatus.Fitted), row.FeatureId);
            Assert.That(row.Log2Effect, Is.EqualTo(1).Within(0.1), row.FeatureId);
            Assert.That(row.QuantStyle, Is.EqualTo("tmt"));
            Assert.That(row.ReporterAcquisition, Is.EqualTo("ms3_sps"));
            Assert.That(row.QuantBasis, Is.Null);
            Assert.That((row.NSamplesNumerator, row.NSamplesDenominator), Is.EqualTo((6, 6)), "three per group per plex; no reference");
            Assert.That(row.NPeptides, Is.EqualTo(4), "four peptides, each one ion in each of two plex runs (M5b ruling 13)");
        }
        var model = result.Metadata.Models.Single();
        Assert.That(model.Formula, Is.EqualTo("log2 protein_summary ~ plex + condition"),
            "one value per protein and sample leaves no random term, and plex is never also a batch column");
        Assert.That((model.RobustRule, model.DfMethod), Is.EqualTo(((string?)null, DifferentialConstants.DfResidual)));
        Assert.That(result.Metadata.Normalization.Single().Setting, Is.EqualTo(IsobaricNormalization.ChannelThenProteinMedian));
    }

    [Test]
    public void TheIsobaricRowsPassTheWritersValidationAndDoNotDependOnTheThreadCount()
    {
        string Written(int threads)
        {
            var text = new StringWriter();
            DifferentialResultWriter.Write(text, Run(threads).Rows, DifferentialHeaderStyle.Machine);
            return text.ToString();
        }

        Assert.That(Written(4), Is.EqualTo(Written(1)));
    }

    /// <summary>
    /// The settings an isobaric table accepts: its channel median (asked for by name or by the label-free default) or
    /// none. A background set and a label-free-only setting are refused, naming what was asked.
    /// </summary>
    [Test]
    public void AnIsobaricTableAcceptsItsOwnNormalizationAndRefusesTheLabelFreeOnes()
    {
        Assert.That(Run(settings: new DifferentialSettings { Normalization = IsobaricNormalization.GlobalChannelMedian })
            .Metadata.Normalization.Single().Setting, Is.EqualTo(IsobaricNormalization.ChannelThenProteinMedian));
        Assert.That(Run(settings: new DifferentialSettings { Normalization = SharedPeptideNormalization.None }).Metadata.Normalization,
            Is.Empty);

        foreach (var (setting, groups) in new (string, string[]?)[]
                 {
                     ("background_set:human", new[] { "BG001" }), (SharedPeptideNormalization.SharedPeptideMedianHalf, null),
                     ("global_channel_mediann", null),
                 })
        {
            var ex = Assert.Throws<ArgumentException>(() => Run(settings: new DifferentialSettings { Normalization = setting, BackgroundSetGroups = groups }));
            Assert.That(ex!.Message, Does.Contain($"'{setting}'"), setting);
        }
    }

    /// <summary>
    /// The statistics report names the channel median (it fell to the generic sentence, "over 0 reference peptides",
    /// before the follow-up to mzLib #1591).
    /// </summary>
    [Test]
    public void TheReportSaysTheChannelsWereShiftedOnTheirMedians()
    {
        string report = Report(Run());

        Assert.That(report, Does.Contain("median log2 intensity in each plex run").And.Not.Contain("0 reference peptides"));
        Assert.That(report, Does.Contain("each sample's median protein was evened, over the proteins with a value in every sample (at least 103"));
        Assert.That(report, Does.Not.Contain("robust weighting on"));
    }

    private static string Report(DifferentialAnalysisResult result) =>
        StatisticalReportWriter.Build(result.Metadata, result.Rows, result.Diagnostics, result.Decisions).Markdown;

    /// <summary>
    /// The report says at its top that the MSstatsTMT method was used, then gives its steps as this run took them, where mzLib differs
    /// from the R package, and the references, numbered as they are cited. The decisions file's settings line names the method too.
    /// </summary>
    [Test]
    public void TheReportGivesTheMSstatsTMTMethodItsDifferencesAndItsReferences()
    {
        var result = RunReference(1);
        string report = Report(result);

        Assert.That(report.IndexOf("estimated by the **MSstatsTMT method** (Huang et al., 2020), with variances shared between proteins as in **DEqMS**", StringComparison.Ordinal),
            Is.InRange(0, report.IndexOf("## 1. Methods", StringComparison.Ordinal)), "before everything else");
        string method = Method(report);
        Assert.That(method, Does.Contain("3. **Normalization.** Each channel's median").And.Contain("5. **Protein normalization.** In each plex, each sample's median")
            .And.Contain("by least squares. No value was down-weighted").And.Contain("| normalization | ion medians | ion medians, then protein medians |"));
        Assert.That(method, Does.Contain("The 40 protein groups with two or more usable ions, and the 4 with one in one plex run (`moderated_t`)"));
        Assert.That(method, Does.Contain("not the R package").And.Contain("| missing values | imputed").And.Contain("| plex runs | a random effect |"));
        Assert.That(References(method), Is.EqualTo(new[] { "Huang", "Choi", "Tukey", "Smyth", "Zhu", "Benjamini" }));
        foreach (string doi in new[] { "10.1074/mcp.RA120.002105", "10.1093/bioinformatics/btu305", "10.2202/1544-6115.1027", "10.1074/mcp.TIR119.001646", "10.1111/j.2517-6161.1995.tb02031.x" })
            Assert.That(method, Does.Contain("https://doi.org/" + doi));
        Assert.That(result.Decisions.Single(d => d.Rule == DifferentialDecisionRules.Settings).Facts, Does.Contain("MSstatsTMT's (Huang et al. 2020")
            .And.Contain("normalization global_channel_median,"), "never the label-free default's name");

        string animals = Method(Report(RunReference(1, individual: "animal")));
        Assert.That(animals, Does.Contain("linear mixed model by REML with Satterthwaite's degrees of freedom [4]").And.Contain("None: each protein has its own, because an individual has several values."));
        Assert.That(References(animals), Is.EqualTo(new[] { "Huang", "Choi", "Tukey", "Kuznetsova", "Benjamini" }));
        Assert.That(Method(Report(RunReference(1, new DifferentialSettings()))), Does.Contain("5. **Protein normalization.** None: too few proteins")
            .And.Contain("3. **Normalization.** Each channel's median").And.Not.Contain("| normalization |"), "44 proteins, fewer than 100");
        Assert.That(Method(Report(RunReference(1, new DifferentialSettings { Normalization = SharedPeptideNormalization.None }))), Does.Contain("3. **Normalization.** None.")
            .And.Contain("5. **Protein normalization.** None.").And.Contain("| normalization | ion medians | none |"));
    }

    /// <summary>The report's section on the method.</summary>
    internal static string Method(string report) =>
        report[report.IndexOf("### The MSstats", StringComparison.Ordinal)..report.IndexOf("## 2. Design", StringComparison.Ordinal)];

    /// <summary>The first author of each reference, after checking that every citation in the text has one, and every one a citation.</summary>
    internal static string[] References(string method)
    {
        int at = method.IndexOf("References:", StringComparison.Ordinal);
        var listed = method[at..].Split((char)10).Select(l => l.Split(". ", 2)).Where(l => l.Length == 2 && int.TryParse(l[0], out _)).ToList();
        var cited = System.Text.RegularExpressions.Regex.Matches(method[..at], "[[]([0-9]+)]").Select(m => int.Parse(m.Groups[1].Value)).Distinct().Order();
        Assert.That(listed.Select(l => int.Parse(l[0])), Is.EqualTo(cited));
        return listed.Select(l => l[1].Split(',')[0]).ToArray();
    }

    private static List<Dictionary<string, string>> Read(string file)
    {
        var lines = File.ReadAllLines(Path.Combine(TestContext.CurrentContext.TestDirectory, "Quantification", "Differential",
            "ReferenceData", file)).Where(l => l.Length > 0).ToList();
        var header = lines[0].Split('\t');
        return lines.Skip(1).Select(l => header.Zip(l.Split('\t')).ToDictionary(z => z.First, z => z.Second)).ToList();
    }

    private static double Num(string s) => double.Parse(s, CultureInfo.InvariantCulture);

    /// <summary>The R fixture's dataset, over its first <paramref name="injections"/> injections of each plex.</summary>
    private static DifferentialAnalysisResult RunReference(int injections, DifferentialSettings? settings = null, string? individual = null)
    {
        var design = new SampleExperimentalDesign();
        foreach (int plex in new[] { 1, 2 })
            for (int t = 1; t <= injections; t++)
                design.Add($@"C:\data\p{plex}t{t}.raw", Enumerable.Range(0, 6).Select(i => (ISampleInfo)new IsobaricQuantSampleInfo(
                    $@"C:\data\p{plex}t{t}.raw", i < 3 ? "A" : "B", 0, t, 0, plex, Labels[i], 126 + i, false) { SampleName = $"s{plex}_{i}" }).ToArray());
        var rows = Read("tmt_summary_values.tsv").Where(r => int.Parse(r["techrep"]) <= injections).ToList();
        var psms = rows.Select((r, n) => new IsobaricPsm($"p{r["plex"]}t{r["techrep"]}", n + 1, r["ion"], r["ion"], 2, new[] { r["protein"] },
            Enumerable.Range(1, 6).Select(c => Num(r[$"c{c}"])).ToArray()));
        var samples = AnalysisSample.FromExperimentalDesign(design);
        return DifferentialAnalysis.Run(new DifferentialRequest
        {
            IsobaricTable = IsobaricObservationTable.Build(design, psms,
                rows.Select(r => r["protein"]).Distinct().Select(g => new ProteinGroupInfo(g, 0, false, false))),
            // "animal": channel i of plex 1 and channel i of plex 2 are one animal; "sample": each channel is its own.
            Samples = samples.Select(s => individual is null ? s : s with { Individual = individual == "animal" ? s.SampleId[^1..] : s.SampleId }).ToList(),
            Spec = new DesignSpec { Factors = new[] { new FactorSpec(AnalysisSample.ConditionFactor, "A") } },
            Contrasts = new[] { DifferentialContrastRequest.Between(AnalysisSample.ConditionFactor, "B", "A") },
            Settings = settings ?? new DifferentialSettings { NormalizationFloor = 20 },
        }, 1);
    }

    /// <summary>
    /// With one injection of each plex, and with two polished together: medpolish, the two normalizations and limma give the runner's
    /// effect, SE, df, p and adjusted p for every protein. The four proteins with one ion in one run are moderated apart.
    /// </summary>
    [TestCase(1, "once")]
    [TestCase(2, "twice")]
    public void TheProteinSummaryAgreesWithMedpolishAndLimma(int injections, string layout)
    {
        var rows = RunReference(injections).Rows.ToDictionary(r => r.FeatureId);
        var reference = Read("tmt_summary_results.tsv").Where(r => r["layout"] == layout).ToList();

        Assert.That(rows.Keys, Is.EquivalentTo(reference.Select(r => r["protein"])));
        foreach (var r in reference)
        {
            var row = rows[r["protein"]];
            bool oneIon = injections == 1 && string.CompareOrdinal(row.FeatureId, "P40") > 0;
            Assert.That((row.Status, row.ModelUsed), Is.EqualTo(oneIon
                ? (DifferentialStatus.FittedSinglePeptide, DifferentialConstants.ModeratedT)
                : (DifferentialStatus.Fitted, DifferentialConstants.ProteinSummary)), row.FeatureId);
            Assert.That(row.Log2Effect, Is.EqualTo(Num(r["estimate"])).Within(1e-8), row.FeatureId);
            Assert.That(row.StandardError, Is.EqualTo(Num(r["se"])).Within(1e-6).Percent, row.FeatureId);
            Assert.That(row.Df, Is.EqualTo(Num(r["df"])).Within(1e-4).Percent, row.FeatureId);
            Assert.That(row.PValue, Is.EqualTo(Num(r["p"])).Within(1e-4).Percent, row.FeatureId);
            Assert.That(row.PAdjusted, Is.EqualTo(Num(r["q"])).Within(1e-4).Percent, row.FeatureId);
            Assert.That((row.Robust, row.RobustFellBack), Is.EqualTo(((bool?)false, (bool?)null)), "never reweighted");
        }
    }

    /// <summary>
    /// An animal with a sample in each plex is a random term, and then nothing is moderated; an individual label that only repeats the
    /// sample's changes nothing.
    /// </summary>
    [Test]
    public void AnAnimalInTwoPlexesIsARandomTerm()
    {
        var result = RunReference(1, individual: "animal");
        Assert.That(result.Metadata.Models.Select(m => m.Formula).First(), Is.EqualTo("log2 protein_summary ~ plex + condition + (1|individual)"));
        Assert.That(result.Metadata.Models.Select(m => m.Prior!.Df), Is.All.Zero);
        Assert.That(RunReference(1, individual: "sample").Rows.Select(r => r.PValue), Is.EqualTo(RunReference(1).Rows.Select(r => r.PValue)));
    }

    /// <summary>Asking for robust weighting changes no isobaric number, and the settings line says it was not applied.</summary>
    [Test]
    public void AProteinSummaryIsNeverReweighted()
    {
        var asked = RunReference(1, new DifferentialSettings { NormalizationFloor = 20, Robust = true });
        var not = RunReference(1, new DifferentialSettings { NormalizationFloor = 20, Robust = false });

        Assert.That(asked.Rows.Select(r => (r.Log2Effect, r.StandardError, r.PAdjusted)), Is.EqualTo(not.Rows.Select(r => (r.Log2Effect, r.StandardError, r.PAdjusted))));
        Assert.That(asked.Decisions.Single(d => d.Rule == DifferentialDecisionRules.Settings).Facts,
            Does.Contain("robust weighting off").And.Contain("summarized by median polish"));
    }

    /// <summary>With fewer complete proteins than the floor, the proteins are not evened, and the metadata says why.</summary>
    [Test]
    public void TooFewProteinsAreNotEvened()
    {
        var result = RunReference(1, new DifferentialSettings()); // the floor is 100; the fixture has 44 proteins

        var normalization = result.Metadata.Normalization.Single();
        Assert.That((normalization.Setting, normalization.ReferenceSetSize), Is.EqualTo((IsobaricNormalization.GlobalChannelMedian, 0)));
        Assert.That(normalization.Warnings, Has.Count.EqualTo(2).And.Some.Contains("plex1: ").And.Some.Contains("fewer than 100"));
        Assert.That(result.Rows.Select(r => r.Normalization), Is.All.EqualTo(IsobaricNormalization.GlobalChannelMedian));

        var evened = RunReference(1).Metadata.Normalization.Single().PerSampleShift;
        Assert.That(evened.Keys, Is.EquivalentTo(normalization.PerSampleShift.Keys).And.Count.EqualTo(12));
        Assert.That(evened.Select(s => Math.Abs(s.Value - normalization.PerSampleShift[s.Key])), Is.All.InRange(1e-6, 0.5),
            "a sample's recorded shift holds both steps");
    }
}
