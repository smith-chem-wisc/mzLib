using System;
using System.Collections.Generic;
using System.Diagnostics.CodeAnalysis;
using System.IO;
using System.Linq;
using System.Text;
using NUnit.Framework;
using Quantification.Differential;

namespace Test.Quantification.Differential;

/// <summary>
/// The STAT1 runner end to end on a small label-free set with known effects (A = 0, B = +1, C = +2 in log2): every
/// status rule of ruling 2 in its order, the reference-absent comparison (ruling 1), the one-peptide path (ruling 6), the
/// row set (ruling 12), and rows the results writer accepts.
/// </summary>
[TestFixture]
[ExcludeFromCodeCoverage]
public class DifferentialAnalysisTests
{
    private static readonly string[] Ids = { "s1", "s2", "s3", "s4", "s5", "s6", "s7", "s8", "s9" };
    private static string GroupOf(string id) => (Array.IndexOf(Ids, id) / 3) switch { 0 => "A", 1 => "B", _ => "C" };
    private static double Effect(string group) => group switch { "A" => 0, "B" => 1, _ => 2 };

    private static PeptideRunValues Peptide(Random rng, string sequence, string groups, double offset, IEnumerable<string> samples) =>
        new(sequence, sequence, groups.Split(';'), samples.ToDictionary(s => s,
            s => new RunValue(Math.Pow(2, 20 + offset + Effect(GroupOf(s)) + 0.05 * Gaussian(rng)), ObservationState.Quantified)));

    private static double Gaussian(Random rng) =>
        Math.Sqrt(-2 * Math.Log(1 - rng.NextDouble())) * Math.Cos(2 * Math.PI * rng.NextDouble());

    internal static DifferentialRequest Request()
    {
        var rng = new Random(20261110);
        var all = Ids;
        var notC = Ids.Where(s => GroupOf(s) != "C").ToArray();
        var notA = Ids.Where(s => GroupOf(s) != "A").ToArray();
        var peptides = new List<PeptideRunValues>();
        for (int k = 0; k < 3; k++) peptides.Add(Peptide(rng, $"P1PEP{k}", "P1", k * 0.5, all));
        for (int k = 0; k < 3; k++) peptides.Add(Peptide(rng, $"P2PEP{k}", "P2", k * 0.5, notC));
        for (int k = 0; k < 3; k++) peptides.Add(Peptide(rng, $"P3PEP{k}", "P3", k * 0.5, notA));
        peptides.Add(Peptide(rng, "P4PEP", "P4", 0, all));
        // A second one-peptide protein so the t-test's moderation has more than one feature.
        peptides.Add(Peptide(rng, "P6PEP", "P6", 0.3, all));
        peptides.Add(Peptide(rng, "SHAREDPEP", "P5;P1", 0, all));
        peptides.Add(Peptide(rng, "DECOYPEP", "DECOY", 0, all));
        peptides.Add(Peptide(rng, "WEAKPEP", "WEAK", 0, all));
        var groups = new[]
        {
            new ProteinGroupInfo("P1", 0, false, false), new ProteinGroupInfo("P2", 0, false, false),
            new ProteinGroupInfo("P3", 0, false, false), new ProteinGroupInfo("P4", 0, false, false),
            new ProteinGroupInfo("P5", 0, false, false), new ProteinGroupInfo("P6", 0, false, false),
            new ProteinGroupInfo("DECOY", 0, true, false), new ProteinGroupInfo("WEAK", 0.05, false, false),
        };
        var runs = Ids.Select(s => new ObservationRun(s, s)).ToList();
        var table = ObservationTable.Build(runs, runs.Select(r => r.FileName), peptides, groups, QuantBasis.MsmsOnly);
        return new DifferentialRequest
        {
            Table = table,
            Samples = Ids.Select(s => new AnalysisSample(s) { Factors = new Dictionary<string, string> { ["group"] = GroupOf(s) } }).ToList(),
            Spec = new DesignSpec { Factors = new[] { new FactorSpec("group") } },
            Contrasts = new[]
            {
                DifferentialContrastRequest.Between("group", "B", "A"), DifferentialContrastRequest.Between("group", "C", "A"),
                DifferentialContrastRequest.Between("group", "C", "B"),
            },
            Settings = new DifferentialSettings { Normalization = SharedPeptideNormalization.None },
        };
    }

    private static DifferentialResult Row(DifferentialAnalysisResult r, string feature, string contrast) =>
        r.Rows.Single(x => x.FeatureId == feature && x.ContrastId == contrast);

    [Test]
    public void EveryStatusRuleAppliesInItsOrderAndFittedEffectsRecoverTheTruth()
    {
        var result = DifferentialAnalysis.Run(Request(), maxThreads: 1);

        Assert.That(result.Rows.Select(r => r.FeatureId).Distinct(), Is.EquivalentTo(new[] { "P1", "P2", "P3", "P4", "P5", "P6" }),
            "the decoy and the group above 1% q get no rows");

        // P1: every comparison fitted, near the truth.
        Assert.That(Row(result, "P1", "c1").Status, Is.EqualTo(DifferentialStatus.Fitted));
        Assert.That(Row(result, "P1", "c1").Log2Effect, Is.EqualTo(1).Within(0.15));
        Assert.That(Row(result, "P1", "c2").Log2Effect, Is.EqualTo(2).Within(0.15));
        Assert.That(Row(result, "P1", "c3").Log2Effect, Is.EqualTo(1).Within(0.15));

        // P2 lacks C: B vs A fitted; the comparisons needing C are absent on the side that lacks it.
        Assert.That(Row(result, "P2", "c1").Status, Is.EqualTo(DifferentialStatus.Fitted));
        Assert.That(Row(result, "P2", "c1").Log2Effect, Is.EqualTo(1).Within(0.15));
        Assert.That(Row(result, "P2", "c2").Status, Is.EqualTo(DifferentialStatus.AbsentInNumerator));
        Assert.That(Row(result, "P2", "c3").Status, Is.EqualTo(DifferentialStatus.AbsentInNumerator));

        // P3 lacks the reference A: only C vs B, and it is C minus B (1), not the surviving column read as C vs A (2).
        Assert.That(Row(result, "P3", "c1").Status, Is.EqualTo(DifferentialStatus.AbsentInDenominator));
        Assert.That(Row(result, "P3", "c2").Status, Is.EqualTo(DifferentialStatus.AbsentInDenominator));
        Assert.That(Row(result, "P3", "c3").Status, Is.EqualTo(DifferentialStatus.Fitted));
        Assert.That(Row(result, "P3", "c3").Log2Effect, Is.EqualTo(1).Within(0.15));

        // P4: one usable peptide, the moderated t-test.
        Assert.That(Row(result, "P4", "c2").Status, Is.EqualTo(DifferentialStatus.FittedSinglePeptide));
        Assert.That(Row(result, "P4", "c2").ModelUsed, Is.EqualTo(DifferentialConstants.ModeratedT));
        Assert.That(Row(result, "P4", "c2").Log2Effect, Is.EqualTo(2).Within(0.2));

        // P5: only a shared peptide.
        Assert.That(Row(result, "P5", "c1").Status, Is.EqualTo(DifferentialStatus.BelowSupport(DifferentialConstants.NoUniquePeptides)));
        Assert.That(Row(result, "P5", "c1").Log2Effect, Is.Null);

        // covariates_fitted: the group is the comparison's own factor and the only term. design_sha256: one stratum, one hash, on
        // every row. Nothing is reweighted, whatever the setting.
        Assert.That(result.Rows.Select(r => r.CovariatesFitted), Is.All.Null);
        Assert.That(Row(result, "P1", "c1").ModelUsed, Is.EqualTo(DifferentialConstants.ProteinSummary));
        Assert.That((Row(result, "P1", "c1").Robust, Row(result, "P1", "c1").RobustFellBack), Is.EqualTo(((bool?)false, (bool?)null)));
        Assert.That(result.Rows.Select(r => r.DesignSha256).Distinct().Single(), Does.Match("^[0-9a-f]{64}$"));
    }

    /// <summary>
    /// Model means (ruling 3): each side's estimated mean averages the protein's peptides with equal weight, so P1 (peptides
    /// at +0, +0.5 and +1 over 20; groups at 0, +1 and +2) has means near 20.5, 21.5 and 22.5, P3 with its reference absent
    /// still has C near 22.5 and B near 21.5, and the one-peptide P4 near 20 and 22. On every fitted row the numerator mean
    /// minus the denominator mean is the effect; a row with no fit has no means.
    /// </summary>
    [Test]
    public void TheMeansAverageThePeptidesAndTheirDifferenceIsTheEffect()
    {
        var result = DifferentialAnalysis.Run(Request(), maxThreads: 1);

        var fitted = result.Rows.Where(r => DifferentialStatus.IsFitted(r.Status)).ToList();
        Assert.That(fitted, Has.Count.GreaterThan(5));
        foreach (var r in fitted)
            Assert.That(r.MeanNumerator!.Value - r.MeanDenominator!.Value, Is.EqualTo(r.Log2Effect!.Value).Within(1e-9),
                $"{r.FeatureId} {r.ContrastId}");
        Assert.That(result.Rows.Where(r => !DifferentialStatus.IsFitted(r.Status)),
            Is.All.Matches<DifferentialResult>(r => r.MeanNumerator is null && r.MeanDenominator is null));

        Assert.That(Row(result, "P1", "c1").MeanNumerator, Is.EqualTo(21.5).Within(0.1));
        Assert.That(Row(result, "P1", "c1").MeanDenominator, Is.EqualTo(20.5).Within(0.1));
        Assert.That(Row(result, "P1", "c2").MeanNumerator, Is.EqualTo(22.5).Within(0.1));
        Assert.That(Row(result, "P3", "c3").MeanNumerator, Is.EqualTo(22.5).Within(0.1));
        Assert.That(Row(result, "P3", "c3").MeanDenominator, Is.EqualTo(21.5).Within(0.1));
        Assert.That(Row(result, "P4", "c2").MeanNumerator, Is.EqualTo(22).Within(0.1));
        Assert.That(Row(result, "P4", "c2").MeanDenominator, Is.EqualTo(20).Within(0.1));
    }

    /// <summary>
    /// A protein never seen in batch b2 still compares its groups (batch b2 is dropped from its design, ruling 1), but a mean
    /// at the stratum's batch proportions cannot come from its data: both means are averaged over the samples of batch b1,
    /// the one it was measured in (ruling 18), their difference is still the effect, and the decisions record says so for
    /// each of its contrasts. A protein seen in both batches has its means at the stratum's proportions, with no line.
    /// </summary>
    [Test]
    public void AProteinMissingFromABatchKeepsItsEffectAndHasItsMeansOverTheBatchItWasMeasuredIn()
    {
        var rng = new Random(7);
        string BatchOf(string id) => Array.IndexOf(Ids, id) % 3 == 0 ? "b2" : "b1";
        var inB1 = Ids.Where(s => BatchOf(s) == "b1").ToArray();
        var peptides = new List<PeptideRunValues>();
        foreach (var protein in new[] { "FULL1", "FULL2" })
            for (int k = 0; k < 3; k++) peptides.Add(Peptide(rng, $"{protein}PEP{k}", protein, k * 0.5, Ids));
        for (int k = 0; k < 3; k++) peptides.Add(Peptide(rng, $"ONLYB1PEP{k}", "ONLYB1", k * 0.5, inB1));
        var groups = new[] { "FULL1", "FULL2", "ONLYB1" }.Select(g => new ProteinGroupInfo(g, 0, false, false)).ToArray();
        var runs = Ids.Select(s => new ObservationRun(s, s)).ToList();
        var request = Request() with
        {
            Table = ObservationTable.Build(runs, runs.Select(r => r.FileName), peptides, groups, QuantBasis.MsmsOnly),
            Samples = Ids.Select(s => new AnalysisSample(s)
            {
                Factors = new Dictionary<string, string> { ["group"] = GroupOf(s) },
                Batch = BatchOf(s),
            }).ToList(),
        };

        var result = DifferentialAnalysis.Run(request, maxThreads: 1);

        var only = result.Rows.Where(r => r.FeatureId == "ONLYB1").ToList();
        Assert.That(only.Select(r => r.Status), Is.All.EqualTo(DifferentialStatus.Fitted));
        Assert.That(only.Select(r => r.Log2Effect), Is.All.Not.Null);
        // 20 + the mean of the peptide offsets (0, 0.5, 1) + the group's effect, measured in batch b1 only.
        var expected = new Dictionary<string, double> { ["group=A"] = 20.5, ["group=B"] = 21.5, ["group=C"] = 22.5 };
        foreach (var r in only)
        {
            Assert.That(r.MeanNumerator, Is.EqualTo(expected[r.Numerator!]).Within(0.1), r.ContrastId);
            Assert.That(r.MeanDenominator, Is.EqualTo(expected[r.Denominator!]).Within(0.1), r.ContrastId);
            Assert.That(r.MeanNumerator!.Value - r.MeanDenominator!.Value, Is.EqualTo(r.Log2Effect!.Value).Within(1e-9), r.ContrastId);
        }
        var recorded = result.Decisions.Where(d => d.Rule == DifferentialDecisionRules.MeansOverSeenLevels).ToList();
        Assert.That(recorded.Select(d => (d.FeatureId, d.ContrastId)),
            Is.EquivalentTo(new[] { ("ONLYB1", "c1"), ("ONLYB1", "c2"), ("ONLYB1", "c3") }));
        Assert.That(recorded.Select(d => d.Facts), Is.All.EqualTo("no value in batch=b2"));
        Assert.That(result.Decisions.Select(d => d.Rule), Has.None.EqualTo(DifferentialDecisionRules.MeansNotEstimable));
        Assert.That(result.Rows.Where(r => r.FeatureId == "FULL1"), Is.All.Matches<DifferentialResult>(r => r.MeanNumerator is not null));
        Assert.That(result.Rows.Where(r => r.FeatureId == "FULL1").Select(r => r.CovariatesFitted), Is.All.EqualTo("batch"));
        Assert.That(only.Select(r => r.CovariatesFitted), Is.All.Null, "batch left out of its own fit");
    }

    /// <summary>
    /// A protein never measured in batch b3, whose samples fall in three parts that share no peptide: two in batch b1, and all it
    /// has of b2. Its data cannot tell batch b2 from that part, so a mean weighing them differently (b2 a quarter of the samples of b1
    /// and b2, the part a third of the parts) cannot be estimated even over the batches it was measured in (ruling 18): both means
    /// are left empty and recorded, and the effect is still reported.
    /// </summary>
    [Test]
    public void AMeanItsDataCannotGiveEvenOverTheBatchesItWasMeasuredInIsLeftEmptyAndRecorded()
    {
        var rng = new Random(11);
        string BatchOf(string id) => id switch { "s3" or "s6" => "b2", "s9" => "b3", _ => "b1" };
        var peptides = new List<PeptideRunValues>();
        foreach (var protein in new[] { "FULL1", "FULL2" })
            for (int k = 0; k < 3; k++) peptides.Add(Peptide(rng, $"{protein}PEP{k}", protein, k * 0.5, Ids));
        foreach (var (k, part) in new[] { (0, "s1 s4 s7"), (1, "s1 s4 s7"), (2, "s2 s5 s8"), (3, "s2 s5 s8"), (4, "s3 s6") })
            peptides.Add(Peptide(rng, $"CONFPEP{k}", "CONF", k * 0.3, part.Split(' ')));
        var groups = new[] { "FULL1", "FULL2", "CONF" }.Select(g => new ProteinGroupInfo(g, 0, false, false)).ToArray();
        var runs = Ids.Select(s => new ObservationRun(s, s)).ToList();
        var request = Request() with
        {
            Table = ObservationTable.Build(runs, runs.Select(r => r.FileName), peptides, groups, QuantBasis.MsmsOnly),
            Samples = Ids.Select(s => new AnalysisSample(s)
            {
                Factors = new Dictionary<string, string> { ["group"] = GroupOf(s) },
                Batch = BatchOf(s),
            }).ToList(),
        };

        var result = DifferentialAnalysis.Run(request, maxThreads: 1);

        var conf = result.Rows.Where(r => r.FeatureId == "CONF").ToList();
        Assert.That(conf.Select(r => r.Status), Is.All.EqualTo(DifferentialStatus.Fitted));
        Assert.That(conf.Select(r => r.Log2Effect), Is.All.Not.Null);
        Assert.That(conf, Is.All.Matches<DifferentialResult>(r => r.MeanNumerator is null && r.MeanDenominator is null));
        var recorded = result.Decisions.Where(d => d.Rule == DifferentialDecisionRules.MeansNotEstimable).ToList();
        Assert.That(recorded.Select(d => (d.FeatureId, d.ContrastId)),
            Is.EquivalentTo(new[] { ("CONF", "c1"), ("CONF", "c2"), ("CONF", "c3") }));
        Assert.That(recorded.Select(d => d.Facts), Is.All.Contains("even over the levels it was measured in"));
        Assert.That(result.Decisions.Select(d => d.Rule), Has.None.EqualTo(DifferentialDecisionRules.MeansOverSeenLevels),
            "averaging over b1 and b2 does not give a mean its data can estimate either");
        Assert.That(result.Rows.Where(r => r.FeatureId == "FULL1"), Is.All.Matches<DifferentialResult>(r => r.MeanNumerator is not null));
    }

    /// <summary>
    /// Ruling 19: SPLIT has peptide X in some samples of every group and Y in the rest. No peptide links the two sets, so each is
    /// summarized alone and the groups are compared within them. APART has X in group A only, and Y in B and C: a median polish of all
    /// its samples would say B is A's equal, but nothing compares them, so those comparisons are confounded and C against B is fitted.
    /// </summary>
    [Test]
    public void SamplesThatNoPeptideLinksAreNotComparedWithEachOther()
    {
        var rng = new Random(5);
        var result = DifferentialAnalysis.Run(With(Request(), new[] { "SPLIT", "APART" }, new[]
        {
            Peptide(rng, "SPLITX", "SPLIT", 0, new[] { "s1", "s2", "s4", "s7" }), Peptide(rng, "SPLITY", "SPLIT", 5, new[] { "s3", "s5", "s6", "s8", "s9" }),
            Peptide(rng, "APARTX", "APART", 0, new[] { "s1", "s2", "s3" }), Peptide(rng, "APARTY", "APART", 5, new[] { "s4", "s5", "s6", "s7", "s8", "s9" }),
        }), maxThreads: 1);

        foreach (var (contrast, truth) in new[] { ("c1", 1.0), ("c2", 2.0), ("c3", 1.0) })
        {
            Assert.That(Row(result, "SPLIT", contrast).Status, Is.EqualTo(DifferentialStatus.Fitted));
            Assert.That(Row(result, "SPLIT", contrast).Log2Effect, Is.EqualTo(truth).Within(0.2), contrast);
        }
        Assert.That(new[] { "c1", "c2", "c3" }.Select(c => Row(result, "APART", c).Status),
            Is.EqualTo(new[] { AnalysisDesign.NotEstimableConfounded, AnalysisDesign.NotEstimableConfounded, DifferentialStatus.Fitted }));
        Assert.That(Row(result, "APART", "c3").Log2Effect, Is.EqualTo(1).Within(0.2));
        Assert.That(result.Decisions.Where(d => d.Rule == DifferentialDecisionRules.SeparateParts).Select(d => d.FeatureId), Is.EqualTo(new[] { "APART", "SPLIT" }));
        Assert.That(DifferentialDecisionRules.Ruling(DifferentialDecisionRules.SeparateParts), Is.EqualTo("M5b-19"));
    }

    /// <summary>A request with more proteins and peptides in its table.</summary>
    private static DifferentialRequest With(DifferentialRequest request, IEnumerable<string> groups, IEnumerable<PeptideRunValues> peptides)
    {
        var runs = Ids.Select(s => new ObservationRun(s, s)).ToList();
        return request with
        {
            Table = ObservationTable.Build(runs, runs.Select(r => r.FileName),
                request.Table!.Peptides.Select((pep, p) => new PeptideRunValues(pep.FullSequence, pep.BaseSequence, pep.ProteinGroups,
                    Ids.Select((id, s) => (id, v: request.Table.Log2Intensity(p, s))).Where(t => !double.IsNaN(t.v))
                        .ToDictionary(t => t.id, t => new RunValue(Math.Pow(2, t.v), ObservationState.Quantified)))).Concat(peptides),
                request.Table.ProteinGroups.Values.Concat(groups.Select(g => new ProteinGroupInfo(g, 0, false, false))), QuantBasis.MsmsOnly),
        };
    }

    /// <summary>A protein's match-between-runs values are its peptides', though it is tested on one value a sample.</summary>
    [Test]
    public void TheMatchBetweenRunsValuesAreCountedBeforeTheSummary()
    {
        var rng = new Random(2);
        var runs = Ids.Select(s => new ObservationRun(s, s)).ToList();
        var peptides = Enumerable.Range(0, 3).Select(k => Peptide(rng, $"PEP{k}", "P", k, Ids)).Select((p, k) => new PeptideRunValues(p.FullSequence, p.BaseSequence, p.ProteinGroups,
            p.ByRun.ToDictionary(v => v.Key, v => k == 0 && v.Key is "s1" or "s9" ? v.Value with { State = ObservationState.MbrTransferred } : v.Value)));
        var row = DifferentialAnalysis.Run(Request() with { Table = ObservationTable.Build(runs, Ids, peptides, new[] { new ProteinGroupInfo("P", 0, false, false) }, QuantBasis.MbrKept) }, 1)
            .Rows.First();

        Assert.That((row.NMbrValues, row.NObservations, row.NPeptides), Is.EqualTo(((int?)2, (int?)9, (int?)3)), "PEP0 in s1 and s9");
    }

    private static DifferentialRequest Individuals(Func<string, string> individual, Func<string, string>? group = null) => Request() with
    {
        Samples = Ids.Select(s => new AnalysisSample(s) { Individual = individual(s), Factors = new Dictionary<string, string> { ["group"] = (group ?? GroupOf)(s) } }).ToList(),
    };

    /// <summary>
    /// Ruling 20: two samples of one individual in one group are repeats, averaged peptide by peptide, so every protein gives what it
    /// gives with the two samples' log2 values averaged beforehand. The support rule counts individuals: with one in each group, no
    /// row has a number.
    /// </summary>
    [Test]
    public void SeveralSamplesOfOneIndividualInAGroupAreOneValue()
    {
        // s1 and s2 are one individual of A; every other sample is its own.
        // ODD's peptides never meet in one of their two samples, and still they are one value.
        var rng = new Random(3);
        var request = With(Individuals(s => s == "s2" ? "s1" : s), new[] { "ODD" }, new[]
            { Peptide(rng, "ODDX", "ODD", 0, new[] { "s1", "s3", "s4", "s5", "s7" }), Peptide(rng, "ODDY", "ODD", 2, new[] { "s2", "s6", "s8", "s9" }) });
        var result = DifferentialAnalysis.Run(request, maxThreads: 1);
        var averaged = Ids.Where(s => s != "s2").ToList();
        var table = ObservationTable.Build(averaged.Select(s => new ObservationRun(s, s)).ToList(), averaged, request.Table!.Peptides.Select((pep, p) =>
            new PeptideRunValues(pep.FullSequence, pep.BaseSequence, pep.ProteinGroups, averaged.Select(s => (s, v: (s == "s1" ? new[] { 0, 1 } : new[] { Array.IndexOf(Ids, s) })
                    .Select(i => request.Table.Log2Intensity(p, i)).Where(v => !double.IsNaN(v)).DefaultIfEmpty(double.NaN).Average()))
                .Where(t => !double.IsNaN(t.v)).ToDictionary(t => t.s, t => new RunValue(Math.Pow(2, t.v), ObservationState.Quantified)))),
            request.Table.ProteinGroups.Values, QuantBasis.MsmsOnly);
        var before = DifferentialAnalysis.Run(request with { Table = table, Samples = request.Samples.Where(s => s.SampleId != "s2").ToList() }, maxThreads: 1);

        foreach (string contrast in new[] { "c1", "c2", "c3" })
        {
            foreach (string protein in new[] { "P1", "P4", "ODD" })
                Assert.That(Row(result, protein, contrast).Log2Effect, Is.EqualTo(Row(before, protein, contrast).Log2Effect!.Value).Within(1e-9), contrast);
            Assert.That(Row(result, "P4", contrast).PValue, Is.EqualTo(Row(before, "P4", contrast).PValue!.Value).Within(1e-6).Percent, contrast);
        }
        Assert.That((Row(result, "P4", "c1").NSamplesDenominator, Row(result, "P4", "c1").NObservations), Is.EqualTo(((int?)3, (int?)8)), "three samples, two values of A");
        Assert.That(result.Decisions.Single(d => d.Rule == DifferentialDecisionRules.RepeatsAveraged).Facts, Does.EndWith(": s1"));
        Assert.That(result.Metadata.Models.Select(m => m.Formula), Is.All.EqualTo("log2 protein_summary ~ group"));

        var one = DifferentialAnalysis.Run(Individuals(GroupOf), maxThreads: 1);
        Assert.That(one.Rows.Select(r => r.PValue), Is.All.Null);
        Assert.That(Row(one, "P1", "c1").Status, Is.EqualTo("below_support:min_2_per_side"));
        Assert.That(Row(one, "P1", "c1").StatusDetail, Is.EqualTo("individuals with a value: numerator 1, denominator 1 (samples: 3, 3)"));
    }

    /// <summary>
    /// DATA-DEFINITIONS v3.57: a row counts the individuals with a value beside the samples, and the metadata counts them per level.
    /// Both are left out when the samples name no individuals, and a slope row has neither count.
    /// </summary>
    [Test]
    public void IndividualsAreCountedBesideSamplesWhenTheSamplesNameThem()
    {
        // A: s1 and s2 are one individual, s3 another. B: s4, s5, s6 are three. C: s7 and s8 are one, s9 another. BONLY has no value in A, and in B only in s4 and s5.
        var rng = new Random(4);
        var request = With(Individuals(s => s == "s2" ? "s1" : s == "s8" ? "s7" : s), new[] { "BONLY" }, new[] { Peptide(rng, "BONLYX", "BONLY", 0, new[] { "s4", "s5" }) });
        var named = DifferentialAnalysis.Run(request, maxThreads: 1);
        (int?, int?, int?, int?) Counts(DifferentialResult r) => (r.NSamplesNumerator, r.NSamplesDenominator, r.NIndividualsNumerator, r.NIndividualsDenominator);

        Assert.That(Row(named, "P1", "c1").Numerator, Is.EqualTo("group=B"));
        Assert.That(Counts(Row(named, "P1", "c1")), Is.EqualTo(((int?)3, (int?)3, (int?)3, (int?)2)));
        Assert.That((Row(named, "P1", "c3").Numerator, Row(named, "P1", "c3").Denominator), Is.EqualTo(("group=C", "group=B")));
        Assert.That(Counts(Row(named, "P1", "c3")), Is.EqualTo(((int?)3, (int?)3, (int?)2, (int?)3)));
        Assert.That(Counts(Row(named, "BONLY", "c1")), Is.EqualTo(((int?)2, (int?)0, (int?)2, (int?)0)));
        Assert.That(named.Metadata.Strata.Single().SamplesPerLevel, Is.EqualTo(new Dictionary<string, int> { ["group=A"] = 3, ["group=B"] = 3, ["group=C"] = 3 }));
        Assert.That(named.Metadata.Strata.Single().IndividualsPerLevel, Is.EqualTo(new Dictionary<string, int> { ["group=A"] = 2, ["group=B"] = 3, ["group=C"] = 2 }));

        var unnamed = DifferentialAnalysis.Run(Request(), maxThreads: 1);
        Assert.That(unnamed.Rows.Select(r => (r.NIndividualsNumerator, r.NIndividualsDenominator)), Is.All.EqualTo(((int?)null, (int?)null)));
        Assert.That(unnamed.Metadata.Strata.Single().IndividualsPerLevel, Is.Null);

        var slope = DifferentialAnalysis.Run(Request() with
        {
            Samples = Ids.Select((s, i) => new AnalysisSample(s) { Individual = s, Covariates = new Dictionary<string, double> { ["age"] = 20 + 5 * i } }).ToList(),
            Spec = new DesignSpec { Covariates = new[] { new CovariateSpec("age", "years", 10, "decade") } },
            Contrasts = new[] { DifferentialContrastRequest.Slope("age") },
        }, maxThreads: 1);
        Assert.That(slope.Rows.Select(r => (r.NIndividualsNumerator, r.NIndividualsDenominator)), Is.All.EqualTo(((int?)null, (int?)null)));
    }

    /// <summary>
    /// Ruling 20: an individual in several groups is information. Each individual (s1, s4 and s7, and so on) is in all three groups, so
    /// it is a random term and no variance is shared between proteins: each estimate's df is its own. With two individuals of two ages,
    /// each in both tissues, nothing says how much individuals differ, so the tissues can be compared and the ages cannot.
    /// </summary>
    [Test]
    public void AnIndividualInSeveralGroupsIsARandomTermAndNothingIsModerated()
    {
        string Who(string s) => "d" + Array.IndexOf(Ids, s) % 3;
        var paired = DifferentialAnalysis.Run(Individuals(Who), maxThreads: 1);

        var row = Row(paired, "P1", "c2");
        Assert.That((row.Status, row.CovariatesFitted, row.DfMethod), Is.EqualTo((DifferentialStatus.Fitted, "individual(random)", DifferentialConstants.DfSatterthwaite)));
        Assert.That(row.Log2Effect, Is.EqualTo(2).Within(0.15));
        Assert.That(row.Df, Is.LessThanOrEqualTo(6.001), "nine values and three groups: no prior's df are added");
        Assert.That(paired.Metadata.Models.Select(m => m.Prior!.Df), Is.All.Zero);
        Assert.That(paired.Decisions.Count(d => d.Rule == DifferentialDecisionRules.NotModerated), Is.EqualTo(1));
        Assert.That(paired.Decisions.Select(d => d.Rule), Has.None.EqualTo(DifferentialDecisionRules.NoPrior));

        var ages = Request() with
        {
            Samples = Ids.Select((s, i) => new AnalysisSample(s)
            {
                Individual = i < 4 ? "young" : "old", Covariates = new Dictionary<string, double> { ["age"] = i < 4 ? 20 : 70 },
                Factors = new Dictionary<string, string> { ["tissue"] = i % 2 == 0 ? "t1" : "t2" },
            }).ToList(),
            Spec = new DesignSpec { Factors = new[] { new FactorSpec("tissue", "t1") }, Covariates = new[] { new CovariateSpec("age", "years") } },
            Contrasts = new[] { DifferentialContrastRequest.Between("tissue", "t2", "t1"), DifferentialContrastRequest.Slope("age") },
        };
        var result = DifferentialAnalysis.Run(ages, maxThreads: 1);
        Assert.That(Row(result, "P1", "c1").Status, Is.EqualTo(DifferentialStatus.Fitted), "within individuals");
        Assert.That(Row(result, "P1", "c2").Status, Is.EqualTo(AnalysisDesign.NotEstimableConfounded), "between them");
    }

    /// <summary>
    /// Ruling 14: the fewest samples per side is a setting (default 2), named in the status, written into the metadata and
    /// so into the analysis id. With 4, every comparison of these 3-sample groups is below support. Fewer than 2 is refused.
    /// </summary>
    [Test]
    public void TheMinimumSamplesPerSideIsASetting()
    {
        var request = Request();
        var standard = DifferentialAnalysis.Run(request, maxThreads: 1);
        var four = DifferentialAnalysis.Run(request with { Settings = request.Settings with { MinimumSamplesPerSide = 4 } }, maxThreads: 1);

        Assert.That(Row(standard, "P1", "c1").Status, Is.EqualTo(DifferentialStatus.Fitted));
        Assert.That(Row(four, "P1", "c1").Status, Is.EqualTo(DifferentialStatus.BelowSupport("min_4_per_side")));
        Assert.That(four.Rows.Where(r => r.FeatureId == "P1").Select(r => r.Status), Is.All.EqualTo("below_support:min_4_per_side"));
        Assert.That(four.Decisions.Any(d => d.Rule == DifferentialDecisionRules.MinPerSide && d.FeatureId == "P1"), Is.True);
        Assert.That(four.Metadata.AnalysisId, Is.Not.EqualTo(standard.Metadata.AnalysisId));
        Assert.That(Encoding.UTF8.GetString(DifferentialMetadataWriter.ToBytes(four.Metadata, four.Rows)),
            Does.Contain("\"minimum_samples_per_side\": 4").And.Contain("\"normalization_floor\": 100"));
        Assert.Throws<ArgumentException>(() => DifferentialAnalysis.Run(
            request with { Settings = request.Settings with { MinimumSamplesPerSide = 1 } }, maxThreads: 1));
        Assert.Throws<ArgumentException>(() => DifferentialAnalysis.Run(
            request with { Settings = request.Settings with { NormalizationFloor = 0 } }, maxThreads: 1));
    }

    [Test]
    public void TheRowsPassTheWritersValidationAndOneFamilyCoversBothModels()
    {
        var result = DifferentialAnalysis.Run(Request(), maxThreads: 1);

        Assert.DoesNotThrow(() => DifferentialResultWriter.Write(TextWriter.Null, result.Rows, DifferentialHeaderStyle.Machine));
        var c2 = result.Rows.Where(r => r.ContrastId == "c2" && DifferentialStatus.IsFitted(r.Status)).ToList();
        Assert.That(c2.Select(r => r.ModelUsed).Distinct(), Is.EquivalentTo(new[] { DifferentialConstants.ProteinSummary, DifferentialConstants.ModeratedT }));
        Assert.That(c2.Select(r => r.FamilySize), Is.All.EqualTo(c2.Count));
    }

    [Test]
    public void TheDecisionsRecordNamesEachRuleThatChangedSomething()
    {
        var result = DifferentialAnalysis.Run(Request(), maxThreads: 1);

        Assert.That(result.Decisions.Select(d => d.Rule), Is.All.Matches<string>(DifferentialDecisionRules.IsValid));
        var rowSet = result.Decisions.Single(d => d.Rule == DifferentialDecisionRules.RowSet);
        Assert.That(rowSet.Facts, Does.Contain("decoy 1").And.Contain("above_1pct_q 1"));
        Assert.That(result.Decisions.Any(d => d.Rule == DifferentialDecisionRules.ReducedDesign && d.FeatureId == "P3"), Is.True);
        Assert.That(result.Decisions.Any(d => d.Rule == DifferentialDecisionRules.AbsentSide && d.FeatureId == "P2" && d.ContrastId == "c2"), Is.True);
        Assert.That(result.Decisions.Any(d => d.Rule == DifferentialDecisionRules.SinglePeptide && d.FeatureId == "P4"), Is.True);
        Assert.That(result.Decisions.Any(d => d.Rule == DifferentialDecisionRules.NoUniquePeptides && d.FeatureId == "P5"), Is.True);
    }

    [Test]
    public void TheOutputDoesNotDependOnTheThreadCount()
    {
        string Written(int threads)
        {
            var text = new StringWriter();
            DifferentialResultWriter.Write(text, DifferentialAnalysis.Run(Request(), threads).Rows, DifferentialHeaderStyle.Machine);
            return text.ToString();
        }

        // Compared as written: records hold lists, which compare by reference.
        Assert.That(Written(4), Is.EqualTo(Written(1)));
    }

    /// <summary>
    /// aging REQ-QP-18 (DATA-DEFINITIONS v3.39): a slope row gives its covariate's distinct stored values, the smallest and
    /// the largest, over the samples with a value. P2 has values in s1 to s6 only. s4 and s5 differ in the tenth decimal
    /// place, so exact equality counts them twice. P7's two samples share one age, so its slope is refused, and the columns
    /// still say what it held. P5 has only a shared peptide, so no sample has a value: 0 and two empty cells. A
    /// between-levels row leaves all three empty.
    /// </summary>
    [Test]
    public void ASlopeRowGivesTheDistinctSmallestAndLargestCovariateValuesOfItsSamplesWithAValue()
    {
        var age = new Dictionary<string, double>
        {
            ["s1"] = 30, ["s2"] = 30, ["s3"] = 41, ["s4"] = 50, ["s5"] = 50.0000000001, ["s6"] = 58, ["s7"] = 63, ["s8"] = 70,
            ["s9"] = 77.5,
        };
        var rng = new Random(20261129);
        var notC = Ids.Where(s => GroupOf(s) != "C").ToArray();
        var peptides = new List<PeptideRunValues>();
        for (int k = 0; k < 3; k++) peptides.Add(Peptide(rng, $"P1PEP{k}", "P1", k * 0.5, Ids));
        for (int k = 0; k < 3; k++) peptides.Add(Peptide(rng, $"P2PEP{k}", "P2", k * 0.5, notC));
        for (int k = 0; k < 2; k++) peptides.Add(Peptide(rng, $"P7PEP{k}", "P7", k * 0.5, new[] { "s1", "s2" }));
        peptides.Add(Peptide(rng, "SHAREDPEP", "P5;P1", 0, Ids));
        var groups = new[] { "P1", "P2", "P5", "P7" }.Select(g => new ProteinGroupInfo(g, 0, false, false)).ToArray();
        var runs = Ids.Select(s => new ObservationRun(s, s)).ToList();
        var request = Request() with
        {
            Table = ObservationTable.Build(runs, runs.Select(r => r.FileName), peptides, groups, QuantBasis.MsmsOnly),
            Samples = Ids.Select(s => new AnalysisSample(s) { Covariates = new Dictionary<string, double> { ["age"] = age[s] } }).ToList(),
            Spec = new DesignSpec { Covariates = new[] { new CovariateSpec("age", "years", 10, "decade") } },
            Contrasts = new[] { DifferentialContrastRequest.Slope("age") },
        };
        var rows = DifferentialAnalysis.Run(request, maxThreads: 1).Rows.ToDictionary(r => r.FeatureId);

        (int?, double?, double?) Range(string feature) =>
            (rows[feature].NCovariateValues, rows[feature].CovariateMin, rows[feature].CovariateMax);
        Assert.That(Range("P1"), Is.EqualTo(((int?)8, (double?)30, (double?)77.5)));
        Assert.That(rows["P1"].NSamplesWithValue, Is.EqualTo(9));
        Assert.That(Range("P2"), Is.EqualTo(((int?)5, (double?)30, (double?)58)));
        Assert.That(rows["P2"].NSamplesWithValue, Is.EqualTo(6));
        Assert.That(DifferentialStatus.IsFitted(rows["P7"].Status), Is.False, rows["P7"].Status);
        Assert.That(Range("P7"), Is.EqualTo(((int?)1, (double?)30, (double?)30)));
        Assert.That(Range("P5"), Is.EqualTo(((int?)0, (double?)null, (double?)null)));

        var between = DifferentialAnalysis.Run(Request(), maxThreads: 1).Rows;
        Assert.That(between.Select(r => (r.NCovariateValues, r.CovariateMin, r.CovariateMax)),
            Is.All.EqualTo(((int?)null, (double?)null, (double?)null)));
    }
}
