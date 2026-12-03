using System;
using System.Collections.Generic;
using System.Diagnostics.CodeAnalysis;
using System.Globalization;
using System.IO;
using System.Linq;
using NUnit.Framework;
using StatisticalModels;

namespace Test.StatisticalModels;

/// <summary>
/// QuantProject ROBUSTSTAB: a fit must not depend on the order of its rows. Nine problems of mzLib's differential runner
/// (<c>ReferenceData/robuststab_*.tsv</c>, <c>PROVENANCE_robuststab.txt</c>) on which master's robust fit moved by up to
/// 0.41 in a design coefficient, or fell back in one row order and settled in the other, when the rows were reversed.
/// Three rules make them agree: reweighting settles on the weights, not the penalised residual sum of squares; a single
/// random term with no residual df within its levels is left out (with only estimable terms); and a fit with 4 or fewer
/// such df is not reweighted. A boundary tie of 1e-8 keeps a flat criterion on its boundary when every term is kept. The
/// expected w of each problem is counted by hand from its fixture, and each fit is compared with R's under the same rules
/// (<c>make_robuststab_fixtures.R</c>). And a fit that reaches the round limit at its noise floor has settled
/// (QuantProject ROBUSTSTAB section 7, ruled 2026-12-02): SIM1884, a simulated protein whose settling was decided by its
/// row order before that rule, settles in every order on one answer.
/// </summary>
[TestFixture]
[ExcludeFromCodeCoverage]
public class RobustStabilityTests
{
    /// <summary>Two row orders of one problem agree to this, relative to max(1, |value|), in every design coefficient.</summary>
    private const double Order = 1e-8;

    /// <summary>
    /// SIM1884's row orders: as written, reversed, and the random permutations of seeds 1 and 2, each drawn as REQ-QP-15's
    /// trace harness drew them (<c>Enumerable.Range(0, n).OrderBy(_ =&gt; new Random(seed).Next())</c>).
    /// </summary>
    private static readonly string[] RowOrders = { "written", "reversed", "perm1", "perm2" };

    /// <summary>
    /// SIM1884's slope (c2, its covariate x per SD) once reweighting has settled: R's fit under the same rules gives
    /// -0.088140879792788729 (<c>robuststab_r_results.tsv</c>, settled by the 1e-8 test at round 657), and this fit gave
    /// -0.0881408797863 in the two row orders that happened to settle before the noise floor. The one-round fit gives
    /// -0.0758186, 0.012 away.
    /// </summary>
    private const double Sim1884SettledSlope = -0.08814087979;

    /// <summary>
    /// SIM1884's fits that settle agree to this (QuantProject ROBUSTSTAB section 3a's row-order limit on log2 effects):
    /// near its fixed point the refit's rounding moves the weights by about 1e-7 per round.
    /// </summary>
    private const double Floor = 1e-7;

    private static readonly CultureInfo Inv = CultureInfo.InvariantCulture;

    /// <summary>
    /// Feature; the random structure with only estimable terms; the within-level df of the single term the problem's
    /// labels call for, when it was left out at w &lt;= 0 (else null); the fitted model's within-level df; reweighted; fell
    /// back to one round. The last seven settled on a degenerate point at w 5 to 10 under the weights rule alone (se
    /// 10^2 to 10^5 on PXD014098, PXD048877 and PXD025240), so they fall back (ruled 2026-11-30).
    /// </summary>
    private static readonly object[] Replays =
    {
        new object?[] { "Q9HAD4", RandomStructure.None, 0, 2, false, null },
        new object?[] { "Q9BSJ6", RandomStructure.None, 0, 5, true, false },
        new object?[] { "Q92544", RandomStructure.None, -1, 2, false, null },
        new object?[] { "Q8BPE4", RandomStructure.None, 0, 2, false, null },
        new object?[] { "Q6L8Q7", RandomStructure.None, 0, 2, false, null },
        new object?[] { "Q9H0H0", RandomStructure.None, 0, 2, false, null },
        new object?[] { "Q6P566", RandomStructure.None, 0, 2, false, null },
        new object?[] { "Q15323", RandomStructure.Individual, null, 18, true, false },
        new object?[] { "P50990", RandomStructure.Individual, null, 385, true, false },
        new object?[] { "Q9JJA4", RandomStructure.Sample, null, 5, true, true },
        new object?[] { "O88876", RandomStructure.Sample, null, 5, true, true },
        new object?[] { "Q64735", RandomStructure.Sample, null, 10, true, true },
        new object?[] { "Q3UTJ2-2", RandomStructure.Sample, null, 6, true, true },
        new object?[] { "A7RDN6", RandomStructure.Sample, null, 7, true, true },
        new object?[] { "P84089", RandomStructure.Sample, null, 5, true, true },
        new object?[] { "Q3TVA9", RandomStructure.Sample, null, 5, true, true },
    };

    private static readonly string[] Degenerate = { "Q9JJA4", "O88876", "Q64735", "Q3UTJ2-2", "A7RDN6", "P84089", "Q3TVA9" };

    [TestCaseSource(nameof(Replays))]
    public void TheRunnersFitDoesNotDependOnRowOrder(string feature, RandomStructure structure, int? leftOutAt, int withinDf,
        bool reweighted, bool? fellBack)
    {
        var (forward, common) = Load(feature, reverse: false);
        var (reversed, _) = Load(feature, reverse: true);
        var names = Enumerable.Range(0, common).Select(j => "c" + j).ToList();
        var a = NestedMixedModel.Fit(new[] { forward }, names, maxThreads: 1, robust: true, estimableRandomTermsOnly: true);
        var b = NestedMixedModel.Fit(new[] { reversed }, names, maxThreads: 1, robust: true, estimableRandomTermsOnly: true);
        foreach (var (fit, order) in new[] { (a, "forward"), (b, "reversed") })
        {
            string at = $"{feature} {order}";
            Assert.That(fit.Status[0], Is.EqualTo(FeatureFitStatus.Fitted), at);
            Assert.That(fit.Structure[0], Is.EqualTo(structure), at + " structure");
            Assert.That(fit.TermLeftOutAtWithinLevelDf[0], Is.EqualTo(leftOutAt), at + " term left out at w");
            Assert.That(fit.WithinLevelDf[0], Is.EqualTo(withinDf), at + " within-level df");
            Assert.That(fit.RobustApplied[0], Is.EqualTo(reweighted), at + " reweighted");
            Assert.That(fit.RobustFellBack[0], Is.EqualTo(fellBack), at + " fell back");
            if (!reweighted)
            {
                Assert.That(fit.RobustIterations[0], Is.Zero, at);
                Assert.That(fit.RobustConverged[0], Is.Null, at);
                Assert.That(fit.Weights(0)!.Where(double.IsFinite), Is.All.EqualTo(1.0), at + " weights");
            }
        }
        AssertSameFit(a, b, common, feature);
    }

    [TestCase("Q9HAD4")]
    [TestCase("Q9BSJ6")]
    [TestCase("Q92544")]
    [TestCase("Q8BPE4")]
    public void WithEveryTermKept_ANonIdentifiedVarianceRatioDoesNotDependOnRowOrder(string feature)
    {
        // Fitted with every random term its labels call for (no estimable-terms rule), the sample term stays in although
        // w <= 0: these four REML criteria are exactly flat in the variance ratio, and on master the minimiser stopped
        // at θ = 884 in one row order and 0 in the other (Q92544). The fit is not reweighted (w <= 4), and its fixed part
        // must still not depend on the row order: a flat criterion's ties go to the boundary.
        var (forward, common) = Load(feature, reverse: false);
        var (reversed, _) = Load(feature, reverse: true);
        var names = Enumerable.Range(0, common).Select(j => "c" + j).ToList();
        var a = NestedMixedModel.Fit(new[] { forward }, names, maxThreads: 1, robust: true);
        var b = NestedMixedModel.Fit(new[] { reversed }, names, maxThreads: 1, robust: true);
        foreach (var fit in new[] { a, b })
        {
            Assert.That(fit.Status[0], Is.EqualTo(FeatureFitStatus.Fitted), feature);
            Assert.That(fit.Structure[0], Is.EqualTo(RandomStructure.Sample), feature);
            Assert.That(fit.TermLeftOutAtWithinLevelDf[0], Is.Null, feature);
            Assert.That(fit.WithinLevelDf[0], Is.LessThanOrEqualTo(0), feature);
            Assert.That(fit.RobustApplied[0], Is.False, feature);
        }
        AssertSameFit(a, b, common, feature);
        Assert.That(b.SampleVariance[0], Is.EqualTo(a.SampleVariance[0]).Within(Order * Math.Max(1, a.ResidualVariance[0])),
            feature + " sample variance");
    }

    [TestCase("Q9HAD4")]
    [TestCase("Q9BSJ6")]
    [TestCase("Q92544")]
    [TestCase("Q8BPE4")]
    [TestCase("Q6L8Q7")]
    [TestCase("Q9H0H0")]
    [TestCase("Q6P566")]
    [TestCase("Q15323")]
    [TestCase("P50990")]
    [TestCase("Q9JJA4")]
    [TestCase("O88876")]
    [TestCase("Q64735")]
    [TestCase("Q3UTJ2-2")]
    [TestCase("A7RDN6")]
    [TestCase("P84089")]
    [TestCase("Q3TVA9")]
    [TestCase("SIM1884")]
    public void TheRunnersFitEqualsR(string feature)
    {
        // make_robuststab_fixtures.R fits each problem under the same rules, written from QuantProject's plan: lm when no
        // random term is left (as mzLib's least squares), lme4 otherwise, msqrob2's weights until they settle within 1e-8.
        var expected = LmmData.Rows("robuststab_r_results.tsv").Single(r => r["feature"] == feature);
        var weights = LmmData.Rows("robuststab_r_weights.tsv").Where(r => r["feature"] == feature)
            .ToDictionary(r => int.Parse(r["row"], Inv), r => LmmData.Parse(r["weight"]));
        var (problem, common) = Load(feature, reverse: false);
        var fit = NestedMixedModel.Fit(new[] { problem }, Enumerable.Range(0, common).Select(j => "c" + j).ToList(), maxThreads: 1,
            robust: true, estimableRandomTermsOnly: true);

        Assert.That(fit.Status[0], Is.EqualTo(FeatureFitStatus.Fitted));
        Assert.That(fit.Structure[0].ToString(), Is.EqualTo(expected["structure"]));
        Assert.That(fit.TermLeftOutAtWithinLevelDf[0], Is.EqualTo(Count(expected["term_left_out_at"])), "term left out at w");
        Assert.That(fit.WithinLevelDf[0], Is.EqualTo(Count(expected["within_df"])), "within-level df");
        bool reweighted = bool.Parse(expected["reweighted"]);
        Assert.That(fit.RobustApplied[0], Is.EqualTo(reweighted), "reweighted");
        if (reweighted)
        {
            Assert.That(fit.RobustConverged[0], Is.EqualTo(bool.Parse(expected["converged"])), "settled");
            Assert.That(fit.RobustFellBack[0], Is.EqualTo(bool.Parse(expected["fell_back"])), "fell back");
            // Rounds are not compared one for one: R's and this fit's weights agree to about 1e-7, so each crosses the 1e-8
            // test at its own round (P50990: 34 in R, 36 here), as in ReferenceComparisonRobustLmmTests.
            Assert.That(fit.RobustIterations[0], Is.GreaterThanOrEqualTo(2), "rounds");
        }
        // Least squares: the two agree to rounding. A mixed fit: to the optimisers' precision, as the robust R references.
        double tolerance = fit.Structure[0] == RandomStructure.None ? 1e-9 : 1e-5;
        var w = fit.Weights(0)!;
        for (int i = 0; i < w.Count; i++)
            Assert.That(w[i], Is.EqualTo(weights[i]).Within(tolerance), $"weight {i}");
        for (int j = 0; j < common; j++)
        {
            double r = LmmData.Parse(expected["c" + j]);
            Assert.That(Math.Abs(fit.Coefficient(0, j) - r), Is.LessThanOrEqualTo(tolerance * Math.Max(1, Math.Abs(r))), $"c{j}");
        }
        double s2 = LmmData.Parse(expected["sigma2"]);
        Assert.That(Math.Abs(fit.ResidualVariance[0] - s2), Is.LessThanOrEqualTo(tolerance * Math.Max(1, s2)), "sigma2");
    }

    [TestCaseSource(nameof(Degenerate))]
    public void ReweightingThatSettlesOnADegeneratePoint_FallsBackToOneRound(string feature)
    {
        // Ruled 2026-11-30 and 2026-12-01: a fit that settles with a weight below 1e-6 has not settled. Each of these settled so under the weights rule alone (se 10^2 to 10^5, against master's
        // one-round 0.4 to 1.9); now each is the one-round fit, exactly, and flagged.
        var (problem, common) = Load(feature, reverse: false);
        var names = Enumerable.Range(0, common).Select(j => "c" + j).ToList();
        var fit = NestedMixedModel.Fit(new[] { problem }, names, maxThreads: 1, robust: true, estimableRandomTermsOnly: true);
        var oneRound = NestedMixedModel.Fit(new[] { problem }, names, 1, true, 1, estimableRandomTermsOnly: true);
        Assert.That(fit.Status[0], Is.EqualTo(FeatureFitStatus.Fitted));
        Assert.That(fit.RobustDegenerate[0], Is.True, "settled on a degenerate point");
        Assert.That(fit.RobustConverged[0], Is.False);
        Assert.That(fit.RobustFellBack[0], Is.True);
        Assert.That(fit.RobustIterations[0], Is.GreaterThan(1));
        Assert.That(fit.Weights(0), Is.EqualTo(oneRound.Weights(0)), "the first round's weights");
        for (int j = 0; j < common; j++) Assert.That(fit.Coefficient(0, j), Is.EqualTo(oneRound.Coefficient(0, j)));
        Assert.That(fit.ResidualVariance[0], Is.EqualTo(oneRound.ResidualVariance[0]));
        Assert.That(oneRound.RobustDegenerate[0], Is.False, "one round is not judged: it has nothing to settle");
        Assert.That(fit.Weights(0)!.Min(), Is.GreaterThanOrEqualTo(NestedMixedModel.RobustDegenerateWeight));
    }

    [Test]
    public void AFitThatStallsAtItsNoiseFloor_SettlesInEveryRowOrder_OnOneAnswer()
    {
        // QuantProject ROBUSTSTAB section 7 (ruled 2026-12-02). SIM1884 (REQ-QP-15's simulation, PROVENANCE_robuststab.txt):
        // its largest weight change falls by about 0.991 per round, then from about round 600 sits at a floor of 1e-7 to
        // 7e-7, the refit's own rounding, above the 1e-8 test. Before the rule, one round dipping below 1e-8 by chance
        // decided it: it settled in the reversed and seed-2 orders (slope -0.0881409) and fell back to the first round's
        // -0.0758186 in the written and seed-1 orders. Now a fit that reaches the round limit with no weight changed by more
        // than 1e-5 in its last 100 rounds has settled too, on its last round: one outcome and one answer in every order.
        var fits = RowOrders.Select(order => FitSim1884(order, 1000)).ToList(); // the round limit the runner fits with
        for (int k = 0; k < fits.Count; k++)
        {
            var fit = fits[k];
            string at = "SIM1884 " + RowOrders[k];
            Assert.That(fit.Status[0], Is.EqualTo(FeatureFitStatus.Fitted), at);
            Assert.That(fit.Structure[0], Is.EqualTo(RandomStructure.Individual), at);
            Assert.That(fit.RobustApplied[0], Is.True, at);
            Assert.That(fit.RobustConverged[0], Is.True, at + ": settled");
            Assert.That(fit.RobustFellBack[0], Is.False, at);
            Assert.That(fit.RobustDegenerate[0], Is.False, at);
            Assert.That(fit.Coefficient(0, 2), Is.EqualTo(Sim1884SettledSlope).Within(Floor), at + " slope");
        }
        AssertOneAnswer(fits);
    }

    [Test]
    public void AtTheRoundLimit_AFitQuietForItsLastHundredRounds_SettlesOnItsLastRound()
    {
        // SIM1884 with a limit of 600 rounds. By then its weights have moved by at most 1e-5 per round since about round
        // 400 (the change falls through 1e-5 at rounds 385 to 405 in the four row orders), so it has been quiet for at least
        // 100 rounds; and it has not settled by the 1e-8 test (the change is still about 1.6e-6 at round 600, above 1e-6 in
        // rounds 501 to 600). So it reaches the limit and settles at its noise floor, on its 600th round: its slope is
        // already within 1.1e-8 of the settled one, far from the first round's (the four orders do the same: QuantProject
        // results/robuststab/floor_rule/sim1884_limits.txt).
        const int limit = 600;
        var fit = FitSim1884("written", limit);
        var oneRound = FitSim1884("written", 1);
        Assert.That(fit.RobustIterations[0], Is.EqualTo(limit), "the limit is reached, not the 1e-8 test");
        Assert.That(fit.RobustAtNoiseFloor[0], Is.True, "settled at its noise floor");
        Assert.That(fit.RobustConverged[0], Is.True);
        Assert.That(fit.RobustFellBack[0], Is.False);
        Assert.That(fit.RobustDegenerate[0], Is.False);
        Assert.That(fit.Weights(0), Is.Not.EqualTo(oneRound.Weights(0)), "its last round's weights, not the first's");
        Assert.That(fit.Coefficient(0, 2), Is.EqualTo(Sim1884SettledSlope).Within(Floor), "slope");
    }

    [Test]
    public void AtTheRoundLimit_AFitThatMovedMoreThan1e5WithinItsLastHundredRounds_FallsBack()
    {
        // SIM1884 with a limit of 450 rounds: its weights have moved by at most 1e-5 per round only since about round 400 (385
        // to 405 in the four row orders), some 50 rounds, not 100, although its last round's change is below 1e-5. It has
        // not reached its noise floor, so it falls back to one round as any fit at the limit does: exactly the one-round fit.
        const int limit = 450;
        var fit = FitSim1884("written", limit);
        var oneRound = FitSim1884("written", 1);
        Assert.That(fit.RobustIterations[0], Is.EqualTo(limit));
        Assert.That(fit.RobustAtNoiseFloor[0], Is.False);
        Assert.That(fit.RobustConverged[0], Is.False);
        Assert.That(fit.RobustFellBack[0], Is.True);
        Assert.That(fit.Weights(0), Is.EqualTo(oneRound.Weights(0)), "the first round's weights");
        for (int j = 0; j < 3; j++) Assert.That(fit.Coefficient(0, j), Is.EqualTo(oneRound.Coefficient(0, j)), "c" + j);
        Assert.That(fit.ResidualVariance[0], Is.EqualTo(oneRound.ResidualVariance[0]));
    }

    [Test]
    public void AtTheRoundLimit_AFitAtItsNoiseFloorOnADegeneratePoint_FallsBack()
    {
        // P84089 settles on a degenerate point by the 1e-8 test at round 773 (ReweightingThatSettlesOnADegeneratePoint...).
        // Stopped at a limit of 700 it is already at its noise floor, its weights moving by at most 1e-5 per round, with a
        // weight below 1e-6: the degenerate-point test applies to a fit settled at its noise floor as to any settled fit,
        // so it falls back to the one-round fit, exactly.
        var (problem, common) = Load("P84089", reverse: false);
        var names = Enumerable.Range(0, common).Select(j => "c" + j).ToList();
        var fit = NestedMixedModel.Fit(new[] { problem }, names, 1, true, 700, estimableRandomTermsOnly: true);
        var oneRound = NestedMixedModel.Fit(new[] { problem }, names, 1, true, 1, estimableRandomTermsOnly: true);
        Assert.That(fit.Status[0], Is.EqualTo(FeatureFitStatus.Fitted));
        Assert.That(fit.RobustIterations[0], Is.EqualTo(700));
        Assert.That(fit.RobustAtNoiseFloor[0], Is.True, "at its noise floor");
        Assert.That(fit.RobustDegenerate[0], Is.True, "on a degenerate point");
        Assert.That(fit.RobustConverged[0], Is.False);
        Assert.That(fit.RobustFellBack[0], Is.True);
        Assert.That(fit.Weights(0), Is.EqualTo(oneRound.Weights(0)), "the first round's weights");
        for (int j = 0; j < common; j++) Assert.That(fit.Coefficient(0, j), Is.EqualTo(oneRound.Coefficient(0, j)));
        Assert.That(fit.ResidualVariance[0], Is.EqualTo(oneRound.ResidualVariance[0]));
    }

    /// <summary>SIM1884 in one of <see cref="RowOrders"/>, fitted robust as the runner fits it, with a round limit.</summary>
    private static NestedMixedModelFit FitSim1884(string order, int limit)
    {
        var (problem, common) = Load("SIM1884", order);
        return NestedMixedModel.Fit(new[] { problem }, Enumerable.Range(0, common).Select(j => "c" + j).ToList(), 1, true, limit,
            estimableRandomTermsOnly: true);
    }

    /// <summary>
    /// One answer: every design coefficient within <see cref="Floor"/>, and σ² within 1e-6 relatively (at its noise floor
    /// SIM1884's σ² moves by about ±5e-9 per round around 0.0336, 1.5e-7 relatively).
    /// </summary>
    private static void AssertOneAnswer(IReadOnlyList<NestedMixedModelFit> fits)
    {
        for (int j = 0; j < 3; j++)
        {
            var c = fits.Select(f => f.Coefficient(0, j)).ToList();
            Assert.That(c.Max() - c.Min(), Is.LessThanOrEqualTo(Floor * Math.Max(1, Math.Abs(c[0]))), $"c{j} across row orders: {string.Join(", ", c)}");
        }
        var s = fits.Select(f => f.ResidualVariance[0]).ToList();
        Assert.That(s.Max() - s.Min(), Is.LessThanOrEqualTo(1e-6 * s[0]), $"sigma2 across row orders: {string.Join(", ", s)}");
    }

    private static int? Count(string text) => text == "NA" ? null : int.Parse(text, Inv);

    private static void AssertSameFit(NestedMixedModelFit a, NestedMixedModelFit b, int common, string feature)
    {
        for (int j = 0; j < common; j++)
        {
            double x = a.Coefficient(0, j), y = b.Coefficient(0, j);
            Assert.That(Math.Abs(x - y), Is.LessThanOrEqualTo(Order * Math.Max(1, Math.Abs(x))), $"{feature} c{j}: {x} vs {y}");
        }
        double s = a.ResidualVariance[0];
        Assert.That(Math.Abs(s - b.ResidualVariance[0]), Is.LessThanOrEqualTo(Order * Math.Max(1, s)), $"{feature} sigma2");
    }

    /// <summary>A dumped problem, in its own row order or reversed, and its number of common columns.</summary>
    private static (NestedMixedModelProblem Problem, int Common) Load(string feature, bool reverse) =>
        Load(feature, reverse ? "reversed" : "written");

    /// <summary>A dumped problem in one of <see cref="RowOrders"/>, and its number of common columns.</summary>
    private static (NestedMixedModelProblem Problem, int Common) Load(string feature, string order)
    {
        var written = File.ReadAllLines(Path.Combine(TestContext.CurrentContext.TestDirectory, "StatisticalModels", "ReferenceData",
                $"robuststab_{feature}.tsv"))
            .Skip(1).Where(l => l.Length > 0).Select(l => l.Split('\t')).ToList();
        int n = written.Count;
        int[] perm = order switch
        {
            "written" => Enumerable.Range(0, n).ToArray(),
            "reversed" => Enumerable.Range(0, n).Reverse().ToArray(),
            "perm1" => Shuffled(n, 1),
            "perm2" => Shuffled(n, 2),
            _ => throw new ArgumentException(order, nameof(order)),
        };
        var lines = perm.Select(i => written[i]).ToList();
        int c = lines[0].Length - 4;
        int levels = lines.Max(l => int.Parse(l[c + 1], Inv)) + 1;
        var common = new double[lines.Count, c];
        var nuisance = levels > 0 ? new double[lines.Count, levels] : null;
        for (int i = 0; i < lines.Count; i++)
        {
            for (int k = 0; k < c; k++) common[i, k] = double.Parse(lines[i][1 + k], Inv);
            int level = int.Parse(lines[i][c + 1], Inv);
            if (level >= 0) nuisance![i, level] = 1;
        }
        bool individual = lines.Any(l => l[c + 3].Length > 0);
        return (new NestedMixedModelProblem(lines.Select(l => double.Parse(l[0], Inv)).ToArray(), common, nuisance,
            lines.Select(l => l[c + 2]).ToArray(), individual ? lines.Select(l => (string?)l[c + 3]).ToArray() : null), c);
    }

    /// <summary>A random order of n rows, drawn as REQ-QP-15's trace harness drew it.</summary>
    private static int[] Shuffled(int n, int seed)
    {
        var rng = new Random(seed);
        return Enumerable.Range(0, n).OrderBy(_ => rng.Next()).ToArray();
    }
}
