using System;
using System.Collections.Generic;
using System.Diagnostics.CodeAnalysis;
using System.Linq;
using Chromatography.RetentionTimeCalibration;
using Chromatography.RetentionTimePrediction;
using MathNet.Numerics.Statistics;
using MzLibUtil;
using NUnit.Framework;

namespace Test.RetentionTimePrediction;

/// <summary>
/// The parity test: is a modification class predicted as accurately (bias) and precisely (spread, P90) as unmodified
/// peptidoforms in the same runs? Residuals are synthetic with known distributions, so every expected value is known.
/// </summary>
[TestFixture]
[ExcludeFromCodeCoverage]
public class TestRetentionTimeParity
{
    private const string Label = "unlabelled";
    private const string Phospho = "phosphorylation";

    private static double Gaussian(Random random) =>
        Math.Sqrt(-2 * Math.Log(1 - random.NextDouble())) * Math.Cos(2 * Math.PI * random.NextDouble());

    private static double Laplace(Random random)
    {
        double u = random.NextDouble() - 0.5;
        return -Math.Sign(u) * Math.Log(1 - 2 * Math.Abs(u));
    }

    private static RetentionTimeResidual Row(string modification, int deposit, int run, string peptidoform, double? residual) =>
        new(peptidoform, $"run{deposit}.{run}", $"PXD{deposit:000000}", Label, modification, residual);

    /// <summary>
    /// A class and a reference spread over deposits (one run each), every row its own peptidoform, residuals drawn by
    /// <paramref name="draw"/> and scaled by <paramref name="classScale"/> for the class.
    /// </summary>
    private static List<RetentionTimeResidual> Study(Random random, Func<Random, double> draw, int deposits,
        int classPerDeposit, int referencePerDeposit, double classScale = 1, double classShift = 0)
    {
        var rows = new List<RetentionTimeResidual>();
        for (int d = 0; d < deposits; d++)
        {
            for (int i = 0; i < referencePerDeposit; i++)
                rows.Add(Row(RetentionTimeParity.Unmodified, d, 0, $"REF{d}_{i}", draw(random)));
            for (int i = 0; i < classPerDeposit; i++)
                rows.Add(Row(Phospho, d, 0, $"MOD{d}_{i}", classShift + classScale * draw(random)));
        }
        return rows;
    }

    private static RetentionTimeParityRow PhosphoRow(RetentionTimeParityReport report) =>
        report.Rows.Single(r => r.LabelClass == Label && r.ModificationClass == Phospho);

    private static double RobustSpread(IEnumerable<double> values)
    {
        var v = values.ToArray();
        double median = v.Median();
        return 1.4826 * v.Select(x => Math.Abs(x - median)).Median();
    }

    // ---- 1. statistics against analytic values ----

    [TestCase("normal", 1.0, 1.6448536)]                 // spread = sigma; P90 of |N(0,1)| = z(0.95)
    [TestCase("laplace", 1.0276573, 2.3025851)]          // spread = 1.4826 ln 2; P90 of |Laplace(1)| = ln 10
    public void BiasSpreadAndP90MatchTheirDistributions(string distribution, double spread, double p90)
    {
        Func<Random, double> draw = distribution == "normal" ? Gaussian : Laplace;
        var rows = Study(new Random(11), draw, deposits: 4, classPerDeposit: 25_000, referencePerDeposit: 2_500);

        var row = PhosphoRow(RetentionTimeParity.Judge(rows, new RetentionTimeParityOptions(BootstrapResamples: 10)));

        Assert.That(row.Bias, Is.EqualTo(0).Within(0.02));
        Assert.That(row.Spread, Is.EqualTo(spread).Within(0.01 * spread));
        Assert.That(row.P90, Is.EqualTo(p90).Within(0.01 * p90));
    }

    // ---- 2. ratios ----

    [TestCase(1.0)]
    [TestCase(1.1)]
    [TestCase(2.0)]
    public void AClassScaledByKHasSpreadAndP90RatiosOfK(double k)
    {
        var random = new Random(5);
        var rows = new List<RetentionTimeResidual>();
        for (int d = 0; d < 3; d++)
            for (int i = 0; i < 300; i++)
            {
                double e = 0.3 + Gaussian(random);
                rows.Add(Row(RetentionTimeParity.Unmodified, d, 0, $"REF{d}_{i}", e));
                rows.Add(Row(Phospho, d, 0, $"MOD{d}_{i}", k * e));
            }

        var row = PhosphoRow(RetentionTimeParity.Judge(rows, new RetentionTimeParityOptions(BootstrapResamples: 50)));

        Assert.That(row.SpreadRatio.Estimate, Is.EqualTo(k).Within(1e-9));
        Assert.That(row.P90Ratio.Estimate, Is.EqualTo(k).Within(1e-9));
    }

    /// <summary>A class shifted earlier fails exactly as one shifted later does: the bias bound is on |difference|.</summary>
    [TestCase(0.5)]
    [TestCase(-0.5)]
    public void ABiasInEitherDirectionFails(double shift)
    {
        var random = new Random(31);
        var rows = new List<RetentionTimeResidual>();
        for (int d = 0; d < 4; d++)
            for (int i = 0; i < 300; i++)
            {
                double e = Gaussian(random);
                rows.Add(Row(RetentionTimeParity.Unmodified, d, 0, $"REF{d}_{i}", e));
                rows.Add(Row(Phospho, d, 0, $"MOD{d}_{i}", e + shift));
            }

        var row = PhosphoRow(RetentionTimeParity.Judge(rows, new RetentionTimeParityOptions(BootstrapResamples: 200)));

        Assert.That(row.SpreadRatio.Estimate, Is.EqualTo(1).Within(1e-9), "a pure shift leaves the spread alone");
        Assert.That(row.Verdict, Is.EqualTo(ParityVerdict.Fail));
    }

    /// <summary>
    /// A point estimate inside the margin is not parity: the verdict needs the interval's upper end inside it. The class
    /// widens only the residuals near zero, so its spread ratio is about 1.07 while its P90 and bias match the reference.
    /// </summary>
    [Test]
    public void APointEstimateInsideTheMarginIsNotEnough()
    {
        var random = new Random(41);
        var rows = new List<RetentionTimeResidual>();
        for (int d = 0; d < 4; d++)
            for (int i = 0; i < 250; i++)
            {
                rows.Add(Row(RetentionTimeParity.Unmodified, d, 0, $"REF{d}_{i}", Gaussian(random)));
                double e = Gaussian(random);
                rows.Add(Row(Phospho, d, 0, $"MOD{d}_{i}", Math.Abs(e) <= 1 ? 1.07 * e : e));
            }

        var row = PhosphoRow(RetentionTimeParity.Judge(rows, new RetentionTimeParityOptions(BootstrapResamples: 400)));

        Assert.That(row.SpreadRatio.Estimate, Is.LessThanOrEqualTo(1.10), "premise: the estimate alone would pass");
        Assert.That(row.SpreadRatio.Upper, Is.GreaterThan(1.10), "premise: the bound does not");
        Assert.That(row.P90Ratio.Upper, Is.LessThanOrEqualTo(1.10), "premise: only the spread fails");
        Assert.That(row.BiasDifference.Upper, Is.LessThanOrEqualTo(0.2 * row.ReferenceSpread), "premise: only the spread fails");
        Assert.That(row.Verdict, Is.EqualTo(ParityVerdict.Fail));
    }

    /// <summary>
    /// The same for the bias: the class is the reference shifted by 0.15 SD, so its bias difference is inside the margin of
    /// 0.20 while the interval's upper end is not.
    /// </summary>
    [Test]
    public void ABiasEstimateInsideTheMarginIsNotEnough()
    {
        var random = new Random(43);
        var rows = new List<RetentionTimeResidual>();
        for (int d = 0; d < 4; d++)
            for (int i = 0; i < 500; i++)
            {
                double e = Gaussian(random);
                rows.Add(Row(RetentionTimeParity.Unmodified, d, 0, $"REF{d}_{i}", e));
                rows.Add(Row(Phospho, d, 0, $"MOD{d}_{i}", e + 0.15));
            }

        var row = PhosphoRow(RetentionTimeParity.Judge(rows, new RetentionTimeParityOptions(BootstrapResamples: 400)));

        Assert.That(row.BiasDifference.Estimate, Is.LessThanOrEqualTo(0.2 * row.ReferenceSpread), "premise: the estimate alone would pass");
        Assert.That(row.BiasDifference.Upper, Is.GreaterThan(0.2 * row.ReferenceSpread), "premise: the bound does not");
        Assert.That(row.SpreadRatio.Upper, Is.LessThanOrEqualTo(1.10), "premise: only the bias fails");
        Assert.That(row.P90Ratio.Upper, Is.LessThanOrEqualTo(1.10), "premise: only the bias fails");
        Assert.That(row.Verdict, Is.EqualTo(ParityVerdict.Fail));
    }

    // ---- 3. the reference is weighted run by run as the class is ----

    [TestCase(2, 0)]  // run B is in another deposit
    [TestCase(1, 1)]  // run B is in run A's deposit: matching by deposit would not tell them apart
    public void TheReferenceIsWeightedRunByRunAsTheClassIs(int depositB, int runB)
    {
        // The class has 3 rows in run A and 1 in run B, so run A's reference carries 3/4 of the weight.
        var rows = new List<RetentionTimeResidual>
        {
            Row(Phospho, 1, 0, "M1", 0), Row(Phospho, 1, 0, "M2", 0), Row(Phospho, 1, 0, "M3", 0), Row(Phospho, depositB, runB, "M4", 0),
            Row(RetentionTimeParity.Unmodified, 1, 0, "R1", 1), Row(RetentionTimeParity.Unmodified, 1, 0, "R2", 2),
            Row(RetentionTimeParity.Unmodified, depositB, runB, "R3", 10), Row(RetentionTimeParity.Unmodified, depositB, runB, "R4", 20),
            Row(RetentionTimeParity.Unmodified, depositB, runB, "R5", 30), Row(RetentionTimeParity.Unmodified, depositB, runB, "R6", 40),
        };

        var row = PhosphoRow(RetentionTimeParity.Judge(rows));

        // Weighted: 1 and 2 carry 0.375 each, so the lower weighted median is 2. Unweighted it would be 10.
        Assert.That(row.ReferenceBias, Is.EqualTo(2));
        // Deviations from 2: 0 and 1 carry 0.375 each, so their weighted median is 1.
        Assert.That(row.ReferenceSpread, Is.EqualTo(1.4826).Within(1e-12));
        Assert.That(row.Verdict, Is.EqualTo(ParityVerdict.Insufficient));
    }

    /// <summary>
    /// The folds of one run have calibrations of their own, so the reference is matched to the class by fold too: a class row
    /// is compared with reference rows the same calibration scored.
    /// </summary>
    [Test]
    public void TheReferenceIsAlsoWeightedByCalibrationFoldAsTheClassIs()
    {
        // As above, with two folds of one run for the two runs: fold 0 scored 3 class rows and fold 1 scored 1.
        RetentionTimeResidual Scored(string modification, int fold, string peptidoform, double residual) =>
            Row(modification, 1, 0, peptidoform, residual) with { CalibrationFold = fold };
        var rows = new List<RetentionTimeResidual>
        {
            Scored(Phospho, 0, "M1", 0), Scored(Phospho, 0, "M2", 0), Scored(Phospho, 0, "M3", 0), Scored(Phospho, 1, "M4", 0),
            Scored(RetentionTimeParity.Unmodified, 0, "R1", 1), Scored(RetentionTimeParity.Unmodified, 0, "R2", 2),
            Scored(RetentionTimeParity.Unmodified, 1, "R3", 10), Scored(RetentionTimeParity.Unmodified, 1, "R4", 20),
            Scored(RetentionTimeParity.Unmodified, 1, "R5", 30), Scored(RetentionTimeParity.Unmodified, 1, "R6", 40),
        };

        var row = PhosphoRow(RetentionTimeParity.Judge(rows));

        Assert.That(row.ReferenceBias, Is.EqualTo(2), "unmatched by fold it would be 10");
        Assert.That(row.ReferenceSpread, Is.EqualTo(1.4826).Within(1e-12));
        Assert.That(row.Runs, Is.EqualTo(1), "a fold is not a run");
    }

    /// <summary>
    /// Contract v1.4 (iRT D19): prediction error grows along the gradient, so the reference is matched to the class by
    /// decile of predicted retention as well as by run. A class that elutes late, with the late reference's own error, is
    /// at parity matched that way; matched by run alone it looks worse than it is.
    /// </summary>
    [Test]
    public void TheReferenceIsAlsoWeightedByElutionDecileAsTheClassIs()
    {
        var random = new Random(11);
        var rows = new List<RetentionTimeResidual>();
        for (int d = 0; d < 3; d++)
        {
            for (int i = 0; i < 4000; i++)
            {
                double predicted = 100.0 * i / 4000;
                rows.Add(Row(RetentionTimeParity.Unmodified, d, 0, $"REF{d}_{i}", (0.2 + 0.8 * predicted / 100) * Gaussian(random))
                    with { PredictedIrt = predicted });
            }
            for (int i = 0; i < 1000; i++)
            {
                double predicted = 80 + 20.0 * i / 1000; // the class elutes in the last fifth
                rows.Add(Row(Phospho, d, 0, $"MOD{d}_{i}", (0.2 + 0.8 * predicted / 100) * Gaussian(random)) with { PredictedIrt = predicted });
            }
        }
        var options = new RetentionTimeParityOptions(MinimumPeptidoforms: 1, BootstrapResamples: 200);

        var matched = PhosphoRow(RetentionTimeParity.Judge(rows, options));
        var runOnly = PhosphoRow(RetentionTimeParity.Judge(rows, options with { ElutionStrata = 1 }));

        Assert.That(matched.SpreadRatio.Estimate, Is.EqualTo(1).Within(0.08), "matched by decile, the late class is at parity");
        Assert.That(runOnly.SpreadRatio.Estimate, Is.GreaterThan(1.3), "matched by run alone it is not (contract v1.3)");
        // Every resample is matched as the estimate is, or the interval would describe another reference
        Assert.That(matched.SpreadRatio.Estimate, Is.InRange(matched.SpreadRatio.Lower, matched.SpreadRatio.Upper));
        Assert.That(matched.Verdict, Is.EqualTo(ParityVerdict.Pass));
    }

    /// <summary>
    /// A class row with no reference row of its run, calibration and band has nothing to be compared with, so it is left out
    /// of the class's statistics and counts. The report says what share was compared. Coverage, the model's share, is not touched.
    /// </summary>
    [Test]
    public void AClassRowWithNoReferenceRowToMatchIsNotCompared()
    {
        RetentionTimeResidual Scored(string modification, int deposit, int fold, string peptidoform, double residual) =>
            Row(modification, deposit, 0, peptidoform, residual) with { CalibrationFold = fold };
        var rows = new List<RetentionTimeResidual>
        {
            Scored(Phospho, 1, 0, "M1", 1), Scored(Phospho, 1, 0, "M2", 2), Scored(Phospho, 1, 0, "M3", 3),
            Scored(RetentionTimeParity.Unmodified, 1, 0, "R1", 1), Scored(RetentionTimeParity.Unmodified, 1, 0, "R2", 2),
            Scored(RetentionTimeParity.Unmodified, 1, 0, "R3", 3),
            // No reference row in fold 1 of that run, nor anywhere in deposit 2
            Scored(Phospho, 1, 1, "M4", 100), Scored(Phospho, 1, 1, "M5", 200), Scored(Phospho, 2, 0, "M6", 300),
            Scored(Phospho, 2, 0, "M7", 400), Scored(Phospho, 2, 0, "M8", 500),
        };

        var row = PhosphoRow(RetentionTimeParity.Judge(rows));

        Assert.That(row.Bias, Is.EqualTo(2), "of all eight rows it would be 3");
        Assert.That(row.SpreadRatio.Estimate, Is.EqualTo(1));
        Assert.That(row.P90Ratio.Estimate, Is.EqualTo(1));
        Assert.That(row.Matched, Is.EqualTo(3 / 8.0));
        Assert.That(row.Peptidoforms, Is.EqualTo(3), "the peptidoforms compared");
        Assert.That(row.Deposits, Is.EqualTo(1));
        Assert.That(row.Runs, Is.EqualTo(1));
        Assert.That(row.Coverage, Is.EqualTo(1), "the model predicted them all");
    }

    /// <summary>The minimums are on what is compared: 1,200 scored peptidoforms of which 900 have a reference are too few.</summary>
    [TestCase(900, ParityVerdict.Insufficient)]
    [TestCase(1200, ParityVerdict.Pass)]
    public void TooFewMatchedPeptidoformsAreInsufficient(int matched, ParityVerdict expected)
    {
        var rows = new List<RetentionTimeResidual>();
        var random = new Random(23);
        for (int i = 0; i < 1200; i++)
        {
            double e = Gaussian(random);
            rows.Add(Row(Phospho, i % 3, i < matched ? 0 : 1, $"MOD{i}", e));
            for (int k = 0; k < 4; k++)
                rows.Add(Row(RetentionTimeParity.Unmodified, i % 3, 0, $"REF{i}_{k}", e));
        }

        var row = PhosphoRow(RetentionTimeParity.Judge(rows, new RetentionTimeParityOptions(ParityMargin: 1.2, BootstrapResamples: 100)));

        Assert.That(row.Matched, Is.EqualTo(matched / 1200.0));
        Assert.That(row.Peptidoforms, Is.EqualTo(matched));
        Assert.That(row.Verdict, Is.EqualTo(expected));
    }

    /// <summary>
    /// A resample leaves out the class rows whose cell drew no reference row, as the estimate leaves out those whose cell has
    /// none. Here the widest errors sit in runs with one reference row each, which a resample misses a third of the time.
    /// Their class rows kept, every interval would sit above the estimate it is drawn around.
    /// </summary>
    [Test]
    public void AResampleLeavesOutClassRowsWhoseReferenceWasNotDrawn()
    {
        var random = new Random(29);
        var rows = new List<RetentionTimeResidual>();
        for (int d = 0; d < 4; d++)
        {
            for (int i = 0; i < 500; i++)
            {
                double e = Gaussian(random);
                rows.Add(Row(RetentionTimeParity.Unmodified, d, 0, $"REF{d}_{i}", e));
                rows.Add(Row(Phospho, d, 0, $"MOD{d}_{i}", e));
            }
            for (int run = 1; run <= 500; run++)
            {
                double e = 4 * Gaussian(random);
                rows.Add(Row(RetentionTimeParity.Unmodified, d, run, $"REF{d}_run{run}", e));
                rows.Add(Row(Phospho, d, run, $"MOD{d}_run{run}", e));
            }
        }

        var row = PhosphoRow(RetentionTimeParity.Judge(rows, new RetentionTimeParityOptions(BootstrapResamples: 200)));

        Assert.That(row.Matched, Is.EqualTo(1), "premise: every class row has a reference row");
        Assert.That(row.SpreadRatio.Estimate, Is.EqualTo(1).Within(1e-9), "premise: the class is the reference");
        Assert.That(row.SpreadRatio.Estimate, Is.InRange(row.SpreadRatio.Lower, row.SpreadRatio.Upper));
        Assert.That(row.P90Ratio.Estimate, Is.InRange(row.P90Ratio.Lower, row.P90Ratio.Upper));
    }

    // ---- 4. determinism ----

    [Test]
    public void TheSameSeedGivesTheSameIntervalsAndAnotherSeedDoesNot()
    {
        var rows = Study(new Random(3), Gaussian, deposits: 3, classPerDeposit: 80, referencePerDeposit: 200);
        var options = new RetentionTimeParityOptions(MinimumPeptidoforms: 1, BootstrapResamples: 200);

        var first = PhosphoRow(RetentionTimeParity.Judge(rows, options));
        var again = PhosphoRow(RetentionTimeParity.Judge(rows, options));
        var other = PhosphoRow(RetentionTimeParity.Judge(rows, options with { Seed = options.Seed + 1 }));

        Assert.That(again, Is.EqualTo(first));
        Assert.That(other.SpreadRatio.Upper, Is.Not.EqualTo(first.SpreadRatio.Upper));
        Assert.That(other.SpreadRatio.Estimate, Is.EqualTo(first.SpreadRatio.Estimate), "the point estimate is not resampled");
    }

    /// <summary>
    /// A resample draws a peptidoform with all its rows. Seen in 20 runs with the same error in each, the peptidoforms hold
    /// no more than they do seen once, so every interval is the same. Drawn row by row, the intervals would narrow to about a
    /// fifth, and the class, whose spread ratio of 1.04 is too uncertain to pass, would pass.
    /// </summary>
    [Test]
    public void PeptidoformsSeenInManyRunsAreDrawnWhole()
    {
        var random = new Random(61);
        var once = new List<RetentionTimeResidual>();
        for (int d = 0; d < 3; d++)
            for (int i = 0; i < 400; i++)
            {
                double e = Gaussian(random);
                once.Add(Row(RetentionTimeParity.Unmodified, d, 0, $"REF{d}_{i}", e));
                once.Add(Row(Phospho, d, 0, $"MOD{d}_{i}", 1.04 * e));
            }
        var repeated = once.SelectMany(r => Enumerable.Range(0, 20).Select(run => r with { Run = $"{r.Run}.{run}" })).ToList();
        var options = new RetentionTimeParityOptions(BootstrapResamples: 200);

        var row = PhosphoRow(RetentionTimeParity.Judge(repeated, options));
        var single = PhosphoRow(RetentionTimeParity.Judge(once, options));

        Assert.That(row, Is.EqualTo(single with { Runs = 60 }));
        Assert.That(row.SpreadRatio.Estimate, Is.EqualTo(1.04).Within(1e-9), "premise: the estimate alone would pass");
        Assert.That(row.Verdict, Is.EqualTo(ParityVerdict.Fail));
    }

    // ---- 5. interval coverage ----

    /// <summary>
    /// With a true ratio of 1, a verdict's upper bound (one-sided 95% by default) must fall below 1 in at most about 5% of
    /// studies, or parity would be granted too easily; and the interval must not be anti-conservative overall. Each study is 200 class peptidoforms
    /// over 4 deposits. About 15 s, so explicit, as the repository's benchmark checks are.
    /// </summary>
    [Test, Explicit("statistical calibration of the bootstrap, ~15 s; run before changing the resampling")]
    public void NinetyFivePercentIntervalsCoverATrueRatioOfOne()
    {
        const int studies = 400;
        var random = new Random(2026);
        var options = new RetentionTimeParityOptions(MinimumPeptidoforms: 1, BootstrapResamples: 400);
        int covered = 0, upperBelowTruth = 0;
        for (int s = 0; s < studies; s++)
        {
            var rows = Study(random, Gaussian, deposits: 4, classPerDeposit: 50, referencePerDeposit: 100);
            var ratio = PhosphoRow(RetentionTimeParity.Judge(rows, options with { Seed = s })).SpreadRatio;
            if (ratio.Lower <= 1 && 1 <= ratio.Upper)
                covered++;
            if (ratio.Upper < 1)
                upperBelowTruth++;
        }

        TestContext.Out.WriteLine($"coverage {covered / (double)studies:P1}; upper bound below the truth {upperBelowTruth / (double)studies:P1}");
        Assert.That(upperBelowTruth / (double)studies, Is.LessThanOrEqualTo(0.065), "the bound a verdict uses");
        Assert.That(covered / (double)studies, Is.GreaterThanOrEqualTo(0.88));
    }

    /// <summary>
    /// Power: how often a class at true parity (same distribution as the reference) passes each bound under three margin
    /// conventions, by class size. Prints a table; asserts nothing. The reference is three times the class.
    /// </summary>
    [Explicit("power table for the contract's margins, ~1 min per case")]
    [TestCase(0.95, 0.10)]   // the contract as first written (iRT D5)
    [TestCase(0.90, 0.10)]   // one-sided 95% bounds, the usual equivalence-test convention
    [TestCase(0.90, 0.20)]   // the defaults (iRT D12)
    public void PowerOfTheDefaultMarginsAtTrueParity(double intervalLevel, double biasMargin)
    {
        const int studies = 50;
        // The bounds' power alone: the sufficiency minimum is set aside so small classes are judged at all
        var options = new RetentionTimeParityOptions(BiasMargin: biasMargin, IntervalLevel: intervalLevel,
            MinimumPeptidoforms: 1, BootstrapResamples: 200);
        TestContext.Out.WriteLine($"interval {intervalLevel:P0}, bias margin {biasMargin} x spread");
        TestContext.Out.WriteLine("class n | pass all | spread <= 1.10 | P90 <= 1.10 | bias bound");
        foreach (int n in new[] { 200, 500, 1000, 2000, 4000 })
        {
            var random = new Random(n);
            int all = 0, spread = 0, p90 = 0, bias = 0;
            for (int s = 0; s < studies; s++)
            {
                var row = PhosphoRow(RetentionTimeParity.Judge(Study(random, Gaussian, 4, n / 4, 3 * n / 4), options with { Seed = s }));
                all += row.Verdict == ParityVerdict.Pass ? 1 : 0;
                spread += row.SpreadRatio.Upper <= options.ParityMargin ? 1 : 0;
                p90 += row.P90Ratio.Upper <= options.ParityMargin ? 1 : 0;
                bias += row.BiasDifference.Upper <= options.BiasMargin * row.ReferenceSpread ? 1 : 0;
            }
            TestContext.Out.WriteLine($"{n,7} | {all / (double)studies,8:P0} | {spread / (double)studies,14:P0} | {p90 / (double)studies,11:P0} | {bias / (double)studies,18:P0}");
        }
    }

    // ---- 6. sufficiency ----

    [TestCase(999, 3, true)]
    [TestCase(1000, 2, true)]
    [TestCase(1000, 3, false)]
    public void TooFewPeptidoformsOrDepositsAreInsufficient(int peptidoforms, int deposits, bool insufficient)
    {
        var random = new Random(9);
        var rows = new List<RetentionTimeResidual>();
        for (int i = 0; i < peptidoforms; i++)
            rows.Add(Row(Phospho, i % deposits, 0, $"MOD{i}", Gaussian(random)));
        for (int d = 0; d < deposits; d++)
            for (int i = 0; i < 100; i++)
                rows.Add(Row(RetentionTimeParity.Unmodified, d, 0, $"REF{d}_{i}", Gaussian(random)));

        var row = PhosphoRow(RetentionTimeParity.Judge(rows, new RetentionTimeParityOptions(BootstrapResamples: 20)));

        Assert.That(row.Verdict == ParityVerdict.Insufficient, Is.EqualTo(insufficient));
        Assert.That(row.Peptidoforms, Is.EqualTo(peptidoforms));
        Assert.That(row.Deposits, Is.EqualTo(deposits));
    }

    // ---- 7. calibration ----

    private static double TrueIrt(double minutes) => -20 + 3.5 * minutes + 0.05 * minutes * minutes;

    private static List<RetentionTimeObservation> Run(Random random, string run, string deposit, int unmodified, int modified,
        double noiseSd, double modifiedShift = 0, string modification = Phospho, Func<double, double>? truth = null)
    {
        truth ??= TrueIrt;
        var rows = new List<RetentionTimeObservation>();
        for (int i = 0; i < unmodified + modified; i++)
        {
            bool isModified = i >= unmodified;
            double rt = 1 + 39 * random.NextDouble();
            double predicted = truth(rt) + noiseSd * Gaussian(random) - (isModified ? modifiedShift : 0);
            string sequence = $"{run}PEPTIDE{i}";
            rows.Add(new RetentionTimeObservation(sequence, sequence, run, deposit, Label,
                isModified ? modification : RetentionTimeParity.Unmodified, new RtMinutes(rt), new Irt(predicted)));
        }
        return rows;
    }

    /// <summary>
    /// On a straight gradient a perfect model leaves nothing to explain. (On a curved one the calibrator's own smoothing
    /// bias remains, up to 0.6 iRT at its default bandwidth per TestIrtCalibration, the same for every class in the run.)
    /// </summary>
    [Test]
    public void APerfectModelOnAStraightGradientLeavesResidualsNearZero()
    {
        var observations = Run(new Random(21), "r1", "PXD000001", unmodified: 400, modified: 50, noiseSd: 0,
            truth: rt => 6.25 * rt - 107);

        var residuals = RetentionTimeParity.Residuals(observations);

        Assert.That(residuals, Has.Count.EqualTo(450));
        Assert.That(residuals.Select(r => Math.Abs(r.ResidualIrt!.Value)).Median(), Is.LessThan(0.05));
        Assert.That(residuals.Where(r => r.ModificationClass == Phospho).Select(r => Math.Abs(r.ResidualIrt!.Value)).Median(),
            Is.LessThan(0.05));
    }

    // ---- 8. cross-fitting ----

    /// <summary>
    /// An over-flexible calibration flatters the anchors it was fitted to. Scored cross-fitted, the reference looks like
    /// fresh peptidoforms from the same distribution, which is what the modified class is.
    /// </summary>
    [Test]
    public void CrossFittingScoresTheReferenceOutOfSample()
    {
        // 2,000 of each, so the spread ratio's own error (about 4%) is well inside the 10% band
        var observations = Run(new Random(8), "r1", "PXD000001", unmodified: 2000, modified: 2000, noiseSd: 2);
        var calibration = new IrtCalibrationOptions(Bandwidth: 0.003, Knots: 4000, RobustnessIterations: 0, MinimumBinShare: 0);
        var options = new RetentionTimeParityOptions(Calibration: calibration);

        var anchors = observations.Where(o => o.ModificationClass == RetentionTimeParity.Unmodified).ToList();
        var inSample = IrtCalibration.Fit(anchors.Select(o => (o.ObservedRt, o.PredictedIrt!.Value)).ToList(), calibration);
        double inSampleSpread = RobustSpread(anchors.Select(o => inSample.ToIrt(o.ObservedRt).Value - o.PredictedIrt!.Value.Value));

        var residuals = RetentionTimeParity.Residuals(observations, options);
        double reference = RobustSpread(residuals.Where(r => r.ModificationClass == RetentionTimeParity.Unmodified).Select(r => r.ResidualIrt!.Value));
        double modified = RobustSpread(residuals.Where(r => r.ModificationClass == Phospho).Select(r => r.ResidualIrt!.Value));

        Assert.That(inSampleSpread, Is.LessThan(0.9 * reference), "in-sample anchors look better than they are");
        Assert.That(reference / modified, Is.InRange(0.9, 1.1), "cross-fitted, the reference matches fresh draws");
    }

    /// <summary>
    /// A modified row is scored by the calibration an unmodified row of its base sequence is, the one fitted without their
    /// fold. Scored by all the anchors it would see a quarter more of them than the reference does, its own unmodified form
    /// among them, and in a run near the anchor minimum the class would look better than it is.
    /// </summary>
    [Test]
    public void AModifiedRowIsScoredByItsBaseSequencesFold()
    {
        var anchors = Run(new Random(17), "r1", "PXD000001", unmodified: 60, modified: 0, noiseSd: 2);
        var twins = anchors.Select(a => a with { Peptidoform = a.Peptidoform + "[mod]", ModificationClass = Phospho });

        var residuals = RetentionTimeParity.Residuals(anchors.Concat(twins).ToList()).ToLookup(r => r.ModificationClass, r => r.ResidualIrt!.Value);

        Assert.That(residuals[Phospho], Is.EqualTo(residuals[RetentionTimeParity.Unmodified]), "same sequence, time and prediction");
    }

    /// <summary>
    /// In runs at the anchor minimum, a class drawn like the reference reads within two points of parity. Scored by a
    /// calibration on all the anchors, where the reference has four fifths of them, it reads lower than that.
    /// </summary>
    [Test]
    public void AClassLikeTheReferenceIsAtParityInRunsOfFewAnchors()
    {
        var random = new Random(8);
        var observations = Enumerable.Range(0, 800)
            .SelectMany(run => Run(random, $"run{run}", $"PXD{run % 4:000000}", unmodified: 50, modified: 100, noiseSd: 2)).ToList();
        // Fewer knots than the default, for speed: 4,000 calibrations are fitted
        var options = new RetentionTimeParityOptions(BootstrapResamples: 1, Calibration: new IrtCalibrationOptions(Knots: 20));

        var row = PhosphoRow(RetentionTimeParity.Evaluate(observations, options));

        Assert.That(row.SpreadRatio.Estimate, Is.EqualTo(1).Within(0.02));
        Assert.That(row.P90Ratio.Estimate, Is.EqualTo(1).Within(0.02));
    }

    /// <summary>
    /// Runs at the anchor minimum whose anchors thin out along the gradient as the prediction error grows, beside larger runs
    /// that set the elution bands. The class has the reference's error but elutes evenly, so many of its late rows have no
    /// anchor to match. Counted all the same, they made it look a fifth worse than the reference. It is at parity.
    /// </summary>
    [Test]
    public void AClassAtParityStaysThereWhereAnchorsThinOutAsErrorGrows()
    {
        var random = new Random(19);
        var observations = new List<RetentionTimeObservation>();
        void Add(string run, int deposit, int rows, string modification, Func<double> position)
        {
            for (int i = 0; i < rows; i++)
            {
                double u = position(), rt = 1 + 39 * u;
                string sequence = $"{run}{modification}PEPTIDE{i}";
                observations.Add(new RetentionTimeObservation(sequence, sequence, run, $"PXD{deposit:000000}", Label, modification,
                    new RtMinutes(rt), new Irt(TrueIrt(rt) + (0.8 + 2.4 * u) * Gaussian(random))));
            }
        }
        for (int run = 0; run < 400; run++)
        {
            Add($"small{run}", run % 4, 50, RetentionTimeParity.Unmodified, () => 1 - Math.Sqrt(random.NextDouble())); // density falls to 0
            Add($"small{run}", run % 4, 100, Phospho, random.NextDouble);
        }
        for (int run = 0; run < 20; run++)
            Add($"large{run}", run % 4, 2000, RetentionTimeParity.Unmodified, random.NextDouble);
        // Fewer knots than the default, for speed, as above
        var options = new RetentionTimeParityOptions(BootstrapResamples: 1, Calibration: new IrtCalibrationOptions(Knots: 20));

        var row = PhosphoRow(RetentionTimeParity.Evaluate(observations, options));

        Assert.That(row.SpreadRatio.Estimate, Is.EqualTo(1).Within(0.05));
        Assert.That(row.P90Ratio.Estimate, Is.EqualTo(1).Within(0.05));
        Assert.That(row.Matched, Is.InRange(0.4, 0.8), "premise: many class rows have no anchor to match");
    }

    // ---- 9. non-inferiority ----

    [Test]
    public void IdenticalModelsAreExactlyNonInferior()
    {
        var rows = Study(new Random(4), Gaussian, deposits: 3, classPerDeposit: 0, referencePerDeposit: 400);

        var row = RetentionTimeParity.NonInferiority(rows, rows, new RetentionTimeParityOptions(BootstrapResamples: 100)).Single();

        Assert.That(row.SpreadRatio, Is.EqualTo(new ParityInterval(1, 1, 1)));
        Assert.That(row.P90Ratio, Is.EqualTo(new ParityInterval(1, 1, 1)));
        Assert.That(row.Verdict, Is.EqualTo(ParityVerdict.Pass));
    }

    [Test]
    public void ACandidateTwiceAsNoisyIsInferior()
    {
        var baseline = Study(new Random(4), Gaussian, deposits: 3, classPerDeposit: 0, referencePerDeposit: 400);
        var candidate = baseline.Select(r => r with { ResidualIrt = 2 * r.ResidualIrt }).ToList();

        var row = RetentionTimeParity.NonInferiority(baseline, candidate, new RetentionTimeParityOptions(BootstrapResamples: 100)).Single();

        Assert.That(row.SpreadRatio.Estimate, Is.EqualTo(2).Within(1e-9));
        Assert.That(row.Verdict, Is.EqualTo(ParityVerdict.Fail));
    }

    /// <summary>
    /// Non-inferiority needs the whole interval inside the margin. The candidate adds noise only to the residuals near
    /// zero, so its spread ratio is inside 1.05 but the interval's upper end is not, while its P90 stays put.
    /// </summary>
    [Test]
    public void NonInferiorityNeedsTheUpperEndInsideTheMargin()
    {
        var random = new Random(53);
        var baseline = Study(random, Gaussian, deposits: 3, classPerDeposit: 0, referencePerDeposit: 400);
        var candidate = baseline.Select(r =>
        {
            double e = r.ResidualIrt!.Value;
            return r with { ResidualIrt = Math.Abs(e) <= 1 ? e + 0.20 * Gaussian(random) : e };
        }).ToList();

        var row = RetentionTimeParity.NonInferiority(baseline, candidate, new RetentionTimeParityOptions(BootstrapResamples: 400)).Single();

        Assert.That(row.SpreadRatio.Estimate, Is.LessThanOrEqualTo(1.05), "premise: the estimate alone would pass");
        Assert.That(row.SpreadRatio.Upper, Is.GreaterThan(1.05), "premise: the upper end does not");
        Assert.That(row.P90Ratio.Upper, Is.LessThanOrEqualTo(1.05), "premise: only the spread fails");
        Assert.That(row.Verdict, Is.EqualTo(ParityVerdict.Fail));
    }

    // ---- 10. coverage ----

    [TestCase(260, ParityVerdict.PartialCoverage)]  // 4,000 of 4,260 predicted: 93.9%
    [TestCase(200, ParityVerdict.Pass)]             // 4,000 of 4,200 predicted: 95.2%
    public void TooManyRefusalsArePartialCoverage(int refused, ParityVerdict expected)
    {
        // Class and reference share their residuals, so parity holds; 4,000 peptidoforms give the power to show it.
        var random = new Random(12);
        var rows = new List<RetentionTimeResidual>();
        for (int d = 0; d < 4; d++)
            for (int i = 0; i < 1000; i++)
            {
                double e = Gaussian(random);
                rows.Add(Row(RetentionTimeParity.Unmodified, d, 0, $"REF{d}_{i}", e));
                rows.Add(Row(Phospho, d, 0, $"MOD{d}_{i}", e));
            }
        for (int i = 0; i < refused; i++)
            rows.Add(Row(Phospho, i % 4, 0, $"REFUSED{i}", null));

        var row = PhosphoRow(RetentionTimeParity.Judge(rows, new RetentionTimeParityOptions(BootstrapResamples: 100)));

        Assert.That(row.Verdict, Is.EqualTo(expected));
    }

    /// <summary>
    /// A class the data hold enough of, left short by the model's refusals, is at partial coverage: the model is what is
    /// missing. One with too little data whatever the model predicts stays insufficient.
    /// </summary>
    [TestCase(0, 1500, 4, ParityVerdict.PartialCoverage)]   // every peptidoform refused
    [TestCase(900, 1100, 4, ParityVerdict.PartialCoverage)] // 2,000 seen, 900 left to score
    [TestCase(600, 200, 4, ParityVerdict.Insufficient)]     // 800 seen: too few had none been refused
    [TestCase(0, 1500, 2, ParityVerdict.Insufficient)]      // 2 deposits: too few had none been refused
    [TestCase(980, 40, 4, ParityVerdict.Insufficient)]      // 96% predicted, so coverage holds, but 980 are too few
    public void RefusalsThatLeaveAClassShortArePartialCoverage(int predicted, int refused, int deposits, ParityVerdict expected)
    {
        var random = new Random(15);
        var rows = Study(random, Gaussian, deposits, classPerDeposit: 0, referencePerDeposit: 100);
        for (int i = 0; i < predicted + refused; i++)
            rows.Add(Row(Phospho, i % deposits, 0, $"MOD{i}", i < predicted ? Gaussian(random) : null));

        var row = PhosphoRow(RetentionTimeParity.Judge(rows, new RetentionTimeParityOptions(BootstrapResamples: 20)));

        Assert.That(row.Verdict, Is.EqualTo(expected));
        Assert.That(row.Coverage, Is.EqualTo(predicted / (double)(predicted + refused)));
        Assert.That(row.Peptidoforms, Is.EqualTo(predicted), "the peptidoforms scored, not those seen");
        Assert.That(row.SpreadRatio.Upper, Is.NaN, "nothing is resampled below the minimum");
    }

    /// <summary>
    /// Coverage counts peptidoforms, not observations: a predicted peptidoform seen in 40 runs weighs no more than a
    /// refused one seen once, and the reverse.
    /// </summary>
    [TestCase(40, 1)]  // 300 predicted in 40 runs each, 300 refused once: 12,000 of 12,300 observations scored
    [TestCase(1, 40)]  // 300 predicted once, 300 refused in 40 runs each: 300 of 12,300
    public void CoverageCountsPeptidoformsNotObservations(int predictedRuns, int refusedRuns)
    {
        var random = new Random(13);
        var rows = new List<RetentionTimeResidual>();
        for (int d = 0; d < 4; d++)
            for (int i = 0; i < 75; i++)
            {
                for (int run = 0; run < predictedRuns; run++)
                {
                    double e = Gaussian(random);
                    rows.Add(Row(RetentionTimeParity.Unmodified, d, run, $"REF{d}_{i}", e));
                    rows.Add(Row(Phospho, d, run, $"MOD{d}_{i}", e));
                }
                for (int run = 0; run < refusedRuns; run++)
                    rows.Add(Row(Phospho, d, run, $"REFUSED{d}_{i}", null));
            }

        var row = PhosphoRow(RetentionTimeParity.Judge(rows,
            new RetentionTimeParityOptions(MinimumPeptidoforms: 300, BootstrapResamples: 50)));

        Assert.That(row.Peptidoforms, Is.EqualTo(300));
        Assert.That(row.Coverage, Is.EqualTo(0.5));
        Assert.That(row.Verdict, Is.EqualTo(ParityVerdict.PartialCoverage));
    }

    // ---- end to end ----

    /// <summary>A class predicted 5 iRT early fails on bias; a class predicted as well as unmodified passes.</summary>
    [Test]
    public void EvaluateFailsAShiftedClassAndPassesAFaithfulOne()
    {
        var random = new Random(77);
        var observations = new List<RetentionTimeObservation>();
        for (int d = 0; d < 4; d++)
        {
            observations.AddRange(Run(random, $"faithful{d}", $"PXD00000{d}", unmodified: 800, modified: 800, noiseSd: 1));
            observations.AddRange(Run(random, $"shifted{d}", $"PXD00000{d}", unmodified: 800, modified: 800, noiseSd: 1,
                modifiedShift: 5, modification: "acetylation"));
        }

        var report = RetentionTimeParity.Evaluate(observations, new RetentionTimeParityOptions(BootstrapResamples: 300));

        var faithful = report.Rows.Single(r => r.ModificationClass == Phospho);
        var shifted = report.Rows.Single(r => r.ModificationClass == "acetylation");
        Assert.That(faithful.Verdict, Is.EqualTo(ParityVerdict.Pass));
        Assert.That(shifted.Verdict, Is.EqualTo(ParityVerdict.Fail));
        Assert.That(shifted.Bias - shifted.ReferenceBias, Is.EqualTo(5).Within(0.3));
        Assert.That(report.UncalibratedRuns, Is.Empty);
    }

    /// <summary>
    /// Cross-fitting must not move the reference's bias relative to the class: over 40 runs of a faithful model, the
    /// class-minus-reference median averages zero.
    /// </summary>
    [Test]
    public void CrossFittingAddsNoBiasOffset()
    {
        var diffs = new List<double>();
        for (int seed = 0; seed < 40; seed++)
        {
            var random = new Random(1000 + seed);
            var obs = Run(random, "r", "PXD000001", unmodified: 800, modified: 800, noiseSd: 1);
            var res = RetentionTimeParity.Residuals(obs);
            double refMed = res.Where(r => r.ModificationClass == RetentionTimeParity.Unmodified).Select(r => r.ResidualIrt!.Value).Median();
            double modMed = res.Where(r => r.ModificationClass == Phospho).Select(r => r.ResidualIrt!.Value).Median();
            diffs.Add(modMed - refMed);
        }
        Assert.That(diffs.Average(), Is.EqualTo(0).Within(0.02), $"sd over runs {diffs.StandardDeviation():F3}");
    }

    [Test]
    public void ARunWithTooFewAnchorsIsListedAndNotScored()
    {
        var observations = Run(new Random(1), "thin", "PXD000009", unmodified: 30, modified: 10, noiseSd: 1);

        var report = RetentionTimeParity.Evaluate(observations);

        Assert.That(report.UncalibratedRuns, Is.EqualTo(new[] { "thin" }));
        Assert.That(RetentionTimeParity.Residuals(observations), Is.Empty);
    }

    // ---- input contract ----

    [Test]
    public void NullInputsAreRefused()
    {
        Assert.Throws<ArgumentNullException>(() => RetentionTimeParity.Residuals(null!));
        Assert.Throws<ArgumentNullException>(() => RetentionTimeParity.Judge(null!));
        Assert.Throws<ArgumentNullException>(() => RetentionTimeParity.Evaluate(null!));
        Assert.Throws<ArgumentNullException>(() => RetentionTimeParity.NonInferiority(null!, []));
        Assert.Throws<ArgumentNullException>(() => RetentionTimeParity.NonInferiority([], null!));
    }

    private static IEnumerable<TestCaseData> BadOptions()
    {
        var o = new RetentionTimeParityOptions();
        yield return new TestCaseData(o with { ParityMargin = 0.99 }).SetName("ParityMarginBelowOne");
        yield return new TestCaseData(o with { BiasMargin = -0.1 }).SetName("NegativeBiasMargin");
        yield return new TestCaseData(o with { NonInferiorityMargin = 0.99 }).SetName("NonInferiorityMarginBelowOne");
        yield return new TestCaseData(o with { MinimumPeptidoforms = 0 }).SetName("NoMinimumPeptidoforms");
        yield return new TestCaseData(o with { MinimumDeposits = 0 }).SetName("NoMinimumDeposits");
        yield return new TestCaseData(o with { MinimumCoverage = 1.1 }).SetName("CoverageAboveOne");
        yield return new TestCaseData(o with { MinimumAnchors = 2 }).SetName("TooFewMinimumAnchors");
        yield return new TestCaseData(o with { CrossFitFolds = 1 }).SetName("OneFold");
        yield return new TestCaseData(o with { BootstrapResamples = 0 }).SetName("NoResamples");
        yield return new TestCaseData(o with { IntervalLevel = 1 }).SetName("IntervalLevelOfOne");
        yield return new TestCaseData(o with { ElutionStrata = 0 }).SetName("NoElutionStrata");
    }

    [TestCaseSource(nameof(BadOptions))]
    public void OutOfRangeOptionsAreRefused(RetentionTimeParityOptions options)
    {
        Assert.Throws<ArgumentOutOfRangeException>(() => RetentionTimeParity.Judge([], options));
        Assert.Throws<ArgumentOutOfRangeException>(() => RetentionTimeParity.Residuals([], options));
    }

    /// <summary>
    /// Each residual carries its observation's prediction and the fold whose calibration scored it, so the reference can be
    /// matched by elution position and by calibration.
    /// </summary>
    [Test]
    public void ResidualsCarryTheirPredictionAndFold()
    {
        var observations = Run(new Random(5), "r", "PXD000001", unmodified: 80, modified: 20, noiseSd: 0.5);

        var residuals = RetentionTimeParity.Residuals(observations);

        var predicted = observations.ToDictionary(o => o.Peptidoform, o => o.PredictedIrt?.Value);
        Assert.That(residuals.Where(r => r.ResidualIrt.HasValue), Is.Not.Empty);
        Assert.That(residuals.All(r => r.PredictedIrt == predicted[r.Peptidoform]), Is.True);
        Assert.That(residuals.Select(r => r.CalibrationFold).Distinct(), Is.EquivalentTo(new[] { 0, 1, 2, 3, 4 }));
    }

    [Test]
    public void NonFiniteTimesAreRefused()
    {
        var good = Run(new Random(2), "r", "PXD000001", unmodified: 60, modified: 0, noiseSd: 1);
        var badRt = good.Select((o, i) => i == 0 ? o with { ObservedRt = new RtMinutes(double.NaN) } : o).ToList();
        var badIrt = good.Select((o, i) => i == 0 ? o with { PredictedIrt = new Irt(double.PositiveInfinity) } : o).ToList();

        Assert.Throws<ArgumentException>(() => RetentionTimeParity.Residuals(badRt));
        Assert.Throws<ArgumentException>(() => RetentionTimeParity.Residuals(badIrt));
    }

    [Test]
    public void ARefusedPredictionIsKeptAsANullResidual()
    {
        var observations = Run(new Random(6), "r", "PXD000001", unmodified: 100, modified: 5, noiseSd: 1);
        observations[^1] = observations[^1] with { PredictedIrt = null };

        var residuals = RetentionTimeParity.Residuals(observations);

        Assert.That(residuals, Has.Count.EqualTo(105));
        Assert.That(residuals.Count(r => r.ResidualIrt is null), Is.EqualTo(1));
    }

    /// <summary>
    /// The bootstrap summarizes each resample by scanning rows sorted once, not by copying and sorting the drawn rows. The
    /// scan must equal the direct summary, ties and zero weights included.
    /// </summary>
    [Test]
    public void TheScanningSummaryEqualsTheSortingSummary()
    {
        var random = new Random(7);
        for (int trial = 0; trial < 300; trial++)
        {
            int n = random.Next(1, 400);
            int digits = trial % 3 == 0 ? 1 : 6; // coarse values tie often
            var values = Enumerable.Range(0, n).Select(_ => Math.Round(random.NextDouble() * 10 - 5, digits)).ToArray();
            var weights = Enumerable.Range(0, n).Select(_ => random.Next(4) == 0 ? 0.0 : random.Next(1, 4) * random.NextDouble()).ToArray();
            var order = Enumerable.Range(0, n).OrderBy(i => values[i]).ToArray();

            var expected = RetentionTimeParity.Summarize((double[])values.Clone(), (double[])weights.Clone());
            var actual = RetentionTimeParity.SummarizeSorted(order.Select(i => values[i]).ToArray(), order.Select(i => weights[i]).ToArray());

            Assert.That(actual, Is.EqualTo(expected), $"trial {trial}, {n} values");
        }
    }
}