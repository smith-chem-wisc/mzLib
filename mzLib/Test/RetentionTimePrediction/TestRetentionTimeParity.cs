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

    // ---- 3. the reference is weighted run by run as the class is ----

    [Test]
    public void TheReferenceIsWeightedRunByRunAsTheClassIs()
    {
        // The class has 3 rows in run A and 1 in run B, so run A's reference carries 3/4 of the weight.
        var rows = new List<RetentionTimeResidual>
        {
            Row(Phospho, 1, 0, "M1", 0), Row(Phospho, 1, 0, "M2", 0), Row(Phospho, 1, 0, "M3", 0), Row(Phospho, 2, 0, "M4", 0),
            Row(RetentionTimeParity.Unmodified, 1, 0, "R1", 1), Row(RetentionTimeParity.Unmodified, 1, 0, "R2", 2),
            Row(RetentionTimeParity.Unmodified, 2, 0, "R3", 10), Row(RetentionTimeParity.Unmodified, 2, 0, "R4", 20),
            Row(RetentionTimeParity.Unmodified, 2, 0, "R5", 30), Row(RetentionTimeParity.Unmodified, 2, 0, "R6", 40),
        };

        var row = PhosphoRow(RetentionTimeParity.Judge(rows));

        // Weighted: 1 and 2 carry 0.375 each, so the lower weighted median is 2. Unweighted it would be 10.
        Assert.That(row.ReferenceBias, Is.EqualTo(2));
        // Deviations from 2: 0 and 1 carry 0.375 each, so their weighted median is 1.
        Assert.That(row.ReferenceSpread, Is.EqualTo(1.4826).Within(1e-12));
        Assert.That(row.Verdict, Is.EqualTo(ParityVerdict.Insufficient));
    }

    // ---- 4. determinism ----

    [Test]
    public void TheSameSeedGivesTheSameIntervalsAndAnotherSeedDoesNot()
    {
        var rows = Study(new Random(3), Gaussian, deposits: 3, classPerDeposit: 80, referencePerDeposit: 200);
        var options = new RetentionTimeParityOptions(BootstrapResamples: 200);

        var first = PhosphoRow(RetentionTimeParity.Judge(rows, options));
        var again = PhosphoRow(RetentionTimeParity.Judge(rows, options));
        var other = PhosphoRow(RetentionTimeParity.Judge(rows, options with { Seed = options.Seed + 1 }));

        Assert.That(again, Is.EqualTo(first));
        Assert.That(other.SpreadRatio.Upper, Is.Not.EqualTo(first.SpreadRatio.Upper));
        Assert.That(other.SpreadRatio.Estimate, Is.EqualTo(first.SpreadRatio.Estimate), "the point estimate is not resampled");
    }

    // ---- 5. interval coverage ----

    /// <summary>
    /// With a true ratio of 1, the 95% interval for the spread ratio must contain 1 in 93-97% of studies: neither
    /// too eager to fail a class at parity nor too lax. Each study is 200 class peptidoforms over 4 deposits.
    /// </summary>
    [Test]
    public void NinetyFivePercentIntervalsCoverATrueRatioOfOne()
    {
        const int studies = 400;
        var random = new Random(2026);
        var options = new RetentionTimeParityOptions(BootstrapResamples: 400);
        int covered = 0;
        for (int s = 0; s < studies; s++)
        {
            var rows = Study(random, Gaussian, deposits: 4, classPerDeposit: 50, referencePerDeposit: 100);
            var ratio = PhosphoRow(RetentionTimeParity.Judge(rows, options with { Seed = s })).SpreadRatio;
            if (ratio.Lower <= 1 && 1 <= ratio.Upper)
                covered++;
        }

        Assert.That(covered / (double)studies, Is.InRange(0.93, 0.97));
    }

    // ---- 6. sufficiency ----

    [TestCase(199, 3, true)]
    [TestCase(200, 2, true)]
    [TestCase(200, 3, false)]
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
        double noiseSd, double modifiedShift = 0, string modification = Phospho)
    {
        var rows = new List<RetentionTimeObservation>();
        for (int i = 0; i < unmodified + modified; i++)
        {
            bool isModified = i >= unmodified;
            double rt = 1 + 39 * random.NextDouble();
            double predicted = TrueIrt(rt) + noiseSd * Gaussian(random) - (isModified ? modifiedShift : 0);
            string sequence = $"{run}PEPTIDE{i}";
            rows.Add(new RetentionTimeObservation(sequence, sequence, run, deposit, Label,
                isModified ? modification : RetentionTimeParity.Unmodified, new RtMinutes(rt), new Irt(predicted)));
        }
        return rows;
    }

    [Test]
    public void APerfectModelLeavesResidualsNearZeroAfterCalibration()
    {
        var observations = Run(new Random(21), "r1", "PXD000001", unmodified: 400, modified: 50, noiseSd: 0);

        var residuals = RetentionTimeParity.Residuals(observations);

        Assert.That(residuals, Has.Count.EqualTo(450));
        Assert.That(residuals.Select(r => Math.Abs(r.ResidualIrt!.Value)).Median(), Is.LessThan(0.1));
        Assert.That(residuals.Where(r => r.ModificationClass == Phospho).Select(r => Math.Abs(r.ResidualIrt!.Value)).Median(),
            Is.LessThan(0.1));
    }

    // ---- 8. cross-fitting ----

    /// <summary>
    /// An over-flexible calibration flatters the anchors it was fitted to. Scored cross-fitted, the reference looks like
    /// fresh peptidoforms from the same distribution, which is what the modified class is.
    /// </summary>
    [Test]
    public void CrossFittingScoresTheReferenceOutOfSample()
    {
        var observations = Run(new Random(8), "r1", "PXD000001", unmodified: 600, modified: 600, noiseSd: 2);
        var calibration = new IrtCalibrationOptions(Bandwidth: 0.01, Knots: 1000, RobustnessIterations: 0, MinimumBinShare: 0);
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

    // ---- 9. non-inferiority ----

    [Test]
    public void IdenticalModelsAreExactlyNonInferior()
    {
        var rows = Study(new Random(4), Gaussian, deposits: 3, classPerDeposit: 0, referencePerDeposit: 100);

        var row = RetentionTimeParity.NonInferiority(rows, rows, new RetentionTimeParityOptions(BootstrapResamples: 100)).Single();

        Assert.That(row.SpreadRatio, Is.EqualTo(new ParityInterval(1, 1, 1)));
        Assert.That(row.P90Ratio, Is.EqualTo(new ParityInterval(1, 1, 1)));
        Assert.That(row.Verdict, Is.EqualTo(ParityVerdict.Pass));
    }

    [Test]
    public void ACandidateTwiceAsNoisyIsInferior()
    {
        var baseline = Study(new Random(4), Gaussian, deposits: 3, classPerDeposit: 0, referencePerDeposit: 100);
        var candidate = baseline.Select(r => r with { ResidualIrt = 2 * r.ResidualIrt }).ToList();

        var row = RetentionTimeParity.NonInferiority(baseline, candidate, new RetentionTimeParityOptions(BootstrapResamples: 100)).Single();

        Assert.That(row.SpreadRatio.Estimate, Is.EqualTo(2).Within(1e-9));
        Assert.That(row.Verdict, Is.EqualTo(ParityVerdict.Fail));
    }

    // ---- 10. coverage ----

    [TestCase(130, ParityVerdict.PartialCoverage)]  // 2,000 of 2,130 predicted: 93.9%
    [TestCase(100, ParityVerdict.Pass)]             // 2,000 of 2,100 predicted: 95.2%
    public void TooManyRefusalsArePartialCoverage(int refused, ParityVerdict expected)
    {
        // Class and reference share their residuals, so parity holds; 2,000 peptidoforms give the power to show it.
        var random = new Random(12);
        var rows = new List<RetentionTimeResidual>();
        for (int d = 0; d < 4; d++)
            for (int i = 0; i < 500; i++)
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
    }

    [TestCaseSource(nameof(BadOptions))]
    public void OutOfRangeOptionsAreRefused(RetentionTimeParityOptions options)
    {
        Assert.Throws<ArgumentOutOfRangeException>(() => RetentionTimeParity.Judge([], options));
        Assert.Throws<ArgumentOutOfRangeException>(() => RetentionTimeParity.Residuals([], options));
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
}
