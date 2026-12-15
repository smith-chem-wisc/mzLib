using System;
using System.Collections.Generic;
using System.Diagnostics.CodeAnalysis;
using System.Linq;
using System.Reflection;
using Chromatography.RetentionTimeCalibration;
using MzLibUtil;
using NUnit.Framework;

namespace Test.RetentionTimeCalibration;

/// <summary>
/// Calibrating one run onto a spectral library's iRT scale: anchors are (observed apex RT in minutes, library iRT) pairs
/// from a first pass's confident identifications, some of them wrong. The model maps run minutes to iRT and back, never
/// the library to minutes.
/// </summary>
[TestFixture]
[ExcludeFromCodeCoverage]
public class TestIrtCalibration
{
    /// <summary>A nonlinear, increasing run-minutes to iRT curve over 1 to 40 minutes, with negative iRT at the start.</summary>
    private static double TrueIrt(double minutes) => -20 + 3.5 * minutes + 0.05 * minutes * minutes;

    private static List<(RtMinutes, Irt)> Anchors(Func<double, double> truth, int count, double noiseSd, double outlierFraction = 0,
        int seed = 1, double minRt = 1, double maxRt = 40)
    {
        var random = new Random(seed);
        var anchors = new List<(RtMinutes, Irt)>(count);
        for (int i = 0; i < count; i++)
        {
            double rt = minRt + random.NextDouble() * (maxRt - minRt);
            double irt = random.NextDouble() < outlierFraction
                ? -30 + random.NextDouble() * 200                      // a wrong identification: any iRT at all
                : truth(rt) + noiseSd * Gaussian(random);
            anchors.Add((new RtMinutes(rt), new Irt(irt)));
        }
        return anchors;
    }

    private static double Gaussian(Random random) =>
        Math.Sqrt(-2 * Math.Log(1 - random.NextDouble())) * Math.Cos(2 * Math.PI * random.NextDouble());

    private static double MaxInteriorError(IrtCalibrationModel model, Func<double, double> truth) =>
        Enumerable.Range(0, 100).Select(i => 3 + i * 0.34)
            .Max(rt => Math.Abs(model.ToIrt(new RtMinutes(rt)).Value - truth(rt)));

    [Test]
    public void AnExactLineIsRecoveredByEitherKind()
    {
        Func<double, double> line = rt => 6.25 * rt - 107;
        var anchors = Anchors(line, 200, noiseSd: 0);

        var linear = IrtCalibration.Fit(anchors, new IrtCalibrationOptions(Kind: IrtCalibrationKind.Linear));
        var lowess = IrtCalibration.Fit(anchors, new IrtCalibrationOptions(Kind: IrtCalibrationKind.Lowess));

        Assert.That(MaxInteriorError(linear, line), Is.LessThan(1e-6));
        Assert.That(MaxInteriorError(lowess, line), Is.LessThan(0.05));
    }

    /// <summary>A curved run is fitted by LOWESS; a straight line leaves an error the iRT window would have to absorb.</summary>
    [Test]
    public void LowessRecoversACurveThatALineCannot()
    {
        var anchors = Anchors(TrueIrt, 1000, noiseSd: 1.0);

        var lowess = IrtCalibration.Fit(anchors, new IrtCalibrationOptions(Kind: IrtCalibrationKind.Lowess));
        var linear = IrtCalibration.Fit(anchors, new IrtCalibrationOptions(Kind: IrtCalibrationKind.Linear));

        Assert.That(MaxInteriorError(lowess, TrueIrt), Is.LessThan(0.6));
        Assert.That(MaxInteriorError(linear, TrueIrt), Is.GreaterThan(3), "the curve is real; a line misses it");
    }

    /// <summary>A first pass always carries wrong identifications; 30% of them must not bend the curve.</summary>
    [Test]
    public void ThirtyPercentWrongAnchorsDoNotBendTheCurve()
    {
        var anchors = Anchors(TrueIrt, 1500, noiseSd: 1.0, outlierFraction: 0.3);

        var lowess = IrtCalibration.Fit(anchors);

        Assert.That(MaxInteriorError(lowess, TrueIrt), Is.LessThan(1.0));
        Assert.That(lowess.ResidualSd, Is.EqualTo(1.0).Within(0.25), "the robust residual SD reflects the good anchors, not the wrong ones");
    }

    [Test]
    public void ALinearFitIgnoresWrongAnchorsToo()
    {
        Func<double, double> line = rt => 6.25 * rt - 107;
        var model = IrtCalibration.Fit(Anchors(line, 800, noiseSd: 1.0, outlierFraction: 0.3),
            new IrtCalibrationOptions(Kind: IrtCalibrationKind.Linear));

        Assert.That(MaxInteriorError(model, line), Is.LessThan(0.5));
    }

    [Test]
    public void TheMapIsIncreasingAndInvertible()
    {
        var model = IrtCalibration.Fit(Anchors(TrueIrt, 1000, noiseSd: 2.0, outlierFraction: 0.1));

        double previous = double.NegativeInfinity;
        for (double rt = -10; rt <= 60; rt += 0.05)
        {
            var irt = model.ToIrt(new RtMinutes(rt));
            Assert.That(irt.Value, Is.GreaterThan(previous), $"increasing at {rt} min");
            previous = irt.Value;
            Assert.That(model.ToRtMinutes(irt).Value, Is.EqualTo(rt).Within(1e-6), $"round trip at {rt} min");
        }
    }

    /// <summary>Beyond the anchors the map continues as a straight line, and says so.</summary>
    [Test]
    public void OutsideTheAnchorsTheMapIsLinearAndFlagged()
    {
        var model = IrtCalibration.Fit(Anchors(TrueIrt, 1000, noiseSd: 0.5));

        double step1 = model.ToIrt(new RtMinutes(45)).Value - model.ToIrt(new RtMinutes(44)).Value;
        double step2 = model.ToIrt(new RtMinutes(55)).Value - model.ToIrt(new RtMinutes(54)).Value;
        Assert.That(step2, Is.EqualTo(step1).Within(1e-9));
        Assert.That(model.IsExtrapolated(new RtMinutes(45)), Is.True);
        Assert.That(model.IsExtrapolated(new RtMinutes(0.5)), Is.True);
        Assert.That(model.IsExtrapolated(new RtMinutes(20)), Is.False);
    }

    /// <summary>
    /// An isocratic hold: for five minutes nothing elutes at a new iRT, so noisy local fits dip. The map must still be
    /// increasing and invertible there.
    /// </summary>
    [Test]
    public void AFlatStretchStillGivesAnIncreasingInvertibleMap()
    {
        Func<double, double> hold = rt => rt < 18 ? 4 * rt : rt < 23 ? 72 : 72 + 4 * (rt - 23);
        var model = IrtCalibration.Fit(Anchors(hold, 1500, noiseSd: 3.0, seed: 5), new IrtCalibrationOptions(Knots: 200, Bandwidth: 0.05));

        double previous = double.NegativeInfinity;
        for (double rt = 1; rt <= 40; rt += 0.01)
        {
            double irt = model.ToIrt(new RtMinutes(rt)).Value;
            Assert.That(irt, Is.GreaterThan(previous), $"increasing at {rt:F2} min");
            Assert.That(model.ToRtMinutes(new Irt(irt)).Value, Is.EqualTo(rt).Within(1e-6));
            previous = irt;
        }
    }

    /// <summary>
    /// A gradient that bends sharply, with wrong anchors clustered where it bends. Per-bin medians smear the bend, so
    /// starting weights mistrust good anchors there. Robustness iterations re-weight against the fitted curve and recover it.
    /// </summary>
    [Test]
    public void RobustnessIterationsRecoverASharpBendThatMediansSmear()
    {
        Func<double, double> bend = rt => rt < 20 ? 2 * rt : 40 + 9 * (rt - 20);
        var anchors = Anchors(bend, 1500, noiseSd: 0.5, seed: 11);
        var random = new Random(12);
        for (int i = 0; i < 80; i++) // about 30% of the anchors in the bend: a local minority, as wrong IDs are
        {
            double rt = 18 + random.NextDouble() * 5;
            anchors.Add((new RtMinutes(rt), new Irt(bend(rt) + 25 + 10 * random.NextDouble())));
        }

        double Error(int iterations) => Enumerable.Range(0, 60).Select(i => 17 + i * 0.1)
            .Max(rt => Math.Abs(IrtCalibration.Fit(anchors, new IrtCalibrationOptions(Bandwidth: 0.1, RobustnessIterations: iterations))
                .ToIrt(new RtMinutes(rt)).Value - bend(rt)));

        double withoutIterations = Error(0), withIterations = Error(3);
        Assert.That(withIterations, Is.LessThan(withoutIterations), $"iterations must help: {withIterations:F2} vs {withoutIterations:F2}");
        Assert.That(withIterations, Is.LessThan(4.0));
    }

    [Test]
    public void TheFitDoesNotDependOnAnchorOrder()
    {
        var anchors = Anchors(TrueIrt, 600, noiseSd: 1.0, outlierFraction: 0.2);
        var shuffled = anchors.OrderBy(a => a.Item2.Value).ToList();

        var a = IrtCalibration.Fit(anchors);
        var b = IrtCalibration.Fit(shuffled);

        for (double rt = 1; rt <= 40; rt += 1)
            Assert.That(b.ToIrt(new RtMinutes(rt)).Value, Is.EqualTo(a.ToIrt(new RtMinutes(rt)).Value).Within(1e-9));
    }

    [Test]
    public void TooFewAnchorsAreRefused()
    {
        var e = Assert.Throws<ArgumentException>(() => IrtCalibration.Fit(Anchors(TrueIrt, 19, noiseSd: 0)));
        Assert.That(e!.Message, Does.Contain("19"));

        Assert.DoesNotThrow(() => IrtCalibration.Fit(Anchors(TrueIrt, 20, noiseSd: 0)));
    }

    [Test]
    public void AnchorsThatSpanNoTimeAreRefused()
    {
        var sameTime = Enumerable.Range(0, 50).Select(i => (new RtMinutes(10), new Irt(i))).ToList();

        Assert.Throws<ArgumentException>(() => IrtCalibration.Fit(sameTime));
    }

    [Test]
    public void NonFiniteAnchorsAreRefused()
    {
        var anchors = Anchors(TrueIrt, 50, noiseSd: 0);
        anchors[7] = (new RtMinutes(double.NaN), new Irt(3));

        Assert.Throws<ArgumentException>(() => IrtCalibration.Fit(anchors));
    }

    [Test]
    public void OptionsAreChecked()
    {
        var anchors = Anchors(TrueIrt, 100, noiseSd: 0);

        Assert.Throws<ArgumentNullException>(() => IrtCalibration.Fit(null!));
        Assert.Throws<ArgumentOutOfRangeException>(() => IrtCalibration.Fit(anchors, new IrtCalibrationOptions(Bandwidth: 0)));
        Assert.Throws<ArgumentOutOfRangeException>(() => IrtCalibration.Fit(anchors, new IrtCalibrationOptions(Bandwidth: 1.5)));
        Assert.Throws<ArgumentOutOfRangeException>(() => IrtCalibration.Fit(anchors, new IrtCalibrationOptions(Knots: 2)));
        Assert.Throws<ArgumentOutOfRangeException>(() => IrtCalibration.Fit(anchors, new IrtCalibrationOptions(MinimumAnchors: 1)));
        Assert.Throws<ArgumentOutOfRangeException>(() => IrtCalibration.Fit(anchors, new IrtCalibrationOptions(RobustnessIterations: -1)));
        Assert.Throws<ArgumentOutOfRangeException>(() => IrtCalibration.Fit(anchors, new IrtCalibrationOptions(MinimumBinShare: -0.01)));
        Assert.Throws<ArgumentOutOfRangeException>(() => IrtCalibration.Fit(anchors, new IrtCalibrationOptions(MinimumBinShare: 1)));
        Assert.Throws<ArgumentOutOfRangeException>(() => IrtCalibration.Fit(anchors, new IrtCalibrationOptions(MinimumBinShare: double.NaN)));
    }

    /// <summary>The smallest legal values of each option are accepted, not only the defaults.</summary>
    [Test]
    public void TheSmallestLegalOptionsAreAccepted()
    {
        var anchors = Anchors(TrueIrt, 100, noiseSd: 0.5);

        Assert.DoesNotThrow(() => IrtCalibration.Fit(anchors.Take(3).ToList(), new IrtCalibrationOptions(Kind: IrtCalibrationKind.Linear, MinimumAnchors: 3)));
        Assert.DoesNotThrow(() => IrtCalibration.Fit(anchors, new IrtCalibrationOptions(Knots: 3)));
        Assert.DoesNotThrow(() => IrtCalibration.Fit(anchors, new IrtCalibrationOptions(Bandwidth: 1)));
        Assert.DoesNotThrow(() => IrtCalibration.Fit(anchors, new IrtCalibrationOptions(RobustnessIterations: 0)));
    }

    /// <summary>The first and last anchors are inside the fitted range; only beyond them is extrapolated.</summary>
    [Test]
    public void TheAnchorsThemselvesAreNotExtrapolated()
    {
        var model = IrtCalibration.Fit(Anchors(TrueIrt, 200, noiseSd: 0.5));

        Assert.That(model.IsExtrapolated(model.FirstAnchor), Is.False);
        Assert.That(model.IsExtrapolated(model.LastAnchor), Is.False);
        Assert.That(model.IsExtrapolated(new RtMinutes(model.FirstAnchor.Value - 1e-9)), Is.True);
        Assert.That(model.IsExtrapolated(new RtMinutes(model.LastAnchor.Value + 1e-9)), Is.True);
    }

    [Test]
    public void TheModelReportsWhatItWasFittedOn()
    {
        var model = IrtCalibration.Fit(Anchors(TrueIrt, 300, noiseSd: 1.0, minRt: 2, maxRt: 38));

        Assert.That(model.AnchorCount, Is.EqualTo(300));
        Assert.That(model.Kind, Is.EqualTo(IrtCalibrationKind.Lowess));
        Assert.That(model.FirstAnchor.Value, Is.InRange(2, 2.5));
        Assert.That(model.LastAnchor.Value, Is.InRange(37.5, 38));
    }

    /// <summary>
    /// Before any anchors exist, a search needs a provisional map: the straight line through two known points (for example,
    /// the library's iRT range laid over the run's gradient).
    /// </summary>
    [Test]
    public void AProvisionalLineRunsThroughItsTwoPoints()
    {
        var line = IrtCalibration.Line((new RtMinutes(2), new Irt(-10)), (new RtMinutes(42), new Irt(110)));

        Assert.That(line.ToIrt(new RtMinutes(2)).Value, Is.EqualTo(-10).Within(1e-12));
        Assert.That(line.ToIrt(new RtMinutes(22)).Value, Is.EqualTo(50).Within(1e-12));
        Assert.That(line.ToRtMinutes(new Irt(170)).Value, Is.EqualTo(62).Within(1e-12));
        Assert.That(line.Kind, Is.EqualTo(IrtCalibrationKind.Linear));
        Assert.That(line.AnchorCount, Is.Zero);
        Assert.That(line.ResidualSd, Is.NaN, "a line through two stated points has measured nothing");
    }

    [Test]
    public void AProvisionalLineMustIncrease()
    {
        Assert.Throws<ArgumentException>(() => IrtCalibration.Line((new RtMinutes(2), new Irt(50)), (new RtMinutes(42), new Irt(10))));
        Assert.Throws<ArgumentException>(() => IrtCalibration.Line((new RtMinutes(2), new Irt(10)), (new RtMinutes(2), new Irt(50))));
    }

    /// <summary>iRT and run minutes are different quantities; only a calibration model converts between them.</summary>
    [Test]
    public void IrtAndMinutesDoNotConvert()
    {
        foreach (var type in new[] { typeof(Irt), typeof(RtMinutes) })
            Assert.That(type.GetMethods(BindingFlags.Public | BindingFlags.Static).Where(m => m.Name is "op_Implicit" or "op_Explicit"), Is.Empty, type.Name);
        Assert.That(new Irt(12.5).ToString(), Is.EqualTo("12.5 iRT"));
        Assert.That(new RtMinutes(3.25).ToString(), Is.EqualTo("3.25 min"));
    }

    /// <summary>
    /// A first pass on PXD022589 (HF-X) found its anchors at 42-54 min, where its provisional line was right, plus about 20
    /// false ones scattered over 12-30 min, where nothing elutes. Lying near the curve's extrapolation, they kept some weight,
    /// were the nearest anchors to the early knots, and bent the curve; the search then lost 20% of its precursors. A stretch
    /// of the run with almost no anchors must not shape the curve: it is extrapolated from where the anchors are.
    /// </summary>
    [Test]
    public void AFewAnchorsInAnEmptyStretchDoNotBendTheCurve()
    {
        static double Truth(double minutes) => 67 + 13.4 * (minutes - 45);
        var random = new Random(5);
        var right = Anchors(Truth, 1100, noiseSd: 2, minRt: 42, maxRt: 54);
        var withStray = right.ToList();
        for (int i = 0; i < 22; i++)
        {
            double rt = 12 + random.NextDouble() * 18;
            withStray.Add((new RtMinutes(rt), new Irt(Truth(rt) + 8 + 2 * Gaussian(random))));
        }

        var model = IrtCalibration.Fit(withStray);
        var unbent = IrtCalibration.Fit(right);

        Assert.That(model.AnchorCount, Is.EqualTo(1100));
        foreach (double minutes in new[] { 15.0, 20, 25, 30, 35, 42, 48, 54 })
            Assert.That(model.ToIrt(new RtMinutes(minutes)).Value, Is.EqualTo(unbent.ToIrt(new RtMinutes(minutes)).Value).Within(1e-9), $"at {minutes} min");
        // Kept, the stray anchors pull the extrapolated stretch toward themselves
        var bent = IrtCalibration.Fit(withStray, new IrtCalibrationOptions(MinimumBinShare: 0));
        Assert.That(bent.ToIrt(new RtMinutes(20)).Value - unbent.ToIrt(new RtMinutes(20)).Value, Is.GreaterThan(3));
    }

    /// <summary>
    /// Setting aside the anchors in a near-empty stretch never leaves fewer than MinimumAnchors: then every anchor is kept,
    /// rather than the fit refusing anchors it was given enough of.
    /// </summary>
    [Test]
    public void SparseAnchorsAreKeptWhenSettingThemAsideWouldLeaveTooFew()
    {
        static double Truth(double minutes) => 67 + 13.4 * (minutes - 45);
        var anchors = Anchors(Truth, 400, noiseSd: 2, minRt: 42, maxRt: 54);
        foreach (double rt in new[] { 15.0, 22, 28 })
            anchors.Add((new RtMinutes(rt), new Irt(Truth(rt) + 8)));

        Assert.That(IrtCalibration.Fit(anchors).AnchorCount, Is.EqualTo(400));
        Assert.That(IrtCalibration.Fit(anchors, new IrtCalibrationOptions(MinimumAnchors: 402)).AnchorCount, Is.EqualTo(403));
    }

    /// <summary>
    /// Nor does it leave anchors that span no time: then every anchor is kept, rather than the fit refusing anchors that
    /// span the run.
    /// </summary>
    [Test]
    public void SparseAnchorsAreKeptWhenSettingThemAsideWouldLeaveNoTimeSpan()
    {
        var anchors = Enumerable.Range(0, 50).Select(i => (new RtMinutes(10), new Irt(i * 0.01))).ToList();
        anchors.Add((new RtMinutes(40), new Irt(100)));

        var model = IrtCalibration.Fit(anchors);

        Assert.That(model.AnchorCount, Is.EqualTo(51));
        Assert.That(model.LastAnchor.Value, Is.EqualTo(40));
    }

    /// <summary>Anchors spread thinly but evenly over the run are all kept: thin is not empty.</summary>
    [Test]
    public void EvenlySparseAnchorsAreAllUsed()
    {
        var anchors = Anchors(TrueIrt, 60, noiseSd: 1);

        var model = IrtCalibration.Fit(anchors);

        Assert.That(model.AnchorCount, Is.EqualTo(60));
        for (double minutes = 5; minutes <= 35; minutes += 5)
            Assert.That(model.ToIrt(new RtMinutes(minutes)).Value, Is.EqualTo(TrueIrt(minutes)).Within(2.0), $"at {minutes} min");
    }

    /// <summary>
    /// Anchors whose predicted iRT misses the run's curve by a fixed amount per covariate, the way a predictor trained on one
    /// gradient misses a steeper one by a peptide-specific amount: the curve's iRT at the anchor's time is its predicted
    /// iRT plus coefficients times its covariates, plus noise.
    /// </summary>
    private static List<(RtMinutes, Irt, IReadOnlyList<double>)> CovariateAnchors(double[] coefficients, int count, double noiseSd,
        double outlierFraction = 0, int seed = 7)
    {
        var random = new Random(seed);
        var anchors = new List<(RtMinutes, Irt, IReadOnlyList<double>)>(count);
        for (int i = 0; i < count; i++)
        {
            double rt = 1 + random.NextDouble() * 39;
            var covariates = coefficients.Select(_ => Gaussian(random)).ToArray();
            double shift = coefficients.Zip(covariates, (b, c) => b * c).Sum();
            double predicted = random.NextDouble() < outlierFraction
                ? -30 + random.NextDouble() * 200
                : TrueIrt(rt) - shift + noiseSd * Gaussian(random);
            anchors.Add((new RtMinutes(rt), new Irt(predicted), covariates));
        }
        return anchors;
    }

    [Test]
    public void CovariatesAreFittedWithTheCurve()
    {
        double[] truth = { 4.0, -2.5 };
        var anchors = CovariateAnchors(truth, 2000, noiseSd: 0.5);

        var model = IrtCalibration.FitWithCovariates(anchors);
        var plain = IrtCalibration.Fit(anchors.Select(a => (a.Item1, a.Item2)).ToList());

        Assert.That(model.Coefficients.Count, Is.EqualTo(2));
        Assert.That(model.Coefficients[0], Is.EqualTo(truth[0]).Within(0.1));
        Assert.That(model.Coefficients[1], Is.EqualTo(truth[1]).Within(0.1));
        Assert.That(MaxInteriorError(model, TrueIrt), Is.LessThan(1.0), "the curve is the run's, not bent by the covariates");
        double spread = Spread(anchors.Select(a => model.ToIrt(a.Item1).Value - model.Expected(a.Item2, a.Item3).Value));
        Assert.That(spread, Is.LessThan(0.7), "left with the noise alone");
        Assert.That(model.ResidualSd, Is.LessThan(plain.ResidualSd / 3), "the covariates explain what the plain fit leaves");
    }

    [Test]
    public void CovariatesAreFittedThroughWrongIdentifications()
    {
        double[] truth = { 3.0 };
        var model = IrtCalibration.FitWithCovariates(CovariateAnchors(truth, 2000, noiseSd: 0.5, outlierFraction: 0.1));

        Assert.That(model.Coefficients[0], Is.EqualTo(truth[0]).Within(0.15));
    }

    [Test]
    public void WithoutCovariatesItIsThePlainFit()
    {
        var anchors = Anchors(TrueIrt, 300, noiseSd: 0.5);
        var plain = IrtCalibration.Fit(anchors);
        var none = IrtCalibration.FitWithCovariates(anchors.Select(a => (a.Item1, a.Item2, (IReadOnlyList<double>)Array.Empty<double>())).ToList());

        Assert.That(none.Coefficients, Is.Empty);
        Assert.That(plain.Coefficients, Is.Empty);
        foreach (double rt in new[] { 2.0, 10, 25, 39 })
            Assert.That(none.ToIrt(new RtMinutes(rt)).Value, Is.EqualTo(plain.ToIrt(new RtMinutes(rt)).Value));
        Assert.That(plain.Expected(new Irt(12.5), Array.Empty<double>()).Value, Is.EqualTo(12.5));
    }

    [Test]
    public void TooFewAnchorsForCovariatesMoveNothing()
    {
        var anchors = CovariateAnchors(new[] { 4.0, -2.5 }, IrtCalibration.MinimumCovariateAnchors - 1, noiseSd: 0.5);

        var model = IrtCalibration.FitWithCovariates(anchors);

        Assert.That(model.Coefficients, Is.EqualTo(new[] { 0.0, 0.0 }));
        Assert.That(model.Expected(new Irt(12.5), new[] { 1.0, 1.0 }).Value, Is.EqualTo(12.5));
    }

    [Test]
    public void CovariatesAreValidated()
    {
        var ragged = CovariateAnchors(new[] { 1.0, 1.0 }, 300, noiseSd: 0.5);
        ragged[5] = (ragged[5].Item1, ragged[5].Item2, new[] { 1.0 });
        Assert.Throws<ArgumentException>(() => IrtCalibration.FitWithCovariates(ragged), "one length for every anchor");

        var infinite = CovariateAnchors(new[] { 1.0 }, 300, noiseSd: 0.5);
        infinite[5] = (infinite[5].Item1, infinite[5].Item2, new[] { double.NaN });
        Assert.Throws<ArgumentException>(() => IrtCalibration.FitWithCovariates(infinite), "finite covariates");

        var model = IrtCalibration.FitWithCovariates(CovariateAnchors(new[] { 1.0, 1.0 }, 300, noiseSd: 0.5));
        Assert.Throws<ArgumentException>(() => model.Expected(new Irt(1), new[] { 1.0 }), "as many covariates as coefficients");
        Assert.Throws<ArgumentNullException>(() => model.Expected(new Irt(1), null!));
    }

    /// <summary>
    /// The shift of a drifting run: coefficients that change linearly along the run, from the first coefficients minus the
    /// drift at its start (1 min) to plus the drift at its end (40 min).
    /// </summary>
    private static double DriftingShift(double[] coefficients, double[] drift, IReadOnlyList<double> covariates, double minutes)
    {
        double u = (minutes - 20.5) / 19.5;
        double shift = 0;
        for (int k = 0; k < covariates.Count; k++)
            shift += (coefficients[k] + drift[k] * u) * covariates[k];
        return shift;
    }

    /// <param name="covariateMean">Each covariate's mean: a real one need not be centred on zero (a length factor is always positive).</param>
    /// <param name="covariateSd">Each covariate's SD.</param>
    private static List<(RtMinutes, Irt, IReadOnlyList<double>)> DriftingAnchors(double[] coefficients, double[] drift, int count, double noiseSd, int seed = 11,
        double covariateMean = 0, double covariateSd = 1)
    {
        var random = new Random(seed);
        var anchors = new List<(RtMinutes, Irt, IReadOnlyList<double>)>(count);
        for (int i = 0; i < count; i++)
        {
            double rt = 1 + random.NextDouble() * 39;
            var covariates = coefficients.Select(_ => covariateMean + covariateSd * Gaussian(random)).ToArray();
            anchors.Add((new RtMinutes(rt), new Irt(TrueIrt(rt) - DriftingShift(coefficients, drift, covariates, rt) + noiseSd * Gaussian(random)), covariates));
        }
        return anchors;
    }

    [Test]
    public void CovariatesCanDriftAlongTheRun()
    {
        double[] truth = { 3.0, -2.0 }, drift = { 2.0, 1.5 };
        var anchors = DriftingAnchors(truth, drift, 3000, noiseSd: 0.5);

        var drifting = IrtCalibration.FitWithCovariates(anchors, drift: true);
        var fixedCoefficients = IrtCalibration.FitWithCovariates(anchors);

        Assert.That(drifting.Coefficients.Count, Is.EqualTo(2));
        Assert.That(drifting.DriftCoefficients.Count, Is.EqualTo(2));
        Assert.That(drifting.DriftCoefficients[0], Is.EqualTo(drift[0]).Within(0.3), "the first covariate's drift");
        Assert.That(drifting.DriftCoefficients[1], Is.EqualTo(drift[1]).Within(0.3), "the second covariate's drift");
        Assert.That(MaxInteriorError(drifting, TrueIrt), Is.LessThan(1.0), "the curve is the run's");
        double spread = Spread(anchors.Select(a => drifting.ToIrt(a.Item1).Value - drifting.Expected(a.Item2, a.Item3, a.Item1).Value));
        double fixedSpread = Spread(anchors.Select(a => fixedCoefficients.ToIrt(a.Item1).Value - fixedCoefficients.Expected(a.Item2, a.Item3).Value));
        Assert.That(spread, Is.LessThan(0.7), "left with the noise alone");
        Assert.That(fixedSpread, Is.GreaterThan(1.0), "coefficients that cannot drift leave the drift behind");
        foreach (double minutes in new[] { 8.0, 20, 32 })
        {
            var covariates = new[] { 1.0, -1.0 };
            var predicted = new Irt(TrueIrt(minutes) - DriftingShift(truth, drift, covariates, minutes));
            Assert.That(drifting.Expected(predicted, covariates, new RtMinutes(minutes)).Value, Is.EqualTo(TrueIrt(minutes)).Within(0.3), $"at {minutes} min");
        }
    }

    /// <summary>
    /// A covariate whose mean is not zero (as a length factor's never is) makes its drift column carry a part that depends on
    /// time alone. The curve must take that part, and the drift coefficients must still come out unbiased. These are the
    /// review's cases on #1646: before the time-only column, m = 5 gave drift {0.40, -0.15} for a true {2, 1.5}.
    /// </summary>
    [TestCase(5.0, 1.0, 3.0, -2.0, 2.0, 1.5)]
    [TestCase(0.3, 0.05, 60.0, -40.0, 40.0, 30.0)]
    public void DriftIsUnbiasedWhenACovariateIsNotCentred(double mean, double sd, double coefficient1, double coefficient2, double drift1, double drift2)
    {
        double[] truth = { coefficient1, coefficient2 }, drift = { drift1, drift2 };
        var anchors = DriftingAnchors(truth, drift, 3000, noiseSd: 0.5, covariateMean: mean, covariateSd: sd);

        var model = IrtCalibration.FitWithCovariates(anchors, drift: true);

        // The generator's position spans 1 to 40 min; the fit's spans its anchors' 1st to 99th percentiles, about 2% less,
        // which scales a fitted drift by as much: hence 3% of the drift, or 0.6, whichever is larger
        static double Tolerance(double d) => Math.Max(0.6, 0.03 * Math.Abs(d));
        Assert.That(model.DriftCoefficients[0], Is.EqualTo(drift1).Within(Tolerance(drift1)), "the first covariate's drift");
        Assert.That(model.DriftCoefficients[1], Is.EqualTo(drift2).Within(Tolerance(drift2)), "the second covariate's drift");
        Assert.That(MaxInteriorError(model, TrueIrt), Is.LessThan(1.0), "the curve is the run's");
        double spread = Spread(anchors.Select(a => model.ToIrt(a.Item1).Value - model.Expected(a.Item2, a.Item3, a.Item1).Value));
        Assert.That(spread, Is.LessThan(0.7), "left with the noise alone");
    }

    [Test]
    public void DriftWithNoFiniteTimeIsRefusedAsFitRefusesIt()
    {
        var anchors = DriftingAnchors(new[] { 3.0 }, new[] { 2.0 }, 500, noiseSd: 0.5)
            .Select(a => (new RtMinutes(double.NaN), a.Item2, a.Item3)).ToList();
        Assert.Throws<ArgumentException>(() => IrtCalibration.FitWithCovariates(anchors, drift: true), "Fit's own refusal, not an index out of range");
    }

    [Test]
    public void AnAnalyteNotYetSeenIsPlacedWhereItWillElute()
    {
        double[] truth = { 3.0, -2.0 }, drift = { 2.0, 1.5 };
        var model = IrtCalibration.FitWithCovariates(DriftingAnchors(truth, drift, 3000, noiseSd: 0.5), drift: true);

        foreach (double minutes in new[] { 5.0, 20, 35 })
        {
            var covariates = new[] { 1.5, 1.0 };
            var predicted = new Irt(TrueIrt(minutes) - DriftingShift(truth, drift, covariates, minutes));
            var expected = model.Expected(predicted, covariates);
            Assert.That(expected.Value, Is.EqualTo(model.Expected(predicted, covariates, new RtMinutes(minutes)).Value).Within(0.2), $"at {minutes} min");
            Assert.That(model.ToRtMinutes(expected).Value, Is.EqualTo(minutes).Within(0.15), $"found at {minutes} min");
        }
    }

    [Test]
    public void WithoutDriftWhereTheAnalyteElutesChangesNothing()
    {
        var anchors = CovariateAnchors(new[] { 4.0, -2.5 }, 2000, noiseSd: 0.5);
        var model = IrtCalibration.FitWithCovariates(anchors);

        Assert.That(model.DriftCoefficients, Is.Empty);
        var covariates = new[] { 1.0, 2.0 };
        foreach (double minutes in new[] { 2.0, 20, 39 })
            Assert.That(model.Expected(new Irt(50), covariates, new RtMinutes(minutes)).Value, Is.EqualTo(model.Expected(new Irt(50), covariates).Value));

        var none = IrtCalibration.FitWithCovariates(Anchors(TrueIrt, 300, noiseSd: 0.5).Select(a => (a.Item1, a.Item2, (IReadOnlyList<double>)Array.Empty<double>())).ToList(), drift: true);
        Assert.That(none.Coefficients, Is.Empty);
        Assert.That(none.DriftCoefficients, Is.Empty);

        var few = IrtCalibration.FitWithCovariates(DriftingAnchors(new[] { 3.0 }, new[] { 2.0 }, IrtCalibration.MinimumCovariateAnchors - 1, noiseSd: 0.5), drift: true);
        Assert.That(few.Coefficients, Is.EqualTo(new[] { 0.0 }));
        Assert.That(few.DriftCoefficients, Is.EqualTo(new[] { 0.0 }));
        Assert.That(few.Expected(new Irt(12.5), new[] { 1.0 }, new RtMinutes(30)).Value, Is.EqualTo(12.5));
    }

    [Test]
    public void TheTimeOfADriftingExpectationIsValidated()
    {
        var model = IrtCalibration.FitWithCovariates(DriftingAnchors(new[] { 3.0 }, new[] { 2.0 }, 500, noiseSd: 0.5), drift: true);

        Assert.Throws<ArgumentException>(() => model.Expected(new Irt(1), new[] { 1.0, 2.0 }, new RtMinutes(10)), "as many covariates as coefficients");
        Assert.Throws<ArgumentNullException>(() => model.Expected(new Irt(1), null!, new RtMinutes(10)));
        Assert.That(double.IsNaN(model.Expected(new Irt(1), new[] { 1.0 }, new RtMinutes(double.NaN)).Value), "a missing time has no expectation");
    }

    /// <summary>1.4826 x the median absolute deviation from the median.</summary>
    private static double Spread(IEnumerable<double> values)
    {
        var v = values.Order().ToArray();
        double median = v[v.Length / 2];
        var deviations = v.Select(x => Math.Abs(x - median)).Order().ToArray();
        return 1.4826 * deviations[deviations.Length / 2];
    }
}
