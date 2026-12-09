using MathNet.Numerics.Statistics;
using MzLibUtil;

namespace Chromatography.RetentionTimeCalibration;

/// <summary>The shape of a run-minutes to iRT calibration.</summary>
public enum IrtCalibrationKind
{
    /// <summary>A straight line, fitted robustly.</summary>
    Linear,

    /// <summary>A robust locally weighted regression (Cleveland 1979), for runs whose gradient bends.</summary>
    Lowess,
}

/// <param name="Kind">Straight line or LOWESS curve.</param>
/// <param name="MinimumAnchors">Fewer anchors than this are refused rather than fitted.</param>
/// <param name="Bandwidth">LOWESS only: the fraction of anchors in each local fit, in (0, 1].</param>
/// <param name="Knots">LOWESS only: how many points along the run the curve is evaluated at.</param>
/// <param name="RobustnessIterations">Rounds of downweighting anchors with large residuals.</param>
/// <param name="MinimumBinShare">
/// The anchors' time span is cut into <see cref="IrtCalibration.DensityBins"/> equal stretches, and anchors in a stretch holding
/// fewer than this share of the busiest stretch's anchors are set aside: the curve is extrapolated there from where the
/// anchors are. A handful of wrong identifications where nothing elutes otherwise bend it (PXD022589: 20% of precursors
/// lost). Anchors spread thinly but evenly are all kept. 0 keeps every anchor.
/// </param>
public sealed record IrtCalibrationOptions(
    IrtCalibrationKind Kind = IrtCalibrationKind.Lowess,
    int MinimumAnchors = 20,
    double Bandwidth = 0.3,
    int Knots = 100,
    int RobustnessIterations = 3,
    double MinimumBinShare = 0.05);

/// <summary>
/// Fits one run's retention times onto a library's iRT scale from anchors: the observed apex RT, in minutes, of
/// confidently identified precursors paired with their library iRT. Anchors from a first pass include wrong
/// identifications, so the fit is robust. It starts from per-bin medians and then applies Tukey bisquare reweighting.
/// </summary>
public static class IrtCalibration
{
    private const int StartingBins = 20;

    /// <summary>Equal stretches of the anchors' time span over which <see cref="IrtCalibrationOptions.MinimumBinShare"/> is judged.</summary>
    public const int DensityBins = 20;

    /// <summary>
    /// With fewer anchors, <see cref="FitWithCovariates"/> fits no coefficients (they are zero) and the curve is the plain
    /// fit: as MetaMorpheus's DIA composition model, which also fits a run's anchors on peptide terms.
    /// </summary>
    public const int MinimumCovariateAnchors = 200;

    /// <summary>Rounds of fitting the curve and the coefficients in turn.</summary>
    private const int CovariateRounds = 3;

    /// <summary>
    /// Fits a run's calibration together with covariates of each anchor: the curve's iRT at an anchor's time is the
    /// anchor's iRT plus <see cref="IrtCalibrationModel.Coefficients"/> times its covariates. For a predicted iRT whose error
    /// depends, run by run, on properties of the peptide: a model trained on long gradients misses a steeper one by an
    /// amount that grows with the peptide's sensitivity to steepness, which differs from peptide to peptide.
    /// </summary>
    /// <remarks>
    /// <para>
    /// The curve and the coefficients are fitted in turn (backfitting): the curve onto iRT plus the current shift
    /// (<see cref="Fit"/>, robust as ever), then the coefficients by least squares of the curve's residuals on the
    /// covariates, with an intercept the curve absorbs, refitted without anchors beyond 3 robust SDs, twice. Fitting them
    /// together matters: fitted only on the residuals of a plain fit, the curve has already bent to take part of the
    /// covariates' effect.
    /// </para>
    /// <para>
    /// With <paramref name="drift"/>, each coefficient may also change linearly along the run
    /// (<see cref="IrtCalibrationModel.DriftCoefficients"/>): the shift is (coefficient + drift coefficient x position)
    /// times the covariate, the position running from -1 at the anchors' 1st percentile of time to +1 at their 99th
    /// (held there beyond). A predictor trained on one gradient can miss another by an amount that grows or shrinks
    /// along it; on the iRT project's test runs this mattered most on gradients of 150 minutes and more.
    /// </para>
    /// <para>
    /// Without covariates (all of length 0) this is <see cref="Fit"/>. With fewer than <see cref="MinimumCovariateAnchors"/>
    /// anchors the coefficients (and drift coefficients) are zero.
    /// </para>
    /// </remarks>
    /// <param name="anchors">Each anchor's observed time, predicted iRT and covariates.</param>
    /// <param name="options">The curve's options, as for <see cref="Fit"/>.</param>
    /// <param name="drift">Whether each coefficient may change linearly along the run.</param>
    /// <exception cref="ArgumentNullException"><paramref name="anchors"/>, or an anchor's covariates, is null.</exception>
    /// <exception cref="ArgumentException">
    /// Covariates of differing lengths or not finite, or anything <see cref="Fit"/> refuses.
    /// </exception>
    public static IrtCalibrationModel FitWithCovariates(IReadOnlyList<(RtMinutes Rt, Irt Irt, IReadOnlyList<double> Covariates)> anchors,
        IrtCalibrationOptions? options = null, bool drift = false)
    {
        ArgumentNullException.ThrowIfNull(anchors);
        int count = anchors.Count == 0 ? 0 : anchors[0].Covariates?.Count ?? throw new ArgumentNullException(nameof(anchors), "An anchor's covariates are null.");
        foreach (var anchor in anchors)
        {
            if (anchor.Covariates is null)
                throw new ArgumentNullException(nameof(anchors), "An anchor's covariates are null.");
            if (anchor.Covariates.Count != count)
                throw new ArgumentException($"Every anchor needs {count} covariates; one has {anchor.Covariates.Count}.", nameof(anchors));
            if (anchor.Covariates.Any(c => !double.IsFinite(c)))
                throw new ArgumentException("Every covariate must be finite.", nameof(anchors));
        }
        var plain = anchors.Select(a => (a.Rt, a.Irt)).ToList();
        if (count == 0)
            return Fit(plain, options);
        if (anchors.Count < MinimumCovariateAnchors)
            return Fit(plain, options) with { Coefficients = new double[count], DriftCoefficients = drift ? new double[count] : Array.Empty<double>() };
        // Fit validates the anchors (finite times among them) before the drift block reads their times
        IrtCalibrationModel model = Fit(plain, options);

        // With drift, each covariate is fitted twice: as given, and times the anchor's position along the run. The position
        // itself joins the design too, as a time-only column the curve absorbs, as it absorbs the intercept: a covariate x
        // with a mean m that is not zero (a length factor is always positive) makes x times the position carry m times the
        // position, which depends on time alone, and without that column the drift coefficients and the curve share it
        // between them, and the drift comes out biased. The shift uses the covariates' coefficients only.
        double middle = 0, halfWidth = 1;
        if (drift)
        {
            var times = anchors.Select(a => a.Rt.Value).Order().ToArray();
            double first = times[(int)(0.01 * (times.Length - 1))], last = times[(int)(0.99 * (times.Length - 1))];
            middle = (first + last) / 2;
            halfWidth = Math.Max((last - first) / 2, 1e-9);
        }
        var fitted = drift
            ? anchors.Select(a =>
            {
                double position = IrtCalibrationModel.Position(a.Rt.Value, middle, halfWidth);
                return (a.Rt, a.Irt, (IReadOnlyList<double>)a.Covariates.Concat(a.Covariates.Select(c => c * position)).Append(position).ToArray());
            }).ToList()
            : anchors;
        int width = drift ? 2 * count : count;
        int design = drift ? width + 1 : width;

        var coefficients = new double[width];
        for (int round = 0; round < CovariateRounds; round++)
        {
            var current = model;
            coefficients = CovariateCoefficients(fitted, a => current.ToIrt(a.Rt).Value - a.Irt.Value, design)[..width];
            var shifted = coefficients;
            model = Fit(fitted.Select(a => (a.Rt, new Irt(a.Irt.Value + Shift(shifted, a.Covariates)))).ToList(), options);
        }
        return model with
        {
            Coefficients = coefficients[..count],
            DriftCoefficients = drift ? coefficients[count..] : Array.Empty<double>(),
            DriftMiddle = middle,
            DriftHalfWidth = halfWidth,
        };
    }

    /// <summary>The coefficients of covariates times shift, by least squares with an intercept, refitted twice without
    /// anchors beyond 3 robust SDs (1.4826 x the median absolute deviation) of the fit before.</summary>
    private static double[] CovariateCoefficients(IReadOnlyList<(RtMinutes Rt, Irt Irt, IReadOnlyList<double> Covariates)> anchors,
        Func<(RtMinutes Rt, Irt Irt, IReadOnlyList<double> Covariates), double> residual, int count)
    {
        var rows = anchors.Select(a => (X: a.Covariates, Y: residual(a))).Where(r => double.IsFinite(r.Y)).ToList();
        double[] solution = LeastSquares(rows, count);
        for (int pass = 0; pass < 2; pass++)
        {
            var fitted = solution;
            var left = rows.Select(r => r.Y - fitted[0] - Shift(fitted.Skip(1).ToArray(), r.X)).ToArray();
            double median = left.Median();
            double scale = 1.4826 * left.Select(v => Math.Abs(v - median)).Median();
            if (!(scale > 0))
                break;
            var kept = rows.Where((_, i) => Math.Abs(left[i] - median) <= 3 * scale).ToList();
            if (kept.Count <= count + 1)
                break;
            solution = LeastSquares(kept, count);
        }
        return solution.Skip(1).ToArray();
    }

    /// <summary>Intercept then coefficients, by the normal equations (a vanishing ridge keeps a degenerate column solvable).</summary>
    private static double[] LeastSquares(List<(IReadOnlyList<double> X, double Y)> rows, int count)
    {
        int n = count + 1;
        var xtx = new double[n, n];
        var xty = new double[n];
        var x = new double[n];
        foreach (var (covariates, y) in rows)
        {
            x[0] = 1;
            for (int k = 0; k < count; k++)
                x[k + 1] = covariates[k];
            for (int i = 0; i < n; i++)
            {
                xty[i] += x[i] * y;
                for (int j = 0; j < n; j++)
                    xtx[i, j] += x[i] * x[j];
            }
        }
        for (int i = 0; i < n; i++)
            xtx[i, i] += 1e-9 * (1 + xtx[i, i]);
        return MathNet.Numerics.LinearAlgebra.Matrix<double>.Build.DenseOfArray(xtx)
            .Solve(MathNet.Numerics.LinearAlgebra.Vector<double>.Build.DenseOfArray(xty)).ToArray();
    }

    private static double Shift(IReadOnlyList<double> coefficients, IReadOnlyList<double> covariates)
    {
        double sum = 0;
        for (int k = 0; k < coefficients.Count; k++)
            sum += coefficients[k] * covariates[k];
        return sum;
    }

    /// <exception cref="ArgumentNullException"><paramref name="anchors"/> is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException">An option is out of range.</exception>
    /// <exception cref="ArgumentException">
    /// Too few anchors, a non-finite value, anchors that span no time, or a fit that does not increase with time.
    /// </exception>
    public static IrtCalibrationModel Fit(IReadOnlyList<(RtMinutes Rt, Irt Irt)> anchors, IrtCalibrationOptions? options = null)
    {
        ArgumentNullException.ThrowIfNull(anchors);
        options ??= new IrtCalibrationOptions();
        ValidateOptions(options);
        if (anchors.Count < options.MinimumAnchors)
            throw new ArgumentException($"Calibration needs at least {options.MinimumAnchors} anchors; got {anchors.Count}.", nameof(anchors));
        if (anchors.Any(a => !double.IsFinite(a.Rt.Value) || !double.IsFinite(a.Irt.Value)))
            throw new ArgumentException("Every anchor's retention time and iRT must be finite.", nameof(anchors));

        var sorted = Dense(anchors.OrderBy(a => a.Rt.Value).ThenBy(a => a.Irt.Value).ToArray(), options);
        double[] x = sorted.Select(a => a.Rt.Value).ToArray();
        double[] y = sorted.Select(a => a.Irt.Value).ToArray();
        if (x[^1] <= x[0])
            throw new ArgumentException("The anchors span no time, so no calibration can be fitted.", nameof(anchors));

        // Robust start: residuals from per-bin medians decide the first weights
        double[] weights = BisquareWeights(Residuals(x, y, BinnedMedianCurve(x, y)));

        IrtCalibrationModel model = options.Kind == IrtCalibrationKind.Linear
            ? FitLinear(x, y, weights, options.RobustnessIterations)
            : FitLowess(x, y, weights, options);

        return model with { ResidualSd = InlierSd(Residuals(x, y, model)), AnchorCount = sorted.Length };
    }

    /// <summary>
    /// The anchors outside sparse stretches of their time span (see <see cref="IrtCalibrationOptions.MinimumBinShare"/>). If
    /// fewer than <see cref="IrtCalibrationOptions.MinimumAnchors"/> would remain, or those left would span no time, all are kept.
    /// </summary>
    private static (RtMinutes Rt, Irt Irt)[] Dense((RtMinutes Rt, Irt Irt)[] sorted, IrtCalibrationOptions options)
    {
        double first = sorted[0].Rt.Value, span = sorted[^1].Rt.Value - first;
        if (options.MinimumBinShare <= 0 || !(span > 0))
            return sorted;
        int Bin(double rt) => Math.Min(DensityBins - 1, (int)((rt - first) / span * DensityBins));
        var counts = new int[DensityBins];
        foreach (var anchor in sorted)
            counts[Bin(anchor.Rt.Value)]++;
        double floor = options.MinimumBinShare * counts.Max();
        var dense = sorted.Where(a => counts[Bin(a.Rt.Value)] >= floor).ToArray();
        return dense.Length >= options.MinimumAnchors && dense[^1].Rt.Value > dense[0].Rt.Value ? dense : sorted;
    }

    /// <summary>
    /// The straight line through two stated points, for a search's first pass before any anchors exist (for example, the
    /// library's iRT range laid over the run's gradient). It has measured nothing, so its ResidualSd is NaN.
    /// </summary>
    /// <exception cref="ArgumentException">The points share a retention time, or iRT does not increase between them.</exception>
    public static IrtCalibrationModel Line((RtMinutes Rt, Irt Irt) first, (RtMinutes Rt, Irt Irt) second)
    {
        double run = second.Rt.Value - first.Rt.Value;
        if (!(run != 0) || !double.IsFinite(run))
            throw new ArgumentException("The two points must be at different, finite retention times.");
        double slope = (second.Irt.Value - first.Irt.Value) / run;
        double intercept = first.Irt.Value - slope * first.Rt.Value;
        var ordered = new[] { first.Rt.Value, second.Rt.Value }.Order().ToArray();
        return LineModel(ordered, intercept, slope) with { ResidualSd = double.NaN, AnchorCount = 0 };
    }

    private static IrtCalibrationModel FitLinear(double[] x, double[] y, double[] weights, int iterations)
    {
        var (intercept, slope) = WeightedLine(x, y, weights, 0, x.Length);
        for (int iteration = 0; iteration < iterations; iteration++)
        {
            var line = LineModel(x, intercept, slope);
            weights = BisquareWeights(Residuals(x, y, line));
            (intercept, slope) = WeightedLine(x, y, weights, 0, x.Length);
        }
        return LineModel(x, intercept, slope);
    }

    private static IrtCalibrationModel FitLowess(double[] x, double[] y, double[] weights, IrtCalibrationOptions options)
    {
        int neighbours = Math.Clamp((int)Math.Ceiling(options.Bandwidth * x.Length), 3, x.Length);
        double[] knotRt = Enumerable.Range(0, options.Knots)
            .Select(k => x[0] + (x[^1] - x[0]) * k / (options.Knots - 1)).ToArray();

        IrtCalibrationModel model = LocalFits(x, y, weights, knotRt, neighbours);
        for (int iteration = 0; iteration < options.RobustnessIterations; iteration++)
        {
            weights = BisquareWeights(Residuals(x, y, model));
            model = LocalFits(x, y, weights, knotRt, neighbours);
        }
        return model;
    }

    /// <summary>A local weighted line at each knot, with tricube distance weights, made strictly increasing.</summary>
    private static IrtCalibrationModel LocalFits(double[] x, double[] y, double[] robustness, double[] knotRt, int neighbours)
    {
        var knotIrt = new double[knotRt.Length];
        double firstSlope = 0, lastSlope = 0;
        var local = new double[x.Length];
        for (int k = 0; k < knotRt.Length; k++)
        {
            // The neighbours nearest this knot form a contiguous run of the sorted anchors
            int lo = LowerBound(x, knotRt[k]), hi = lo;
            while (hi - lo < neighbours)
            {
                if (lo > 0 && (hi >= x.Length || knotRt[k] - x[lo - 1] <= x[hi] - knotRt[k])) lo--;
                else hi++;
            }
            double reach = Math.Max(knotRt[k] - x[lo], x[hi - 1] - knotRt[k]) * 1.0001 + 1e-12;
            for (int i = lo; i < hi; i++)
            {
                double u = Math.Abs(x[i] - knotRt[k]) / reach;
                double tricube = Math.Pow(1 - u * u * u, 3);
                local[i] = tricube * robustness[i];
            }
            var (intercept, slope) = WeightedLine(x, y, local, lo, hi);
            knotIrt[k] = intercept + slope * knotRt[k];
            if (k == 0) firstSlope = slope;
            if (k == knotRt.Length - 1) lastSlope = slope;
            Array.Clear(local, lo, hi - lo);
        }

        MakeStrictlyIncreasing(knotIrt);
        double fallback = (knotIrt[^1] - knotIrt[0]) / (knotRt[^1] - knotRt[0]);
        return new IrtCalibrationModel(IrtCalibrationKind.Lowess, knotRt, knotIrt,
            firstSlope > 0 ? firstSlope : fallback, lastSlope > 0 ? lastSlope : fallback);
    }

    private static IrtCalibrationModel LineModel(double[] x, double intercept, double slope)
    {
        if (!(slope > 0))
            throw new ArgumentException("The anchors' iRT does not increase with retention time, so the map cannot be inverted.");
        double[] knotRt = [x[0], x[^1]];
        return new IrtCalibrationModel(IrtCalibrationKind.Linear, knotRt, knotRt.Select(t => intercept + slope * t).ToArray(), slope, slope);
    }

    /// <summary>Weighted least-squares line over anchors [from, to).</summary>
    private static (double Intercept, double Slope) WeightedLine(double[] x, double[] y, double[] w, int from, int to)
    {
        double sw = 0, sx = 0, sy = 0;
        for (int i = from; i < to; i++) { sw += w[i]; sx += w[i] * x[i]; sy += w[i] * y[i]; }
        if (sw <= 0)
            return (y.Skip(from).Take(to - from).Average(), 0);
        double mx = sx / sw, my = sy / sw, sxx = 0, sxy = 0;
        for (int i = from; i < to; i++) { sxx += w[i] * (x[i] - mx) * (x[i] - mx); sxy += w[i] * (x[i] - mx) * (y[i] - my); }
        double slope = sxx > 0 ? sxy / sxx : 0;
        return (my - slope * mx, slope);
    }

    /// <summary>Medians of iRT within equal-count RT bins, as a piecewise-linear curve: a start that ignores wrong anchors.</summary>
    private static IrtCalibrationModel BinnedMedianCurve(double[] x, double[] y)
    {
        int bins = Math.Min(StartingBins, x.Length / 3);
        var rt = new List<double>();
        var irt = new List<double>();
        for (int b = 0; b < bins; b++)
        {
            int from = b * x.Length / bins, to = (b + 1) * x.Length / bins;
            double binRt = Statistics.Median(x[from..to]);
            if (rt.Count > 0 && binRt <= rt[^1])
                continue;
            rt.Add(binRt);
            irt.Add(Statistics.Median(y[from..to]));
        }
        if (rt.Count < 2)
        {
            rt = [x[0], x[^1]];
            irt = [Statistics.Median(y), Statistics.Median(y) + 1e-9];
        }
        double[] knotIrt = irt.ToArray();
        MakeStrictlyIncreasing(knotIrt);
        double slope = (knotIrt[^1] - knotIrt[0]) / (rt[^1] - rt[0]);
        return new IrtCalibrationModel(IrtCalibrationKind.Linear, rt.ToArray(), knotIrt, slope, slope);
    }

    private static double[] Residuals(double[] x, double[] y, IrtCalibrationModel model) =>
        x.Select((rt, i) => y[i] - model.ToIrt(new RtMinutes(rt)).Value).ToArray();

    /// <summary>Tukey bisquare weights with scale 6 × the median absolute residual (Cleveland's choice for LOWESS).</summary>
    private static double[] BisquareWeights(double[] residuals)
    {
        double scale = 6 * Statistics.Median(residuals.Select(Math.Abs));
        if (!(scale > 0))
            return residuals.Select(r => r == 0 ? 1.0 : 0.0).ToArray();
        return residuals.Select(r => { double u = r / scale; return Math.Abs(u) < 1 ? (1 - u * u) * (1 - u * u) : 0; }).ToArray();
    }

    /// <summary>
    /// The residual SD among anchors that fit: residuals beyond 3 robust SDs are set aside and the SD re-estimated, twice.
    /// A plain MAD would be inflated by wrong identifications.
    /// </summary>
    private static double InlierSd(double[] residuals)
    {
        double sd = 1.4826 * Statistics.Median(residuals.Select(Math.Abs));
        for (int round = 0; round < 2 && sd > 0; round++)
        {
            var inliers = residuals.Where(r => Math.Abs(r) <= 3 * sd).ToArray();
            if (inliers.Length < 2)
                break;
            sd = Math.Sqrt(inliers.Average(r => r * r));
        }
        return sd;
    }

    /// <summary>Isotonic (pool-adjacent-violators) then a tiny tilt on any flat run, so the map is invertible.</summary>
    private static void MakeStrictlyIncreasing(double[] values)
    {
        var blocks = new List<(double Mean, int Count)>();
        foreach (double v in values)
        {
            blocks.Add((v, 1));
            while (blocks.Count > 1 && blocks[^2].Mean >= blocks[^1].Mean)
            {
                var (m2, c2) = blocks[^1];
                var (m1, c1) = blocks[^2];
                blocks.RemoveRange(blocks.Count - 2, 2);
                blocks.Add(((m1 * c1 + m2 * c2) / (c1 + c2), c1 + c2));
            }
        }
        int i = 0;
        foreach (var (mean, count) in blocks)
            for (int j = 0; j < count; j++)
                values[i++] = mean;
        double span = Math.Max(1e-9, Math.Abs(values[^1] - values[0]));
        for (int k = 1; k < values.Length; k++)
            if (values[k] <= values[k - 1])
                values[k] = values[k - 1] + span * 1e-9;
    }

    private static int LowerBound(double[] sorted, double value)
    {
        int lo = 0, hi = sorted.Length;
        while (lo < hi) { int mid = (lo + hi) >>> 1; if (sorted[mid] < value) lo = mid + 1; else hi = mid; }
        return lo;
    }

    private static void ValidateOptions(IrtCalibrationOptions options)
    {
        if (options.MinimumAnchors < 3)
            throw new ArgumentOutOfRangeException(nameof(options), options.MinimumAnchors, "MinimumAnchors must be at least 3.");
        if (!(options.Bandwidth > 0 && options.Bandwidth <= 1))
            throw new ArgumentOutOfRangeException(nameof(options), options.Bandwidth, "Bandwidth must be in (0, 1].");
        if (options.Knots < 3)
            throw new ArgumentOutOfRangeException(nameof(options), options.Knots, "Knots must be at least 3.");
        if (options.RobustnessIterations < 0)
            throw new ArgumentOutOfRangeException(nameof(options), options.RobustnessIterations, "RobustnessIterations cannot be negative.");
        if (!(options.MinimumBinShare >= 0 && options.MinimumBinShare < 1))
            throw new ArgumentOutOfRangeException(nameof(options), options.MinimumBinShare, "MinimumBinShare must be in [0, 1).");
    }
}

/// <summary>
/// One run's calibrated map between retention time in minutes and library iRT. It is strictly increasing, piecewise
/// linear through its knots, and continues linearly beyond the anchors (see <see cref="IsExtrapolated"/>).
/// </summary>
public sealed record IrtCalibrationModel
{
    private readonly double[] _knotRt;
    private readonly double[] _knotIrt;
    private readonly double _slopeBefore;
    private readonly double _slopeAfter;

    internal IrtCalibrationModel(IrtCalibrationKind kind, double[] knotRt, double[] knotIrt, double slopeBefore, double slopeAfter)
    {
        Kind = kind;
        _knotRt = knotRt;
        _knotIrt = knotIrt;
        _slopeBefore = slopeBefore;
        _slopeAfter = slopeAfter;
    }

    public IrtCalibrationKind Kind { get; }

    /// <summary>
    /// Robust residual SD of the anchors about the fit, in iRT units (wrong identifications set aside). After
    /// <see cref="IrtCalibration.FitWithCovariates"/> it is the spread about the expected iRT (the predicted iRT plus the
    /// covariates' shift, at the anchor's time when the coefficients drift), not about the predicted iRT itself: a window
    /// set from it belongs around that expectation.
    /// </summary>
    public double ResidualSd { get; init; }

    /// <summary>
    /// The anchors the fit used. Anchors set aside in near-empty stretches of the run (see
    /// <see cref="IrtCalibrationOptions.MinimumBinShare"/>) are not counted, so this can be fewer than were given.
    /// </summary>
    public int AnchorCount { get; init; }

    /// <summary>
    /// The run's coefficients on the anchors' covariates (<see cref="IrtCalibration.FitWithCovariates"/>): this run's map finds
    /// an analyte at its iRT plus these times its covariates. Empty for a plain fit.
    /// </summary>
    public IReadOnlyList<double> Coefficients { get; init; } = Array.Empty<double>();

    /// <summary>
    /// How each of <see cref="Coefficients"/> changes along the run, when fitted with drift
    /// (<see cref="IrtCalibration.FitWithCovariates"/>): per unit of position, which runs from -1 at the anchors' 1st
    /// percentile of time to +1 at their 99th. Empty for a fit without drift.
    /// </summary>
    public IReadOnlyList<double> DriftCoefficients { get; init; } = Array.Empty<double>();

    /// <summary>The middle of the anchors' 1st-to-99th-percentile time, where a drifting coefficient is itself.</summary>
    internal double DriftMiddle { get; init; }

    /// <summary>Half the anchors' 1st-to-99th-percentile time: a position of 1.</summary>
    internal double DriftHalfWidth { get; init; } = 1;

    /// <summary>A time's position along the run, -1 to +1, held at the ends. A missing time (NaN) has none.</summary>
    internal static double Position(double minutes, double middle, double halfWidth) => Math.Clamp((minutes - middle) / halfWidth, -1, 1);

    /// <summary>
    /// Where this run's map finds an analyte with this iRT and these covariates, eluting at <paramref name="at"/>: for an
    /// observed analyte, its own time. Without drift the time changes nothing, and this is
    /// <see cref="Expected(Irt, IReadOnlyList{double})"/>. With drift, a missing time (NaN) has no expectation (NaN).
    /// </summary>
    /// <exception cref="ArgumentNullException"><paramref name="covariates"/> is null.</exception>
    /// <exception cref="ArgumentException">Not as many covariates as <see cref="Coefficients"/>.</exception>
    public Irt Expected(Irt predicted, IReadOnlyList<double> covariates, RtMinutes at)
    {
        double shift = FixedShift(covariates);
        if (DriftCoefficients.Count > 0)
            shift += DriftShift(covariates, at.Value);
        return new Irt(predicted.Value + shift);
    }

    /// <summary>
    /// Where this run's map finds an analyte with this iRT and these covariates: the iRT plus <see cref="Coefficients"/>
    /// times the covariates. For a plain fit, with no covariates, the iRT itself. With drift, the analyte is taken to
    /// elute where this map finds it (two rounds settle it), for an analyte not yet seen; an observed one is placed by
    /// its own time with <see cref="Expected(Irt, IReadOnlyList{double}, RtMinutes)"/>.
    /// </summary>
    /// <exception cref="ArgumentNullException"><paramref name="covariates"/> is null.</exception>
    /// <exception cref="ArgumentException">Not as many covariates as <see cref="Coefficients"/>.</exception>
    public Irt Expected(Irt predicted, IReadOnlyList<double> covariates)
    {
        double shift = FixedShift(covariates);
        if (DriftCoefficients.Count == 0)
            return new Irt(predicted.Value + shift);
        double total = shift;
        for (int round = 0; round < 2; round++)
            total = shift + DriftShift(covariates, ToRtMinutes(new Irt(predicted.Value + total)).Value);
        return new Irt(predicted.Value + total);
    }

    private double FixedShift(IReadOnlyList<double> covariates)
    {
        ArgumentNullException.ThrowIfNull(covariates);
        if (covariates.Count != Coefficients.Count)
            throw new ArgumentException($"This calibration has {Coefficients.Count} coefficients; got {covariates.Count} covariates.", nameof(covariates));
        double shift = 0;
        for (int k = 0; k < covariates.Count; k++)
            shift += Coefficients[k] * covariates[k];
        return shift;
    }

    private double DriftShift(IReadOnlyList<double> covariates, double minutes)
    {
        double position = Position(minutes, DriftMiddle, DriftHalfWidth), shift = 0;
        for (int k = 0; k < covariates.Count; k++)
            shift += DriftCoefficients[k] * position * covariates[k];
        return shift;
    }

    /// <summary>The earliest retention time among the anchors the fit used; the map is fitted from here.</summary>
    public RtMinutes FirstAnchor => new(_knotRt[0]);

    /// <summary>The latest retention time among the anchors the fit used; the map is fitted up to here.</summary>
    public RtMinutes LastAnchor => new(_knotRt[^1]);

    /// <summary>Maps a run retention time onto iRT. A missing time (NaN) maps to NaN.</summary>
    public Irt ToIrt(RtMinutes retentionTime) => new(Evaluate(_knotRt, _knotIrt, retentionTime.Value, _slopeBefore, _slopeAfter));

    /// <summary>Maps an iRT back onto this run's minutes. A missing time (NaN) maps to NaN.</summary>
    public RtMinutes ToRtMinutes(Irt indexedRetentionTime) =>
        new(Evaluate(_knotIrt, _knotRt, indexedRetentionTime.Value, 1 / _slopeBefore, 1 / _slopeAfter));

    /// <summary>
    /// True outside the anchors' span, where the map is a straight-line continuation rather than fitted.
    /// A missing time (NaN) is never inside the span, so it is extrapolated.
    /// </summary>
    public bool IsExtrapolated(RtMinutes retentionTime) =>
        double.IsNaN(retentionTime.Value) || retentionTime.Value < _knotRt[0] || retentionTime.Value > _knotRt[^1];

    private static double Evaluate(double[] from, double[] to, double value, double slopeBefore, double slopeAfter)
    {
        // NaN fails every comparison below, and Array.BinarySearch sorts it before every knot,
        // which indexed from[-1]. A missing time has no image: return NaN.
        if (double.IsNaN(value))
            return double.NaN;
        if (value <= from[0])
            return to[0] + slopeBefore * (value - from[0]);
        if (value >= from[^1])
            return to[^1] + slopeAfter * (value - from[^1]);
        int hi = Array.BinarySearch(from, value);
        if (hi >= 0)
            return to[hi];
        hi = ~hi;
        int lo = hi - 1;
        double t = (value - from[lo]) / (from[hi] - from[lo]);
        return to[lo] + t * (to[hi] - to[lo]);
    }
}
