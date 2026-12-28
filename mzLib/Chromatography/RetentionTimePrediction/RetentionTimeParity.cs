using Chromatography.RetentionTimeCalibration;
using MzLibUtil;

namespace Chromatography.RetentionTimePrediction;

/// <summary>
/// One peptidoform observed in one run, with one model's predicted iRT for it. The model is anyone's: the parity test
/// reads numbers, not predictors, so Chronologer, a Koina model and a fine-tuned model are scored the same way.
/// </summary>
/// <param name="Peptidoform">The full sequence, modifications and sites included.</param>
/// <param name="BaseSequence">The unmodified sequence; calibration folds are drawn by it.</param>
/// <param name="Run">The run the time was observed in; each run is calibrated on its own.</param>
/// <param name="Deposit">The deposit (for example a ProteomeXchange accession) the run belongs to; resampling is within it.</param>
/// <param name="LabelClass">The label every peptidoform in the comparison shares, such as unlabelled or TMT.</param>
/// <param name="ModificationClass">
/// The class judged against <see cref="RetentionTimeParity.Unmodified"/>, which is the reference of its label class.
/// </param>
/// <param name="ObservedRt">The observed retention time in this run.</param>
/// <param name="PredictedIrt">The model's prediction; null when the model refused the peptidoform.</param>
public sealed record RetentionTimeObservation(
    string Peptidoform,
    string BaseSequence,
    string Run,
    string Deposit,
    string LabelClass,
    string ModificationClass,
    RtMinutes ObservedRt,
    Irt? PredictedIrt);

/// <summary>
/// One observation's prediction error after its run's calibration: observed time mapped onto iRT, minus the predicted
/// iRT. Positive means the peptidoform eluted later than predicted. Null when the model refused it.
/// <see cref="PredictedIrt"/> places it on the gradient, for matching the reference by elution position, and
/// <see cref="CalibrationFold"/> says which of its run's calibrations scored it, for matching the reference by calibration.
/// </summary>
public sealed record RetentionTimeResidual(
    string Peptidoform,
    string Run,
    string Deposit,
    string LabelClass,
    string ModificationClass,
    double? ResidualIrt,
    double? PredictedIrt = null,
    int CalibrationFold = 0);

/// <param name="ParityMargin">The most a class's spread or P90 may exceed the reference's, as a ratio (the upper bound).</param>
/// <param name="BiasMargin">The most a class's bias may differ from the reference's, as a fraction of the reference spread.</param>
/// <param name="NonInferiorityMargin">The most a candidate model's reference spread or P90 may exceed a baseline's.</param>
/// <param name="MinimumPeptidoforms">Fewer compared peptidoforms than this leave a class insufficient, or at partial coverage (below).</param>
/// <param name="MinimumDeposits">Fewer compared deposits than this leave a class insufficient, or at partial coverage (below).</param>
/// <param name="MinimumCoverage">
/// A smaller share of a class's peptidoforms predicted leaves it at partial coverage, if the peptidoforms seen, refused
/// ones included, meet both minimums. If they do not, the class is insufficient whatever the model predicts.
/// </param>
/// <param name="MinimumAnchors">A run with fewer reference anchors than this is not calibrated, so not scored.</param>
/// <param name="CrossFitFolds">Folds over base sequences: each row is scored by a calibration fitted without its fold.</param>
/// <param name="BootstrapResamples">Resamples behind each interval.</param>
/// <param name="IntervalLevel">
/// The two-sided interval's coverage. Its upper end is the bound a verdict uses, so the default 0.90 makes each bound a
/// one-sided 95% limit, the usual convention for an equivalence test (two one-sided tests).
/// </param>
/// <param name="Seed">Fixes the folds and every resample, so the same input always gives the same report.</param>
/// <param name="Calibration">How each run is calibrated; <see cref="IrtCalibration"/>'s defaults when null.</param>
/// <param name="ElutionStrata">
/// Quantile bands of predicted retention (over a label class's unmodified rows) the reference is matched in, as well as
/// by run and calibration: prediction error grows along the gradient, so a class is compared with reference rows that
/// elute where it does. 1 matches by run and calibration alone; rows without a prediction count as one band. A class row
/// with no reference row to match is not compared (<see cref="RetentionTimeParityRow.Matched"/>).
/// </param>
public sealed record RetentionTimeParityOptions(
    double ParityMargin = 1.10,
    double BiasMargin = 0.20,
    double NonInferiorityMargin = 1.05,
    int MinimumPeptidoforms = 1000,
    int MinimumDeposits = 3,
    double MinimumCoverage = 0.95,
    int MinimumAnchors = 50,
    int CrossFitFolds = 5,
    int BootstrapResamples = 2000,
    double IntervalLevel = 0.90,
    int Seed = 20261203,
    IrtCalibrationOptions? Calibration = null,
    int ElutionStrata = 10);

/// <summary>What the parity test concluded for one class.</summary>
public enum ParityVerdict
{
    /// <summary>Every bound held at the upper end of its interval.</summary>
    Pass,

    /// <summary>At least one bound did not hold.</summary>
    Fail,

    /// <summary>Too few peptidoforms or deposits to judge, unless too many refusals are why (<see cref="PartialCoverage"/>); never a pass.</summary>
    Insufficient,

    /// <summary>The model refused too many of the class's peptidoforms to judge; never a pass.</summary>
    PartialCoverage,
}

/// <summary>A point estimate with its bootstrap interval. The interval is NaN when no resampling was done.</summary>
public readonly record struct ParityInterval(double Estimate, double Lower, double Upper);

/// <summary>
/// One modification class judged against the unmodified peptidoforms of its label class, in the same runs. Only the class's
/// matched rows are compared: its counts, bias, spread and P90 are theirs.
/// </summary>
/// <param name="Coverage">The share of the class's distinct peptidoforms the model predicted.</param>
/// <param name="Matched">
/// The share of the class's scored rows that are compared: those with a reference row of the same run, calibration and
/// elution band. The rest say nothing about parity, since nothing shows how well the model does on unmodified peptides there.
/// </param>
public sealed record RetentionTimeParityRow(
    string LabelClass,
    string ModificationClass,
    int Peptidoforms,
    int Deposits,
    int Runs,
    double Coverage,
    double Matched,
    double Bias,
    double Spread,
    double P90,
    double ReferenceBias,
    double ReferenceSpread,
    double ReferenceP90,
    ParityInterval SpreadRatio,
    ParityInterval P90Ratio,
    ParityInterval BiasDifference,
    ParityVerdict Verdict);

/// <summary>A candidate model's error on unmodified peptidoforms against a baseline's, on the same rows.</summary>
public sealed record RetentionTimeNonInferiorityRow(
    string LabelClass,
    int Peptidoforms,
    int Deposits,
    ParityInterval SpreadRatio,
    ParityInterval P90Ratio,
    ParityVerdict Verdict);

/// <summary>Every class's verdict, the runs that could not be calibrated, and the seed that reproduces it.</summary>
public sealed record RetentionTimeParityReport(
    IReadOnlyList<RetentionTimeParityRow> Rows,
    IReadOnlyList<string> UncalibratedRuns,
    int Seed);

/// <summary>
/// Judges whether a retention-time model predicts each modified-peptide class as accurately and precisely as it predicts
/// unmodified peptides in the same runs.
/// <list type="bullet">
/// <item>Each run is calibrated on its own unmodified peptidoforms (<see cref="IrtCalibration"/>). Every peptidoform,
/// modified or not, is scored cross-fitted, by a calibration that never saw its base sequence. So the reference is not
/// flattered by its own fit, nor a class by more anchors than the reference had.</item>
/// <item>A class's bias is its median residual. Its spread is 1.4826 × the median absolute deviation, and its P90 is the
/// 90th percentile of absolute deviation. Both are compared with the reference, weighted as the class is: by run, by which
/// of the run's calibrations scored the row, and by elution position. A class row no reference row matches is left out.</item>
/// <item>Intervals come from a seeded bootstrap of peptidoforms within each deposit. The deposits themselves are held
/// fixed, so a verdict is about the deposits judged (see <see cref="Judge"/>).</item>
/// </list>
/// </summary>
public static class RetentionTimeParity
{
    /// <summary>The modification class that is each label class's reference.</summary>
    public const string Unmodified = "unmodified";

    /// <summary>The factor that makes a median absolute deviation estimate a normal SD.</summary>
    private const double MadScale = 1.4826;

    /// <summary>Calibrates every run and scores every observation; runs with too few anchors are left out.</summary>
    /// <exception cref="ArgumentNullException"><paramref name="observations"/> is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException">An option is out of range.</exception>
    /// <exception cref="ArgumentException">An observed or predicted time is not finite.</exception>
    public static IReadOnlyList<RetentionTimeResidual> Residuals(IReadOnlyList<RetentionTimeObservation> observations,
        RetentionTimeParityOptions? options = null)
    {
        ArgumentNullException.ThrowIfNull(observations);
        options ??= new RetentionTimeParityOptions();
        ValidateOptions(options);
        foreach (var o in observations)
            if (!double.IsFinite(o.ObservedRt.Value) || o.PredictedIrt is { } p && !double.IsFinite(p.Value))
                throw new ArgumentException($"Observed and predicted times must be finite; {o.Peptidoform} in {o.Run} is not.", nameof(observations));

        var residuals = new List<RetentionTimeResidual>(observations.Count);
        foreach (var run in observations.GroupBy(o => (o.LabelClass, o.Deposit, o.Run))
                     .OrderBy(g => g.Key.LabelClass, StringComparer.Ordinal).ThenBy(g => g.Key.Deposit, StringComparer.Ordinal)
                     .ThenBy(g => g.Key.Run, StringComparer.Ordinal))
            residuals.AddRange(ScoreRun(run.ToList(), options));
        return residuals;
    }

    /// <summary>Judges every modification class of every label class from scored residuals.</summary>
    /// <remarks>
    /// Each interval resamples peptidoforms within each deposit and holds the deposits fixed. A pass therefore means parity
    /// on the deposits judged, not on a lab that is not among them: when a class's bias differs from lab to lab, that
    /// spread is not in the interval. Resampling the deposits too would put it there, but with as few as
    /// <see cref="RetentionTimeParityOptions.MinimumDeposits"/> deposits (3 by default) such an interval would rest on a
    /// handful of distinct resamples.
    /// </remarks>
    /// <exception cref="ArgumentNullException"><paramref name="residuals"/> is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException">An option is out of range.</exception>
    public static RetentionTimeParityReport Judge(IReadOnlyList<RetentionTimeResidual> residuals,
        RetentionTimeParityOptions? options = null)
    {
        ArgumentNullException.ThrowIfNull(residuals);
        options ??= new RetentionTimeParityOptions();
        ValidateOptions(options);

        var classes = new List<(string Label, string Modification, List<RetentionTimeResidual> Rows, List<RetentionTimeResidual> Reference,
            double[] Cuts)>();
        foreach (var label in residuals.GroupBy(r => r.LabelClass).OrderBy(g => g.Key, StringComparer.Ordinal))
        {
            var reference = label.Where(r => r.ModificationClass == Unmodified && r.ResidualIrt.HasValue).ToList();
            var cuts = ElutionCuts(reference, options.ElutionStrata);
            foreach (var modification in label.Where(r => r.ModificationClass != Unmodified)
                         .GroupBy(r => r.ModificationClass).OrderBy(g => g.Key, StringComparer.Ordinal))
                classes.Add((label.Key, modification.Key, modification.ToList(), reference, cuts));
        }

        // Each class draws from its own seeded generator, so judging them in parallel gives the same report
        var rows = new RetentionTimeParityRow[classes.Count];
        Parallel.For(0, classes.Count, i => rows[i] = JudgeClass(classes[i].Label, classes[i].Modification, classes[i].Rows,
            classes[i].Reference, classes[i].Cuts, options));
        return new RetentionTimeParityReport(rows, [], options.Seed);
    }

    /// <summary><see cref="Residuals"/> then <see cref="Judge"/>, listing the runs that could not be calibrated.</summary>
    /// <exception cref="ArgumentNullException"><paramref name="observations"/> is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException">An option is out of range.</exception>
    /// <exception cref="ArgumentException">An observed or predicted time is not finite.</exception>
    public static RetentionTimeParityReport Evaluate(IReadOnlyList<RetentionTimeObservation> observations,
        RetentionTimeParityOptions? options = null)
    {
        var residuals = Residuals(observations, options);
        var scored = residuals.Select(r => (r.LabelClass, r.Deposit, r.Run)).ToHashSet();
        var uncalibrated = observations.Select(o => (o.LabelClass, o.Deposit, o.Run)).Distinct()
            .Where(run => !scored.Contains(run)).Select(run => run.Run).Distinct().Order(StringComparer.Ordinal).ToList();
        return Judge(residuals, options) with { UncalibratedRuns = uncalibrated };
    }

    /// <summary>
    /// Whether a candidate model's error on unmodified peptidoforms is no worse than a baseline's, on the rows both
    /// scored, with a paired bootstrap: each resample draws the same peptidoforms for both models.
    /// </summary>
    /// <exception cref="ArgumentNullException">Either list is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException">An option is out of range.</exception>
    public static IReadOnlyList<RetentionTimeNonInferiorityRow> NonInferiority(IReadOnlyList<RetentionTimeResidual> baseline,
        IReadOnlyList<RetentionTimeResidual> candidate, RetentionTimeParityOptions? options = null)
    {
        ArgumentNullException.ThrowIfNull(baseline);
        ArgumentNullException.ThrowIfNull(candidate);
        options ??= new RetentionTimeParityOptions();
        ValidateOptions(options);

        var candidateByRow = candidate.Where(r => r.ModificationClass == Unmodified && r.ResidualIrt.HasValue)
            .GroupBy(r => (r.LabelClass, r.Deposit, r.Run, r.Peptidoform))
            .ToDictionary(g => g.Key, g => g.First().ResidualIrt!.Value);
        var pairs = baseline.Where(r => r.ModificationClass == Unmodified && r.ResidualIrt.HasValue)
            .Select(r => (Row: r, Candidate: candidateByRow.TryGetValue((r.LabelClass, r.Deposit, r.Run, r.Peptidoform), out double c) ? c : (double?)null))
            .Where(p => p.Candidate.HasValue)
            .Select(p => (p.Row, Baseline: p.Row.ResidualIrt!.Value, Candidate: p.Candidate!.Value))
            .ToList();

        var rows = new List<RetentionTimeNonInferiorityRow>();
        foreach (var label in pairs.GroupBy(p => p.Row.LabelClass).OrderBy(g => g.Key, StringComparer.Ordinal))
        {
            var labelPairs = label.ToList();
            int peptidoforms = labelPairs.Select(p => p.Row.Peptidoform).Distinct().Count();
            int deposits = labelPairs.Select(p => p.Row.Deposit).Distinct().Count();
            var (spread, p90) = CompareModels(labelPairs.Select(p => p.Baseline).ToArray(), labelPairs.Select(p => p.Candidate).ToArray());

            if (peptidoforms < options.MinimumPeptidoforms || deposits < options.MinimumDeposits)
            {
                rows.Add(new RetentionTimeNonInferiorityRow(label.Key, peptidoforms, deposits, Unresampled(spread), Unresampled(p90),
                    ParityVerdict.Insufficient));
                continue;
            }

            var groups = labelPairs.GroupBy(p => p.Row.Deposit).OrderBy(g => g.Key, StringComparer.Ordinal)
                .Select(d => d.GroupBy(p => p.Row.Peptidoform).OrderBy(g => g.Key, StringComparer.Ordinal)
                    .Select(g => g.Select(p => (p.Baseline, p.Candidate)).ToArray()).ToArray())
                .ToArray();

            // Both models' rows sorted once, numbered by the same peptidoform groups: one draw of counts per resample (the
            // same generator calls as drawing the rows) weights both, and each is summarized by a scan
            var baselineRows = new SortedRows(groups.Select(d => d.Select(g => g.Select(p => (0, p.Baseline)).ToArray()).ToArray()).ToArray());
            var candidateRows = new SortedRows(groups.Select(d => d.Select(g => g.Select(p => (0, p.Candidate)).ToArray()).ToArray()).ToArray());
            var counts = new int[baselineRows.GroupCount];
            var baselineWeights = new double[baselineRows.Values.Length];
            var candidateWeights = new double[candidateRows.Values.Length];
            var random = new Random(SubSeed(options.Seed, label.Key));
            var spreads = new double[options.BootstrapResamples];
            var p90s = new double[options.BootstrapResamples];
            for (int b = 0; b < options.BootstrapResamples; b++)
            {
                baselineRows.Draw(random, counts);
                for (int i = 0; i < baselineWeights.Length; i++) baselineWeights[i] = counts[baselineRows.Groups[i]];
                for (int i = 0; i < candidateWeights.Length; i++) candidateWeights[i] = counts[candidateRows.Groups[i]];
                var drawnBaseline = SummarizeSorted(baselineRows.Values, baselineWeights);
                var drawnCandidate = SummarizeSorted(candidateRows.Values, candidateWeights);
                spreads[b] = drawnCandidate.Spread / drawnBaseline.Spread;
                p90s[b] = drawnCandidate.P90 / drawnBaseline.P90;
            }

            var spreadInterval = Interval(spread, spreads, options.IntervalLevel);
            var p90Interval = Interval(p90, p90s, options.IntervalLevel);
            bool pass = spreadInterval.Upper <= options.NonInferiorityMargin && p90Interval.Upper <= options.NonInferiorityMargin;
            rows.Add(new RetentionTimeNonInferiorityRow(label.Key, peptidoforms, deposits, spreadInterval, p90Interval,
                pass ? ParityVerdict.Pass : ParityVerdict.Fail));
        }
        return rows;
    }

    /// <summary>
    /// One run's residuals, each by the calibration fitted on the unmodified peptidoforms outside its base sequence's fold.
    /// A run that cannot be calibrated returns nothing.
    /// </summary>
    private static List<RetentionTimeResidual> ScoreRun(List<RetentionTimeObservation> run, RetentionTimeParityOptions options)
    {
        var anchors = run.Where(o => o.ModificationClass == Unmodified && o.PredictedIrt.HasValue).ToList();
        if (anchors.Count < options.MinimumAnchors)
            return [];

        var calibration = options.Calibration ?? new IrtCalibrationOptions();
        var withoutFold = new IrtCalibrationModel[options.CrossFitFolds];
        try
        {
            for (int fold = 0; fold < options.CrossFitFolds; fold++)
                withoutFold[fold] = IrtCalibration.Fit(AnchorPairs(anchors.Where(a => Fold(a.BaseSequence, options) != fold)), calibration);
        }
        catch (ArgumentException e) when (e is not ArgumentOutOfRangeException)
        {
            return []; // too few anchors in a fold, or anchors that do not increase: this run cannot be calibrated
        }

        return run.Select(o =>
        {
            int fold = Fold(o.BaseSequence, options);
            double? residual = null;
            if (o.PredictedIrt is { } predicted)
                residual = withoutFold[fold].ToIrt(o.ObservedRt).Value - predicted.Value;
            return new RetentionTimeResidual(o.Peptidoform, o.Run, o.Deposit, o.LabelClass, o.ModificationClass, residual,
                o.PredictedIrt?.Value, fold);
        }).ToList();
    }

    private static List<(RtMinutes Rt, Irt Irt)> AnchorPairs(IEnumerable<RetentionTimeObservation> anchors) =>
        anchors.Select(a => (a.ObservedRt, a.PredictedIrt!.Value)).ToList();

    /// <summary>
    /// The predicted retention times that split a label class's reference into <paramref name="strata"/> equal-count bands;
    /// none when there is one band or no reference row carries a prediction.
    /// </summary>
    private static double[] ElutionCuts(List<RetentionTimeResidual> reference, int strata)
    {
        var predicted = reference.Where(r => r.PredictedIrt.HasValue).Select(r => r.PredictedIrt!.Value).Order().ToArray();
        if (strata <= 1 || predicted.Length == 0)
            return [];
        return Enumerable.Range(1, strata - 1).Select(k => predicted[(int)((long)predicted.Length * k / strata)]).ToArray();
    }

    /// <summary>The band a predicted time falls in: the number of cuts below it; band 0 without a prediction.</summary>
    private static int ElutionBand(double? predicted, double[] cuts)
    {
        if (!predicted.HasValue || cuts.Length == 0)
            return 0;
        int band = 0;
        while (band < cuts.Length && predicted.Value > cuts[band]) band++;
        return band;
    }

    private static RetentionTimeParityRow JudgeClass(string label, string modification, List<RetentionTimeResidual> all,
        List<RetentionTimeResidual> reference, double[] cuts, RetentionTimeParityOptions options)
    {
        var scored = all.Where(r => r.ResidualIrt.HasValue).ToList();
        // Coverage is over distinct peptidoforms, as MinimumCoverage promises: one seen in 40 runs counts once, as a
        // refused one seen once does
        int seenPeptidoforms = all.Select(r => r.Peptidoform).Distinct().Count();
        double coverage = seenPeptidoforms == 0 ? 0 : scored.Select(r => r.Peptidoform).Distinct().Count() / (double)seenPeptidoforms;
        // Refusals are the reason a class cannot be judged only when the data hold enough of it without them
        bool refusedTooMany = coverage < options.MinimumCoverage && seenPeptidoforms >= options.MinimumPeptidoforms
            && all.Select(r => r.Deposit).Distinct().Count() >= options.MinimumDeposits;

        // Cells (one of a run's calibrations and a band of predicted retention) are numbered so a resample can count them;
        // only reference rows in the class's deposits can carry weight. Matched by run and band alone (contract v1.4), a
        // cell's few reference rows would each count for many, though each was left out of its own calibration and so had
        // fewer neighbours there than the class's rows: in runs of 50 anchors the reference looked 2 to 4% worse than it is
        int bands = cuts.Length + 1;
        var calibrationIndex = new Dictionary<(string Deposit, string Run, int Fold), int>();
        int CellOf(RetentionTimeResidual r)
        {
            var calibration = (r.Deposit, r.Run, r.CalibrationFold);
            if (!calibrationIndex.TryGetValue(calibration, out int i))
                calibrationIndex[calibration] = i = calibrationIndex.Count;
            return i * bands + ElutionBand(r.PredictedIrt, cuts);
        }
        var classDeposits = scored.Select(r => r.Deposit).ToHashSet();
        var referenceGroups = PeptidoformGroups(reference.Where(r => classDeposits.Contains(r.Deposit)), CellOf);
        // A class row whose cell holds no reference row has nothing to be compared with. Left in, it would count for the class
        // and not for the reference: where anchors thin out as error grows, a class at parity would look worse than it is
        var referenceCells = Flatten(referenceGroups).Select(r => r.Run).ToHashSet();
        var compared = scored.Where(r => referenceCells.Contains(CellOf(r))).ToList();
        double matched = scored.Count == 0 ? 0 : compared.Count / (double)scored.Count;
        int peptidoforms = compared.Select(r => r.Peptidoform).Distinct().Count();
        int deposits = compared.Select(r => r.Deposit).Distinct().Count();
        int runCount = compared.Select(r => (r.Deposit, r.Run)).Distinct().Count();
        var classGroups = PeptidoformGroups(compared, CellOf);
        int cells = calibrationIndex.Count * bands;

        var estimate = Compare(Flatten(classGroups), Flatten(referenceGroups), cells);
        if (peptidoforms < options.MinimumPeptidoforms || deposits < options.MinimumDeposits)
            return Row(refusedTooMany ? ParityVerdict.PartialCoverage : ParityVerdict.Insufficient, Unresampled(estimate.SpreadRatio),
                Unresampled(estimate.P90Ratio), Unresampled(estimate.BiasDifference));

        // Each resample draws peptidoforms within deposits, as Compare would see the drawn rows, but as counts over rows
        // sorted once: a scan per resample instead of a copy and two sorts of the whole reference
        var random = new Random(SubSeed(options.Seed, label + "\u0001" + modification));
        var spreadRatios = new double[options.BootstrapResamples];
        var p90Ratios = new double[options.BootstrapResamples];
        var biasDifferences = new double[options.BootstrapResamples];
        var classRows = new SortedRows(classGroups);
        var referenceRows = new SortedRows(referenceGroups);
        var classCounts = new int[classRows.GroupCount];
        var referenceCounts = new int[referenceRows.GroupCount];
        var classPerRun = new double[cells];
        var referencePerRun = new double[cells];
        var classWeights = new double[classRows.Values.Length];
        var referenceWeights = new double[referenceRows.Values.Length];
        for (int b = 0; b < options.BootstrapResamples; b++)
        {
            classRows.Draw(random, classCounts);
            referenceRows.Draw(random, referenceCounts);
            Array.Clear(classPerRun);
            Array.Clear(referencePerRun);
            for (int i = 0; i < referenceWeights.Length; i++)
                referencePerRun[referenceRows.Runs[i]] += referenceCounts[referenceRows.Groups[i]];
            // A resample can draw none of a small cell's reference rows; its class rows are then left out, as in the estimate
            for (int i = 0; i < classWeights.Length; i++)
            {
                int run = classRows.Runs[i];
                classWeights[i] = referencePerRun[run] > 0 ? classCounts[classRows.Groups[i]] : 0;
                classPerRun[run] += classWeights[i];
            }
            for (int i = 0; i < referenceWeights.Length; i++)
            {
                int drawn = referenceCounts[referenceRows.Groups[i]], run = referenceRows.Runs[i];
                referenceWeights[i] = drawn == 0 ? 0 : drawn * classPerRun[run] / referencePerRun[run];
            }
            var drawnClass = SummarizeSorted(classRows.Values, classWeights);
            var drawnReference = SummarizeSorted(referenceRows.Values, referenceWeights);
            spreadRatios[b] = drawnClass.Spread / drawnReference.Spread;
            p90Ratios[b] = drawnClass.P90 / drawnReference.P90;
            biasDifferences[b] = Math.Abs(drawnClass.Bias - drawnReference.Bias);
        }

        var spreadRatio = Interval(estimate.SpreadRatio, spreadRatios, options.IntervalLevel);
        var p90Ratio = Interval(estimate.P90Ratio, p90Ratios, options.IntervalLevel);
        var biasDifference = Interval(estimate.BiasDifference, biasDifferences, options.IntervalLevel);
        ParityVerdict verdict = refusedTooMany ? ParityVerdict.PartialCoverage
            : spreadRatio.Upper <= options.ParityMargin && p90Ratio.Upper <= options.ParityMargin
              && biasDifference.Upper <= options.BiasMargin * estimate.Reference.Spread ? ParityVerdict.Pass
            : ParityVerdict.Fail;
        return Row(verdict, spreadRatio, p90Ratio, biasDifference);

        RetentionTimeParityRow Row(ParityVerdict v, ParityInterval spread, ParityInterval p90, ParityInterval bias) =>
            new(label, modification, peptidoforms, deposits, runCount, coverage, matched,
                estimate.Class.Bias, estimate.Class.Spread, estimate.Class.P90,
                estimate.Reference.Bias, estimate.Reference.Spread, estimate.Reference.P90, spread, p90, bias, v);
    }

    /// <summary>Rows grouped by deposit, then by peptidoform, in ordinal order so a seed always draws the same rows.</summary>
    private static (int Run, double Value)[][][] PeptidoformGroups(IEnumerable<RetentionTimeResidual> rows,
        Func<RetentionTimeResidual, int> runOf) =>
        rows.GroupBy(r => r.Deposit).OrderBy(g => g.Key, StringComparer.Ordinal)
            .Select(d => d.GroupBy(r => r.Peptidoform).OrderBy(g => g.Key, StringComparer.Ordinal)
                .Select(g => g.Select(r => (runOf(r), r.ResidualIrt!.Value)).ToArray()).ToArray())
            .ToArray();

    /// <summary>
    /// A class's or reference's rows sorted by value once, each with its run and its peptidoform group (numbered deposit
    /// by deposit, as <see cref="PeptidoformGroups"/> orders them), so a resample is a count per group.
    /// </summary>
    private sealed class SortedRows
    {
        public readonly double[] Values;
        public readonly int[] Runs;
        public readonly int[] Groups;
        public readonly int GroupCount;
        private readonly (int Offset, int Size)[] _deposits;

        public SortedRows((int Run, double Value)[][][] groups)
        {
            _deposits = new (int, int)[groups.Length];
            var values = new List<double>();
            var runs = new List<int>();
            var members = new List<int>();
            int group = 0;
            for (int d = 0; d < groups.Length; d++)
            {
                _deposits[d] = (group, groups[d].Length);
                foreach (var peptidoform in groups[d])
                {
                    foreach (var (run, value) in peptidoform)
                    {
                        values.Add(value);
                        runs.Add(run);
                        members.Add(group);
                    }
                    group++;
                }
            }
            GroupCount = group;
            Values = values.ToArray();
            var order = Enumerable.Range(0, Values.Length).ToArray();
            Array.Sort((double[])Values.Clone(), order);
            Values = order.Select(i => values[i]).ToArray();
            Runs = order.Select(i => runs[i]).ToArray();
            Groups = order.Select(i => members[i]).ToArray();
        }

        /// <summary>
        /// Within every deposit, draws as many peptidoforms as it has, with replacement. The count applies to all of a
        /// peptidoform's rows.
        /// </summary>
        public void Draw(Random random, int[] counts)
        {
            Array.Clear(counts);
            foreach (var (offset, size) in _deposits)
                for (int k = 0; k < size; k++)
                    counts[offset + random.Next(size)]++;
        }
    }

    private static List<(int Run, double Value)> Flatten((int Run, double Value)[][][] groups) =>
        groups.SelectMany(d => d.SelectMany(g => g)).ToList();

    internal readonly record struct Summary(double Bias, double Spread, double P90);

    private readonly record struct Comparison(Summary Class, Summary Reference, double SpreadRatio, double P90Ratio, double BiasDifference);

    /// <summary>
    /// The class summarized with equal weights; the reference with each run weighted by the class's count in that run,
    /// split over the run's reference rows, so the reference is drawn from the class's runs in the class's proportions.
    /// </summary>
    private static Comparison Compare(List<(int Run, double Value)> classRows, List<(int Run, double Value)> referenceRows, int runs)
    {
        var classPerRun = new int[runs];
        var referencePerRun = new int[runs];
        foreach (var (run, _) in classRows) classPerRun[run]++;
        foreach (var (run, _) in referenceRows) referencePerRun[run]++;

        var classSummary = Summarize(classRows.Select(r => r.Value).ToArray(), Enumerable.Repeat(1.0, classRows.Count).ToArray());
        var referenceSummary = Summarize(referenceRows.Select(r => r.Value).ToArray(),
            referenceRows.Select(r => classPerRun[r.Run] / (double)referencePerRun[r.Run]).ToArray());
        return new Comparison(classSummary, referenceSummary, classSummary.Spread / referenceSummary.Spread,
            classSummary.P90 / referenceSummary.P90, Math.Abs(classSummary.Bias - referenceSummary.Bias));
    }

    /// <summary>The candidate's spread and P90 over the baseline's, on the same rows.</summary>
    private static (double Spread, double P90) CompareModels(double[] baseline, double[] candidate)
    {
        var ones = Enumerable.Repeat(1.0, baseline.Length).ToArray();
        var b = Summarize(baseline, ones);
        var c = Summarize(candidate, ones);
        return (c.Spread / b.Spread, c.P90 / b.P90);
    }

    /// <summary>Weighted median, 1.4826 × weighted median absolute deviation, and weighted 90th percentile of it.</summary>
    internal static Summary Summarize(double[] values, double[] weights)
    {
        var sorted = (double[])values.Clone();
        var w = (double[])weights.Clone();
        Array.Sort(sorted, w);
        double bias = LowerWeightedQuantile(sorted, w, 0.5);
        for (int i = 0; i < sorted.Length; i++)
            sorted[i] = Math.Abs(sorted[i] - bias);
        Array.Sort(sorted, w);
        return new Summary(bias, MadScale * LowerWeightedQuantile(sorted, w, 0.5), LowerWeightedQuantile(sorted, w, 0.9));
    }

    /// <summary><see cref="Summarize"/> of values already sorted ascending, by scanning them.</summary>
    internal static Summary SummarizeSorted(double[] sortedValues, double[] weights)
    {
        double total = 0;
        for (int i = 0; i < weights.Length; i++) total += weights[i];
        if (!(total > 0))
            return new Summary(double.NaN, double.NaN, double.NaN);

        // The weighted median: the first value whose cumulative weight reaches half the total
        double target = 0.5 * total * (1 - 1e-12), cumulative = 0;
        int median = -1;
        for (int i = 0; i < sortedValues.Length; i++)
        {
            if (!(weights[i] > 0)) continue;
            cumulative += weights[i];
            median = i;
            if (cumulative >= target) break;
        }
        double bias = sortedValues[median];

        // Absolute deviations in ascending order, by walking outward from the median on both sides
        double madTarget = 0.5 * total * (1 - 1e-12), p90Target = 0.9 * total * (1 - 1e-12);
        double mad = double.NaN, lastDeviation = double.NaN;
        cumulative = 0;
        int right = median, left = median - 1;
        while (right < sortedValues.Length || left >= 0)
        {
            double rightDeviation = right < sortedValues.Length ? sortedValues[right] - bias : double.PositiveInfinity;
            double leftDeviation = left >= 0 ? bias - sortedValues[left] : double.PositiveInfinity;
            int i;
            double deviation;
            if (rightDeviation <= leftDeviation) { i = right++; deviation = rightDeviation; }
            else { i = left--; deviation = leftDeviation; }
            if (!(weights[i] > 0)) continue;
            cumulative += weights[i];
            lastDeviation = deviation;
            if (double.IsNaN(mad) && cumulative >= madTarget) mad = deviation;
            if (cumulative >= p90Target) return new Summary(bias, MadScale * mad, deviation);
        }
        return new Summary(bias, MadScale * (double.IsNaN(mad) ? lastDeviation : mad), lastDeviation);
    }

    /// <summary>
    /// The smallest value whose cumulative weight reaches <paramref name="probability"/> of the total: deterministic, and
    /// always one of the values. NaN when no value carries weight.
    /// </summary>
    private static double LowerWeightedQuantile(double[] sortedValues, double[] weights, double probability)
    {
        double total = weights.Sum();
        if (!(total > 0))
            return double.NaN;
        double target = probability * total * (1 - 1e-12), cumulative = 0;
        int last = -1;
        for (int i = 0; i < sortedValues.Length; i++)
        {
            if (!(weights[i] > 0))
                continue;
            cumulative += weights[i];
            last = i;
            if (cumulative >= target)
                return sortedValues[i];
        }
        return sortedValues[last];
    }

    /// <summary>The percentile interval of the resamples around the point estimate; an undefined resample counts as infinite.</summary>
    private static ParityInterval Interval(double estimate, double[] resamples, double level)
    {
        var sorted = resamples.Select(r => double.IsNaN(r) ? double.PositiveInfinity : r).Order().ToArray();
        double tail = (1 - level) / 2;
        return new ParityInterval(estimate, sorted[Rank(tail)], sorted[Rank(1 - tail)]);

        int Rank(double p) => Math.Clamp((int)Math.Ceiling(p * sorted.Length) - 1, 0, sorted.Length - 1);
    }

    private static ParityInterval Unresampled(double estimate) => new(estimate, double.NaN, double.NaN);

    /// <summary>The cross-fitting fold of a base sequence: a stable hash, never string.GetHashCode, which differs per process.</summary>
    private static int Fold(string baseSequence, RetentionTimeParityOptions options) =>
        (int)(SeededHash(options.Seed, baseSequence) % (ulong)options.CrossFitFolds);

    /// <summary>A seed for one class, so adding a class never changes another's intervals.</summary>
    private static int SubSeed(int seed, string key) => unchecked((int)SeededHash(seed, key));

    /// <summary><see cref="StableHash"/> of the seed, a field separator, then the text.</summary>
    private static ulong SeededHash(int seed, string text) =>
        StableHash.Mix(StableHash.Append(StableHash.AppendSeparator(
            StableHash.Fnv1a64(seed.ToString(System.Globalization.CultureInfo.InvariantCulture))), text));

    private static void ValidateOptions(RetentionTimeParityOptions options)
    {
        if (!(options.ParityMargin >= 1))
            throw new ArgumentOutOfRangeException(nameof(options), options.ParityMargin, "ParityMargin must be at least 1.");
        if (!(options.BiasMargin >= 0))
            throw new ArgumentOutOfRangeException(nameof(options), options.BiasMargin, "BiasMargin cannot be negative.");
        if (!(options.NonInferiorityMargin >= 1))
            throw new ArgumentOutOfRangeException(nameof(options), options.NonInferiorityMargin, "NonInferiorityMargin must be at least 1.");
        if (options.MinimumPeptidoforms < 1)
            throw new ArgumentOutOfRangeException(nameof(options), options.MinimumPeptidoforms, "MinimumPeptidoforms must be at least 1.");
        if (options.MinimumDeposits < 1)
            throw new ArgumentOutOfRangeException(nameof(options), options.MinimumDeposits, "MinimumDeposits must be at least 1.");
        if (!(options.MinimumCoverage >= 0 && options.MinimumCoverage <= 1))
            throw new ArgumentOutOfRangeException(nameof(options), options.MinimumCoverage, "MinimumCoverage must be in [0, 1].");
        if (options.MinimumAnchors < 3)
            throw new ArgumentOutOfRangeException(nameof(options), options.MinimumAnchors, "MinimumAnchors must be at least 3.");
        if (options.CrossFitFolds < 2)
            throw new ArgumentOutOfRangeException(nameof(options), options.CrossFitFolds, "CrossFitFolds must be at least 2.");
        if (options.ElutionStrata < 1)
            throw new ArgumentOutOfRangeException(nameof(options), options.ElutionStrata, "ElutionStrata must be at least 1.");
        if (options.BootstrapResamples < 1)
            throw new ArgumentOutOfRangeException(nameof(options), options.BootstrapResamples, "BootstrapResamples must be at least 1.");
        if (!(options.IntervalLevel > 0 && options.IntervalLevel < 1))
            throw new ArgumentOutOfRangeException(nameof(options), options.IntervalLevel, "IntervalLevel must be in (0, 1).");
    }
}
