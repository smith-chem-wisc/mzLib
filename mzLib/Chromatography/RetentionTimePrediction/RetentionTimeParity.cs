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
/// </summary>
public sealed record RetentionTimeResidual(
    string Peptidoform,
    string Run,
    string Deposit,
    string LabelClass,
    string ModificationClass,
    double? ResidualIrt);

/// <param name="ParityMargin">The most a class's spread or P90 may exceed the reference's, as a ratio (the upper bound).</param>
/// <param name="BiasMargin">The most a class's bias may differ from the reference's, as a fraction of the reference spread.</param>
/// <param name="NonInferiorityMargin">The most a candidate model's reference spread or P90 may exceed a baseline's.</param>
/// <param name="MinimumPeptidoforms">Fewer scored peptidoforms than this leave a class insufficient.</param>
/// <param name="MinimumDeposits">Fewer deposits than this leave a class insufficient.</param>
/// <param name="MinimumCoverage">A smaller share of a class's peptidoforms predicted leaves it at partial coverage.</param>
/// <param name="MinimumAnchors">A run with fewer reference anchors than this is not calibrated, so not scored.</param>
/// <param name="CrossFitFolds">Folds over base sequences: each anchor is scored by a calibration fitted without its fold.</param>
/// <param name="BootstrapResamples">Resamples behind each interval.</param>
/// <param name="IntervalLevel">The two-sided interval's coverage; its upper end is the bound a verdict uses.</param>
/// <param name="Seed">Fixes the folds and every resample, so the same input always gives the same report.</param>
/// <param name="Calibration">How each run is calibrated; <see cref="IrtCalibration"/>'s defaults when null.</param>
public sealed record RetentionTimeParityOptions(
    double ParityMargin = 1.10,
    double BiasMargin = 0.10,
    double NonInferiorityMargin = 1.05,
    int MinimumPeptidoforms = 200,
    int MinimumDeposits = 3,
    double MinimumCoverage = 0.95,
    int MinimumAnchors = 50,
    int CrossFitFolds = 5,
    int BootstrapResamples = 2000,
    double IntervalLevel = 0.95,
    int Seed = 20261203,
    IrtCalibrationOptions? Calibration = null);

/// <summary>What the parity test concluded for one class.</summary>
public enum ParityVerdict
{
    /// <summary>Every bound held at the upper end of its interval.</summary>
    Pass,

    /// <summary>At least one bound did not hold.</summary>
    Fail,

    /// <summary>Too few peptidoforms or deposits to judge; never a pass.</summary>
    Insufficient,

    /// <summary>The model refused too many of the class's peptidoforms to judge; never a pass.</summary>
    PartialCoverage,
}

/// <summary>A point estimate with its bootstrap interval. The interval is NaN when no resampling was done.</summary>
public readonly record struct ParityInterval(double Estimate, double Lower, double Upper);

/// <summary>One modification class judged against the unmodified peptidoforms of its label class, in the same runs.</summary>
public sealed record RetentionTimeParityRow(
    string LabelClass,
    string ModificationClass,
    int Peptidoforms,
    int Deposits,
    int Runs,
    double Coverage,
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
/// <item>Each run is calibrated on its own unmodified peptidoforms (<see cref="IrtCalibration"/>). Those anchors are
/// scored cross-fitted, by a calibration that never saw them, so the reference is not flattered by its own fit.</item>
/// <item>A class's bias is its median residual. Its spread is 1.4826 × the median absolute deviation, and its P90 is the
/// 90th percentile of absolute deviation. Both are compared with the reference, weighted run by run as the class is.</item>
/// <item>Intervals come from a seeded bootstrap of peptidoforms within each deposit.</item>
/// </list>
/// </summary>
public static class RetentionTimeParity
{
    /// <summary>The modification class that is each label class's reference.</summary>
    public const string Unmodified = "unmodified";

    /// <summary>Calibrates every run and scores every observation; runs with too few anchors are left out.</summary>
    /// <exception cref="ArgumentNullException"><paramref name="observations"/> is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException">An option is out of range.</exception>
    /// <exception cref="ArgumentException">An observed or predicted time is not finite.</exception>
    public static IReadOnlyList<RetentionTimeResidual> Residuals(IReadOnlyList<RetentionTimeObservation> observations,
        RetentionTimeParityOptions? options = null) =>
        throw new NotImplementedException();

    /// <summary>Judges every modification class of every label class from scored residuals.</summary>
    /// <exception cref="ArgumentNullException"><paramref name="residuals"/> is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException">An option is out of range.</exception>
    public static RetentionTimeParityReport Judge(IReadOnlyList<RetentionTimeResidual> residuals,
        RetentionTimeParityOptions? options = null) =>
        throw new NotImplementedException();

    /// <summary><see cref="Residuals"/> then <see cref="Judge"/>, listing the runs that could not be calibrated.</summary>
    public static RetentionTimeParityReport Evaluate(IReadOnlyList<RetentionTimeObservation> observations,
        RetentionTimeParityOptions? options = null) =>
        throw new NotImplementedException();

    /// <summary>
    /// Whether a candidate model's error on unmodified peptidoforms is no worse than a baseline's, on the rows both
    /// scored, with a paired bootstrap: each resample draws the same peptidoforms for both models.
    /// </summary>
    /// <exception cref="ArgumentNullException">Either list is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException">An option is out of range.</exception>
    public static IReadOnlyList<RetentionTimeNonInferiorityRow> NonInferiority(IReadOnlyList<RetentionTimeResidual> baseline,
        IReadOnlyList<RetentionTimeResidual> candidate, RetentionTimeParityOptions? options = null) =>
        throw new NotImplementedException();
}
