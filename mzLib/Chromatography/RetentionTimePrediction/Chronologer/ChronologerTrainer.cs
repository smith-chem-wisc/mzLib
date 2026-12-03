using TorchSharp;
using static TorchSharp.torch;

namespace Chromatography.RetentionTimePrediction.Chronologer;

/// <summary>One peptide and the retention time it should be predicted at, in Chronologer's units (% acetonitrile).</summary>
public sealed record ChronologerTrainingExample(IRetentionPredictable Peptide, double TargetPercentAcetonitrile);

/// <param name="Epochs">Passes over the examples.</param>
/// <param name="BatchSize">Examples per optimizer step.</param>
/// <param name="LearningRate">Adam's step size.</param>
/// <param name="Seed">Fixes the shuffling and libtorch's random state, so the same input gives the same weights.</param>
/// <param name="OutlierQuantile">
/// Each epoch, examples whose current error lies beyond this quantile of all errors are left out of the loss, as
/// Chronologer's authors masked likely wrong identifications. 1 keeps every example.
/// </param>
/// <param name="FrozenParameterPrefixes">Parameters whose names start with one of these are not trained (for example "seq_embed").</param>
/// <param name="Threads">libtorch's intra-op threads.</param>
public sealed record ChronologerTrainingOptions(
    int Epochs = 10,
    int BatchSize = 256,
    double LearningRate = 1e-4,
    int Seed = 20261203,
    double OutlierQuantile = 0.99,
    IReadOnlyList<string>? FrozenParameterPrefixes = null,
    int Threads = 8);

/// <summary>What training did: examples used and refused, each epoch's mean absolute error, and where the weights went.</summary>
public sealed record ChronologerTrainingResult(int Examples, int Refused, IReadOnlyList<double> EpochMeanAbsoluteError, string WeightsPath);

/// <summary>
/// Fine-tunes Chronologer's weights on peptides with known retention times, starting from the published weights or a
/// given file, and saves the result where <see cref="ChronologerRetentionTimePredictor"/> can load it. The loss is the mean
/// absolute error (Chronologer's Laplace loss at a fixed scale).
/// </summary>
public static class ChronologerTrainer
{
    /// <summary>Fine-tunes on <paramref name="examples"/> and writes the weights to <paramref name="outputWeightsPath"/>.</summary>
    /// <exception cref="ArgumentNullException">An argument is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException">An option is out of range.</exception>
    /// <exception cref="ArgumentException">No example can be encoded.</exception>
    public static ChronologerTrainingResult FineTune(IReadOnlyList<ChronologerTrainingExample> examples, string outputWeightsPath,
        ChronologerTrainingOptions? options = null, string? startWeightsPath = null) =>
        throw new NotImplementedException();

    /// <summary>Fine-tunes on examples already encoded as token ids (see <see cref="ChronologerRetentionTimePredictor.Encode(string)"/>).</summary>
    internal static ChronologerTrainingResult FineTune(IReadOnlyList<(long[] Tokens, double Target)> encoded, int refused,
        string outputWeightsPath, ChronologerTrainingOptions options, string? startWeightsPath) =>
        throw new NotImplementedException();

    /// <summary>Batched predictions for encoded peptides from the published weights or a given file.</summary>
    internal static double[] Predict(IReadOnlyList<long[]> tokens, string? weightsPath) =>
        throw new NotImplementedException();
}
