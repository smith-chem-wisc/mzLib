using Chromatography.RetentionTimeCalibration;

namespace Chromatography.RetentionTimePrediction;

/// <summary>Stub for the red commit.</summary>
public sealed class MappedRetentionTimePredictor : IRetentionTimePredictor
{
    public MappedRetentionTimePredictor(IRetentionTimePredictor inner, IrtCalibrationModel map, string predictorName, string provenance, bool ownsInner = false) =>
        throw new NotImplementedException();
    public string PredictorName => throw new NotImplementedException();
    public string Provenance => throw new NotImplementedException();
    public SeparationType SeparationType => throw new NotImplementedException();
    public double? PredictRetentionTimeEquivalent(IRetentionPredictable peptide, out RetentionTimeFailureReason? failureReason) => throw new NotImplementedException();
    public IReadOnlyList<(double? PredictedValue, IRetentionPredictable Peptide, RetentionTimeFailureReason? FailureReason)> PredictRetentionTimeEquivalents(
        IEnumerable<IRetentionPredictable> peptides, int maxThreads = 1) => throw new NotImplementedException();
    public string? GetFormattedSequence(IRetentionPredictable peptide, out RetentionTimeFailureReason? failureReason) => throw new NotImplementedException();
    public void Dispose() => throw new NotImplementedException();
    internal static IrtCalibrationModel ParseMapTable(string text, out string provenance) => throw new NotImplementedException();
}