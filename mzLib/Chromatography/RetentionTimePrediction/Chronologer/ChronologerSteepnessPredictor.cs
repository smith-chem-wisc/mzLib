using Omics.SequenceConversion;

namespace Chromatography.RetentionTimePrediction.Chronologer;

/// <summary>Stub for the red commit.</summary>
public sealed class ChronologerSteepnessPredictor : IDisposable
{
    public ChronologerSteepnessPredictor(string weightsPath, int latentFactors, ChronologerUserSlots? userSlots = null,
        SequenceConversionHandlingMode sequenceHandlingMode = SequenceConversionHandlingMode.ReturnNull) => throw new NotImplementedException();

    public static double LengthFactor(string baseSequence) => throw new NotImplementedException();

    public IReadOnlyList<(IReadOnlyList<double>? Covariates, IRetentionPredictable Peptide, RetentionTimeFailureReason? FailureReason)> PredictCovariates(
        IEnumerable<IRetentionPredictable> peptides) => throw new NotImplementedException();

    public void Dispose() => throw new NotImplementedException();
}
