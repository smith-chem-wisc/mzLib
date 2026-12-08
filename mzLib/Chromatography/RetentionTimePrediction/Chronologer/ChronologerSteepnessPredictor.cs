using Omics.SequenceConversion;

namespace Chromatography.RetentionTimePrediction.Chronologer;

/// <summary>
/// A peptide's covariates for a run calibration fitted with them (mzLib's IrtCalibration.FitWithCovariates): its length
/// factor, then a Chronologer's factors for it, such as the iRT project's steepness factors. A model trained on long
/// gradients misses a steeper one by an amount that grows with the peptide's sensitivity to steepness (about 1/S in
/// linear solvent-strength theory, S growing with size), which a run's calibration can fit, one coefficient per covariate.
/// </summary>
/// <remarks>
/// <para>
/// The covariates are [<see cref="LengthFactor"/>, factor 1 .. factor <see cref="LatentFactors"/>]. The length factor is
/// analytic, so every peptide has it; the factors come from a Chronologer with that many outputs, trained with
/// <see cref="ChronologerTrainer.FineTuneVectors"/>.
/// </para>
/// <para>
/// Peptides are encoded as a <see cref="ChronologerRetentionTimePredictor"/> encodes them (with the slot map, if given), so
/// a peptide the encoder refuses has no covariates and carries the reason. Not thread-safe; the caller disposes it.
/// </para>
/// </remarks>
public sealed class ChronologerSteepnessPredictor : IDisposable
{
    // Encoding does not depend on the weights: the published ones serve, in the vocabulary the slot map needs
    private readonly ChronologerRetentionTimePredictor _encoder;
    private readonly Chronologer _model;
    private bool _disposed;

    /// <param name="weightsPath">Weights of a Chronologer with <paramref name="latentFactors"/> outputs.</param>
    /// <param name="latentFactors">The model's outputs: the factors after the length factor.</param>
    /// <param name="userSlots">The slot map the weights were trained with, if any.</param>
    /// <param name="sequenceHandlingMode">What to do with a modification neither the alphabet nor a slot covers.</param>
    /// <exception cref="ArgumentNullException"><paramref name="weightsPath"/> is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="latentFactors"/> is less than 1.</exception>
    public ChronologerSteepnessPredictor(string weightsPath, int latentFactors, ChronologerUserSlots? userSlots = null,
        SequenceConversionHandlingMode sequenceHandlingMode = SequenceConversionHandlingMode.ReturnNull,
        IReadOnlySet<(string LabelClass, string PeptidoformClass)>? appliesTo = null)
    {
        ArgumentNullException.ThrowIfNull(weightsPath);
        if (latentFactors < 1)
            throw new ArgumentOutOfRangeException(nameof(latentFactors), latentFactors, "A steepness model has at least one factor.");
        LatentFactors = latentFactors;
        _encoder = userSlots is null
            ? new ChronologerRetentionTimePredictor(sequenceHandlingMode)
            : new ChronologerRetentionTimePredictor(sequenceHandlingMode, null, userSlots);
        _model = new Chronologer(weightsPath, evalMode: true, Chronologer.VocabularyFor(userSlots), latentFactors);
    }

    /// <summary>The steepness weights shipped beside ChronologerPtm's: two factors, trained with its slot map.</summary>
    internal const string PtmWeightsFile = "Chronologer_PTM_steepness_20261207_TorchSharp.dat";

    /// <summary>
    /// The steepness model that goes with <see cref="ChronologerRetentionTimePredictor.CreatePtm"/>: two factors, from
    /// ChronologerPtm's backbone with a new two-output layer, trained on the per-peptide steepness factors learned from the
    /// iRT project's training runs (peptidoforms seen in at least 5 runs). It encodes as ChronologerPtm does, with its slot
    /// map, so it gives covariates wherever ChronologerPtm predicts and refuses what it refuses.
    /// </summary>
    /// <remarks>
    /// With these covariates and drift (<see cref="RetentionTimeCalibration.IrtCalibration.FitWithCovariates"/>), a run's
    /// calibration of ChronologerPtm's % acetonitrile came to 0.90 and 0.97 of Prosit 2025's unmodified spread on 30- and
    /// 60-minute gradients (PXD022589's HF-X series), from 1.22 and 1.15 with a plain calibration, and improved held-out DDA
    /// runs of every gradient length (iRT project, D22).
    /// </remarks>
    /// <param name="sequenceHandlingMode">What to do with a modification neither the alphabet nor a slot covers; the
    /// default is ChronologerPtm's, so the two refuse the same peptides.</param>
    public static ChronologerSteepnessPredictor CreatePtm(
        SequenceConversionHandlingMode sequenceHandlingMode = SequenceConversionHandlingMode.RemoveIncompatibleElements) =>
        new(Chronologer.ExtractEmbedded(PtmWeightsFile), latentFactors: 2,
            ChronologerUserSlots.ParseTsv(Chronologer.ReadEmbeddedText(ChronologerRetentionTimePredictor.PtmSlotsFile)), sequenceHandlingMode);

    /// <summary>The factors the model predicts, after the length factor.</summary>
    public int LatentFactors { get; }

    /// <summary>
    /// The length factor, L^-0.44 for a peptide of L residues: solvent-strength theory's 1/S, as S grows about as
    /// M^0.44.
    /// </summary>
    /// <exception cref="ArgumentNullException"><paramref name="baseSequence"/> is null.</exception>
    /// <exception cref="ArgumentException"><paramref name="baseSequence"/> is empty.</exception>
    public static double LengthFactor(string baseSequence)
    {
        ArgumentNullException.ThrowIfNull(baseSequence);
        if (baseSequence.Length == 0)
            throw new ArgumentException("A peptide has at least one residue.", nameof(baseSequence));
        return Math.Pow(baseSequence.Length, -0.44);
    }

    /// <summary>
    /// Each peptide's covariates, in input order: [length factor, factors...], or null with the reason when the peptide
    /// cannot be encoded.
    /// </summary>
    /// <exception cref="ArgumentNullException"><paramref name="peptides"/> is null.</exception>
    /// <exception cref="ObjectDisposedException">The predictor is disposed.</exception>
    public IReadOnlyList<(IReadOnlyList<double>? Covariates, IRetentionPredictable Peptide, RetentionTimeFailureReason? FailureReason)> PredictCovariates(
        IEnumerable<IRetentionPredictable> peptides)
    {
        ObjectDisposedException.ThrowIf(_disposed, this);
        ArgumentNullException.ThrowIfNull(peptides);
        var list = peptides.ToList();
        var results = new (IReadOnlyList<double>? Covariates, IRetentionPredictable Peptide, RetentionTimeFailureReason? FailureReason)[list.Count];
        var tokens = new List<long[]>(list.Count);
        var encodedAt = new List<int>(list.Count);
        for (int i = 0; i < list.Count; i++)
        {
            var encoded = _encoder.Encode(list[i], out var reason);
            if (encoded is null)
                results[i] = (null, list[i], reason ?? RetentionTimeFailureReason.PredictionError);
            else
            {
                tokens.Add(encoded);
                encodedAt.Add(i);
            }
        }
        var factors = ChronologerTrainer.PredictVectorsWith(_model, tokens);
        for (int k = 0; k < encodedAt.Count; k++)
        {
            int i = encodedAt[k];
            var covariates = new double[LatentFactors + 1];
            covariates[0] = LengthFactor(list[i].BaseSequence);
            Array.Copy(factors[k], 0, covariates, 1, LatentFactors);
            results[i] = (covariates, list[i], null);
        }
        return results;
    }

    public void Dispose()
    {
        if (_disposed)
            return;
        _disposed = true;
        _model.Dispose();
        _encoder.Dispose();
    }
}
