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
/// It is deliberately not called a Chronologer, and it is not an <see cref="IRetentionTimePredictor"/>: it predicts no
/// retention time. The weights behind the factors are a fine-tune of Chronologer's backbone carrying an output layer of
/// their own, published separately (see <c>THIRD-PARTY-NOTICES.md</c>). The published Chronologer, which
/// <see cref="ChronologerRetentionTimePredictor"/> serves, is unchanged by any of this and is held to the values its own
/// code predicts by <c>Test/RetentionTimePrediction/ChronologerPublishedReferenceTests.cs</c>.
/// </para>
/// <para>
/// Peptides are encoded as a <see cref="ChronologerRetentionTimePredictor"/> encodes them (with the slot map, if given), so
/// a peptide the encoder refuses has no covariates and carries the reason. Not thread-safe; the caller disposes it.
/// </para>
/// <para>
/// A model can be switched on for some classes only (<see cref="PeptidoformClasses"/>): unmodified peptides always have
/// covariates, and a modification class only when the switch names it. "Always" means in every label class, including one
/// the switch has no rows for: the shipped table was measured on unlabelled, TMT and TMTpro peptides, so an unmodified
/// iTRAQ or DiLeu peptide has covariates no test split checked. A peptide of a class switched off has none, with
/// <see cref="RetentionTimeFailureReason.NotApplicable"/>, and a consumer calibrates it as it would without the model: with
/// a plain <see cref="RetentionTimeCalibration.IrtCalibration.Fit"/> of the same run.
/// </para>
/// </remarks>
public sealed class PeptideSteepnessPredictor : IDisposable
{
    // Encoding does not depend on the weights: the published ones serve, in the vocabulary the slot map needs
    private readonly ChronologerRetentionTimePredictor _encoder;
    private readonly Chronologer _model;
    private readonly IReadOnlySet<(string LabelClass, string PeptidoformClass)>? _appliesTo;
    private bool _disposed;

    /// <param name="weightsPath">Weights of a Chronologer with <paramref name="latentFactors"/> outputs.</param>
    /// <param name="latentFactors">The model's outputs: the factors after the length factor.</param>
    /// <param name="userSlots">The slot map the weights were trained with, if any.</param>
    /// <param name="sequenceHandlingMode">What to do with a modification neither the alphabet nor a slot covers.</param>
    /// <param name="appliesTo">The (label class, modification class) pairs the model is switched on for, as
    /// <see cref="PeptidoformClasses"/> names them; unmodified peptides always. Null: every class.</param>
    /// <exception cref="ArgumentNullException"><paramref name="weightsPath"/> is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="latentFactors"/> is less than 1.</exception>
    public PeptideSteepnessPredictor(string weightsPath, int latentFactors, ChronologerUserSlots? userSlots = null,
        SequenceConversionHandlingMode sequenceHandlingMode = SequenceConversionHandlingMode.ReturnNull,
        IReadOnlySet<(string LabelClass, string PeptidoformClass)>? appliesTo = null)
        : this(weightsPath ?? throw new ArgumentNullException(nameof(weightsPath)), Chronologer.PublishedWeightsFile, latentFactors,
            userSlots, sequenceHandlingMode, appliesTo)
    {
    }

    /// <summary>A model from a file, or, when <paramref name="weightsPath"/> is null, from weights embedded in this assembly.</summary>
    private PeptideSteepnessPredictor(string? weightsPath, string embeddedWeights, int latentFactors, ChronologerUserSlots? userSlots,
        SequenceConversionHandlingMode sequenceHandlingMode, IReadOnlySet<(string LabelClass, string PeptidoformClass)>? appliesTo)
    {
        if (latentFactors < 1)
            throw new ArgumentOutOfRangeException(nameof(latentFactors), latentFactors, "A steepness model has at least one factor.");
        LatentFactors = latentFactors;
        _appliesTo = appliesTo;
        _encoder = userSlots is null
            ? new ChronologerRetentionTimePredictor(sequenceHandlingMode)
            : new ChronologerRetentionTimePredictor(sequenceHandlingMode, null, userSlots);
        _model = new Chronologer(weightsPath, evalMode: true, Chronologer.VocabularyFor(userSlots), embeddedWeights, outputs: latentFactors);
    }

    /// <summary>The steepness weights shipped beside ChronologerPtm's: two factors.</summary>
    internal const string PtmWeightsFile = "Chronologer_PTM_steepness_r4_20261207_TorchSharp.dat";

    /// <summary>
    /// The slot map <see cref="PtmWeightsFile"/> was trained with, embedded beside it. It is ChronologerPtm's of the round
    /// these weights came from, and deliberately not <see cref="ChronologerRetentionTimePredictor.PtmSlotsFile"/>, which has
    /// gained slots since: a token this map does not hold indexes an embedding row these weights never trained.
    /// </summary>
    internal const string PtmSlotsFile = "Chronologer_PTM_steepness_r4_20261207.slots.tsv";

    /// <summary>The classes the shipped steepness weights are switched on for.</summary>
    internal const string PtmAppliesFile = "Chronologer_PTM_steepness_r4_20261207.applies.tsv";

    /// <summary>
    /// The steepness model that goes with <see cref="ChronologerRetentionTimePredictor.CreatePtm"/>: two factors, from
    /// ChronologerPtm's backbone with a new two-output layer, trained on how each peptide's residual changes from run to
    /// run in the iRT project's training runs (every label and modification class; each peptide's constant offset kept out,
    /// so the factors are steepness alone). It encodes with the slot map those weights were trained with
    /// (<see cref="PtmSlotsFile"/>), so a modification they never learned leaves a peptide without covariates rather than
    /// reading an untrained token. It is switched on for unmodified peptides and for the modification classes its test
    /// split showed it did not widen (an embedded table); every other class has no covariates
    /// (<see cref="RetentionTimeFailureReason.NotApplicable"/>).
    /// </summary>
    /// <remarks>
    /// With these covariates and drift (<see cref="RetentionTimeCalibration.IrtCalibration.FitWithCovariates"/>), a run's
    /// calibration of ChronologerPtm's % acetonitrile came to 0.87 and 0.98 of Prosit 2025's unmodified spread on 30- and
    /// 60-minute gradients (PXD022589's HF-X series), from 1.26 and 1.19 with a plain calibration, and was better than the
    /// plain calibration in 660 of 663 held-out DDA runs of every gradient length (iRT project, D22 round 4, D25, measured
    /// with the ChronologerPtm weights shipped beside them).
    /// </remarks>
    /// <param name="sequenceHandlingMode">What to do with a modification neither the alphabet nor
    /// <see cref="PtmSlotsFile"/> covers. The default refuses it, which is what the switch table was measured with and
    /// what a consumer handles already: no covariates means the plain
    /// <see cref="RetentionTimeCalibration.IrtCalibration.Fit"/> of the same run. Removing it instead would hand back the
    /// covariates of a peptide that is not the one asked about.</param>
    public static PeptideSteepnessPredictor CreatePtm(
        SequenceConversionHandlingMode sequenceHandlingMode = SequenceConversionHandlingMode.ReturnNull) =>
        new(null, PtmWeightsFile, latentFactors: 2,
            ChronologerUserSlots.ParseTsv(Chronologer.ReadEmbeddedText(PtmSlotsFile)), sequenceHandlingMode,
            ParseAppliesTable(Chronologer.ReadEmbeddedText(PtmAppliesFile)));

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
            else if (!AppliesTo(list[i].FullSequence))
                results[i] = (null, list[i], RetentionTimeFailureReason.NotApplicable);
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

    /// <summary>Whether the switch names this peptide's class; unmodified peptides, and every class without a switch, always.</summary>
    private bool AppliesTo(string fullSequence)
    {
        if (_appliesTo is null)
            return true;
        string peptidoformClass = PeptidoformClasses.PeptidoformClassOf(fullSequence);
        return peptidoformClass == PeptidoformClasses.Unmodified
               || _appliesTo.Contains((PeptidoformClasses.LabelClassOf(fullSequence), peptidoformClass));
    }

    /// <summary>
    /// A switch table: tab-separated, with columns label_class, peptidoform_class and applies (yes or no), lines starting
    /// with '#' ignored. Returns the pairs switched on.
    /// </summary>
    /// <exception cref="ArgumentNullException"><paramref name="tsv"/> is null.</exception>
    /// <exception cref="FormatException">A column is missing.</exception>
    public static IReadOnlySet<(string LabelClass, string PeptidoformClass)> ParseAppliesTable(string tsv)
    {
        ArgumentNullException.ThrowIfNull(tsv);
        var lines = tsv.Split('\n').Select(l => l.TrimEnd('\r')).Where(l => l.Length > 0 && !l.StartsWith('#')).ToList();
        var header = lines.Count > 0 ? lines[0].Split('\t') : Array.Empty<string>();
        int label = Array.IndexOf(header, "label_class"), cls = Array.IndexOf(header, "peptidoform_class"), applies = Array.IndexOf(header, "applies");
        if (label < 0 || cls < 0 || applies < 0)
            throw new FormatException("A switch table needs the columns label_class, peptidoform_class and applies.");
        var on = new HashSet<(string, string)>();
        foreach (var fields in lines.Skip(1).Select(l => l.Split('\t')))
            if (fields.Length > Math.Max(label, Math.Max(cls, applies)) && fields[applies].Trim().Equals("yes", StringComparison.OrdinalIgnoreCase))
                on.Add((fields[label], fields[cls]));
        return on;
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
