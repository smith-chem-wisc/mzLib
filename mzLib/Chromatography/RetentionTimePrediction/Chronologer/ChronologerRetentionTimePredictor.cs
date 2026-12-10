using TorchSharp;
using static TorchSharp.torch;
using Omics.SequenceConversion;

namespace Chromatography.RetentionTimePrediction.Chronologer;

/// <summary>
/// Chronologer-based retention time predictor using deep learning.
/// Predicts C18 retention times reported in % ACN.
/// </summary>
public class ChronologerRetentionTimePredictor : RetentionTimePredictor
{
    private static readonly SequenceConversionService ConversionService = SequenceConversionService.Default;
    private static readonly string ChronologerFormatName = ChronologerSequenceFormatSchema.Instance.FormatName;
    private static readonly string MzLibFormatName = MzLibSequenceFormatSchema.Instance.FormatName;
    private static readonly string MassShiftFormatName = MassShiftSequenceFormatSchema.Instance.FormatName;

    private readonly Chronologer _model;
    private readonly object _modelLock = new();
    private bool _disposed;

    protected override int MaxSequenceLength => ChronologerSequenceFormatSchema.MaxSequenceLength;
    public override string PredictorName => "Chronologer";
    public override SeparationType SeparationType => SeparationType.HPLC;

    /// <summary>
    /// Initializes a new Chronologer predictor with custom weights file. Uses default pretrained weights if none provided.
    /// </summary>
    public ChronologerRetentionTimePredictor(
        SequenceConversionHandlingMode sequenceHandlingMode = SequenceConversionHandlingMode.RemoveIncompatibleElements,
        string? weightsPath = null)
        : base(sequenceHandlingMode)
    {
        _model = weightsPath != null
            ? new Chronologer(weightsPath)
            : new Chronologer();
    }

    /// <summary>
    /// A predictor for fine-tuned weights that carry a user-slot map: modifications the published alphabet lacks are
    /// encoded as the slots the weights learned. The default constructor has no slots, so the published model refuses them.
    /// </summary>
    /// <exception cref="ArgumentNullException"><paramref name="userSlots"/> is null.</exception>
    public ChronologerRetentionTimePredictor(SequenceConversionHandlingMode sequenceHandlingMode, string? weightsPath,
        ChronologerUserSlots userSlots)
        : base(sequenceHandlingMode)
    {
        ArgumentNullException.ThrowIfNull(userSlots);
        _model = new Chronologer(weightsPath, evalMode: true, Chronologer.VocabularyFor(userSlots));
        _slotSerializer = new ChronologerSequenceSerializer(lookup: null, userSlots);
    }

    /// <summary>The modification-aware weights shipped beside the published ones, and the slot map they were trained with.</summary>
    internal const string PtmWeightsFile = "Chronologer_PTM_20261210_TorchSharp.dat";
    internal const string PtmSlotsFile = "Chronologer_PTM_20261210.slots.tsv";
    internal const string PtmIrtMapFile = "Chronologer_PTM_20261210.irt_map.tsv";
    internal const string PtmBiognosysIrtMapFile = "Chronologer_PTM_20261210.biognosys_irt_map.tsv";

    /// <summary>
    /// Chronologer fine-tuned for modified peptides: the published weights trained further on about 740,000 peptidoforms
    /// from 159 public deposits (reanalysed by MetaMorpheus), with user slots for modifications the published alphabet
    /// lacks. Those are deamidation (N, Q), carbamylation (N-terminus, K, R), hydroxylation (P, K, N), ammonia loss (N),
    /// citrullination (R), TMTpro (N-terminus, K), and the ubiquitin remnant on K carrying the TMTpro or TMT label
    /// (TMT18-GG, TMT10-GG; mzLib must know those two modifications by name for a sequence to reach their slots).
    /// <para>
    /// On held-out deposits from other labs it predicts every one of those classes, where the published weights refuse
    /// them, and it predicts unmodified peptides as accurately as the published weights. Its error on a modified class
    /// is still larger than on unmodified peptides, from about 1.1 times (oxidation, acetylation) to about 2.5 times
    /// (methylation, phosphorylation, citrullination).
    /// </para>
    /// <para>
    /// GG on K (ubiquitination), unlabelled or labelled, was trained further on enriched ubiquitylomes. On five deposits from
    /// labs it never saw, its error on GG was 0.83 to 0.93 times that on unmodified peptides in the same runs, with GG predicted
    /// 0.06 to 0.25 % acetonitrile early. On one TMTpro deposit acquired by RTS-SPS-MS3 with FAIMS, the typical error was
    /// 1.28 times the unmodified one, with the same large errors and no bias.
    /// </para>
    /// </summary>
    /// <param name="sequenceHandlingMode">What to do with a modification neither the alphabet nor a slot covers.</param>
    public static ChronologerRetentionTimePredictor CreatePtm(
        SequenceConversionHandlingMode sequenceHandlingMode = SequenceConversionHandlingMode.RemoveIncompatibleElements) =>
        new(sequenceHandlingMode, Chronologer.ExtractEmbedded(PtmWeightsFile), ChronologerUserSlots.ParseTsv(Chronologer.ReadEmbeddedText(PtmSlotsFile)));

    /// <summary>
    /// <see cref="CreatePtm"/> on Prosit 2025's iRT scale: its % acetonitrile read through the monotone map shipped with
    /// these weights (fitted against Prosit 2025 40PTM on unmodified peptides), so a spectral library built with it stays
    /// on the iRT scale the rest of the library and the search assume. A retrained model needs its own map.
    /// <para>
    /// Prosit 2025's scale is not the one the Biognosys iRT kit defines: the kit's zero peptide lands near 23 on it and
    /// its 100 near 137. For iRT as the kit defines it, use <see cref="CreatePtmOnBiognosysIrtScale"/>.
    /// </para>
    /// </summary>
    /// <param name="sequenceHandlingMode">What to do with a modification neither the alphabet nor a slot covers.</param>
    public static MappedRetentionTimePredictor CreatePtmOnIrtScale(
        SequenceConversionHandlingMode sequenceHandlingMode = SequenceConversionHandlingMode.RemoveIncompatibleElements)
    {
        var map = MappedRetentionTimePredictor.ParseMapTable(Chronologer.ReadEmbeddedText(PtmIrtMapFile), out string provenance);
        return new MappedRetentionTimePredictor(CreatePtm(sequenceHandlingMode), map, "ChronologerPtm (iRT, mapped onto Prosit 2025)",
            $"weights: {PtmWeightsFile}; map: {PtmIrtMapFile}. {provenance}", ownsInner: true);
    }

    /// <summary>
    /// <see cref="CreatePtm"/> on the iRT scale the Biognosys iRT kit defines: its % acetonitrile through the straight line
    /// shipped with these weights. As a run is put on iRT, the line is fitted on the kit's eleven peptides; on the other
    /// iRT-C18 standards Skyline lists (CiRT, Pierce, RePLiCal and others, 226 peptides the line never saw) it lands within
    /// 2.5 iRT of their values (median), with no systematic offset. A retrained model needs its own line.
    /// <para>
    /// Not <see cref="CreatePtmOnIrtScale"/>: that one is on Prosit 2025's scale, for libraries that mix its times with
    /// Prosit's, and Prosit's scale sits above the kit's (its zero near 23, its 100 near 137).
    /// </para>
    /// </summary>
    /// <param name="sequenceHandlingMode">What to do with a modification neither the alphabet nor a slot covers.</param>
    public static MappedRetentionTimePredictor CreatePtmOnBiognosysIrtScale(
        SequenceConversionHandlingMode sequenceHandlingMode = SequenceConversionHandlingMode.RemoveIncompatibleElements)
    {
        var map = MappedRetentionTimePredictor.ParseMapTable(Chronologer.ReadEmbeddedText(PtmBiognosysIrtMapFile), out string provenance);
        return new MappedRetentionTimePredictor(CreatePtm(sequenceHandlingMode), map, "ChronologerPtm (iRT, on the Biognosys kit's scale)",
            $"weights: {PtmWeightsFile}; map: {PtmBiognosysIrtMapFile}. {provenance}", ownsInner: true);
    }

    /// <summary>The slot-aware serializer of a fine-tuned model; null for the published weights.</summary>
    private readonly ChronologerSequenceSerializer? _slotSerializer;

    /// <summary>
    /// What <see cref="SequenceConversionService.Convert"/> does when no direct converter is registered: parse with the
    /// shared parsers, then serialize, here with this predictor's slot-aware serializer.
    /// </summary>
    private string? ConvertWithSlots(string sequence, string sourceFormat, ConversionWarnings warnings)
    {
        var canonical = ConversionService.Parse(sequence, sourceFormat, warnings, SequenceHandlingMode);
        return canonical is { } parsed ? _slotSerializer!.Serialize(parsed, warnings, SequenceHandlingMode) : null;
    }

    protected override bool ValidateBasicConstraints(IRetentionPredictable peptide, out RetentionTimeFailureReason? failureReason)
    {
        var baseSequence = peptide.BaseSequence;
        if (baseSequence.Any(aa => !CanonicalAminoAcids.Contains(aa)))
        {
            failureReason = RetentionTimeFailureReason.InvalidAminoAcid;
            return false;
        }

        return base.ValidateBasicConstraints(peptide, out failureReason);
    }

    protected override double? PredictCore(IRetentionPredictable peptide, string? formattedSequence = null)
    {
        if (_disposed)
            throw new ObjectDisposedException(nameof(ChronologerRetentionTimePredictor));

        // Get formatted sequence if not provided
        formattedSequence ??= GetFormattedSequence(peptide, out RetentionTimeFailureReason? failureReason);
        if (formattedSequence == null)
            return null;

        // Encode to tensor
        var ids = Encode(formattedSequence);
        if (ids == null)
            return null; // Invalid character

        // Output shape: [1, MaxPepLen+2], dtype int64
        using Tensor sequenceTensor = tensor(ids, dtype: ScalarType.Int64).reshape(1, ChronologerSequenceFormatSchema.EncodedLength);


        // Predict retention time - keep both prediction AND disposal inside lock
        lock (_modelLock)
        {
            // Deterministically dispose every tensor created during inference — including the ~30
            // intermediates allocated inside the model's forward() (residual clones, conv/norm/relu
            // outputs). Without an explicit scope those are reclaimed by the GC finalizer thread, which
            // calls into libtorch's native allocator concurrently with the main thread's allocations and
            // corrupts the native heap (STATUS_HEAP_CORRUPTION, 0xC0000374) once enough predictions have
            // accumulated. The race only surfaces in high-volume runs (e.g. spectral-library builds).
            using var scope = NewDisposeScope();
            using Tensor prediction = _model.Predict(sequenceTensor).cpu();
            return prediction[0].ToDouble();
        }
    }

    /// <summary>
    /// Batched override: formats/encodes the peptides in parallel (CPU) and runs the Chronologer model in
    /// large batched forward passes instead of one locked batch-1 call per peptide. The model is in eval
    /// mode (BatchNorm uses running statistics), so each peptide's prediction is independent of the batch —
    /// results match <see cref="PredictCore"/> to float32 precision (libtorch selects different conv/matmul
    /// kernels at batch size m vs 1, so the two paths are not bit-identical), just far faster for many peptides.
    /// </summary>
    public override IReadOnlyList<(double? PredictedValue, IRetentionPredictable Peptide, RetentionTimeFailureReason? FailureReason)>
        PredictRetentionTimeEquivalents(IEnumerable<IRetentionPredictable> peptides, int maxThreads = 1)
    {
        if (_disposed)
            throw new ObjectDisposedException(nameof(ChronologerRetentionTimePredictor));

        var list = peptides as IReadOnlyList<IRetentionPredictable> ?? peptides.ToList();
        int n = list.Count;
        int encodedLength = ChronologerSequenceFormatSchema.EncodedLength;
        var results = new (double?, IRetentionPredictable, RetentionTimeFailureReason?)[n];
        var encoded = new long[n][];                          // null when the peptide could not be encoded
        var reasons = new RetentionTimeFailureReason?[n];

        // Phase 1 — format + integer-encode each peptide in parallel (pure CPU, no model access).
        System.Threading.Tasks.Parallel.For(0, n,
            new System.Threading.Tasks.ParallelOptions { MaxDegreeOfParallelism = Math.Max(1, maxThreads) }, i =>
        {
            encoded[i] = Encode(list[i], out reasons[i])!;
        });

        var valid = new List<int>(n);
        for (int i = 0; i < n; i++) if (encoded[i] != null) valid.Add(i);

        // Phase 2 — batched model inference. One forward pass per chunk (model lock held once per chunk).
        const int chunkSize = 2048;
        lock (_modelLock)
        {
            using var noGrad = no_grad();
            for (int off = 0; off < valid.Count; off += chunkSize)
            {
                // Deterministically dispose every tensor created during this chunk — including the ~30
                // intermediates allocated inside the model's forward() (residual clones, conv/norm outputs).
                // Without a dispose scope those rely on the GC finalizer thread, which races the main thread's
                // libtorch allocator and corrupts the native heap (0xC0000374) once enough inference has run.
                using var scope = NewDisposeScope();
                int m = Math.Min(chunkSize, valid.Count - off);
                var flat = new long[(long)m * encodedLength];
                for (int j = 0; j < m; j++)
                    Array.Copy(encoded[valid[off + j]], 0, flat, (long)j * encodedLength, encodedLength);

                using Tensor input = tensor(flat, dtype: ScalarType.Int64).reshape(m, encodedLength);
                using Tensor prediction = _model.Predict(input);           // [m, 1]
                double[] preds = prediction.reshape(m).to(ScalarType.Float64).cpu().data<double>().ToArray();
                for (int j = 0; j < m; j++)
                {
                    int i = valid[off + j];
                    results[i] = (preds[j], list[i], null);
                }
            }
        }

        for (int i = 0; i < n; i++)
            if (encoded[i] == null)
                results[i] = ((double?)null, list[i], reasons[i]);

        return results;
    }

    /// <summary>
    /// Validates, formats and encodes one peptide as the model's zero-padded token ids; null, with the reason, when it
    /// cannot. The single path from a peptide to the model's input, shared by both prediction paths and by training.
    /// </summary>
    internal long[]? Encode(IRetentionPredictable peptide, out RetentionTimeFailureReason? failureReason)
    {
        if (!ValidateBasicConstraints(peptide, out failureReason))
            return null;
        string? formatted = GetFormattedSequence(peptide, out RetentionTimeFailureReason? formatReason);
        if (formatted == null)
        {
            failureReason = formatReason ?? RetentionTimeFailureReason.PredictionError;
            return null;
        }
        var ids = Encode(formatted);
        if (ids == null)
            failureReason = RetentionTimeFailureReason.PredictionError;
        return ids;
    }

    /// <summary>A formatted Chronologer sequence as zero-padded token ids; null when it holds a character outside the alphabet.</summary>
    internal static long[]? Encode(string formattedSequence)
    {
        var ids = new long[ChronologerSequenceFormatSchema.EncodedLength]; // zero-padded
        for (int k = 0; k < formattedSequence.Length; k++)
        {
            if (!CodeToInt.TryGetValue(formattedSequence[k], out int v))
                return null;
            ids[k] = v;
        }
        return ids;
    }

    public override string? GetFormattedSequence(IRetentionPredictable peptide, out RetentionTimeFailureReason? failureReason)
    {
        failureReason = null;

        var candidates = new (string? Sequence, string? ForcedFormat)[]
        {
            (peptide.FullSequence, null),
            (peptide.FullSequenceWithMassShifts, MassShiftFormatName),
            (peptide.BaseSequence, MzLibFormatName)
        };

        try
        {
            foreach (var (sequence, forcedFormat) in candidates)
            {
                if (string.IsNullOrWhiteSpace(sequence))
                    continue;

                var attemptWarnings = new ConversionWarnings();

                var sourceFormat = forcedFormat
                    ?? ConversionService.DetectFormat(sequence!)
                    ?? MzLibFormatName;

                var formatted = _slotSerializer is null
                    ? ConversionService.Convert(
                        sequence!,
                        sourceFormat,
                        ChronologerFormatName,
                        attemptWarnings,
                        SequenceHandlingMode)
                    : ConvertWithSlots(sequence!, sourceFormat, attemptWarnings);

                if (formatted != null)
                {
                    return formatted;
                }

                var mappedReason = MapFailureReason(attemptWarnings.FailureReason)
                    ?? (SequenceHandlingMode == SequenceConversionHandlingMode.ReturnNull
                        ? RetentionTimeFailureReason.IncompatibleModifications
                        : null);

                if (SequenceHandlingMode == SequenceConversionHandlingMode.UsePrimarySequence)
                {
                    failureReason = mappedReason;
                    return FormatPrimarySequence(peptide.BaseSequence);
                }

                if (SequenceHandlingMode == SequenceConversionHandlingMode.ReturnNull)
                {
                    failureReason = mappedReason ?? RetentionTimeFailureReason.IncompatibleModifications;
                    return null;
                }

                failureReason ??= mappedReason;
            }
        }
        catch (SequenceConversionException ex)
        {
            HandleConversionException(peptide, ex, ref failureReason);

            if (SequenceHandlingMode == SequenceConversionHandlingMode.UsePrimarySequence)
                return FormatPrimarySequence(peptide.BaseSequence);

            return null;
        }

        failureReason ??= SequenceHandlingMode == SequenceConversionHandlingMode.ReturnNull
            ? RetentionTimeFailureReason.IncompatibleModifications
            : RetentionTimeFailureReason.PredictionError;

        if (SequenceHandlingMode == SequenceConversionHandlingMode.UsePrimarySequence)
        {
            return FormatPrimarySequence(peptide.BaseSequence);
        }

        return null;
    }

    private void HandleConversionException(IRetentionPredictable peptide, SequenceConversionException exception, ref RetentionTimeFailureReason? failureReason)
    {
        failureReason = MapFailureReason(exception.FailureReason);

        if (SequenceHandlingMode == SequenceConversionHandlingMode.ThrowException &&
            exception.FailureReason == ConversionFailureReason.IncompatibleModifications)
        {
            var workingSequence = peptide.FullSequenceWithMassShifts ?? peptide.BaseSequence;
            throw new IncompatibleModificationException(
                peptide.FullSequence,
                workingSequence,
                PredictorName);
        }
    }

    private static string FormatPrimarySequence(string baseSequence)
    {
        return string.Concat(ChronologerSequenceFormatSchema.FreeNTerminus, baseSequence, ChronologerSequenceFormatSchema.CTerminus);
    }

    private static RetentionTimeFailureReason? MapFailureReason(ConversionFailureReason? reason)
    {
        if (!reason.HasValue)
            return null;

        return reason.Value switch
        {
            ConversionFailureReason.IncompatibleModifications => RetentionTimeFailureReason.IncompatibleModifications,
            ConversionFailureReason.InvalidSequence => RetentionTimeFailureReason.EmptySequence,
            _ => RetentionTimeFailureReason.PredictionError
        };
    }

    #region Sequence Encoding 

    // Chronologer alphabet
    // 20 canonical (1..20) + 17 modified (21..37) + 7 N/C states (38..44) + 10 user slots (45..54)
    private static readonly char[] Residues = (
        "ACDEFGHIKLMNPQRSTVWY" +     // 1-20: canonical amino acids
        "cmdestyabunopqrxz" +         // 21-37: modified residues
        "-^()&*_" +                   // 38-44: N/C terminus states
        "0123456789" +                // 45-54: user-defined slots
        "fghijklvw"                   // 55-63: more user slots, for weights of the extended vocabulary (ChronologerUserSlots)
    ).ToCharArray();

    /// <summary>The token id of a Chronologer code character.</summary>
    internal static int TokenOf(char code) => CodeToInt[code];

    private static readonly Dictionary<char, int> CodeToInt =
        Residues.Select((c, i) => (c, i + 1)).ToDictionary(t => t.c, t => t.Item2);

    #endregion

    /// <summary>
    /// Releases the underlying Chronologer TorchSharp model. Overrides the base
    /// <see cref="RetentionTimePredictor.Dispose"/> so that virtual dispatch reaches
    /// this implementation even when the caller holds a base-class or
    /// <see cref="IDisposable"/> reference. Safe to call multiple times.
    /// </summary>
    public override void Dispose()
    {
        if (_disposed)
            return;

        _disposed = true;
        _model?.Dispose();
    }
}