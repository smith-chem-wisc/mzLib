using Omics.SequenceConversion;
using TorchSharp;
using static TorchSharp.torch;

namespace Chromatography.RetentionTimePrediction.Chronologer;

/// <summary>One peptide and the retention time it should be predicted at, in Chronologer's units (% acetonitrile).</summary>
public sealed record ChronologerTrainingExample(IRetentionPredictable Peptide, double TargetPercentAcetonitrile);

/// <summary>
/// A peptide and the values a model with several outputs should predict for it, in a fixed order: for example the iRT
/// project's steepness factors (a peptide's sensitivity to gradient steepness, learned from many runs).
/// </summary>
public sealed record ChronologerVectorTrainingExample(IRetentionPredictable Peptide, IReadOnlyList<double> Targets);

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
/// <param name="Device">
/// Where to train: "cpu", or "cuda" (or "cuda:N") on a GPU. CUDA needs the application to reference a CUDA build of
/// libtorch in place of the CPU build mzLib ships. The saved weights load on any device.
/// </param>
public sealed record ChronologerTrainingOptions(
    int Epochs = 10,
    int BatchSize = 256,
    double LearningRate = 1e-4,
    int Seed = 20261203,
    double OutlierQuantile = 0.99,
    IReadOnlyList<string>? FrozenParameterPrefixes = null,
    int Threads = 8,
    string Device = "cpu");

/// <summary>What training did: examples used and refused, each epoch's mean absolute error, and where the weights went.</summary>
public sealed record ChronologerTrainingResult(int Examples, int Refused, IReadOnlyList<double> EpochMeanAbsoluteError, string WeightsPath);

/// <summary>
/// Fine-tunes Chronologer's weights on peptides with known retention times, starting from the published weights or a
/// given file, and saves the result where <see cref="ChronologerRetentionTimePredictor"/> can load it. The loss is the mean
/// absolute error (Chronologer's Laplace loss at a fixed scale).
/// </summary>
public static class ChronologerTrainer
{
    /// <summary>Where <see cref="FineTune(IReadOnlyList{ChronologerTrainingExample}, string, ChronologerTrainingOptions?, string?, ChronologerUserSlots?)"/> saves the slot map of these weights.</summary>
    public static string SlotsPathFor(string weightsPath) => Path.ChangeExtension(weightsPath, ".slots.tsv");

    /// <summary>Fine-tunes on <paramref name="examples"/> and writes the weights to <paramref name="outputWeightsPath"/>.</summary>
    /// <exception cref="ArgumentNullException">An argument is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException">An option is out of range.</exception>
    /// <param name="userSlots">
    /// Tokens for modifications the published alphabet lacks. Examples are encoded with them; from the published weights each
    /// slot starts as its base residue; and the map is saved at <see cref="SlotsPathFor"/>, so a predictor built from the
    /// weights and the map predicts what was learned.
    /// </param>
    /// <exception cref="ArgumentException">No example can be encoded.</exception>
    public static ChronologerTrainingResult FineTune(IReadOnlyList<ChronologerTrainingExample> examples, string outputWeightsPath,
        ChronologerTrainingOptions? options = null, string? startWeightsPath = null, ChronologerUserSlots? userSlots = null)
    {
        ArgumentNullException.ThrowIfNull(examples);
        ArgumentNullException.ThrowIfNull(outputWeightsPath);
        options ??= new ChronologerTrainingOptions();
        ValidateOptions(options);

        // The predictor's own path from a peptide to tokens, so training sees exactly what prediction will
        using var encoder = userSlots is null
            ? new ChronologerRetentionTimePredictor(SequenceConversionHandlingMode.ReturnNull, startWeightsPath)
            : new ChronologerRetentionTimePredictor(SequenceConversionHandlingMode.ReturnNull, startWeightsPath, userSlots);
        var encoded = new List<(long[] Tokens, double Target)>(examples.Count);
        int refused = 0;
        foreach (var example in examples)
        {
            var tokens = encoder.Encode(example.Peptide, out _);
            if (tokens is null || !double.IsFinite(example.TargetPercentAcetonitrile)) { refused++; continue; }
            encoded.Add((tokens, example.TargetPercentAcetonitrile));
        }
        if (encoded.Count == 0)
            throw new ArgumentException("No example could be encoded for Chronologer.", nameof(examples));
        var result = FineTune(encoded, refused, outputWeightsPath, options, startWeightsPath, userSlots);
        // The slots belong with the weights that learned them
        if (userSlots is not null)
            File.WriteAllText(SlotsPathFor(outputWeightsPath), userSlots.ToTsv());
        return result;
    }

    /// <summary>Fine-tunes on examples already encoded as token ids (see <see cref="ChronologerRetentionTimePredictor.Encode(string)"/>).</summary>
    internal static ChronologerTrainingResult FineTune(IReadOnlyList<(long[] Tokens, double Target)> encoded, int refused,
        string outputWeightsPath, ChronologerTrainingOptions options, string? startWeightsPath, ChronologerUserSlots? userSlots = null)
    {
        ArgumentNullException.ThrowIfNull(encoded);
        return FineTuneVectors(encoded.Select(e => (e.Tokens, new[] { e.Target })).ToList(), outputs: 1, refused, outputWeightsPath, options,
            startWeightsPath, userSlots, newOutputLayer: false);
    }

    /// <summary>
    /// Fine-tunes on examples already encoded as token ids, each with <paramref name="outputs"/> targets: an L1 loss over
    /// every output. One output is the retention-time model's case.
    /// </summary>
    internal static ChronologerTrainingResult FineTuneVectors(IReadOnlyList<(long[] Tokens, double[] Targets)> encoded, int outputs, int refused,
        string outputWeightsPath, ChronologerTrainingOptions options, string? startWeightsPath, ChronologerUserSlots? userSlots, bool newOutputLayer)
    {
        ArgumentNullException.ThrowIfNull(encoded);
        ArgumentNullException.ThrowIfNull(outputWeightsPath);
        ValidateOptions(options);
        var device = DeviceOf(options.Device);
        if (encoded.Count == 0)
            throw new ArgumentException("No example to train on.", nameof(encoded));

        torch.set_num_threads(options.Threads);
        torch.manual_seed(options.Seed);
        var random = new Random(options.Seed);
        int n = encoded.Count, length = ChronologerSequenceFormatSchema.EncodedLength;

        using var model = StartModel(startWeightsPath, userSlots, evalMode: false, outputs, newOutputLayer);
        model.to(device); // before the parameters are collected: moving replaces them
        model.train();
        var frozen = options.FrozenParameterPrefixes ?? [];
        var trainable = new List<TorchSharp.Modules.Parameter>();
        foreach (var (name, parameter) in model.named_parameters())
        {
            if (frozen.Any(prefix => name.StartsWith(prefix, StringComparison.Ordinal)))
                parameter.requires_grad = false;
            else
                trainable.Add(parameter);
        }
        if (trainable.Count == 0)
            throw new ArgumentException("Every parameter is frozen; nothing would train.", nameof(options));
        var optimizer = torch.optim.Adam(trainable, options.LearningRate);

        var tokens = encoded.Select(e => e.Tokens).ToArray();
        var targets = encoded.Select(e => e.Targets).ToArray();
        var epochError = new List<double>(options.Epochs);
        for (int epoch = 0; epoch < options.Epochs; epoch++)
        {
            // Leave out examples whose current error is beyond the outlier quantile: likely wrong identifications
            var kept = Enumerable.Range(0, n).ToArray();
            if (options.OutlierQuantile < 1)
            {
                model.eval();
                var current = PredictVectorsWith(model, tokens);
                model.train();
                var error = current.Select((p, i) => p.Zip(targets[i], (a, b) => Math.Abs(a - b)).Average()).ToArray();
                var sorted = error.Order().ToArray();
                double cutoff = sorted[Math.Clamp((int)Math.Ceiling(options.OutlierQuantile * n) - 1, 0, n - 1)];
                kept = kept.Where(i => error[i] <= cutoff).ToArray();
            }
            for (int i = kept.Length - 1; i > 0; i--) // Fisher-Yates, seeded
            {
                int j = random.Next(i + 1);
                (kept[i], kept[j]) = (kept[j], kept[i]);
            }

            double sumAbsolute = 0;
            int counted = 0;
            for (int offset = 0; offset < kept.Length; offset += options.BatchSize)
            {
                int m = Math.Min(options.BatchSize, kept.Length - offset);
                if (m < 2)
                    continue; // batch normalisation cannot train on one example
                using var scope = NewDisposeScope();
                var flat = new long[(long)m * length];
                var target = new float[m * outputs];
                for (int k = 0; k < m; k++)
                {
                    int i = kept[offset + k];
                    Array.Copy(tokens[i], 0, flat, (long)k * length, length);
                    for (int j = 0; j < outputs; j++)
                        target[k * outputs + j] = (float)targets[i][j];
                }
                using var input = tensor(flat, dtype: ScalarType.Int64).reshape(m, length).to(device);
                using var expected = tensor(target).reshape(m, outputs).to(device);
                using var output = model.call(input).reshape(m, outputs);
                using var loss = torch.nn.functional.l1_loss(output, expected);
                optimizer.zero_grad();
                loss.backward();
                optimizer.step();
                sumAbsolute += loss.item<float>() * m;
                counted += m;
            }
            epochError.Add(counted == 0 ? double.NaN : sumAbsolute / counted);
        }

        model.eval();
        model.to(CPU); // the weights load on any device
        string? directory = Path.GetDirectoryName(Path.GetFullPath(outputWeightsPath));
        if (!string.IsNullOrEmpty(directory))
            Directory.CreateDirectory(directory);
        model.save(outputWeightsPath);
        return new ChronologerTrainingResult(n, refused, epochError, outputWeightsPath);
    }

    /// <summary>
    /// The model training starts from: the published weights or a given file, in the vocabulary the slot map needs. From
    /// the published weights, each slot's row starts as its base residue's (the free N-terminus for an N-terminal slot), so
    /// a new modification starts as its unmodified peptide. Weights trained before keep the slots they learned.
    /// </summary>
    internal static Chronologer StartModel(string? startWeightsPath, ChronologerUserSlots? userSlots, bool evalMode, int outputs = 1,
        bool newOutputLayer = false)
    {
        var model = new Chronologer(startWeightsPath, evalMode, Chronologer.VocabularyFor(userSlots), outputs: outputs,
            newOutputLayer: newOutputLayer);
        if (startWeightsPath is null && userSlots is not null)
            foreach (var (_, residue, slot) in userSlots.Entries)
                model.CopyEmbeddingRow(
                    ChronologerRetentionTimePredictor.TokenOf(residue == ChronologerUserSlots.NTerminus ? ChronologerSequenceFormatSchema.FreeNTerminus : residue),
                    ChronologerRetentionTimePredictor.TokenOf(slot));
        return model;
    }

    /// <summary>
    /// Fine-tunes a model that predicts several values per peptide on <paramref name="examples"/>, and writes its weights to
    /// <paramref name="outputWeightsPath"/>. Examples are encoded as for the one-output FineTune.
    /// </summary>
    /// <param name="newOutputLayer">
    /// Start a new output layer, at zero, on the start weights' backbone: true when they predict something else (a
    /// retention time), false to continue a model of the same width.
    /// </param>
    /// <exception cref="ArgumentNullException">An argument is null.</exception>
    /// <exception cref="ArgumentException">
    /// No example, examples of differing widths, a width of 0, or no example that can be encoded.
    /// </exception>
    public static ChronologerTrainingResult FineTuneVectors(IReadOnlyList<ChronologerVectorTrainingExample> examples, string outputWeightsPath,
        ChronologerTrainingOptions? options = null, string? startWeightsPath = null, ChronologerUserSlots? userSlots = null, bool newOutputLayer = true)
    {
        ArgumentNullException.ThrowIfNull(examples);
        ArgumentNullException.ThrowIfNull(outputWeightsPath);
        if (examples.Count == 0)
            throw new ArgumentException("No example to train on.", nameof(examples));
        int outputs = examples[0].Targets?.Count ?? throw new ArgumentException("An example has no targets.", nameof(examples));
        if (outputs == 0)
            throw new ArgumentException("A model predicts at least one value: an example has no targets.", nameof(examples));
        if (examples.Any(e => e.Targets is null || e.Targets.Count != outputs))
            throw new ArgumentException($"Every example needs {outputs} targets.", nameof(examples));
        options ??= new ChronologerTrainingOptions();
        ValidateOptions(options);

        // Encoding does not depend on the weights: the published ones serve, in the vocabulary the slot map needs. The start
        // weights can have another width, which a one-output predictor cannot load.
        using var encoder = userSlots is null
            ? new ChronologerRetentionTimePredictor(SequenceConversionHandlingMode.ReturnNull)
            : new ChronologerRetentionTimePredictor(SequenceConversionHandlingMode.ReturnNull, null, userSlots);
        var encoded = new List<(long[] Tokens, double[] Targets)>(examples.Count);
        int refused = 0;
        foreach (var example in examples)
        {
            var tokens = encoder.Encode(example.Peptide, out _);
            if (tokens is null || example.Targets.Any(t => !double.IsFinite(t))) { refused++; continue; }
            encoded.Add((tokens, example.Targets.ToArray()));
        }
        if (encoded.Count == 0)
            throw new ArgumentException("No example could be encoded for Chronologer.", nameof(examples));
        var result = FineTuneVectors(encoded, outputs, refused, outputWeightsPath, options, startWeightsPath, userSlots, newOutputLayer);
        if (userSlots is not null)
            File.WriteAllText(SlotsPathFor(outputWeightsPath), userSlots.ToTsv());
        return result;
    }

    /// <summary>Batched predictions of a model with <paramref name="outputs"/> values per peptide.</summary>
    internal static double[][] PredictVectors(IReadOnlyList<long[]> tokens, string? weightsPath, int outputs, ChronologerUserSlots? userSlots = null)
    {
        ArgumentNullException.ThrowIfNull(tokens);
        using var model = new Chronologer(weightsPath, evalMode: true, Chronologer.VocabularyFor(userSlots), outputs: outputs);
        return PredictVectorsWith(model, tokens);
    }

    /// <summary>
    /// The model's predictions, every output per peptide, without gradients, on the model's device, in chunks, each in its
    /// own dispose scope (as the predictor does).
    /// </summary>
    internal static double[][] PredictVectorsWith(Chronologer model, IReadOnlyList<long[]> tokens)
    {
        const int chunk = 2048;
        int length = ChronologerSequenceFormatSchema.EncodedLength, outputs = model.Outputs;
        var device = model.parameters().First().device;
        var result = new double[tokens.Count][];
        using var noGrad = torch.no_grad();
        for (int offset = 0; offset < tokens.Count; offset += chunk)
        {
            using var scope = NewDisposeScope();
            int m = Math.Min(chunk, tokens.Count - offset);
            var flat = new long[(long)m * length];
            for (int k = 0; k < m; k++)
                Array.Copy(tokens[offset + k], 0, flat, (long)k * length, length);
            using var input = tensor(flat, dtype: ScalarType.Int64).reshape(m, length).to(device);
            using var output = model.call(input);
            var values = output.reshape(m * outputs).to(ScalarType.Float64).cpu().data<double>().ToArray();
            for (int k = 0; k < m; k++)
                result[offset + k] = values.AsSpan(k * outputs, outputs).ToArray();
        }
        return result;
    }

    /// <summary>Batched predictions for encoded peptides from the published weights or a given file.</summary>
    internal static double[] Predict(IReadOnlyList<long[]> tokens, string? weightsPath, ChronologerUserSlots? userSlots = null)
    {
        ArgumentNullException.ThrowIfNull(tokens);
        using var model = new Chronologer(weightsPath, evalMode: true, Chronologer.VocabularyFor(userSlots));
        return PredictWith(model, tokens);
    }

    /// <summary>
    /// The model's predictions without gradients, on the model's device, in chunks, each in its own dispose scope (as the
    /// predictor does).
    /// </summary>
    internal static double[] PredictWith(Chronologer model, IReadOnlyList<long[]> tokens)
    {
        const int chunk = 2048;
        int length = ChronologerSequenceFormatSchema.EncodedLength;
        var device = model.parameters().First().device;
        var result = new double[tokens.Count];
        using var noGrad = torch.no_grad();
        for (int offset = 0; offset < tokens.Count; offset += chunk)
        {
            using var scope = NewDisposeScope();
            int m = Math.Min(chunk, tokens.Count - offset);
            var flat = new long[(long)m * length];
            for (int k = 0; k < m; k++)
                Array.Copy(tokens[offset + k], 0, flat, (long)k * length, length);
            using var input = tensor(flat, dtype: ScalarType.Int64).reshape(m, length).to(device);
            using var output = model.call(input);
            Array.Copy(output.reshape(m).to(ScalarType.Float64).cpu().data<double>().ToArray(), 0, result, offset, m);
        }
        return result;
    }

    /// <summary>The device the options name: refused when it is not one, or when it is CUDA and this libtorch has none.</summary>
    /// <exception cref="ArgumentException">Not "cpu", "cuda" or "cuda:N".</exception>
    /// <exception cref="InvalidOperationException">CUDA was named, and libtorch has no CUDA.</exception>
    private static Device DeviceOf(string name)
    {
        ArgumentNullException.ThrowIfNull(name, nameof(ChronologerTrainingOptions.Device));
        string device = name.Trim().ToLowerInvariant();
        if (device == "cpu")
            return CPU;
        if (device == "cuda" || device.StartsWith("cuda:", StringComparison.Ordinal) && int.TryParse(device[5..], out int index) && index >= 0)
        {
            if (!torch.cuda.is_available())
                throw new InvalidOperationException($"Device '{name}' needs CUDA, and this libtorch has none. mzLib ships the CPU build; "
                    + "an application that trains on a GPU references a CUDA build of libtorch (such as libtorch-cuda-12.1-win-x64) in its place.");
            return new Device(device);
        }
        throw new ArgumentException($"'{name}' is not a training device: use \"cpu\", \"cuda\" or \"cuda:N\".", "options");
    }

    private static void ValidateOptions(ChronologerTrainingOptions options)
    {
        ArgumentNullException.ThrowIfNull(options);
        if (options.Epochs < 1)
            throw new ArgumentOutOfRangeException(nameof(options), options.Epochs, "Epochs must be at least 1.");
        if (options.BatchSize < 2)
            throw new ArgumentOutOfRangeException(nameof(options), options.BatchSize, "BatchSize must be at least 2 (batch normalisation).");
        if (!(options.LearningRate > 0) || !double.IsFinite(options.LearningRate))
            throw new ArgumentOutOfRangeException(nameof(options), options.LearningRate, "LearningRate must be positive and finite.");
        if (!(options.OutlierQuantile > 0 && options.OutlierQuantile <= 1))
            throw new ArgumentOutOfRangeException(nameof(options), options.OutlierQuantile, "OutlierQuantile must be in (0, 1].");
        if (options.Threads < 1)
            throw new ArgumentOutOfRangeException(nameof(options), options.Threads, "Threads must be at least 1.");
    }
}