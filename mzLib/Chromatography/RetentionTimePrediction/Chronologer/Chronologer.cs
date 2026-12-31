using System.Reflection;
using TorchSharp;
using TorchSharp.Modules;

namespace Chromatography.RetentionTimePrediction.Chronologer;

/// <summary>
/// Chronologer deep learning model for retention time prediction.
/// Wraps TorchSharp neural network with pre-trained weights from the paper
/// "Deep learning from harmonized peptide libraries enables retention time prediction of diverse post
/// translational modifications" (https://github.com/searlelab/chronologer). 
/// </summary>
internal sealed class Chronologer : torch.nn.Module<torch.Tensor, torch.Tensor>, IDisposable
{
    private bool _disposed;

    /// <summary>
    /// Initializes a new instance of the Chronologer model class with pre-trained weights.
    /// Eval mode is set to true and training mode is set to false by default.
    /// Please use .Predict() for inference, not .forward() directly.
    /// </summary>
    /// <param name="weightsPath">Path to the pre-trained weights file</param>
    /// <param name="evalMode">If true, sets model to evaluation mode (default: true)</param>
    /// <param name="vocabulary">
    /// Token rows of the embedding: <see cref="PublishedVocabulary"/>, or <see cref="ExtendedVocabulary"/> for weights whose
    /// user-slot map goes beyond the ten digits. The published weights load into either: an extended model keeps their 55
    /// rows and appends rows like their untrained slot '0'.
    /// </param>
    /// <param name="embeddedWeights">The embedded weights to load when <paramref name="weightsPath"/> is null.</param>
    /// <param name="outputs">
    /// Values the model predicts per peptide: 1 for a retention time; more for a vector of peptide properties (the iRT
    /// project's steepness factors).
    /// </param>
    /// <param name="newOutputLayer">
    /// Load every weight but the output layer, and start that layer at zero: a model of another width, or for another
    /// target, from a trained backbone (the weights' own output layer is left unread).
    /// </param>
    public Chronologer(string? weightsPath = null, bool evalMode = true, int vocabulary = PublishedVocabulary,
        string embeddedWeights = PublishedWeightsFile, int outputs = 1, bool newOutputLayer = false)
        : base(nameof(Chronologer))
    {
        if (vocabulary is not (PublishedVocabulary or ExtendedVocabulary))
            throw new ArgumentOutOfRangeException(nameof(vocabulary), vocabulary, $"Vocabulary is {PublishedVocabulary} or {ExtendedVocabulary}.");
        if (outputs < 1)
            throw new ArgumentOutOfRangeException(nameof(outputs), outputs, "A model predicts at least one value.");
        seq_embed = torch.nn.Embedding(vocabulary, 64, 0);
        output = torch.nn.Linear(52 * 64, outputs);
        Outputs = outputs;

        RegisterComponents();
        string[] skip = newOutputLayer ? new[] { "output.weight", "output.bias" } : Array.Empty<string>();
        if (weightsPath != null)
            load(weightsPath, strict: true, skip: skip);
        else if (embeddedWeights == PublishedWeightsFile && vocabulary != PublishedVocabulary)
            LoadPublishedIntoExtendedVocabulary(skip);
        else
            LoadEmbedded(embeddedWeights, skip);
        if (newOutputLayer)
            ZeroOutputLayer();

        if (evalMode)
        {
            eval(); // Evaluation mode doesn't update weights
            train(false);
        }
    }

    /// <summary>
    /// Do not use for inferring. Use .Predict() instead. 
    /// Why forward() is not used when predicting outside the training method? 
    /// -> https://stackoverflow.com/questions/58508190/in-pytorch-what-is-the-difference-between-forward-and-an-ordinary-method
    /// </summary>
    public override torch.Tensor forward(torch.Tensor x)
    {
        var input = seq_embed.forward(x).transpose(1, -1);

        // First residual block
        var residual = input.clone();
        input = conv_layer_1.forward(input);
        input = norm_layer_1.forward(input);
        input = relu.forward(input);
        input = conv_layer_2.forward(input);
        input = norm_layer_2.forward(input);
        input = relu.forward(input);
        input = term_block.forward(input);
        input = residual + input;
        input = relu.forward(input);

        // Second residual block
        residual = input.clone();
        input = conv_layer_4.forward(input);
        input = norm_layer_4.forward(input);
        input = relu.forward(input);
        input = conv_layer_5.forward(input);
        input = norm_layer_5.forward(input);
        input = relu.forward(input);
        input = term_block.forward(input);
        input = residual + input;
        input = relu.forward(input);

        // Third residual block
        residual = input.clone();
        input = conv_layer_7.forward(input);
        input = norm_layer_7.forward(input);
        input = term_block.forward(input);
        input = relu.forward(input);
        input = conv_layer_8.forward(input);
        input = norm_layer_8.forward(input);
        input = relu.forward(input);
        input = term_block.forward(input);
        input = residual + input;
        input = relu.forward(input);

        // Output layers
        input = dropout.forward(input);
        input = flatten.forward(input);
        input = output.forward(input);

        return input;
    }

    /// <summary>The published weights, embedded in this assembly.</summary>
    internal const string PublishedWeightsFile = "Chronologer_20220601193755_TorchSharp.dat";

    /// <summary>
    /// A file embedded beside this class, read in place: a copy on disk could collide with another process's.
    /// When the assembly does not embed it, the copy under Resources beside the application.
    /// </summary>
    /// <exception cref="FileNotFoundException">Neither the embedded file nor the copy exists.</exception>
    private static Stream OpenEmbedded(string fileName)
    {
        var info = Assembly.GetExecutingAssembly().GetName();
        var resourceStream = Assembly.GetExecutingAssembly().GetManifestResourceStream($"{info.Name}.RetentionTimePrediction.Chronologer.{fileName}");
        if (resourceStream == null)
        {
            string copy = Path.Combine(AppContext.BaseDirectory, "Resources", fileName);
            if (!File.Exists(copy))
            {
                throw new FileNotFoundException($"Chronologer file {fileName} not found at expected location: {copy}. " +
                    $"Please ensure the resource file is correctly embedded or provide a valid path to the weights file.");
            }
            return File.OpenRead(copy);
        }
        return resourceStream;
    }

    /// <summary>The text of a file embedded beside this class (a slot map that belongs with embedded weights).</summary>
    /// <exception cref="FileNotFoundException">The file is not embedded.</exception>
    internal static string ReadEmbeddedText(string fileName)
    {
        var info = Assembly.GetExecutingAssembly().GetName();
        using var stream = Assembly.GetExecutingAssembly().GetManifestResourceStream($"{info.Name}.RetentionTimePrediction.Chronologer.{fileName}")
            ?? throw new FileNotFoundException($"Chronologer file {fileName} is not embedded in {info.Name}.");
        using var reader = new StreamReader(stream);
        return reader.ReadToEnd();
    }

    /// <summary>
    /// Loads pre-trained weights embedded in this assembly.
    /// </summary>
    /// <param name="skip">Parameters to leave as they are.</param>
    private void LoadEmbedded(string fileName, params string[] skip)
    {
        using var weights = OpenEmbedded(fileName);
        load(weights, strict: true, skip: skip);
    }

    /// <summary>The token rows of the published weights: 54 tokens and padding.</summary>
    internal const int PublishedVocabulary = 55;

    /// <summary>The token rows of weights whose user slots go beyond the ten digits (see ChronologerUserSlots.SlotCharacters).</summary>
    internal const int ExtendedVocabulary = 64;

    /// <summary>The vocabulary weights with this slot map have.</summary>
    internal static int VocabularyFor(Omics.SequenceConversion.ChronologerUserSlots? userSlots) =>
        userSlots?.UsesExtendedSlots == true ? ExtendedVocabulary : PublishedVocabulary;

    /// <summary>
    /// The published weights into an extended model: every parameter but the embedding (and any in <paramref name="skip"/>)
    /// loads as it is; the embedding keeps the published rows, and each appended row starts as the published (untrained)
    /// slot '0'.
    /// </summary>
    private void LoadPublishedIntoExtendedVocabulary(string[] skip)
    {
        LoadEmbedded(PublishedWeightsFile, skip.Append("seq_embed.weight").ToArray());
        using var published = new Chronologer();
        using var noGrad = torch.no_grad();
        var source = published.seq_embed.weight!;
        var target = seq_embed.weight!;
        target.narrow(0, 0, PublishedVocabulary).copy_(source);
        for (int row = PublishedVocabulary; row < target.shape[0]; row++)
            target[row].copy_(source[45]);
    }

    /// <summary>Sets one token's embedding row to another's (a new slot starting as its base residue).</summary>
    internal void CopyEmbeddingRow(long from, long to)
    {
        using var noGrad = torch.no_grad();
        seq_embed.weight![to].copy_(seq_embed.weight![from]);
    }

    /// <summary>
    /// Predicts the retention time of the input peptide sequence. 
    /// The input must be a torch.Tensor of shape (1, 52).
    /// </summary>
    internal torch.Tensor Predict(torch.Tensor input)
    {
        if (_disposed)
            throw new ObjectDisposedException(nameof(Chronologer));

        return call(input);
    }

    // All Modules (shortcut modules are for loading the weights only, not used but required for the weights)
    private Embedding seq_embed;
    private torch.nn.Module<torch.Tensor, torch.Tensor> conv_layer_1 = torch.nn.Conv1d(64, 64, 1, Padding.Same, dilation: 1);
    private torch.nn.Module<torch.Tensor, torch.Tensor> conv_layer_2 = torch.nn.Conv1d(64, 64, 7, Padding.Same, dilation: 1);
    private torch.nn.Module<torch.Tensor, torch.Tensor> conv_layer_3 = torch.nn.Conv1d(64, 64, 1, Padding.Same, dilation: 1); // shortcut
    private torch.nn.Module<torch.Tensor, torch.Tensor> conv_layer_4 = torch.nn.Conv1d(64, 64, 1, Padding.Same, dilation: 2);
    private torch.nn.Module<torch.Tensor, torch.Tensor> conv_layer_5 = torch.nn.Conv1d(64, 64, 7, Padding.Same, dilation: 2);
    private torch.nn.Module<torch.Tensor, torch.Tensor> conv_layer_6 = torch.nn.Conv1d(64, 64, 1, Padding.Same, dilation: 2); // shortcut
    private torch.nn.Module<torch.Tensor, torch.Tensor> conv_layer_7 = torch.nn.Conv1d(64, 64, 1, Padding.Same, dilation: 3);
    private torch.nn.Module<torch.Tensor, torch.Tensor> conv_layer_8 = torch.nn.Conv1d(64, 64, 7, Padding.Same, dilation: 3);
    private torch.nn.Module<torch.Tensor, torch.Tensor> conv_layer_9 = torch.nn.Conv1d(64, 64, 1, Padding.Same, dilation: 3); // shortcut
    private torch.nn.Module<torch.Tensor, torch.Tensor> norm_layer_1 = torch.nn.BatchNorm1d(64);
    private torch.nn.Module<torch.Tensor, torch.Tensor> norm_layer_2 = torch.nn.BatchNorm1d(64);
    private torch.nn.Module<torch.Tensor, torch.Tensor> norm_layer_3 = torch.nn.BatchNorm1d(64); // shortcut
    private torch.nn.Module<torch.Tensor, torch.Tensor> norm_layer_4 = torch.nn.BatchNorm1d(64);
    private torch.nn.Module<torch.Tensor, torch.Tensor> norm_layer_5 = torch.nn.BatchNorm1d(64);
    private torch.nn.Module<torch.Tensor, torch.Tensor> norm_layer_6 = torch.nn.BatchNorm1d(64); // shortcut
    private torch.nn.Module<torch.Tensor, torch.Tensor> norm_layer_7 = torch.nn.BatchNorm1d(64);
    private torch.nn.Module<torch.Tensor, torch.Tensor> norm_layer_8 = torch.nn.BatchNorm1d(64);
    private torch.nn.Module<torch.Tensor, torch.Tensor> norm_layer_9 = torch.nn.BatchNorm1d(64);
    private torch.nn.Module<torch.Tensor, torch.Tensor> term_block = torch.nn.Identity();
    private torch.nn.Module<torch.Tensor, torch.Tensor> relu = torch.nn.ReLU(inplace: true);
    private torch.nn.Module<torch.Tensor, torch.Tensor> dropout = torch.nn.Dropout(0.01);
    private torch.nn.Module<torch.Tensor, torch.Tensor> flatten = torch.nn.Flatten(1);
    private torch.nn.Module<torch.Tensor, torch.Tensor> output;

    /// <summary>Values the model predicts per peptide.</summary>
    internal int Outputs { get; }

    /// <summary>A new output layer starts at zero: before training, every output is 0.</summary>
    private void ZeroOutputLayer()
    {
        using var noGrad = torch.no_grad();
        foreach (var parameter in output.parameters())
            parameter.zero_();
    }

    protected override void Dispose(bool disposing)
    {
        if (!_disposed)
        {
            _disposed = true;
        }
        base.Dispose(disposing);
    }
}
