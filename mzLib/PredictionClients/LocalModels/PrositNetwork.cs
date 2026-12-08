using TorchSharp;
using TorchSharp.Modules;
using static TorchSharp.torch;

namespace PredictionClients.LocalModels;

/// <summary>
/// The network of Prosit 2025 40PTM (Gabriel et al., bioRxiv 2025, 10.1101/2025.11.07.687302), which predicts the relative
/// intensities of a peptide's b and y ions at charges 1 to 3. The field names are those in the weights file.
/// </summary>
/// <remarks>
/// Two things differ from the published network. The adapter lets a modification's effect depend on its residue, where
/// Prosit's is linear in its atoms. And it takes up to <see cref="MaxLength"/> residues: only the two weights that depend on
/// length are larger, and a batch uses as much of them as its peptides are padded to.
/// </remarks>
internal sealed class PrositNetwork : nn.Module
{
    public const int MaxLength = 50;

    /// <summary>y then b, each at charges 1, 2 and 3.</summary>
    public const int IonsPerFragment = 6;

    /// <summary>H, C, N, O, P and S gained, then the same lost.</summary>
    public const int AtomsPerPosition = 12;

    /// <summary>The collision energy, the charge as six flags, and the fragmentation type.</summary>
    public const int MetadataSize = 8;

    private const int Hidden = 512;

    private readonly Embedding embedding = nn.Embedding(26, 16);
    private readonly Linear modification = nn.Linear(AtomsPerPosition, 16);
    private readonly Linear adapter1 = nn.Linear(16 + AtomsPerPosition, 64);
    private readonly Linear adapter2 = nn.Linear(64, 16);
    private readonly GRU encoder1 = nn.GRU(32, Hidden / 2, batchFirst: true, bidirectional: true);
    private readonly GRU encoder2 = nn.GRU(Hidden, Hidden, batchFirst: true);
    private readonly Parameter attention_weight = nn.Parameter(zeros(Hidden));
    private readonly Parameter attention_bias = nn.Parameter(zeros(MaxLength + 2)); // the residues and both termini
    private readonly Linear metadata = nn.Linear(MetadataSize, Hidden);
    private readonly GRU decoder = nn.GRU(Hidden, Hidden, batchFirst: true);
    private readonly Linear decoder_attention = nn.Linear(MaxLength - 1, MaxLength - 1);
    private readonly Linear output = nn.Linear(Hidden, IonsPerFragment);

    public PrositNetwork() : base(nameof(PrositNetwork)) => RegisterComponents();

    /// <summary>The part that depends on the peptide alone, over half the work: the same at every charge and collision energy.</summary>
    /// <param name="tokens">(peptides, length + 2)</param>
    /// <param name="atoms">(peptides, length + 2, <see cref="AtomsPerPosition"/>)</param>
    public Tensor Encode(Tensor tokens, Tensor atoms)
    {
        using var scope = NewDisposeScope();
        var residues = embedding.call(tokens);
        var modified = atoms.ne(0).any(-1, keepdim: true).to_type(ScalarType.Float32);
        var modifications = modification.call(atoms) + modified * adapter2.call(nn.functional.relu(adapter1.call(cat([residues, atoms], -1))));
        var x = encoder2.call(encoder1.call(cat([residues, modifications], -1)).Item1).Item1;
        var weights = exp(tanh(matmul(x, attention_weight) + attention_bias.narrow(0, 0, tokens.shape[1])));
        weights = weights / (weights.sum(1, keepdim: true) + 1e-7);
        return (x * weights.unsqueeze(-1)).sum(1).MoveToOuterDisposeScope();
    }

    /// <param name="encoded">From <see cref="Encode"/>, one row per prediction.</param>
    /// <param name="meta">(predictions, <see cref="MetadataSize"/>)</param>
    /// <param name="fragments">One less than the length the peptides are padded to.</param>
    /// <returns>(predictions, fragments × <see cref="IonsPerFragment"/>): y1+1 y1+2 y1+3 b1+1 b1+2 b1+3 y2+1 ...</returns>
    public Tensor Decode(Tensor encoded, Tensor meta, int fragments)
    {
        using var scope = NewDisposeScope();
        var x = decoder.call((encoded * metadata.call(meta)).unsqueeze(1).repeat(1, fragments, 1)).Item1;
        var attention = nn.functional.linear(x.transpose(1, 2), decoder_attention.weight!.narrow(0, 0, fragments).narrow(1, 0, fragments),
            decoder_attention.bias!.narrow(0, 0, fragments));
        x = x * nn.functional.softmax(attention, -1).transpose(1, 2);
        return nn.functional.leaky_relu(output.call(x), 0.3).flatten(1).MoveToOuterDisposeScope();
    }
}
