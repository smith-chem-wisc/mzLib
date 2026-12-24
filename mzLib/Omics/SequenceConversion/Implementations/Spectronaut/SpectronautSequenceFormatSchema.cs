namespace Omics.SequenceConversion;

/// <summary>
/// Syntax metadata for Spectronaut's modified sequences (EG.ModifiedSequence, and the sequence part of EG.PrecursorId):
/// <c>_[Acetyl (Protein N-term)]M[Oxidation (M)]PEPT[Phospho (STY)]IDE_</c>. Underscores mark the two termini, a
/// modification follows its residue in square brackets, and an N-terminal one stands before the first residue with no
/// separator.
/// </summary>
public sealed class SpectronautSequenceFormatSchema : SequenceFormatSchema
{
    public static SpectronautSequenceFormatSchema Instance { get; } = new();

    private SpectronautSequenceFormatSchema()
        : base(modOpen: '[', modClosed: ']', nTermSeparator: "", cTermSeparator: "")
    {
    }

    public override string FormatName => "Spectronaut";
}
