namespace Omics.SequenceConversion;

/// <summary>
/// Syntax metadata for MaxQuant's modified sequences (the Modified sequence column of msms.txt, evidence.txt and
/// modificationSpecificPeptides.txt): <c>_(Acetyl (Protein N-term))M(Oxidation (M))PEPTIDE_</c>. Underscores mark the
/// two termini, a modification follows its residue in round brackets, and an N-terminal one stands before the first
/// residue with no separator.
/// </summary>
public sealed class MaxQuantSequenceFormatSchema : SequenceFormatSchema
{
    public static MaxQuantSequenceFormatSchema Instance { get; } = new();

    private MaxQuantSequenceFormatSchema()
        : base(modOpen: '(', modClosed: ')', nTermSeparator: "", cTermSeparator: "")
    {
    }

    public override string FormatName => "MaxQuant";
}
