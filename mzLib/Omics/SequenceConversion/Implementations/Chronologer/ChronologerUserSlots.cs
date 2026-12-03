using System.Globalization;

namespace Omics.SequenceConversion;

/// <summary>
/// Extra Chronologer tokens for modifications the published alphabet lacks. Chronologer reserves ten user-defined tokens
/// ('0'-'9'); a fine-tuned model assigns each to one modification on one residue (or at the N-terminus) and learns its
/// embedding. A slot map belongs with the weights that learned it: the published weights never saw these tokens, so the
/// default serializer has no slots and refuses such modifications instead.
/// <para>
/// Keys are the modification's monoisotopic mass shift, rounded to 0.01 Da, and the residue it sits on. The mass is present
/// whatever format the sequence came from. It separates modifications that one UNIMOD id conflates: deamidation on N or Q
/// and citrullination on R share UNIMOD:7. The built-in tokens always win, so hydroxylation on P, sharing oxidation's mass,
/// never captures oxidation on M.
/// </para>
/// </summary>
public sealed class ChronologerUserSlots
{
    /// <summary>The residue key for a modification of the N-terminus.</summary>
    public const char NTerminus = '[';

    private readonly Dictionary<(double MassShift, char Residue), char> _slots;

    /// <summary>The slot entries: rounded mass shift, residue (or <see cref="NTerminus"/>), and slot character.</summary>
    public IReadOnlyList<(double MassShift, char Residue, char Slot)> Entries { get; }

    /// <exception cref="ArgumentNullException"><paramref name="slots"/> is null.</exception>
    /// <exception cref="ArgumentException">A slot is not '0'-'9', a residue is not an uppercase letter or <see cref="NTerminus"/>,
    /// or a key or slot appears twice.</exception>
    public ChronologerUserSlots(IEnumerable<(double MassShift, char Residue, char Slot)> slots) =>
        throw new NotImplementedException();

    /// <summary>The slot for a modification of this mass shift on this residue, if one is assigned.</summary>
    public bool TryGetSlot(double massShift, char residue, out char slot) => throw new NotImplementedException();

    /// <summary>The entries as a tab-separated table (mass_shift, residue, slot), to save beside the weights.</summary>
    public string ToTsv() => throw new NotImplementedException();

    /// <summary>Reads what <see cref="ToTsv"/> wrote.</summary>
    /// <exception cref="FormatException">A line does not parse.</exception>
    public static ChronologerUserSlots ParseTsv(string text) => throw new NotImplementedException();
}
