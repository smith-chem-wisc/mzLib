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

    /// <summary>
    /// The user slot characters, in token order: Chronologer's ten digits, then nine more letters its alphabet does not
    /// use. Weights whose map uses one of the nine have an extended vocabulary (<see cref="UsesExtendedSlots"/>).
    /// </summary>
    public const string SlotCharacters = "0123456789fghijklvw";

    /// <summary>Whether a slot beyond the ten digits is used, so the weights need the extended vocabulary.</summary>
    public bool UsesExtendedSlots => Entries.Any(e => e.Slot is < '0' or > '9');

    private readonly Dictionary<(double MassShift, char Residue), char> _slots;

    /// <summary>The slot entries: rounded mass shift, residue (or <see cref="NTerminus"/>), and slot character.</summary>
    public IReadOnlyList<(double MassShift, char Residue, char Slot)> Entries { get; }

    /// <exception cref="ArgumentNullException"><paramref name="slots"/> is null.</exception>
    /// <exception cref="ArgumentException">A slot is not '0'-'9', a residue is not an uppercase letter or <see cref="NTerminus"/>,
    /// or a key or slot appears twice.</exception>
    public ChronologerUserSlots(IEnumerable<(double MassShift, char Residue, char Slot)> slots)
    {
        ArgumentNullException.ThrowIfNull(slots);
        _slots = new Dictionary<(double, char), char>();
        var used = new HashSet<char>();
        var entries = new List<(double MassShift, char Residue, char Slot)>();
        foreach (var (massShift, residue, slot) in slots)
        {
            if (SlotCharacters.IndexOf(slot) < 0)
                throw new ArgumentException($"Slot '{slot}' is not one of the user tokens ({SlotCharacters}).", nameof(slots));
            if (residue != NTerminus && residue is < 'A' or > 'Z')
                throw new ArgumentException($"Residue '{residue}' is neither an uppercase amino acid nor '{NTerminus}'.", nameof(slots));
            var key = (Round(massShift), residue);
            if (!_slots.TryAdd(key, slot))
                throw new ArgumentException($"{key.Item1:0.00} Da on {residue} is given two slots.", nameof(slots));
            if (!used.Add(slot))
                throw new ArgumentException($"Slot '{slot}' is given to two modifications.", nameof(slots));
            entries.Add((key.Item1, residue, slot));
        }
        Entries = entries;
    }

    /// <summary>The slot for a modification of this mass shift on this residue, if one is assigned.</summary>
    public bool TryGetSlot(double massShift, char residue, out char slot) => _slots.TryGetValue((Round(massShift), residue), out slot);

    /// <summary>The entries as a tab-separated table (mass_shift, residue, slot), to save beside the weights.</summary>
    public string ToTsv() =>
        "mass_shift\tresidue\tslot\n" + string.Concat(Entries.Select(e =>
            $"{e.MassShift.ToString("0.00", CultureInfo.InvariantCulture)}\t{e.Residue}\t{e.Slot}\n"));

    /// <summary>Reads what <see cref="ToTsv"/> wrote.</summary>
    /// <exception cref="FormatException">A line does not parse.</exception>
    public static ChronologerUserSlots ParseTsv(string text)
    {
        ArgumentNullException.ThrowIfNull(text);
        var entries = new List<(double, char, char)>();
        foreach (var line in text.Split('\n').Skip(1).Select(l => l.TrimEnd('\r')).Where(l => l.Length > 0))
        {
            var f = line.Split('\t');
            if (f.Length != 3 || f[1].Length != 1 || f[2].Length != 1
                || !double.TryParse(f[0], NumberStyles.Float, CultureInfo.InvariantCulture, out double mass))
                throw new FormatException($"Not a slot line (mass_shift, residue, slot): '{line}'.");
            entries.Add((mass, f[1][0], f[2][0]));
        }
        return new ChronologerUserSlots(entries);
    }

    private static double Round(double massShift) => Math.Round(massShift, 2, MidpointRounding.AwayFromZero);
}
