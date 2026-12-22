using System.Globalization;
using System.Text.RegularExpressions;
using Omics.Modifications;

namespace Omics.SequenceConversion;

/// <summary>
/// Resolves the modifications of a Spectronaut sequence against Unimod. Spectronaut names them as MaxQuant does, a name
/// and the sites it was searched on: <c>Oxidation (M)</c>, <c>Phospho (STY)</c>, <c>Acetyl (Protein N-term)</c>. The
/// site list says what was searched, not where this one sits, so it is dropped and the residue or terminus the parser
/// found decides. Most names are Unimod's own; the few that are not are mapped (<c>Deamidation</c> is Deamidated,
/// <c>GlyGly</c> is GG, <c>Acetyl D3</c> is Acetyl:2H(3), <c>Lys8</c> is Label:13C(6)15N(2)).
/// </summary>
/// <remarks>
/// A mass given with fewer than two decimals, as Spectronaut 10 writes them (<c>[+42]</c>, <c>[+16]</c>), is not
/// resolved: a nominal mass is about a dalton wide, and Spectronaut 10 gave light and heavy acetyl the same one.
/// A formula (<c>[+O]</c>) resolves to the Unimod entry with that composition at that site.
/// </remarks>
public sealed class SpectronautModificationLookup : UnimodModificationLookup
{
    /// <summary>The shared instance.</summary>
    public new static SpectronautModificationLookup Instance { get; } = new();

    // "Phospho (STY)": a name, a space and a parenthesized site list that ends the text. A name with parentheses of its
    // own and no list ("Label:13C(6)15N(2)") keeps them, because no space precedes them.
    private static readonly Regex SiteList = new(@"^(?<name>.+?) \((?<sites>[^()]*)\)$", RegexOptions.Compiled);

    // Spectronaut's and MaxQuant's names that are not Unimod's
    private static readonly Dictionary<string, string> UnimodNames = new(StringComparer.OrdinalIgnoreCase)
    {
        ["Deamidation"] = "Deamidated",
        ["GlyGly"] = "GG",
        ["Acetyl D3"] = "Acetyl:2H(3)",
        ["Lys4"] = "Label:2H(4)",
        ["Lys6"] = "Label:13C(6)",
        ["Lys8"] = "Label:13C(6)15N(2)",
        ["Arg6"] = "Label:13C(6)",
        ["Arg10"] = "Label:13C(6)15N(4)",
    };

    private SpectronautModificationLookup()
    {
    }

    /// <inheritdoc />
    public override string Name => "Spectronaut";

    /// <inheritdoc />
    /// <remarks>A mass written with fewer than two decimals is not resolved.</remarks>
    public override CanonicalModification? TryResolve(CanonicalModification mod)
    {
        return IsNominalMass(mod.OriginalRepresentation) ? null : base.TryResolve(mod);
    }

    /// <summary>
    /// For a named modification at a terminus, the entries of that name, which the base class narrows to the terminus
    /// before it chooses. Otherwise the residue would decide: an N-terminal acetyl on a peptide starting with S would
    /// become the side-chain Acetyl on S.
    /// </summary>
    protected override IEnumerable<Modification> GetPrimaryCandidates(CanonicalModification mod)
    {
        var primary = base.GetPrimaryCandidates(mod).ToList();
        if (primary.Count > 0 || mod.PositionType == ModificationPositionType.Residue)
        {
            return primary;
        }

        string name = NormalizeRepresentation(mod.OriginalRepresentation);
        return mod.ChemicalFormula != null || IsMassRepresentation(name) ? primary : FilterByName(CandidateSet, name, mod.TargetResidue);
    }

    /// <summary>The Unimod name a Spectronaut modification name stands for, without its site list.</summary>
    protected override string NormalizeRepresentation(string representation)
    {
        string normalized = base.NormalizeRepresentation(representation);
        var match = SiteList.Match(normalized);
        string name = match.Success ? match.Groups["name"].Value.Trim() : normalized;
        return UnimodNames.TryGetValue(name, out var unimodName) ? unimodName : name;
    }

    private static bool IsNominalMass(string? representation)
    {
        string text = representation?.Trim() ?? "";
        if (text.Length < 2 || text[0] is not ('+' or '-')
            || !double.TryParse(text, NumberStyles.AllowLeadingSign | NumberStyles.AllowDecimalPoint, CultureInfo.InvariantCulture, out _))
        {
            return false;
        }

        int point = text.IndexOf('.');
        return point < 0 || text.Length - point - 1 < 2;
    }
}
