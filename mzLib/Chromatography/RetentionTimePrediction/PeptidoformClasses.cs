using Omics.Modifications;

namespace Chromatography.RetentionTimePrediction;

/// <summary>
/// The classes a retention-time model is judged and calibrated by, read from a MetaMorpheus
/// full sequence: its label class (unlabelled, TMT, TMTpro, iTRAQ) and its modification class. Modification names fold
/// into classes (all methylations are "Methylation"); fixed cysteine chemistry and labels count as unmodified; a
/// peptidoform whose modifications share one class is in that class, otherwise in <see cref="TwoOrMoreTypes"/>; metal
/// cations are a control (<see cref="MetalAdduct"/>), never a class.
/// </summary>
public static class PeptidoformClasses
{
    /// <summary>The label class of a peptidoform without a multiplex label.</summary>
    public const string Unlabelled = "unlabelled";

    /// <summary>TMT 6-, 10- and 11-plex.</summary>
    public const string Tmt = "TMT";

    /// <summary>TMTpro (16- and 18-plex), written TMT16 or TMT18 in MetaMorpheus.</summary>
    public const string TmtPro = "TMTpro";

    /// <summary>
    /// The class of a peptidoform with nothing but fixed chemistry and a label. One value with
    /// <see cref="RetentionTimeParity.Unmodified"/>, which is the class the parity judge measures every other against.
    /// </summary>
    public const string Unmodified = RetentionTimeParity.Unmodified;

    /// <summary>The class of a peptidoform whose modifications fall in more than one class.</summary>
    public const string TwoOrMoreTypes = "Two or more types";

    /// <summary>The control class for metal-cation calls: reported, never a parity class.</summary>
    public const string MetalAdduct = "Metal adduct";

    /// <summary>
    /// The label class: <see cref="Unlabelled"/> without a "Multiplex Label"; otherwise its kit
    /// (<see cref="IsobaricMassTag.TryGetTagType"/>) folded into <see cref="Tmt"/>, <see cref="TmtPro"/>, "iTRAQ" or
    /// "DiLeu", or "other label" for a kit it does not know.
    /// </summary>
    /// <exception cref="ArgumentNullException"><paramref name="fullSequence"/> is null.</exception>
    public static string LabelClassOf(string fullSequence)
    {
        ArgumentNullException.ThrowIfNull(fullSequence);
        foreach (var label in Labels(fullSequence))
            if (IsLabel(label))
                return IsobaricMassTag.TryGetTagType(label[MultiplexLabelPrefix.Length..], out var kit)
                    ? kit switch
                    {
                        IsobaricMassTagType.TMT6 or IsobaricMassTagType.TMT10 or IsobaricMassTagType.TMT11 => Tmt,
                        IsobaricMassTagType.TMT16 or IsobaricMassTagType.TMT18 => TmtPro,
                        IsobaricMassTagType.iTRAQ4 or IsobaricMassTagType.iTRAQ8 => "iTRAQ",
                        _ => "DiLeu",
                    }
                    : "other label";
        return Unlabelled;
    }

    /// <summary>
    /// The modification class: <see cref="Unmodified"/> when nothing but fixed chemistry and the label
    /// remains, the one class when every modification shares it, <see cref="TwoOrMoreTypes"/> otherwise.
    /// </summary>
    /// <exception cref="ArgumentNullException"><paramref name="fullSequence"/> is null.</exception>
    public static string PeptidoformClassOf(string fullSequence)
    {
        ArgumentNullException.ThrowIfNull(fullSequence);
        var classes = Labels(fullSequence).Select(ModificationClassOf).Where(c => c.Length > 0).Distinct(StringComparer.Ordinal).ToArray();
        return classes.Length switch
        {
            0 => Unmodified,
            1 => classes[0],
            _ => TwoOrMoreTypes,
        };
    }

    /// <summary>
    /// The bracketed modification labels of a full sequence. Some names hold brackets themselves ("Fe[III] on D"), so
    /// brackets are matched by depth.
    /// </summary>
    private static IEnumerable<string> Labels(string fullSequence)
    {
        int depth = 0, start = -1;
        for (int i = 0; i < fullSequence.Length; i++)
        {
            if (fullSequence[i] == '[') { if (depth++ == 0) start = i + 1; }
            else if (fullSequence[i] == ']' && depth > 0 && --depth == 0) yield return fullSequence[start..i];
        }
    }

    /// <summary>How MetaMorpheus writes an isobaric label in a full sequence: "[Multiplex Label:TMT10 on K]".</summary>
    private const string MultiplexLabelPrefix = "Multiplex Label:";

    private static bool IsLabel(string label) => label.StartsWith(MultiplexLabelPrefix, StringComparison.Ordinal);

    /// <summary>The name without its "Type:" prefix and " on X" site.</summary>
    private static string NameOf(string label)
    {
        string name = label.Contains(':') ? label[(label.IndexOf(':') + 1)..] : label;
        int on = name.LastIndexOf(" on ", StringComparison.Ordinal);
        return on > 0 ? name[..on] : name;
    }

    /// <summary>The class of one modification label; empty for a label, or fixed chemistry that counts as unmodified.</summary>
    /// <remarks>
    /// The first test that matches decides, so the order is the rule: a name holding two classes' words goes to the earlier
    /// one ("Methylmalonylation" holds "methyl" and "malonyl", and is Methylation). Put a new class above any class whose word
    /// its name contains, as Hydroxybutyrylation sits above Butyrylation and Hydroxylation. A class drives the steepness
    /// switch (<see cref="Chronologer.PeptideSteepnessPredictor"/>), so a name folded into the wrong one changes which
    /// peptides have covariates.
    /// </remarks>
    private static string ModificationClassOf(string label)
    {
        if (IsLabel(label)) return "";
        string n = NameOf(label).ToLowerInvariant();
        if (n.Contains("carbamidomethyl")) return "";
        if (n.Contains("ethylmaleimide") || n.Contains("methylthio")) return ""; // one deposit's cysteine chemistry, as carbamidomethyl
        if (n.Contains("phospho")) return "Phosphorylation";
        if (n.Contains("acetyl")) return "Acetylation";
        if (n.Contains("succinyl")) return "Succinylation";
        if (n.Contains("methyl")) return "Methylation";
        if (n.Contains("hydroxybutyryl") || n.Contains("hydroxyisobutyryl")) return "Hydroxybutyrylation"; // an acylation, not a hydroxylation
        if (n.Contains("butyryl")) return "Butyrylation";
        if (n.Contains("glutaryl")) return "Glutarylation";
        if (n.Contains("malonyl")) return "Malonylation";
        if (n.Contains("crotonyl")) return "Crotonylation";
        if (n.Contains("hydroxy")) return "Hydroxylation";
        if (n.Contains("deamid")) return "Deamidation";
        if (n.Contains("citrullin")) return "Citrullination";
        if (n.Contains("carbamyl")) return "Carbamylation";
        if (n.Contains("oxidation")) return "Oxidation";
        if (n.Contains("pyro")) return "Pyro-glutamate";
        if (n.Contains("ammonia loss")) return "Ammonia loss";
        if (n.Contains("water loss")) return "Water loss";
        if (n.Contains("hexnac")) return "HexNAc";
        if (n.Contains("glygly") || n.Contains("ubiquitin") || n.StartsWith("gg", StringComparison.Ordinal)) return "Ubiquitination (GG)";
        if (n.Contains("formyl")) return "Formylation";
        if (n.StartsWith("fe[") || n.StartsWith("cu[") || n.StartsWith("zn[") || n.StartsWith("ca[") || n.StartsWith("mg[")
            || n.StartsWith("ni[") || n.StartsWith("na") || n.StartsWith('k') && n.Length <= 3 || n.Contains("cation")
            || n is "sodium" or "potassium" or "magnesium" or "calcium" or "iron" or "copper" or "zinc" or "nickel" or "lithium")
            return MetalAdduct;
        return NameOf(label);
    }
}
