using System.Globalization;
using Chemistry;
using MzLibUtil;
using Omics.Modifications;
using Omics.SequenceConversion;
using Readers.ExternalResults.IndividualResultRecords;

namespace Readers.ExternalResults.ResultFiles;

/// <summary>
/// Places the entries of an mzTab PSM's modifications cell on its peptide as mzLib modifications.
/// </summary>
/// <remarks>
/// The grammar is "{position}{[param]}-{identifier}", comma-separated (", " for MaxQuant). Each entry is placed or
/// reported, never dropped silently:
/// <list type="table">
/// <item><term>null, NULL, 0, empty</term><description>no modifications</description></item>
/// <item><term>3-UNIMOD:35</term><description>resolved by Unimod id</description></item>
/// <item><term>3-CHEMMOD:15.9949, 3-CHEMMOD:+15.99</term><description>resolved by mass, when the mass has at least two
/// decimals and names exactly one Unimod id at that site, to the precision it is written with</description></item>
/// <item><term>3-CHEMMOD:NH4</term><description>resolved by the formula's mass</description></item>
/// <item><term>9[MS, MS:1002380, ...]-UNIMOD:21</term><description>the score in the position is dropped</description></item>
/// <item><term>3-[MS, MS:1001524, fragment neutral loss, 63.99]</term><description>ignored: an annotation of the
/// spectrum, not a modification of the peptide</description></item>
/// <item><term>MOD:, SUBST:, 3|4-, no position, anything else</term><description>unresolved, with a reason</description></item>
/// </list>
/// </remarks>
internal static class MzTabModifications
{
    private const string NeutralLossAccession = "MS:1001524";
    private const string NoFixedModificationsAccession = "MS:1002453";

    /// <summary>
    /// The tolerance, in Da, for a mass written precisely or computed from a formula. It separates Phospho from Sulfo
    /// (0.0095 Da) and TMTpro from iTRAQ8plex (0.0018 Da), and leaves room for tools' slightly different atomic masses.
    /// </summary>
    private const double PreciseMassTolerance = 0.001;

    private static readonly string[] IdentifierPrefixes = ["UNIMOD:", "MOD:", "CHEMMOD:", "SUBST:", "["];

    /// <summary>The placed modifications and the unresolved entries. Shared by every PSM with the same sequence and
    /// cell, so the reader copies <see cref="Mods"/> per record.</summary>
    internal sealed record Placed(Dictionary<int, Modification> Mods, IReadOnlyList<MzTabUnresolvedModification> Unresolved);

    /// <summary>
    /// Whether a PSM's peptide starts and ends its proteins, as their pre, post and start say. Null where they do not
    /// say, or where the proteins disagree. It decides a fixed modification declared at "Protein N-term" or
    /// "Protein C-term".
    /// </summary>
    /// <remarks>
    /// A peptide starts its protein when pre is "-" or start is 1, and also when pre is "M" at start 2. MaxQuant puts its
    /// "Protein N-term" modifications on the peptide that is left when the initiator Met is removed: in PXD011194,
    /// N-terminal acetyl sits on MAAIRDYK (pre "-", start 1) and on ADFLLRPIK (pre "M", start 2). A peptide ends its
    /// protein when post is "-".
    /// </remarks>
    /// <param name="StartsProtein">True when the peptide starts every protein it lies in, false when it starts none.</param>
    /// <param name="EndsProtein">True when the peptide ends every protein it lies in, false when it ends none.</param>
    internal readonly record struct ProteinTermini(bool? StartsProtein, bool? EndsProtein)
    {
        internal static ProteinTermini Of(IEnumerable<MzTabPsmProtein> proteins)
        {
            var list = proteins as IReadOnlyCollection<MzTabPsmProtein> ?? proteins.ToList();
            return new ProteinTermini(Agreed(list.Select(Starts)), Agreed(list.Select(Ends)));
        }

        private static bool? Starts(MzTabPsmProtein protein)
        {
            if (protein.Pre == "-" || protein.Start == 1)
            {
                return true;
            }

            if (protein.Start == null)
            {
                // A residue before the peptide is not the protein's start, unless it is an initiator Met
                return protein.Pre == null || protein.Pre.Equals("M", StringComparison.OrdinalIgnoreCase) ? null : false;
            }

            if (protein.Start == 2)
            {
                return protein.Pre == null ? null : protein.Pre.Equals("M", StringComparison.OrdinalIgnoreCase);
            }

            return false;
        }

        private static bool? Ends(MzTabPsmProtein protein) => protein.Post == null ? null : protein.Post == "-";

        private static bool? Agreed(IEnumerable<bool?> values)
        {
            var distinct = values.Distinct().Take(2).ToList();
            return distinct.Count == 1 ? distinct[0] : null;
        }
    }

    /// <summary>
    /// The modifications of <paramref name="cell"/> placed on <paramref name="baseSequence"/>, and the entries that
    /// could not be. When the rows leave fixed modifications out, those <paramref name="metadata"/> declares are added at
    /// every site the row leaves unmodified, or reported where they cannot be.
    /// </summary>
    /// <param name="termini">Whether the peptide starts and ends its proteins, for a fixed modification declared at a
    /// protein terminus. Unknown by default.</param>
    /// <param name="addFixedModifications">Whether the rows leave fixed modifications out. By default, whether the producer
    /// leaves them out of its PSMs.</param>
    internal static Placed Place(string? cell, string baseSequence, MzTabMetadata metadata, UnimodModificationLookup lookup,
        ProteinTermini termini = default, bool? addFixedModifications = null)
    {
        var mods = new Dictionary<int, Modification>();
        var unresolved = new List<MzTabUnresolvedModification>();
        bool nTerminusAtFirstResidue = metadata.WritesNTerminalModificationsAtFirstResidue;

        if (!IsNone(cell))
        {
            foreach (var raw in MzTabCvParam.SplitTopLevel(cell!, ','))
            {
                string entry = raw.Trim();
                if (entry.Length == 0)
                {
                    continue;
                }

                if (PlaceEntry(entry, baseSequence, nTerminusAtFirstResidue, mods, lookup) is { } reason)
                {
                    unresolved.Add(new MzTabUnresolvedModification(entry, reason));
                }
            }
        }

        if (addFixedModifications ?? metadata.OmitsFixedModificationsFromPsms)
        {
            AddFixedModifications(metadata, baseSequence, termini, mods, unresolved, lookup);
        }

        return new Placed(mods, unresolved.ToArray());
    }

    private static bool IsNone(string? cell)
    {
        string trimmed = cell?.Trim() ?? "";
        return trimmed.Length == 0 || trimmed.Equals("null", StringComparison.OrdinalIgnoreCase) || trimmed == "0";
    }

    /// <summary>Null when the entry was placed, or ignored as a neutral loss; otherwise why it was not placed.</summary>
    /// <param name="nTerminusAtFirstResidue">The producer writes N-terminal modifications at location 1
    /// (<see cref="MzTabMetadata.WritesNTerminalModificationsAtFirstResidue"/>).</param>
    private static string? PlaceEntry(string entry, string baseSequence, bool nTerminusAtFirstResidue,
        Dictionary<int, Modification> mods, UnimodModificationLookup lookup)
    {
        int split = IdentifierStart(entry);
        string positionText = split < 0 ? "" : entry[..split];
        string identifier = split < 0 ? entry : entry[(split + 1)..];

        if (identifier.StartsWith('['))
        {
            if (MzTabCvParam.TryParse(identifier, out var param) && param.Accession == NeutralLossAccession)
            {
                return null;
            }

            return "a parameter stands where a modification accession should be";
        }

        // A score in the position ("9[MS, MS:1002380, false localization rate, 0.105]") is not part of it
        string position = StripParams(positionText).Trim();
        if (position.Length == 0)
        {
            return "the modification has no position";
        }

        if (position.Contains('|'))
        {
            return $"the position {position} is ambiguous";
        }

        if (!int.TryParse(position, NumberStyles.None, CultureInfo.InvariantCulture, out int location))
        {
            return $"the position {position} is not a number";
        }

        // Proteome Discoverer 2.5 writes N-terminal modifications at location 1, the first residue, never at 0: all
        // 3,944 rows of MSV000096151 have "1-UNIMOD:737" for the N-terminal TMT. Only for that producer: from any
        // other, an entry at 1 is on the first residue, and two are two modifications of it, which mzLib cannot hold.
        if (nTerminusAtFirstResidue && location == 1 && NTerminalReading(identifier, baseSequence, mods, lookup) is { } nTerminal
            && mods.TryAdd(1, nTerminal))
        {
            return null;
        }

        string? reason = Resolve(identifier, baseSequence, location, mods, lookup);

        // A modification only allowed at the N-terminus belongs at the N-terminus, where mzLib keys it
        // (DigestionProduct puts "N-terminal." and "Peptide N-terminal." modifications at 1, not on the residue).
        if (reason == null && location == 1 && !mods.ContainsKey(1) && mods.TryGetValue(2, out var placed)
            && placed.LocationRestriction is "N-terminal." or "Peptide N-terminal.")
        {
            mods.Remove(2);
            mods[1] = placed;
        }

        return reason;
    }

    /// <summary>
    /// The N-terminal modification an entry at location 1 means, from a producer that writes the N-terminus there; null
    /// when it means the first residue.
    /// </summary>
    /// <remarks>
    /// Unimod gives many modifications both an N-terminal form and one on the first residue's side chain, and the cell
    /// does not say which is meant. It is the N-terminus when:
    /// <list type="bullet">
    /// <item>the first residue already has a modification, such as the label on a starting K's side chain;</item>
    /// <item>it is an isobaric label, which every PSM of MSV000096151 has at the N-terminus, those with an unlabelled
    /// starting K included;</item>
    /// <item>the first residue is S, T, Y or H, whose side chains these reagents reach only as a side reaction.</item>
    /// </list>
    /// Otherwise the side chain is the likelier site: Carbamidomethyl on C, GG and Acetyl on K, Methyl on R.
    /// </remarks>
    private static Modification? NTerminalReading(string identifier, string baseSequence, Dictionary<int, Modification> mods,
        UnimodModificationLookup lookup)
    {
        var atNTerminus = new Dictionary<int, Modification>();
        return Resolve(identifier, baseSequence, 0, atNTerminus, lookup) == null
               && atNTerminus[1] is { LocationRestriction: "N-terminal." or "Peptide N-terminal." } nTerminal
               && (mods.ContainsKey(2)
                   || IsobaricMassTag.TryGetTagType(nTerminal.OriginalId, out _)
                   || baseSequence[0] is 'S' or 'T' or 'Y' or 'H')
            ? nTerminal
            : null;
    }

    /// <summary>Null when <paramref name="identifier"/> was placed at <paramref name="location"/>; otherwise why not.</summary>
    private static string? Resolve(string identifier, string baseSequence, int location, Dictionary<int, Modification> mods,
        UnimodModificationLookup lookup)
    {
        if (identifier.StartsWith("UNIMOD:", StringComparison.OrdinalIgnoreCase))
        {
            if (!int.TryParse(identifier["UNIMOD:".Length..], NumberStyles.None, CultureInfo.InvariantCulture, out int unimodId))
            {
                return $"{identifier} is not a Unimod accession";
            }

            return PsiModificationLocation.TryAddUnimod(mods, baseSequence, location, identifier, unimodId, null, lookup, out string? reason)
                ? null
                : reason;
        }

        if (identifier.StartsWith("CHEMMOD:", StringComparison.OrdinalIgnoreCase))
        {
            return PlaceChemMod(identifier, identifier["CHEMMOD:".Length..].Trim(), baseSequence, location, mods, lookup);
        }

        if (identifier.StartsWith("MOD:", StringComparison.OrdinalIgnoreCase))
        {
            return $"{identifier} is a PSI-MOD accession, which this reader does not resolve yet";
        }

        if (identifier.StartsWith("SUBST:", StringComparison.OrdinalIgnoreCase))
        {
            return $"{identifier} is a substitution, not a modification";
        }

        return $"{identifier} is not a modification accession this reader knows";
    }

    private static string? PlaceChemMod(string identifier, string value, string baseSequence, int location,
        Dictionary<int, Modification> mods, UnimodModificationLookup lookup)
    {
        if (double.TryParse(value, NumberStyles.Float, CultureInfo.InvariantCulture, out double mass))
        {
            // MassIVE's converter writes nominal masses ("CHEMMOD:+1"). One Da of uncertainty spans many Unimod
            // entries, and +1 sits within 0.01 Da of Label:13C(1) (1.00335), so a whole number names nothing.
            if (PsiModificationLocation.MassTolerance(value) is not double tolerance)
            {
                return $"{identifier} at location {location} gives the mass with fewer than two decimals, too coarse to name one modification";
            }

            return PsiModificationLocation.TryAddByMass(mods, baseSequence, location, identifier, mass, tolerance, lookup, out string? reason)
                ? null
                : reason;
        }

        // A formula, signed or not: "+NH4", "-H2O"
        int sign = value.StartsWith('-') ? -1 : 1;
        string formulaText = value.TrimStart('+', '-');
        ChemicalFormula formula;
        try
        {
            formula = ChemicalFormula.ParseFormula(formulaText);
        }
        catch (Exception e) when (e is MzLibException or FormatException or ArgumentException or KeyNotFoundException)
        {
            return $"{identifier} at location {location} is neither a mass nor a chemical formula";
        }

        return PsiModificationLocation.TryAddByMass(mods, baseSequence, location, identifier, sign * formula.MonoisotopicMass,
            PreciseMassTolerance, lookup, out string? formulaReason)
            ? null
            : formulaReason;
    }

    /// <summary>
    /// Adds each declared fixed modification at every location of <paramref name="baseSequence"/> it applies to that
    /// the row leaves unmodified. A declaration that cannot be applied is reported, so the PSM is not taken for
    /// fully resolved without it.
    /// </summary>
    private static void AddFixedModifications(MzTabMetadata metadata, string baseSequence, ProteinTermini termini,
        Dictionary<int, Modification> mods, List<MzTabUnresolvedModification> unresolved, UnimodModificationLookup lookup)
    {
        foreach (var declaration in metadata.FixedModifications)
        {
            if (declaration.Param?.Accession == NoFixedModificationsAccession)
            {
                continue;
            }

            string name = $"fixed_mod[{declaration.Index}]";
            var locations = new List<int>();
            if (FixedModificationLocations(declaration, baseSequence, termini, locations) is { } siteReason)
            {
                unresolved.Add(new MzTabUnresolvedModification(name, siteReason));
                continue;
            }

            locations.RemoveAll(location => mods.ContainsKey(location + 1));
            if (locations.Count == 0)
            {
                continue;
            }

            string identifier = IdentifierOf(declaration);
            if (identifier.Length == 0)
            {
                string declared = declaration.Param is { } param
                    ? (param.Accession.Length > 0 ? param.Accession : param.Name)
                    : "";
                unresolved.Add(new MzTabUnresolvedModification(name, declared.Length == 0
                    ? "the declaration names no modification"
                    : $"{declared} is not a UNIMOD or CHEMMOD modification"));
                continue;
            }

            foreach (int location in locations)
            {
                // FixedModificationLocations numbers the N-terminus 0, whatever the producer does in its rows
                if (PlaceEntry($"{location}-{identifier}", baseSequence, false, mods, lookup) is { } reason)
                {
                    unresolved.Add(new MzTabUnresolvedModification($"{name} at location {location}", reason));
                }
            }
        }
    }

    /// <summary>
    /// Whether <paramref name="mods"/>, a row's modifications as written, hold a declared fixed modification at one of its
    /// sites. They are compared by mass, since a file can declare a UNIMOD accession and write a CHEMMOD, or the reverse.
    /// A protein terminus counts as the peptide's: the row does not say where the peptide lies.
    /// </summary>
    internal static bool HoldsAFixedModification(Dictionary<int, Modification> mods, string baseSequence,
        MzTabMetadata metadata, UnimodModificationLookup lookup)
    {
        if (mods.Count == 0)
        {
            return false;
        }

        foreach (var declaration in metadata.FixedModifications)
        {
            string identifier = IdentifierOf(declaration);
            var locations = new List<int>();
            if (identifier.Length == 0
                || FixedModificationLocations(declaration, baseSequence, new ProteinTermini(true, true), locations) != null)
            {
                continue;
            }

            foreach (int location in locations)
            {
                var declared = new Dictionary<int, Modification>();
                if (PlaceEntry($"{location}-{identifier}", baseSequence, false, declared, lookup) == null
                    && declared.Any(d => mods.TryGetValue(d.Key, out var written)
                                         && Math.Abs((written.MonoisotopicMass - d.Value.MonoisotopicMass) ?? double.MaxValue) < PreciseMassTolerance))
                {
                    return true;
                }
            }
        }

        return false;
    }

    /// <summary>The UNIMOD or CHEMMOD identifier <paramref name="declaration"/> names, or empty. MaxQuant writes its
    /// CHEMMOD in the param's name: "[, , CHEMMOD:57.0214637236,]".</summary>
    private static string IdentifierOf(MzTabModificationDeclaration declaration) =>
        new[] { declaration.Param?.Accession, declaration.Param?.Name }
            .FirstOrDefault(s => s != null && (s.StartsWith("UNIMOD:", StringComparison.OrdinalIgnoreCase)
                                               || s.StartsWith("CHEMMOD:", StringComparison.OrdinalIgnoreCase))) ?? "";

    /// <summary>
    /// Null when <paramref name="declaration"/>'s site and position are understood, with the PSI locations on
    /// <paramref name="baseSequence"/> it applies to added to <paramref name="locations"/>; otherwise why they are not.
    /// </summary>
    /// <remarks>
    /// mzTab names a terminus in the site ("N-term", "C-term") or a residue, and qualifies it in the position:
    /// "Anywhere", "Any N-term", "Any C-term", "Protein N-term" or "Protein C-term". A residue at "Any N-term" applies
    /// only when the peptide starts with it, and is placed at the N-terminus. A protein terminus applies as the peptide's
    /// terminus when <paramref name="termini"/> says the peptide starts (or ends) every protein it lies in, and not at all
    /// when it starts (or ends) none. It is reported when pre, post and start do not say, or the proteins disagree.
    /// </remarks>
    private static string? FixedModificationLocations(MzTabModificationDeclaration declaration, string baseSequence,
        ProteinTermini termini, List<int> locations)
    {
        string site = declaration.Site?.Trim() ?? "";
        string position = declaration.Position?.Trim() ?? "";

        char terminus;
        bool onThisPeptide = true;
        if (position.Length == 0 || position.Equals("Anywhere", StringComparison.OrdinalIgnoreCase))
        {
            terminus = ' ';
        }
        else if (position.Equals("Any N-term", StringComparison.OrdinalIgnoreCase))
        {
            terminus = 'N';
        }
        else if (position.Equals("Any C-term", StringComparison.OrdinalIgnoreCase))
        {
            terminus = 'C';
        }
        else if (position.Equals("Protein N-term", StringComparison.OrdinalIgnoreCase)
                 || position.Equals("Protein C-term", StringComparison.OrdinalIgnoreCase))
        {
            terminus = char.ToUpperInvariant(position["Protein ".Length]);
            bool? lies = terminus == 'N' ? termini.StartsProtein : termini.EndsProtein;
            if (lies is not bool known)
            {
                return $"the position {position} depends on where the peptide lies in its proteins, and their "
                       + (terminus == 'N' ? "pre and start do" : "post does") + " not settle it";
            }

            onThisPeptide = known;
        }
        else
        {
            return $"the position {position} is not one mzTab defines";
        }

        if (site.Equals("N-term", StringComparison.OrdinalIgnoreCase) || site.Equals("C-term", StringComparison.OrdinalIgnoreCase))
        {
            char siteTerminus = char.ToUpperInvariant(site[0]);
            if (terminus != ' ' && terminus != siteTerminus)
            {
                return $"the site {site} does not lie at the position {position}";
            }

            if (onThisPeptide)
            {
                locations.Add(siteTerminus == 'N' ? 0 : baseSequence.Length + 1);
            }

            return null;
        }

        if (site.Length != 1 || !char.IsLetter(site[0]))
        {
            return site.Length == 0 ? "the declaration has no site" : $"the site {site} is not a residue, N-term or C-term";
        }

        if (!onThisPeptide)
        {
            return null;
        }

        char residue = char.ToUpperInvariant(site[0]);
        switch (terminus)
        {
            case 'N' when char.ToUpperInvariant(baseSequence[0]) == residue:
                locations.Add(0);
                break;
            case 'C' when char.ToUpperInvariant(baseSequence[^1]) == residue:
                locations.Add(baseSequence.Length + 1);
                break;
            case ' ':
                for (int i = 0; i < baseSequence.Length; i++)
                {
                    if (char.ToUpperInvariant(baseSequence[i]) == residue)
                    {
                        locations.Add(i + 1);
                    }
                }

                break;
        }

        return null;
    }

    /// <summary>
    /// The index of the '-' that separates the position from the identifier: the first one outside brackets that is
    /// followed by a known identifier prefix. 0 or more is that index; -1 means the entry has no position, as in
    /// "UNIMOD:35" or "CHEMMOD:+159.93".
    /// </summary>
    private static int IdentifierStart(string entry)
    {
        int depth = 0;
        for (int i = 0; i < entry.Length; i++)
        {
            char c = entry[i];
            if (c == '[')
            {
                depth++;
            }
            else if (c == ']' && depth > 0)
            {
                depth--;
            }
            else if (c == '-' && depth == 0 && IdentifierPrefixes.Any(p => entry.Length - (i + 1) >= p.Length
                         && string.Compare(entry, i + 1, p, 0, p.Length, StringComparison.OrdinalIgnoreCase) == 0))
            {
                return i;
            }
        }

        // An unknown identifier after a numeric position ("4-FOO:1") still splits there, so the reason names the
        // identifier rather than a missing position
        int dash = entry.IndexOf('-');
        return dash > 0 && entry[..dash].All(char.IsAsciiDigit) ? dash : -1;
    }

    private static string StripParams(string position)
    {
        var kept = new System.Text.StringBuilder();
        int depth = 0;
        foreach (char c in position)
        {
            if (c == '[')
            {
                depth++;
            }
            else if (c == ']' && depth > 0)
            {
                depth--;
            }
            else if (depth == 0)
            {
                kept.Append(c);
            }
        }

        return kept.ToString();
    }
}
