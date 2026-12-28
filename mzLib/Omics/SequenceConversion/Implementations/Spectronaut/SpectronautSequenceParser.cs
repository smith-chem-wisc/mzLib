using System.Collections.Immutable;
using System.Globalization;
using System.Text;
using Chemistry;

namespace Omics.SequenceConversion;

/// <summary>
/// Parses Spectronaut's modified sequences into <see cref="CanonicalSequence"/>: the EG.ModifiedSequence column, or the
/// sequence part of EG.PrecursorId without its charge (<c>_PEPTIDE_.2</c> is <c>_PEPTIDE_</c> at charge 2).
/// </summary>
/// <remarks>
/// <list type="bullet">
/// <item>Underscores mark the termini, and are required: <c>_PEPTIDE_</c>.</item>
/// <item>A modification follows its residue in square brackets: <c>M[Oxidation (M)]</c>. Its site list is the
/// modification's definition, not its site: <c>T[Phospho (STY)]</c> is a phospho on T.</item>
/// <item>A modification before the first residue is N-terminal: <c>_[Acetyl (Protein N-term)]MPEPTIDE_</c>. One after
/// the last residue whose site list names a C-terminus is C-terminal; otherwise it sits on that residue.</item>
/// <item>Names are kept as written, site list included, for <see cref="SpectronautModificationLookup"/> to resolve.
/// A signed number is a mass (<c>[+42]</c>, <c>[+15.9949]</c>), and any other signed text a chemical formula
/// (<c>[+O]</c>, <c>[-H2O]</c>).</item>
/// </list>
/// A residue carries at most one modification, as <see cref="CanonicalSequence"/> holds them.
/// </remarks>
public sealed class SpectronautSequenceParser : ISequenceParser
{
    /// <summary>The shared instance.</summary>
    public static SpectronautSequenceParser Instance { get; } = new();

    private SpectronautSequenceParser()
    {
    }

    /// <inheritdoc />
    public string FormatName => SpectronautSequenceFormatSchema.Instance.FormatName;

    /// <inheritdoc />
    public SequenceFormatSchema Schema => SpectronautSequenceFormatSchema.Instance;

    /// <summary>True for text wrapped in underscores, with balanced square brackets and a residue between them.</summary>
    public bool CanParse(string input)
    {
        if (string.IsNullOrWhiteSpace(input))
        {
            return false;
        }

        string text = input.Trim();
        if (text.Length < 3 || text[0] != '_' || text[^1] != '_')
        {
            return false;
        }

        int depth = 0;
        bool residue = false;
        for (int i = 1; i < text.Length - 1; i++)
        {
            char c = text[i];
            if (c == '[')
            {
                depth++;
            }
            else if (c == ']')
            {
                if (--depth < 0)
                {
                    return false;
                }
            }
            else if (depth == 0)
            {
                if (char.IsLetter(c))
                {
                    residue = true;
                }
                else if (!char.IsWhiteSpace(c))
                {
                    return false;
                }
            }
        }

        return depth == 0 && residue;
    }

    /// <inheritdoc />
    public CanonicalSequence? Parse(
        string input,
        ConversionWarnings? warnings = null,
        SequenceConversionHandlingMode mode = SequenceConversionHandlingMode.ThrowException)
    {
        warnings ??= new ConversionWarnings();
        if (string.IsNullOrWhiteSpace(input))
        {
            return Error(warnings, mode, ConversionFailureReason.InvalidSequence, "Input sequence is null or empty.");
        }

        string text = input.Trim();
        if (text.Length < 2 || text[0] != '_' || text[^1] != '_')
        {
            return Error(warnings, mode, ConversionFailureReason.UnknownFormat,
                $"A Spectronaut sequence is wrapped in underscores, as in _PEPTIDE_: '{input}'.");
        }

        var residues = new StringBuilder();
        var modifications = new List<CanonicalModification>();
        bool lastResidueModified = false;
        bool nTerminusModified = false;
        int end = text.Length - 1;

        for (int i = 1; i < end; i++)
        {
            char c = text[i];
            if (char.IsLetter(c))
            {
                residues.Append(c);
                lastResidueModified = false;
                continue;
            }

            if (char.IsWhiteSpace(c))
            {
                continue;
            }

            if (c != '[')
            {
                return Error(warnings, mode, ConversionFailureReason.UnknownFormat,
                    $"Unexpected character '{c}' at position {i} of '{input}'.");
            }

            int close = ClosingBracket(text, i, end);
            if (close < 0)
            {
                return Error(warnings, mode, ConversionFailureReason.UnknownFormat,
                    $"Unclosed bracket at position {i} of '{input}'.");
            }

            string token = text.Substring(i + 1, close - i - 1).Trim();
            i = close;

            ModificationPositionType position;
            int? residueIndex = null;
            char? target = null;
            if (residues.Length == 0)
            {
                if (nTerminusModified)
                {
                    return Error(warnings, mode, ConversionFailureReason.UnknownFormat,
                        $"More than one modification at the N-terminus of '{input}'.");
                }

                position = ModificationPositionType.NTerminus;
                nTerminusModified = true;
            }
            else if (IsLastToken(text, close, end) && NamesCTerminus(token))
            {
                position = ModificationPositionType.CTerminus;
                target = residues[^1];
            }
            else
            {
                if (lastResidueModified)
                {
                    return Error(warnings, mode, ConversionFailureReason.UnknownFormat,
                        $"More than one modification on residue {residues.Length} of '{input}'.");
                }

                position = ModificationPositionType.Residue;
                residueIndex = residues.Length - 1;
                target = residues[^1];
                lastResidueModified = true;
            }

            if (Modification(token, position, residueIndex, target, input, warnings, mode) is not { } modification)
            {
                return null;
            }

            modifications.Add(modification);
        }

        if (residues.Length == 0)
        {
            return Error(warnings, mode, ConversionFailureReason.InvalidSequence, $"No residues in '{input}'.");
        }

        // An N-terminal modification sits on the first residue, as CanonicalModification.AtNTerminus records it
        char first = residues[0];
        var placed = modifications
            .Select(m => m.PositionType == ModificationPositionType.NTerminus ? m with { TargetResidue = first } : m)
            .ToImmutableArray();
        return new CanonicalSequence(residues.ToString(), placed, FormatName);
    }

    private static CanonicalModification? Modification(string token, ModificationPositionType position, int? residueIndex,
        char? target, string input, ConversionWarnings warnings, SequenceConversionHandlingMode mode)
    {
        if (token.Length == 0)
        {
            return Fail(warnings, mode, token, $"An empty modification in '{input}'.");
        }

        if (token[0] is not ('+' or '-'))
        {
            return new CanonicalModification(position, residueIndex, target, token);
        }

        if (double.TryParse(token, NumberStyles.AllowLeadingSign | NumberStyles.AllowDecimalPoint, CultureInfo.InvariantCulture,
                out double mass))
        {
            return new CanonicalModification(position, residueIndex, target, token, mass);
        }

        ChemicalFormula formula;
        try
        {
            formula = ChemicalFormula.ParseFormula(token[1..].Trim());
        }
        catch (Exception e) when (e is MzLibUtil.MzLibException or FormatException or ArgumentException or KeyNotFoundException)
        {
            return Fail(warnings, mode, token, $"'{token}' in '{input}' is neither a mass nor a chemical formula.");
        }

        if (token[0] == '-')
        {
            formula.Multiply(-1);
        }

        return new CanonicalModification(position, residueIndex, target, token, formula.MonoisotopicMass, formula);
    }

    /// <summary>True when the bracket closing at <paramref name="close"/> is the last thing before the closing underscore.</summary>
    private static bool IsLastToken(string text, int close, int end) => text.AsSpan(close + 1, end - close - 1).IsWhiteSpace();

    /// <summary>True when the modification's site list names a C-terminus: "Amidated (Protein C-term)".</summary>
    private static bool NamesCTerminus(string token)
    {
        int open = token.LastIndexOf('(');
        return open >= 0 && token.EndsWith(')')
                         && token[open..].Contains("C-term", StringComparison.OrdinalIgnoreCase);
    }

    private static int ClosingBracket(string text, int open, int end)
    {
        int depth = 0;
        for (int i = open; i < end; i++)
        {
            if (text[i] == '[')
            {
                depth++;
            }
            else if (text[i] == ']' && --depth == 0)
            {
                return i;
            }
        }

        return -1;
    }

    private static CanonicalModification? Fail(ConversionWarnings warnings, SequenceConversionHandlingMode mode, string token,
        string message)
    {
        warnings.AddIncompatibleItem(token);
        SequenceConversionHelpers.HandleParserError(warnings, mode, ConversionFailureReason.IncompatibleModifications, message);
        return null;
    }

    private static CanonicalSequence? Error(ConversionWarnings warnings, SequenceConversionHandlingMode mode,
        ConversionFailureReason reason, string message) =>
        SequenceConversionHelpers.HandleParserError(warnings, mode, reason, message);
}
