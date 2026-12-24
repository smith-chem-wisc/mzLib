using System.Text;
using System.Text.RegularExpressions;

namespace Omics.SequenceConversion;

/// <summary>
/// Parses MaxQuant's modified sequences into <see cref="CanonicalSequence"/>: the Modified sequence column of msms.txt,
/// evidence.txt and modificationSpecificPeptides.txt.
/// </summary>
/// <remarks>
/// <list type="bullet">
/// <item>The notation is Spectronaut's with round brackets: <c>_(Acetyl (Protein N-term))M(Oxidation (M))PEPTIDE_</c>.
/// The outer brackets are read as square ones and the result as <see cref="SpectronautSequenceParser"/> reads it, so
/// placement is the same: a modification follows its residue, one before the first residue is N-terminal, and one after
/// the last residue is C-terminal when its site list names a C-terminus. Names are kept as written, for
/// <see cref="SpectronautModificationLookup"/> to resolve.</item>
/// <item>Up to MaxQuant 1.6.6, a modification is written as a two-letter token, the first two letters of its name
/// lower-cased: <c>_(ac)AAAAAAAAGDS(ph)DSWDADTFSMEDPVRK_</c>. A parser given the modification names (a row's
/// Modifications column, or the search's variable modifications) writes each token's name in its place; when two names
/// share a token, the position decides, and a token it cannot decide is refused. <see cref="Instance"/> has no names,
/// so it refuses every token.</item>
/// <item>MaxQuant does not write fixed modifications in the sequence.</item>
/// </list>
/// </remarks>
public sealed class MaxQuantSequenceParser : ISequenceParser
{
    /// <summary>The shared instance, with no modification names: it reads full names and refuses two-letter tokens.</summary>
    public static MaxQuantSequenceParser Instance { get; } = new([]);

    // "2 Oxidation (M)": the count the Modifications column puts before a name seen more than once
    private static readonly Regex Count = new(@"^\d+\s+", RegexOptions.Compiled);

    // "Phospho (STY)": the site list that ends a name
    private static readonly Regex SiteList = new(@" \((?<sites>[^()]*)\)$", RegexOptions.Compiled);

    private readonly IReadOnlyList<string> _names;

    /// <summary>A parser that writes each two-letter token's name in its place.</summary>
    /// <param name="modificationNames">
    /// MaxQuant's names of the modifications a token can stand for: <c>Oxidation (M)</c>. A count before a name
    /// (<c>2 Oxidation (M)</c>, as the Modifications column writes it) and <c>Unmodified</c> are ignored; split the
    /// column first (on <c>,</c> in msms.txt and evidence.txt, <c>;</c> in modificationSpecificPeptides.txt).
    /// </param>
    public MaxQuantSequenceParser(IEnumerable<string> modificationNames)
    {
        ArgumentNullException.ThrowIfNull(modificationNames);
        _names = modificationNames
            .Select(name => Count.Replace(name?.Trim() ?? "", ""))
            .Where(name => name.Length >= 2 && !name.Equals("Unmodified", StringComparison.OrdinalIgnoreCase))
            .Distinct(StringComparer.Ordinal)
            .ToArray();
    }

    /// <inheritdoc />
    public string FormatName => MaxQuantSequenceFormatSchema.Instance.FormatName;

    /// <inheritdoc />
    public SequenceFormatSchema Schema => MaxQuantSequenceFormatSchema.Instance;

    /// <summary>
    /// True for text wrapped in underscores, with balanced round brackets and a residue between them. A two-letter token
    /// counts, whether or not this parser can expand it; square brackets do not (that is Spectronaut's notation).
    /// </summary>
    public bool CanParse(string input)
    {
        if (string.IsNullOrWhiteSpace(input))
        {
            return false;
        }

        string text = input.Trim();
        return text.Length >= 3 && text[0] == '_' && text[^1] == '_'
               && Bracket(text, input, expand: false) is { Text: { } bracketed }
               && SpectronautSequenceParser.Instance.CanParse(bracketed);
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
                $"A MaxQuant sequence is wrapped in underscores, as in _PEPTIDE_: '{input}'.");
        }

        var bracketed = Bracket(text, input, expand: true);
        if (bracketed.Text is not { } spectronaut)
        {
            warnings.AddIncompatibleItem(bracketed.Token!);
            return Error(warnings, mode, bracketed.Reason, bracketed.Problem!);
        }

        // Spectronaut's parser reads the rest; a refusal is passed on quoting the sequence as MaxQuant wrote it
        var read = new ConversionWarnings();
        if (SpectronautSequenceParser.Instance.Parse(spectronaut, read, SequenceConversionHandlingMode.ReturnNull) is not { } sequence)
        {
            foreach (string item in read.IncompatibleItems)
            {
                warnings.AddIncompatibleItem(item);
            }

            string problem = read.Errors.Count > 0 ? read.Errors[^1].Replace(spectronaut, input) : $"Could not read '{input}'.";
            return Error(warnings, mode, read.FailureReason ?? ConversionFailureReason.UnknownFormat, problem);
        }

        return sequence with { SourceFormat = FormatName };
    }

    /// <summary>
    /// The sequence with its outer round brackets made square, and each two-letter token replaced by its name when
    /// <paramref name="expand"/> is set; or, when it cannot be read, why. Structure is checked here, so that each
    /// message gives a position in the text MaxQuant wrote.
    /// </summary>
    private (string? Text, string? Problem, ConversionFailureReason Reason, string? Token) Bracket(string text, string input, bool expand)
    {
        var bracketed = new StringBuilder(text.Length).Append('_');
        int end = text.Length - 1;
        char? residue = null;
        for (int i = 1; i < end; i++)
        {
            char c = text[i];
            if (c == '(')
            {
                int close = ClosingBracket(text, i, end);
                if (close < 0)
                {
                    return (null, $"Unclosed bracket at position {i} of '{input}'.", ConversionFailureReason.UnknownFormat, text[i..end]);
                }

                string token = text.Substring(i + 1, close - i - 1).Trim();
                int square = token.IndexOfAny(['[', ']']);
                if (square >= 0)
                {
                    int at = text.IndexOf(token[square], i);
                    return (null, $"Unexpected character '{token[square]}' at position {at} of '{input}'.", ConversionFailureReason.UnknownFormat, token);
                }

                if (expand && IsToken(token))
                {
                    bool last = text.AsSpan(close + 1, end - close - 1).IsWhiteSpace();
                    var (name, problem) = Expand(token, residue, last, input);
                    if (name is null)
                    {
                        return (null, problem, ConversionFailureReason.IncompatibleModifications, token);
                    }

                    token = name;
                }

                bracketed.Append('[').Append(token).Append(']');
                i = close;
            }
            else if (char.IsLetter(c) || char.IsWhiteSpace(c))
            {
                residue = char.IsLetter(c) ? c : residue;
                bracketed.Append(c);
            }
            else
            {
                return (null, $"Unexpected character '{c}' at position {i} of '{input}'.", ConversionFailureReason.UnknownFormat, c.ToString());
            }
        }

        return (bracketed.Append('_').ToString(), null, default, null);
    }

    /// <summary>
    /// The name a two-letter token stands for. When several share it, the position decides: before the first residue,
    /// a name of an N-terminal modification; after the last, one of a C-terminal modification or of that residue's;
    /// elsewhere, one whose site list holds the residue. A name with no site list fits anywhere.
    /// </summary>
    private (string? Name, string? Problem) Expand(string token, char? residue, bool last, string input)
    {
        var sharing = _names.Where(name => name[..2].Equals(token, StringComparison.OrdinalIgnoreCase)).ToList();
        var fitting = sharing.Count > 1 ? sharing.Where(name => Fits(name, residue, last)).ToList() : sharing;

        return fitting.Count == 1
            ? (fitting[0], null)
            : sharing.Count > 1
                ? (null, $"The two-letter token '({token})' in '{input}' could be {string.Join(" or ", sharing)}, and its position does not decide.")
                : _names.Count == 0
                    ? (null, $"MaxQuant's two-letter token '({token})' in '{input}' needs the modification names it abbreviates: " +
                             "give the parser the row's Modifications, or the search's variable modifications.")
                    : (null, $"The two-letter token '({token})' in '{input}' abbreviates none of {string.Join(", ", _names)}.");
    }

    private static bool Fits(string name, char? residue, bool last)
    {
        var match = SiteList.Match(name);
        if (!match.Success)
        {
            return true;
        }

        string sites = match.Groups["sites"].Value;
        if (residue is null)
        {
            return sites.Contains("N-term", StringComparison.OrdinalIgnoreCase);
        }

        if (sites.Contains("term", StringComparison.OrdinalIgnoreCase))
        {
            return last && sites.Contains("C-term", StringComparison.OrdinalIgnoreCase);
        }

        return sites.Contains(residue.Value);
    }

    /// <summary>True for MaxQuant's two-letter tokens, which are lower case: <c>ac</c>, <c>ox</c>.</summary>
    private static bool IsToken(string token) => token.Length == 2 && char.IsAsciiLetterLower(token[0]) && char.IsAsciiLetterLower(token[1]);

    private static int ClosingBracket(string text, int open, int end)
    {
        int depth = 0;
        for (int i = open; i < end; i++)
        {
            if (text[i] == '(')
            {
                depth++;
            }
            else if (text[i] == ')' && --depth == 0)
            {
                return i;
            }
        }

        return -1;
    }

    private static CanonicalSequence? Error(ConversionWarnings warnings, SequenceConversionHandlingMode mode,
        ConversionFailureReason reason, string message) =>
        SequenceConversionHelpers.HandleParserError(warnings, mode, reason, message);
}
