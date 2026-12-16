#nullable enable
using System;
using System.Collections.Generic;
using System.Linq;
using System.Text;

namespace UsefulProteomicsDatabases
{
    /// <summary>
    /// Totals the characters <see cref="ProteinDbLoader.SanitizeAminoAcidSequence(string, char, IDictionary{string, int})"/>
    /// replaced across one database, so a loader can report them once instead of per entry.
    /// </summary>
    internal sealed class UnrecognizedResidueTally
    {
        private const int MaxExampleAccessions = 3;

        private readonly char _replacementCharacter;
        private readonly Dictionary<string, int> _totals = new();
        private readonly Dictionary<string, int> _perEntry = new();
        private readonly List<string> _exampleAccessions = new();

        public UnrecognizedResidueTally(char replacementCharacter)
        {
            _replacementCharacter = replacementCharacter;
        }

        public int AffectedEntries { get; private set; }

        public string Sanitize(string sequence, string accession)
        {
            _perEntry.Clear();
            string sanitized = ProteinDbLoader.SanitizeAminoAcidSequence(sequence, _replacementCharacter, _perEntry);
            if (_perEntry.Count == 0)
            {
                return sanitized;
            }

            AffectedEntries++;
            if (_exampleAccessions.Count < MaxExampleAccessions)
            {
                _exampleAccessions.Add(accession);
            }
            foreach (var (characters, count) in _perEntry)
            {
                _totals[characters] = _totals.GetValueOrDefault(characters) + count;
            }
            return sanitized;
        }

        /// <returns>Null when nothing was replaced.</returns>
        public string? ToWarning(string databaseLocation)
        {
            if (AffectedEntries == 0)
            {
                return null;
            }

            string replaced = string.Join(", ", _totals
                .OrderByDescending(kv => kv.Value)
                .ThenBy(kv => kv.Key, StringComparer.Ordinal)
                .Select(kv => $"{Describe(kv.Key)} ({kv.Value})"));
            string entries = AffectedEntries == 1 ? "1 sequence" : $"{AffectedEntries} sequences";

            return $"{ProteinDbLoader.UnrecognizedResidueWarningPrefix} {entries} contained characters that are not recognized amino acids, "
                + $"replaced with '{_replacementCharacter}': {replaced}. "
                + $"First affected entries: {string.Join(", ", _exampleAccessions)}. Database: {databaseLocation}";
        }

        // Control and non-ASCII characters are spelled out, since many are invisible in a log.
        private static string Describe(string characters)
        {
            if (characters.All(c => c >= 0x20 && c < 0x7F))
            {
                return $"'{characters}'";
            }

            var codePoints = new StringBuilder();
            for (int i = 0; i < characters.Length; i += char.IsSurrogatePair(characters, i) ? 2 : 1)
            {
                if (codePoints.Length > 0)
                {
                    codePoints.Append(' ');
                }
                int codePoint = char.IsSurrogatePair(characters, i) ? char.ConvertToUtf32(characters, i) : characters[i];
                codePoints.Append($"U+{codePoint:X4}");
            }
            return characters.Any(char.IsControl) ? codePoints.ToString() : $"'{characters}' ({codePoints})";
        }
    }
}
