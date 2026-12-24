using System.Globalization;
using System.Xml;
using System.Xml.Linq;
using MzLibUtil;

namespace Readers
{
    /// <summary>
    /// MaxQuant's mqpar.xml: the run's whole configuration, read for its raw files and their parameter groups.
    /// </summary>
    /// <remarks>
    /// <para>
    /// The raw files are four parallel lists at the top: filePaths, experiments, fractions and paramGroupIndices. Each
    /// parameter group (parameterGroups/parameterGroup) holds the enzymes, the modifications, the isobaric labels, the
    /// multiplicity with its label sets, and the LC-MS run type. One search can hold several groups. Fixed modifications sit
    /// at the top up to MaxQuant 1.6.1 and in each group from 1.6.10; a group without its own takes the top-level list.
    /// Measured on mqpar.xml files of MaxQuant 1.5.2.8 to 2.1.0.0.
    /// </para>
    /// <para>
    /// Values are as written, without interpretation: a fraction of 32767 is MaxQuant's "no fraction", and an empty
    /// experiment is blank. File paths are the writer's local paths.
    /// </para>
    /// </remarks>
    public sealed class MaxQuantRunConfiguration
    {
        private MaxQuantRunConfiguration(string filePath, string? version, IReadOnlyList<string> fixedModifications,
            IReadOnlyList<MaxQuantRawFileSettings> rawFiles, IReadOnlyList<MaxQuantParameterGroup> parameterGroups)
        {
            FilePath = filePath;
            Version = version;
            FixedModifications = fixedModifications;
            RawFiles = rawFiles;
            ParameterGroups = parameterGroups;
        }

        public string FilePath { get; }

        /// <summary>maxQuantVersion; null in files that do not record it (MaxQuant 1.2).</summary>
        public string? Version { get; }

        /// <summary>The top-level fixed modifications (MaxQuant up to 1.6.1); empty when the groups hold them.</summary>
        public IReadOnlyList<string> FixedModifications { get; }

        /// <summary>One entry per raw file, in file order.</summary>
        public IReadOnlyList<MaxQuantRawFileSettings> RawFiles { get; }

        /// <summary>The parameter groups, in order; <see cref="MaxQuantRawFileSettings.ParameterGroup"/> indexes this list.</summary>
        public IReadOnlyList<MaxQuantParameterGroup> ParameterGroups { get; }

        /// <exception cref="FileNotFoundException">The file does not exist.</exception>
        /// <exception cref="MzLibException">The file is not MaxQuant's mqpar.xml, its raw-file lists differ in length, or it
        /// cannot be read; the message names it.</exception>
        public static MaxQuantRunConfiguration Read(string filePath)
        {
            if (!File.Exists(filePath))
                throw new FileNotFoundException($"MaxQuant mqpar.xml not found: '{filePath}'", filePath);

            XElement root;
            try
            {
                root = XDocument.Load(filePath).Root!;
            }
            catch (Exception e) when (e is XmlException or IOException or UnauthorizedAccessException)
            {
                throw new MzLibException($"Could not read MaxQuant mqpar.xml '{filePath}': {e.Message}", e);
            }

            if (root.Name.LocalName != "MaxQuantParams")
                throw new MzLibException($"'{filePath}' is not MaxQuant's mqpar.xml: its root is <{root.Name.LocalName}>, not <MaxQuantParams>.");

            var topFixed = Strings(root.Element("fixedModifications"));
            var groups = root.Element("parameterGroups")?.Elements("parameterGroup")
                .Select(group => new MaxQuantParameterGroup(group, topFixed)).ToList() ?? [];

            // Values, not Strings: the four lists are parallel, and a blank experiment must stay blank, not vanish
            var paths = Values(root.Element("filePaths"));
            var experiments = Values(root.Element("experiments"));
            var fractions = Values(root.Element("fractions"));
            var groupIndices = Values(root.Element("paramGroupIndices"));
            foreach (var (name, count) in new[] { ("experiments", experiments.Count), ("fractions", fractions.Count), ("paramGroupIndices", groupIndices.Count) })
                if (count != 0 && count != paths.Count)
                    throw new MzLibException($"MaxQuant mqpar.xml '{filePath}' lists {paths.Count} raw files but {count} {name}.");

            var rawFiles = paths.Select((path, i) => new MaxQuantRawFileSettings(
                path,
                i < experiments.Count ? experiments[i] : null,
                i < fractions.Count ? Integer(fractions[i]) : null,
                i < groupIndices.Count ? Integer(groupIndices[i]) : null)).ToList();

            return new MaxQuantRunConfiguration(filePath, Stated(root.Element("maxQuantVersion")?.Value), topFixed, rawFiles, groups);
        }

        /// <summary>The text of each child element (string, short, int, ...), empty for an empty one.</summary>
        internal static IReadOnlyList<string> Values(XElement? list) => list?.Elements().Select(e => e.Value.Trim()).ToList() ?? [];

        /// <summary>The non-empty texts of a list of strings.</summary>
        internal static IReadOnlyList<string> Strings(XElement? list) => Values(list).Where(v => v.Length > 0).ToList();

        internal static int? Integer(string? text) =>
            int.TryParse(text, NumberStyles.Integer, CultureInfo.InvariantCulture, out int value) ? value : null;

        internal static string? Stated(string? text) => string.IsNullOrWhiteSpace(text) ? null : text.Trim();
    }

    /// <summary>One raw file of mqpar.xml, as written.</summary>
    /// <param name="Path">The raw file's path on the writer's machine.</param>
    /// <param name="Experiment">The experiment; empty when blank, null when mqpar.xml has no experiments list.</param>
    /// <param name="Fraction">The fraction as written; 32767 is MaxQuant's "no fraction".</param>
    /// <param name="ParameterGroup">The index into <see cref="MaxQuantRunConfiguration.ParameterGroups"/>.</param>
    public sealed record MaxQuantRawFileSettings(string Path, string? Experiment, int? Fraction, int? ParameterGroup);

    /// <summary>One parameter group of mqpar.xml: the search settings of the raw files that name it.</summary>
    public sealed class MaxQuantParameterGroup
    {
        internal MaxQuantParameterGroup(XElement group, IReadOnlyList<string> topLevelFixed)
        {
            Enzymes = MaxQuantRunConfiguration.Strings(group.Element("enzymes"));
            EnzymeMode = MaxQuantRunConfiguration.Integer(group.Element("enzymeMode")?.Value);
            VariableModifications = MaxQuantRunConfiguration.Strings(group.Element("variableModifications"));
            var ownFixed = MaxQuantRunConfiguration.Strings(group.Element("fixedModifications"));
            FixedModifications = group.Element("fixedModifications") is null ? topLevelFixed : ownFixed;
            Multiplicity = MaxQuantRunConfiguration.Integer(group.Element("multiplicity")?.Value);
            MaxMissedCleavages = MaxQuantRunConfiguration.Integer(group.Element("maxMissedCleavages")?.Value);
            LcmsRunType = MaxQuantRunConfiguration.Stated(group.Element("lcmsRunType")?.Value);
            Labels = MaxQuantRunConfiguration.Values(group.Element("labelMods"))
                .Select(set => (IReadOnlyList<string>)set.Split(';', StringSplitOptions.RemoveEmptyEntries | StringSplitOptions.TrimEntries))
                .ToList();
            IsobaricLabels = group.Element("isobaricLabels")?.Elements("IsobaricLabelInfo")
                .Select(info => new MaxQuantIsobaricLabel(
                    info.Element("internalLabel")?.Value.Trim() ?? "",
                    MaxQuantRunConfiguration.Stated(info.Element("terminalLabel")?.Value)))
                .ToList() ?? [];
        }

        /// <summary>The enzymes (<c>Trypsin/P</c>).</summary>
        public IReadOnlyList<string> Enzymes { get; }

        /// <summary>enzymeMode as written: 0 specific, 1 semispecific, ...</summary>
        public int? EnzymeMode { get; }

        /// <summary>The variable modifications, by MaxQuant name (<c>Oxidation (M)</c>).</summary>
        public IReadOnlyList<string> VariableModifications { get; }

        /// <summary>The group's fixed modifications, or the top-level ones when the group lists none of its own (MaxQuant up to 1.6.1).</summary>
        public IReadOnlyList<string> FixedModifications { get; }

        /// <summary>The number of label channels (1 label-free, 2 or 3 for SILAC and dimethyl).</summary>
        public int? Multiplicity { get; }

        public int? MaxMissedCleavages { get; }

        /// <summary><c>Standard</c>, <c>Reporter ion MS2</c>, <c>Reporter ion MS3</c>, ...</summary>
        public string? LcmsRunType { get; }

        /// <summary>The label set of each channel, in order (<c>Arg10;Lys8</c>); empty for an unlabelled channel.</summary>
        public IReadOnlyList<IReadOnlyList<string>> Labels { get; }

        /// <summary>The isobaric channels, in order: their lysine and N-terminal labels (<c>TMTpro16plex-Lys126C</c>).</summary>
        public IReadOnlyList<MaxQuantIsobaricLabel> IsobaricLabels { get; }
    }

    /// <summary>One isobaric channel of a parameter group.</summary>
    /// <param name="InternalLabel">The label on lysine (<c>TMTpro16plex-Lys126C</c>).</param>
    /// <param name="TerminalLabel">The label on the N-terminus (<c>TMTpro16plex-Nter126C</c>), when given.</param>
    public sealed record MaxQuantIsobaricLabel(string InternalLabel, string? TerminalLabel);
}
