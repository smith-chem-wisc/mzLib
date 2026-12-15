using MzLibUtil;
using Newtonsoft.Json;
using Newtonsoft.Json.Linq;
using NUnit.Framework;
using System;
using System.Diagnostics.CodeAnalysis;
using System.IO;
using System.Linq;
using System.Text.RegularExpressions;
using UsefulProteomicsDatabases;
using YamlDotNet.Core;
using YamlDotNet.RepresentationModel;

namespace Test.DatabaseTests;

/// <summary>
/// PRIDE's pinned submission rules (<see cref="PrideSubmissionRules"/>): that the embedded JSON is the conversion of the
/// pinned YAML beside it, and that the generic profile files MetaMorpheus's deposit as PRIDE's portal did (trials 1-3,
/// 2026-11-17 and 11-18).
/// </summary>
[TestFixture]
[ExcludeFromCodeCoverage]
public class PrideSubmissionRulesTests
{
    private static string PinnedYamlPath =>
        Path.Combine(TestContext.CurrentContext.TestDirectory, "DatabaseTests", "PrideSubmissionRules", "pride-submission-validation.yaml");

    /// <summary>
    /// The embedded JSON must be exactly what the pinned YAML says. On a mismatch this writes the JSON the YAML gives
    /// beside the test output and names it: to re-pin, replace the YAML, run this, and copy that file over
    /// <c>Resources/pride-submission-validation.json</c> (Resources/PROVENANCE.md).
    /// </summary>
    [Test]
    public void PinnedJsonIsTheConversionOfThePinnedYaml()
    {
        var yaml = new YamlStream();
        using (var reader = new StreamReader(PinnedYamlPath))
            yaml.Load(reader);
        Assert.That(yaml.Documents, Has.Count.EqualTo(1));
        JToken expected = ToJson(yaml.Documents[0].RootNode);

        JToken embedded = JToken.Parse(PrideSubmissionRules.ReadPinnedJson());
        if (!JToken.DeepEquals(expected, embedded))
        {
            string written = Path.Combine(TestContext.CurrentContext.WorkDirectory, "pride-submission-validation.expected.json");
            File.WriteAllText(written, expected.ToString(Formatting.Indented) + "\n");
            Assert.Fail($"The embedded rules are not the pinned YAML's conversion. The conversion is at {written}.");
        }
    }

    /// <summary>
    /// YAML to JSON as YAML 1.2's core schema reads a plain scalar: an integer, a float, true or false, or null when it
    /// looks like one, else a string. A quoted scalar is always a string ("2.4.7" stays one). Aliases arrive already
    /// resolved to their anchored node.
    /// </summary>
    private static JToken ToJson(YamlNode node)
    {
        switch (node)
        {
            case YamlMappingNode mapping:
                var obj = new JObject();
                foreach (var pair in mapping.Children)
                    obj.Add(((YamlScalarNode)pair.Key).Value!, ToJson(pair.Value));
                return obj;
            case YamlSequenceNode sequence:
                return new JArray(sequence.Children.Select(ToJson));
            case YamlScalarNode scalar:
                string value = scalar.Value ?? "";
                if (scalar.Style != ScalarStyle.Plain) return new JValue(value);
                if (value is "" or "~" or "null" or "Null" or "NULL") return JValue.CreateNull();
                if (value is "true" or "True" or "TRUE") return new JValue(true);
                if (value is "false" or "False" or "FALSE") return new JValue(false);
                if (Regex.IsMatch(value, "^[-+]?[0-9]+$")) return new JValue(long.Parse(value));
                if (Regex.IsMatch(value, @"^[-+]?(\.[0-9]+|[0-9]+(\.[0-9]*)?)([eE][-+]?[0-9]+)?$"))
                    return new JValue(double.Parse(value, System.Globalization.CultureInfo.InvariantCulture));
                return new JValue(value);
            default:
                throw new NotSupportedException($"Unexpected YAML node {node.NodeType}.");
        }
    }

    [Test]
    public void PinnedRulesAreVersion247WithTheGenericProfile()
    {
        var rules = PrideSubmissionRules.Pinned;
        Assert.That(rules.Version, Is.EqualTo("2.4.7"));
        Assert.That(rules.ProfileIds, Does.Contain(PrideSubmissionRules.GenericProfileId));
        Assert.That(rules.ProfileIds, Does.Contain("maxquant"));
        Assert.That(rules.ProfileIds, Does.Not.Contain("metamorpheus"), "PRIDE has published a MetaMorpheus profile: use it");
    }

    /// <summary>What the portal did with the trials' files under MetaMorpheus, which applied the generic profile.</summary>
    [TestCase("slicedMouse.raw", PrideFileCategory.Raw)]
    [TestCase("slicedMouse.mzML.gz", PrideFileCategory.Raw)]
    [TestCase("slicedMouse.mzML", PrideFileCategory.Peak)]
    [TestCase("slicedMouse.mzid", PrideFileCategory.Standard)]
    [TestCase("slicedMouseDatabase.fasta", PrideFileCategory.Fasta)]
    [TestCase("experiment.sdrf.tsv", PrideFileCategory.Metadata)]
    [TestCase("results.txt", PrideFileCategory.Analysis)]
    [TestCase("AllQuantifiedPeaks.tsv", PrideFileCategory.Analysis)]
    [TestCase("GPTMD.xml", PrideFileCategory.Analysis)] // ".xml" became an analysis name in 2.4.5 (c2763325)
    [TestCase("checksum.txt", PrideFileCategory.Other)] // the portal's, not the YAML's: ".txt" would be Analysis
    [TestCase("submission.px", PrideFileCategory.Other)]
    [TestCase("slicedMouse.mzID", PrideFileCategory.Other)] // case-sensitive, as on PRIDE's Linux servers
    [TestCase("slicedMouse.RAW", PrideFileCategory.Other)]
    [TestCase("slicedMouseDatabase.fasta.gz", PrideFileCategory.Other)]
    [TestCase("AllPSMs.psmtsv", PrideFileCategory.Other)]
    public void GenericProfileFilesByName(string name, PrideFileCategory expected)
    {
        Assert.That(PrideSubmissionCheck.CategoryOf(name), Is.EqualTo(expected));
    }

    [Test]
    public void ASpectralLibraryTsvIsAnalysisUnlessTheSearchUsedALibrary()
    {
        Assert.That(PrideSubmissionCheck.CategoryOf("library.blib"), Is.EqualTo(PrideFileCategory.Other));
        Assert.That(PrideSubmissionCheck.CategoryOf("library.blib", conditionFlags: new[] { "library_search" }),
            Is.EqualTo(PrideFileCategory.SpectralLibrary));
        Assert.That(PrideSubmissionCheck.CategoryOf("library.tsv", conditionFlags: new[] { "library_search" }),
            Is.EqualTo(PrideFileCategory.Analysis), "the analysis entry comes first in the generic profile");
    }

    [TestCase("slicedMouse.mzID", "slicedMouse.mzid")]
    [TestCase("slicedMouse.RAW", "slicedMouse.raw")]
    [TestCase("slicedMouse.MZML", "slicedMouse.mzML")]
    [TestCase("db.FASTA", "db.fasta")]
    [TestCase("slicedMouse.raw", null)]
    [TestCase("AllPSMs.psmtsv", null)]
    [TestCase("", null)]
    public void CaseFixedNameGivesTheNamePrideMatches(string name, string expected)
    {
        Assert.That(PrideSubmissionCheck.CaseFixedName(name), Is.EqualTo(expected));
    }

    [Test]
    public void PatternsFollowPridesGlob()
    {
        var regex = PrideFileRule.ToRegex("{prefix}.d.zip");
        Assert.That(regex.IsMatch("run.d.zip"), Is.True);
        Assert.That(regex.IsMatch(".d.zip"), Is.True, "{prefix} may be empty");
        Assert.That(regex.IsMatch("run.dXzip"), Is.False, "a dot is a dot");
        Assert.That(PrideFileRule.ToRegex("combined_*.tsv").IsMatch("combined_ion.tsv"), Is.True);
        Assert.That(PrideFileRule.ToRegex("file?.txt").IsMatch("file1.txt"), Is.True);
        Assert.That(PrideFileRule.ToRegex("file?.txt").IsMatch("file12.txt"), Is.False);
    }

    [TestCase("not json")]
    [TestCase("{}")]
    [TestCase("{\"version\": \"1\"}")]
    [TestCase("{\"version\": \"1\", \"tools\": [{\"id\": \"x\", \"files\": [{\"name\": \"a\", \"category\": \"NOPE\"}]}], \"raw_formats\": []}")]
    [TestCase("{\"version\": \"1\", \"tools\": [{\"id\": \"x\"}, {\"id\": \"x\"}], \"raw_formats\": []}")]
    public void RulesThatAreNotTheShapeThrowMzLibException(string json)
    {
        Assert.Throws<MzLibException>(() => PrideSubmissionRules.Parse(json));
    }

    [Test]
    public void AnUnknownProfileIsAnArgumentException()
    {
        var e = Assert.Throws<ArgumentException>(() => PrideSubmissionCheck.CategoryOf("x.raw", profileId: "metamorpheus"));
        Assert.That(e!.Message, Does.Contain("generic"), "names the profiles there are");
    }
}
