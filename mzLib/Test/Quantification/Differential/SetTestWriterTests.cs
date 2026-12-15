using System;
using System.Collections.Generic;
using System.Diagnostics.CodeAnalysis;
using System.IO;
using System.Linq;
using System.Text;
using System.Text.Json;
using NUnit.Framework;
using Quantification.Differential;

namespace Test.Quantification.Differential;

/// <summary>
/// SETTEST1 S5 (QuantProject <c>DEF-DIFF-SET-FILES</c> v2): the results table, the member table, the metadata and the report
/// of one freeze, written together. One fixture holds every verdict, member state, family and contrast kind and is frozen as
/// the golden files; the cells that could pass for a measurement when nothing was measured have tests of their own.
/// </summary>
[TestFixture]
[ExcludeFromCodeCoverage]
public class SetTestWriterTests
{
    private const string Header = "hypothesis_id\tkind\tprediction\tmember\tspecies\tdataset\tfactor\ttest_level\treference_level\tcontexts\tmrna_log2" +
        "\tindependence\tpost_hoc\tprimary\tnote";

    /// <summary>The contract's columns (DATA-DEFINITIONS v3.12, v3.13, v3.16, v3.51), in its order, with both names.</summary>
    private static readonly string[] ResultContract =
    {
        "definition_id|Definition ID", "tests_sha256|Tests SHA-256", "freeze|Freeze", "hypothesis_id|Hypothesis", "kind|Kind", "prediction|Prediction",
        "level|Level", "dataset|Dataset", "stratum|Stratum", "contrast_label|Contrast", "numerator|Numerator", "denominator|Denominator",
        "contexts|Contexts", "contrast_kind|Contrast Kind", "independence|Independence", "post_hoc|Post Hoc", "quant_basis|Quantification Basis",
        "set_log2_effect|Set Log2 Effect", "se|Standard Error", "df|Degrees of Freedom", "df_method|DF Method", "ci90_low|90% CI Lower",
        "ci90_high|90% CI Upper", "margin_log2|Margin (Log2)", "attenuation_fraction|Attenuation Fraction", "mrna_log2_mean|mRNA Log2 Mean",
        "bound|Tested Bound", "p_value|P-Value", "p_adjusted|Adjusted P-Value", "in_family|In Family", "family|Family", "family_size|Family Size",
        "bb_level|Benjamini-Bogomolov Level", "smallest_margin_passed|Smallest Margin Passed", "verdict|Verdict", "verdict_detail|Verdict Detail",
        "n_members|Members", "n_tested|Members Tested", "n_seen_numerator_only|Seen In Numerator Only", "n_seen_denominator_only|Seen In Denominator Only",
        "n_one_side_agree|One-Side Agreeing", "n_one_side_disagree|One-Side Disagreeing", "n_too_few|Members With Too Few Values",
        "n_incomplete|Members Incomplete", "n_shared_group|Members In A Shared Group", "n_no_group|Members With No Group",
        "n_not_in_rowset|Members Not In The Row Set", "n_unmapped|Members Unmapped", "n_datasets_pooled|Datasets Pooled",
        "tau2|Between-Dataset Variance", "n_datasets_agree|Datasets Agreeing", "p_supported_in_2|P (Supported In At Least 2)",
        "model_used|Model Used", "n_peptides|Peptides", "n_observations|Protein-Sample Values", "normalization|Normalization", "method_version|Method Version",
    };

    private static readonly string[] MemberContract =
    {
        "definition_id|Definition ID", "tests_sha256|Tests SHA-256", "hypothesis_id|Hypothesis", "prediction|Prediction", "member|Member", "dataset|Dataset",
        "stratum|Stratum", "contrast_label|Contrast", "contexts|Contexts", "contrast_kind|Contrast Kind", "quant_basis|Quantification Basis", "post_hoc|Post Hoc",
        "member_accessions_used|Member Accessions", "member_state|Member State", "protein_group|Protein Group", "group_genes|Group Genes",
        "other_groups|Other Groups", "in_set_estimate|In Set Estimate", "stat1_log2_effect|STAT1 Log2 Effect", "stat1_se|STAT1 Standard Error",
        "stat1_df|STAT1 Degrees of Freedom", "stat1_status|STAT1 Status", "n_samples_numerator|Numerator Samples With Value",
        "n_samples_denominator|Denominator Samples With Value", "n_samples_total|Samples In Contrast", "mrna_log2|mRNA Log2",
    };

    // ── fixtures ─────────────────────────────────────────────────────────────

    private static SetTestFreeze Freeze(params string[] rows) =>
        SetTestFreeze.Read(Encoding.UTF8.GetBytes(string.Join('\n', rows.Prepend(Header)) + "\n"), "hypotheses-t");

    /// <summary>A row per member of one hypothesis on one dataset.</summary>
    private static string[] Rows(string id, string prediction, string dataset, string members, string kind = "set", string contexts = "", string mrna = "",
        string independence = "independent", string postHoc = "", string note = "") =>
        members.Split(',').Select(m => string.Join('\t', id, kind, prediction, m, "mouse", dataset, "age group", "old", "young", contexts, mrna, independence,
            m == postHoc ? "yes" : "no", "", note)).ToArray();

    private static string Id(string dataset, QuantBasis basis) => $"{dataset}-{basis.ToMachineName()}";

    /// <summary>
    /// A contrast's outcome as <see cref="SetTest.Run"/> leaves it: <paramref name="states"/> gives the members' states in order, and
    /// <paramref name="effect"/> the estimate, or null with the reason it was not tested.
    /// </summary>
    private static SetContrastOutcome Outcome(SetTestFreeze freeze, QuantBasis basis, string id, string dataset, string states, double? effect, double se = 0.1,
        string? untested = null, string? reason = null, int agree = 0, int disagree = 0, int contrast = 0)
    {
        var part = freeze.Parts.Single(p => p.HypothesisId == id);
        var c = part.Contrasts.Where(x => x.Dataset == dataset).ElementAt(contrast);
        var members = states.Length == 0 ? new List<SetMemberResult>() : c.Members.Zip(states.Split(','), (name, state) => Found(name, state, Id(dataset, basis))).ToList();
        double? mrna = c.Rows[0].MrnaLog2;
        bool set = part.IsSet;
        return new SetContrastOutcome
        {
            Part = part, Contrast = c, Setup = new SetContrastSetup { Stratum = "organism part=liver" }, Members = members, Untested = untested, UntestedReason = reason,
            OneSideAgree = agree, OneSideDisagree = disagree,
            BlockedBy = SetVerdict.IsNoChange(part.Prediction) ? members.Where(m => m.State.StartsWith("seen") || m.State == "incomplete").Select(m => m.Assignment.Member).ToList() : Array.Empty<string>(),
            Test = effect is not { } b ? null : SetVerdict.Test(part.Prediction, new SetEstimate
            {
                Log2Effect = b, StandardError = se, Df = 8, DfMethod = set ? SetModel.DfResidual : "moderated_residual", ModelUsed = set ? SetModel.SetSummary : SetModel.Stat1Row,
                Terms = members.Count(m => m.InEstimate), Peptides = 17, Observations = 30,
            }, mrnaMean: mrna),
        };
    }

    /// <summary>A member in <paramref name="state"/>, with a STAT1 row when it has a group.</summary>
    private static SetMemberResult Found(string name, string state, string analysis)
    {
        bool grouped = !(state is "unmapped" or "no_group" or "shared_group" || state.StartsWith("not_in_rowset:"));
        bool inEstimate = state is "tested" or "incomplete";
        return new SetMemberResult
        {
            Assignment = new SetMemberAssignment
            {
                Member = name, State = state, ProteinGroup = grouped ? "P_" + name : null, GroupGenes = grouped ? new[] { name } : Array.Empty<string>(),
                OtherGroups = grouped ? new[] { "Q1_" + name, "Q2_" + name } : Array.Empty<string>(), MemberAccessionsUsed = state == "unmapped" ? Array.Empty<string>() : new[] { "P_" + name, "Q1_" + name },
            },
            InEstimate = inEstimate,
            Stat1Row = !grouped ? null : new DifferentialResult
            {
                DefinitionId = "QuantProject:DEF-DIFF-ABUNDANCE v1", AnalysisId = analysis, Stratum = "organism part=liver", Grain = "protein_group", FeatureId = "P_" + name,
                Quantity = "abundance", EffectType = "abundance_log2_ratio", ContrastId = "c1", Method = "moderated", MethodVersion = "diff-1.2", Normalization = "global_shared_median",
                Status = inEstimate ? DifferentialStatus.Fitted : state == "too_few" ? DifferentialStatus.BelowSupport("min_2_per_side")
                    : state == "seen_one_side:numerator" ? DifferentialStatus.AbsentInDenominator : DifferentialStatus.AbsentInNumerator,
                Log2Effect = inEstimate ? 1.0 / 3 : null, StandardError = inEstimate ? 0.25 : null, Df = inEstimate ? 9.5 : null,
                NSamplesNumerator = state == "seen_one_side:denominator" ? 0 : 4, NSamplesDenominator = state == "seen_one_side:numerator" ? 0 : 5, NSamplesTotal = 10,
            },
        };
    }

    /// <summary>
    /// Every verdict, member state, family and contrast kind. H01 pools D1 and D2 and is supported; H02 to H05 are one per prediction kind; H06 is a single; H07 a maturation contrast;
    /// H08 not run, H09 not testable; H10 a reproduction and a post hoc contrast; H11 two contrasts of one dataset that differ only in <c>contexts</c>.
    /// </summary>
    private static (SetPoolingResult[] Results, SetResultMetadata Metadata) Everything(DifferentialHeaderStyle style = DifferentialHeaderStyle.Machine)
    {
        var freeze = Freeze(new[]
        {
            Rows("H01", "up", "D1", "A,B,C,D,E,F,G,H,I"), Rows("H01", "up", "D2", "A,B,C"), Rows("H02", "unchanged", "D1", "A,B,C,E,F"), Rows("H03", "not_up", "D1", "A,B,C"),
            Rows("H04", "attenuated_down", "D1", "A,B,C", mrna: "-2"), Rows("H05", "not_down", "D1", "A,B,C"), Rows("H06", "up", "D1", "A", "single"),
            Rows("H07", "down", "D1", "A,B,C", note: "MATURATION CONTRAST: P30 against 12 months"), Rows("H08", "up", "D1", "A,B,C"),
            Rows("H09", "down", "D1", "A,B,C,D,E,F,G,H"), Rows("H10", "up", "D1", "A,B,C", independence: "reproduces [12]"), Rows("H10", "up", "D2", "A,B,C", postHoc: "B"),
            Rows("H11", "up", "D1", "A,B,C", contexts: "sex=female"), Rows("H11", "up", "D1", "A,B,C", contexts: "sex=male", independence: "weak (not a test)"),
        }.SelectMany(r => r).ToArray());
        const string three = "tested,tested,tested";
        SetPoolingResult Run(QuantBasis basis)
        {
            SetContrastOutcome Of(string id, string dataset, string states, double? effect, double se = 0.1, string? untested = null, string? reason = null, int agree = 0, int disagree = 0, int contrast = 0) =>
                Outcome(freeze, basis, id, dataset, states, effect, se, untested, reason, agree, disagree, contrast);
            return SetPooling.Run(freeze, basis, new[]
            {
                Of("H01", "D1", three + ",too_few,too_few,seen_one_side:numerator,shared_group,shared_group,shared_group", 3, agree: 1), Of("H01", "D2", three, 3.25, 0.125),
                Of("H02", "D1", three + ",incomplete,seen_one_side:denominator", 0), Of("H03", "D1", three, 2), Of("H04", "D1", three, -0.5), Of("H05", "D1", three, -0.45, 0.5),
                Of("H06", "D1", "tested", 1.0 / 3), Of("H07", "D1", three, -0.75), Of("H08", "D1", "", null, untested: SetVerdictName.NotRun, reason: SetNotRunReason.SpansStrata),
                Of("H09", "D1", "tested,unmapped,unmapped,no_group,no_group,no_group,not_in_rowset:contaminant,seen_one_side:denominator", null, untested: SetVerdictName.NotTestable, reason: "fewer_than_3_tested"),
                Of("H10", "D1", three, 1), Of("H10", "D2", three, 1), Of("H11", "D1", three, 0.5), Of("H11", "D1", three, 0.75, contrast: 1),
            });
        }
        var bases = new[] { QuantBasis.MbrKept, QuantBasis.MsmsOnly }; // not the files' order
        return (bases.Select(Run).ToArray(), new SetResultMetadata
        {
            Software = new[] { new DifferentialSoftware("caller", "1.2.3"), new DifferentialSoftware("mzLib", "9.9.9") },
            Analyses = bases.SelectMany(b => new[] { "D2", "D1" }.Select(d => new SetAnalysisInput(d, b, Id(d, b),
                new[] { new DifferentialInput("protein_database", d + ".xml", new string('a', 64)) }))).ToArray(),
            HeaderStyle = style,
        });
    }

    /// <summary>Writes into a folder of its own, hands the folder over, and removes it.</summary>
    private static void InFolder(Action<string> use)
    {
        string directory = Path.Combine(Path.GetTempPath(), "mzlib-set-writer-" + Guid.NewGuid().ToString("N"));
        try { use(directory); }
        finally { if (Directory.Exists(directory)) Directory.Delete(directory, true); }
    }

    /// <summary>Each row of a written table as cells by column name; every row must be as wide as the header.</summary>
    private static List<Dictionary<string, string>> Table(string path)
    {
        var lines = File.ReadAllText(path).Split('\n');
        Assert.That(lines[^1], Is.Empty, "a final newline");
        var header = lines[0].Split('\t');
        return lines.Skip(1).SkipLast(1).Select(l =>
        {
            var cells = l.Split('\t');
            Assert.That(cells, Has.Length.EqualTo(header.Length), l);
            return header.Zip(cells).ToDictionary(p => p.First, p => p.Second);
        }).ToList();
    }

    private static (List<Dictionary<string, string>> Results, List<Dictionary<string, string>> Members, JsonElement Metadata) Written(SetPoolingResult[] results, SetResultMetadata metadata)
    {
        (List<Dictionary<string, string>>, List<Dictionary<string, string>>, JsonElement) read = default;
        InFolder(d =>
        {
            SetResultWriter.Write(d, results, metadata);
            using var json = JsonDocument.Parse(File.ReadAllBytes(Path.Combine(d, SetResultWriter.MetadataFileName)));
            read = (Table(Path.Combine(d, SetResultWriter.ResultsFileName)), Table(Path.Combine(d, SetResultWriter.MembersFileName)), json.RootElement.Clone());
        });
        return read;
    }

    // ── the files ────────────────────────────────────────────────────────────

    [Test]
    public void TheFourFiles_AreWrittenTogether_AndMatchTheGoldenFiles() => InFolder(directory =>
    {
        var (results, metadata) = Everything();
        string path = SetResultWriter.Write(directory, results, metadata);

        Assert.That(path, Is.EqualTo(Path.Combine(directory, "SetResults.tsv")));
        Assert.That(Directory.GetFiles(directory).Select(Path.GetFileName),
            Is.EquivalentTo(new[] { "SetResults.tsv", "SetMembers.tsv", "SetResults.metadata.json", "SetTestReport.md" }), "nothing else is left");
        foreach (var (file, golden) in new[] { ("SetResults.tsv", "SetResults.golden.tsv"), ("SetMembers.tsv", "SetMembers.golden.tsv"), ("SetResults.metadata.json", "SetResults.golden.metadata.json") })
            Assert.That(File.ReadAllBytes(Path.Combine(directory, file)), Is.EqualTo(File.ReadAllBytes(Path.Combine(TestContext.CurrentContext.TestDirectory,
                "Quantification", "Differential", "GoldenFiles", golden))), $"{file} byte for byte");
        Assert.That(File.ReadAllText(Path.Combine(directory, "SetTestReport.md")), Is.EqualTo(SetTestReport.ToMarkdown(results.Reverse().ToArray())));
    });

    [TestCase(DifferentialHeaderStyle.Machine, 0)]
    [TestCase(DifferentialHeaderStyle.Human, 1)]
    public void TheColumns_AreTheContracts_UnderEitherName(DifferentialHeaderStyle style, int name)
    {
        var (results, metadata) = Everything(style);
        var (rows, members, json) = Written(results, metadata);
        Assert.That(rows[0].Keys, Is.EqualTo(ResultContract.Select(c => c.Split('|')[name])));
        Assert.That(members[0].Keys, Is.EqualTo(MemberContract.Select(c => c.Split('|')[name])));
        foreach (var (key, contract) in new[] { ("result_columns", ResultContract), ("member_columns", MemberContract) })
            Assert.That(json.GetProperty(key).EnumerateArray().Select(c => c.GetProperty("machine").GetString() + "|" + c.GetProperty("human").GetString()), Is.EqualTo(contract), key);
    }

    /// <summary>The fixture is only a test of every case while it holds every case.</summary>
    [Test]
    public void TheFixture_HoldsEveryVerdictStateFamilyAndKind()
    {
        var (results, metadata) = Everything();
        var (rows, members, _) = Written(results, metadata);
        IEnumerable<string> Values(IEnumerable<Dictionary<string, string>> table, string column) => table.Select(r => r[column]).Distinct();
        Assert.That(Values(rows, "verdict"), Is.EquivalentTo(new[] { "supported", "contradicted", "not_informative", "not_testable", "not_run" }));
        Assert.That(Values(rows, "family"), Is.EquivalentTo(new[] { "aging", "maturation", "" }));
        Assert.That(Values(rows, "contrast_kind"), Is.EquivalentTo(new[] { "aging", "maturation" }));
        Assert.That(Values(rows, "independence"), Is.EquivalentTo(new[] { "independent", "reproduction", "not_pooled" }));
        Assert.That(Values(rows, "model_used"), Is.EquivalentTo(new[] { "set_summary", "stat1_row", "random_effects_hartung_knapp_adhoc", "" }));
        Assert.That(Values(members, "member_state"), Is.EquivalentTo(new[]
        {
            "tested", "too_few", "seen_one_side:numerator", "seen_one_side:denominator", "shared_group", "incomplete", "unmapped", "no_group", "not_in_rowset:contaminant", "",
        }));
        foreach (var table in new[] { rows, members })
            Assert.That(table[0].Keys.Where(c => table.All(r => r[c] == "")), Is.Empty, "a column no row fills is not tested");
    }

    // ── what each row says ───────────────────────────────────────────────────

    /// <summary>H01 up: D1 at 3.0 (se 0.1) and D2 at 3.25 (se 0.125), each on 8 df. Q = 0.0625/(0.01 + 0.015625) = 2.439, so τ² = (2.439 − 1)/(C = 164 − (10000 + 4096)/164) &gt; 0.</summary>
    [Test]
    public void APooledRow_FollowsItsDatasets_AndLeavesTheirCellsEmpty()
    {
        var (results, metadata) = Everything();
        var h01 = Written(results, metadata).Results.Where(r => r["hypothesis_id"] == "H01" && r["quant_basis"] == "msms_only").ToList();

        Assert.That(h01.Select(r => (r["level"], r["dataset"])), Is.EqualTo(new[] { ("dataset", "D1"), ("dataset", "D2"), ("pooled", "") }));
        var (d1, pooled) = (h01[0], h01[2]);
        Assert.That(double.Parse(pooled["tau2"]), Is.EqualTo((0.0625 / 0.025625 - 1) / (164 - 14096 / 164.0)).Within(1e-12));
        Assert.That((pooled["n_datasets_pooled"], pooled["n_datasets_agree"], pooled["df"], pooled["n_members"], pooled["n_one_side_agree"]), Is.EqualTo(("2", "2", "1", "9", "1")));
        Assert.That((pooled["contrast_label"], pooled["family"], pooled["independence"], pooled["post_hoc"]), Is.EqualTo(("age group=old vs age group=young", "aging", "independent", "no")));
        foreach (string column in new[] { "dataset", "stratum", "numerator", "denominator", "contexts", "bb_level", "n_tested", "n_too_few", "n_peptides", "n_observations", "normalization", "method_version" })
            Assert.That(pooled[column], Is.Empty, $"{column} is a dataset's; a 0 would read as a measurement");

        Assert.That((d1["set_log2_effect"], d1["se"], d1["n_peptides"], d1["n_observations"], d1["normalization"], d1["method_version"], d1["stratum"]),
            Is.EqualTo(("3", "0.1", "17", "30", "global_shared_median", "diff-1.2", "organism part=liver")));
        Assert.That((d1["n_members"], d1["n_tested"], d1["n_too_few"], d1["n_seen_numerator_only"], d1["n_seen_denominator_only"], d1["n_shared_group"], d1["n_one_side_agree"]),
            Is.EqualTo(("9", "3", "2", "1", "0", "3", "1")));
        // Benjamini-Bogomolov: 3 of the 6 in the aging family are supported (H01, H04, H06), so H01's datasets are judged at 0.05 x 3/6.
        Assert.That((pooled["verdict"], pooled["family_size"], d1["in_family"], d1["verdict_detail"]), Is.EqualTo(("supported", "6", "false", "bb_adjusted_p<=level")));
        Assert.That(double.Parse(d1["bb_level"]), Is.EqualTo(0.025).Within(1e-12));
        foreach (string column in new[] { "n_datasets_pooled", "tau2", "n_datasets_agree", "p_supported_in_2" })
            Assert.That(d1[column], Is.Empty, $"{column} is the pooled row's");
    }

    /// <summary>The records hold 0 where nothing was counted; the file must not.</summary>
    [Test]
    public void WhatWasNotMeasured_IsEmptyAndNeverZero()
    {
        var (results, metadata) = Everything();
        var (rows, members, _) = Written(results, metadata);
        Dictionary<string, string> Row(string id) => rows.First(r => r["hypothesis_id"] == id);

        // H08 was not run, so no member was looked up.
        var notRun = Row("H08");
        Assert.That((notRun["verdict"], notRun["verdict_detail"], notRun["n_members"], notRun["in_family"]), Is.EqualTo(("not_run", "spans_strata", "3", "false")));
        foreach (string column in notRun.Keys.Where(k => k.StartsWith("n_") && k != "n_members").Concat(new[] { "set_log2_effect", "p_value", "margin_log2", "bound", "model_used" }))
            Assert.That(notRun[column], Is.Empty, column);
        Assert.That(members.Where(m => m["hypothesis_id"] == "H08").Select(m => (m["member"], m["member_state"], m["in_set_estimate"])).Take(3),
            Is.EqualTo(new[] { ("A", "", ""), ("B", "", ""), ("C", "", "") }), "its members are listed, without a state");

        // H09 was not tested: its members have states, but no test counted the one seen on one side, and no estimate used the one tested.
        var notTestable = Row("H09");
        Assert.That((notTestable["n_tested"], notTestable["n_seen_denominator_only"], notTestable["n_incomplete"]), Is.EqualTo(("1", "1", "0")));
        Assert.That((notTestable["n_unmapped"], notTestable["n_no_group"], notTestable["n_not_in_rowset"]), Is.EqualTo(("2", "3", "1")));
        Assert.That((notTestable["n_one_side_agree"], notTestable["n_one_side_disagree"]), Is.EqualTo(("", "")));
        Assert.That(members.First(m => m["hypothesis_id"] == "H09" && m["member_state"] == "tested")["in_set_estimate"], Is.EqualTo("false"));

        // A prediction of no change counts no side.
        Assert.That((Row("H02")["n_seen_denominator_only"], Row("H02")["n_one_side_disagree"]), Is.EqualTo(("1", "")));
    }

    /// <summary>
    /// The standard errors are so small that the weights overflow (mzLib #1616): the pooled row is not run, and the τ² its arithmetic left behind is no estimate.
    /// </summary>
    [Test]
    public void APooledRowThatCannotBeComputed_HasNoTauSquared()
    {
        var freeze = Freeze(Rows("H1", "up", "D1", "A,B,C").Concat(Rows("H1", "up", "D2", "A,B,C")).ToArray());
        var result = SetPooling.Run(freeze, QuantBasis.MsmsOnly, new[] { "D1", "D2" }.Select((d, i) =>
            Outcome(freeze, QuantBasis.MsmsOnly, "H1", d, "tested,tested,tested", 0.8 + 0.1 * i, 1e-160)).ToList());
        var pooled = Written(new[] { result }, Everything().Metadata).Results.Single(r => r["level"] == "pooled");
        Assert.That((pooled["verdict_detail"], pooled["tau2"], pooled["se"], pooled["family_size"]), Is.EqualTo(("pooled_not_computable", "", "", "")));
    }

    /// <summary>Two contrasts of one dataset can differ only in <c>contexts</c>, so the member table needs it in its key.</summary>
    [Test]
    public void EveryRowHasItsOwnKey()
    {
        var (results, metadata) = Everything();
        var (rows, members, _) = Written(results, metadata);
        string[] key = { "hypothesis_id", "prediction", "dataset", "stratum", "contrast_label", "contexts", "quant_basis" };
        Assert.That(rows.Select(r => string.Join('|', key.Append("level").Select(k => r[k]))), Is.Unique);
        Assert.That(members.Select(m => string.Join('|', key.Append("member").Select(k => m[k]))), Is.Unique);
        Assert.That(members.Where(m => m["hypothesis_id"] == "H11").Select(m => m["contexts"]).Distinct(), Is.EqualTo(new[] { "sex=female", "sex=male" }));
    }

    [Test]
    public void AMembersOwnFlags_AreItsOwn()
    {
        var (results, metadata) = Everything();
        var (rows, members, _) = Written(results, metadata);
        Assert.That(members.Where(m => m["hypothesis_id"] == "H10" && m["dataset"] == "D2").Take(3).Select(m => m["post_hoc"]), Is.EqualTo(new[] { "no", "yes", "no" }));
        Assert.That(rows.Where(r => r["hypothesis_id"] == "H10").Take(2).Select(r => r["post_hoc"]), Is.EqualTo(new[] { "no", "yes" }), "the contrast is post hoc if any member is");
        Assert.That(members.First(m => m["hypothesis_id"] == "H04")["mrna_log2"], Is.EqualTo("-2"));
        var tested = members[0];
        Assert.That((tested["protein_group"], tested["other_groups"], tested["member_accessions_used"], tested["in_set_estimate"]), Is.EqualTo(("P_A", "Q1_A;Q2_A", "P_A;Q1_A", "true")));
        Assert.That(double.Parse(tested["stat1_log2_effect"]), Is.EqualTo(1.0 / 3), "exactly");
        Assert.That((tested["n_samples_numerator"], tested["n_samples_denominator"], tested["n_samples_total"]), Is.EqualTo(("4", "5", "10")));
    }

    /// <summary>The metadata's counts are the tables', and its families are the pooling's.</summary>
    [Test]
    public void TheMetadata_AgreesWithTheTables()
    {
        var (results, metadata) = Everything();
        var (rows, members, json) = Written(results, metadata);
        var count = json.GetProperty("row_count");
        Assert.That((count.GetProperty("results").GetInt32(), count.GetProperty("members").GetInt32()), Is.EqualTo((rows.Count, members.Count)));
        foreach (string level in new[] { "dataset", "pooled" })
            foreach (var verdict in count.GetProperty(level + "_by_verdict").EnumerateObject())
                Assert.That(verdict.Value.GetInt32(), Is.EqualTo(rows.Count(r => r["level"] == level && r["verdict"] == verdict.Name)), $"{level} {verdict.Name}");
        foreach (var family in json.GetProperty("families").EnumerateArray())
        {
            var inIt = rows.Where(r => r["quant_basis"] == family.GetProperty("quant_basis").GetString() && r["family"] == family.GetProperty("family").GetString()).ToList();
            Assert.That(inIt, Is.Not.Empty);
            Assert.That(inIt.Select(r => int.Parse(r["family_size"])).Append(inIt.Count).Distinct(), Is.EqualTo(new[] { family.GetProperty("size").GetInt32() }));
            Assert.That(family.GetProperty("supported").GetInt32(), Is.EqualTo(inIt.Count(r => r["verdict"] == "supported")));
        }
    }

    // ── refusals ─────────────────────────────────────────────────────────────

    /// <summary>Refused before anything is written: not even the folder is made.</summary>
    [Test]
    public void AResultWhoseAnalysisIsNotListed_IsRefused()
    {
        var (results, metadata) = Everything();
        void Refused(SetResultMetadata m, string message, SetPoolingResult[]? r = null) => InFolder(d =>
        {
            Assert.That(() => SetResultWriter.Write(d, r ?? results, m), Throws.ArgumentException.With.Message.Contains(message));
            Assert.That(Directory.Exists(d), Is.False);
        });
        Refused(metadata with { Analyses = metadata.Analyses.Where(a => a.Dataset != "D2" || a.Basis != QuantBasis.MbrKept).ToArray() }, "no STAT1 analysis for D2 on mbr_kept");
        Refused(metadata with { Analyses = metadata.Analyses.Select(a => a with { AnalysisId = a.Dataset == "D1" ? "other" : a.AnalysisId }).ToArray() }, "is of analysis 'D1-msms_only'");
        Refused(metadata with { Analyses = metadata.Analyses.Append(metadata.Analyses[0]).ToArray() }, "'D2-mbr_kept' of D2 is listed twice");
        Refused(metadata, "exactly one freeze", Array.Empty<SetPoolingResult>());
        Assert.That(() => SetResultWriter.Write(" ", results, metadata), Throws.ArgumentException);
    }

    /// <summary>A dataset searched in parts has several analyses on one basis.</summary>
    [Test]
    public void ADatasetMayHaveSeveralAnalyses()
    {
        var (results, metadata) = Everything();
        var second = metadata.Analyses[0] with { Basis = QuantBasis.MsmsOnly, AnalysisId = "D2-part-2" };
        var (_, _, json) = Written(results, metadata with { Analyses = metadata.Analyses.Append(second).ToArray() });
        Assert.That(json.GetProperty("analyses").EnumerateArray().Select(a => a.GetProperty("analysis_id").GetString()),
            Is.EqualTo(new[] { "D1-msms_only", "D1-mbr_kept", "D2-msms_only", "D2-part-2", "D2-mbr_kept" }));
    }

    [Test]
    public void ATabInAName_BecomesASpace_AndIsCounted()
    {
        var freeze = Freeze(Rows("H1", "up", "D1", "A", "single"));
        var outcome = Outcome(freeze, QuantBasis.MsmsOnly, "H1", "D1", "tested", 1);
        var member = outcome.Members[0];
        outcome = outcome with { Members = new[] { member with { Assignment = member.Assignment with { ProteinGroup = "P1\tP2" } } } };
        var (_, members, json) = Written(new[] { SetPooling.Run(freeze, QuantBasis.MsmsOnly, new[] { outcome }) }, Everything().Metadata);
        Assert.That(members.Single()["protein_group"], Is.EqualTo("P1 P2"));
        Assert.That(json.GetProperty("cleaned_text_cells").GetInt32(), Is.EqualTo(1));
    }

    /// <summary>A report beside another run's table would describe the wrong results. (Windows: an open file cannot be replaced.)</summary>
    [Test]
    public void AFailedReplacement_LeavesAllFourPreviousFiles()
    {
        if (!OperatingSystem.IsWindows())
            Assert.Ignore("Holding a file open blocks replacing it only on Windows.");
        InFolder(directory =>
        {
            var (results, metadata) = Everything();
            SetResultWriter.Write(directory, results[..1], metadata);
            var before = Directory.GetFiles(directory).ToDictionary(f => f, File.ReadAllBytes);
            foreach (string held in before.Keys)
            {
                using (new FileStream(held, FileMode.Open, FileAccess.Read, FileShare.Read))
                    Assert.Catch(() => SetResultWriter.Write(directory, results, metadata), Path.GetFileName(held));
                Assert.That(Directory.GetFiles(directory), Is.EquivalentTo(before.Keys), "no temporary or backup file is left");
                foreach (var (file, bytes) in before) Assert.That(File.ReadAllBytes(file), Is.EqualTo(bytes), $"{Path.GetFileName(held)} held: {Path.GetFileName(file)}");
            }
        });
    }
}
