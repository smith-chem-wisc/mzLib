using System;
using System.Collections.Generic;
using System.Diagnostics.CodeAnalysis;
using System.Linq;
using System.Text;
using MathNet.Numerics.Statistics;
using NUnit.Framework;
using Quantification.Differential;

namespace Test.Quantification.Differential;

/// <summary>
/// The share test (QuantProject <c>DEF-DIFF-SHARE</c> v2): a part split by measure, the model on one value per sample, and the runner
/// on toy members. How often it raises a false alarm was measured on real data (QuantProject <c>results/sharenull</c>).
/// </summary>
[TestFixture]
[ExcludeFromCodeCoverage]
public class SetTestShareModelTests
{
    private const string Header =
        "hypothesis_id\tkind\tprediction\tmember\tspecies\tdataset\tfactor\ttest_level\treference_level\tcontexts\tmrna_log2" +
        "\tindependence\tpost_hoc\tmeasure\tisoform_accession\tmarker_region";

    private static SetTestFreeze Freeze(params string[] rows) =>
        SetTestFreeze.Read(Encoding.UTF8.GetBytes(string.Join('\n', new[] { Header }.Concat(rows)) + "\n"), "t");

    private static string Row(string member, string kind = "single", string prediction = "down", string contexts = "",
        string measure = "exon_peptide", string mrna = "", string independence = "independent", string postHoc = "no",
        string id = "H1", string dataset = "D1") =>
        string.Join('\t', id, kind, prediction, member, "mouse", dataset, "age group", "old", "young", contexts, mrna, independence,
            postHoc, measure, measure == "protein" ? "" : "A_" + member, measure == "protein" ? "" : "A_" + member + ":1-5");

    private static readonly DesignSpec AgeSpec = new() { Factors = new[] { new FactorSpec("age group", "young") } };

    // ── a part split by measure (ruling S5) ─────────────────────────────────

    /// <summary>
    /// H15's case: one part names an exon (EIF4H) and a protein (SFPQ). It is split into a protein part and a share part,
    /// each with its own members and contrasts; the flags are read over the whole original part, so SFPQ's post-hoc row
    /// makes EIF4H's D1 post hoc, and SFPQ's reproduction row makes EIF4H's D2 a reproduction.
    /// </summary>
    [Test]
    public void APartMixingMeasures_IsSplit_WithItsFlagsReadOverTheWholePart()
    {
        var freeze = Freeze(
            Row("EIF4H", "set", dataset: "D1"), Row("SFPQ", "set", measure: "protein", postHoc: "yes", dataset: "D1"),
            Row("EIF4H", "set", dataset: "D2"), Row("SFPQ", "set", measure: "protein", independence: "reproduces [9]", dataset: "D2"),
            Row("EIF4H", "set", dataset: "D3"), Row("SFPQ", "set", measure: "protein", dataset: "D3"));

        Assert.That(freeze.Parts.Select(p => (p.HypothesisId, p.Measure)), Is.EqualTo(new[] { ("H1", "share"), ("H1", "protein") }));
        var share = freeze.Parts.Single(p => p.Measure == SetTestFreeze.ShareMeasure);
        var protein = freeze.Parts.Single(p => p.Measure == SetTestFreeze.ProteinMeasure);
        Assert.That(share.Members, Is.EqualTo(new[] { "EIF4H" }));
        Assert.That(protein.Members, Is.EqualTo(new[] { "SFPQ" }));
        Assert.That(share.Contrasts.SelectMany(c => c.Rows).All(r => r.Member == "EIF4H"));
        Assert.That(share.Contrasts.Select(c => (c.Dataset, c.PostHoc, c.Independence)), Is.EqualTo(new[]
        {
            ("D1", true, SetIndependence.Independent), ("D2", false, SetIndependence.Reproduction), ("D3", false, SetIndependence.Independent),
        }));
        Assert.That(protein.Contrasts.Select(c => (c.PostHoc, c.Independence)),
            Is.EqualTo(share.Contrasts.Select(c => (c.PostHoc, c.Independence))));
        Assert.That(share.Kind, Is.EqualTo("set"));
    }

    [Test]
    public void APartOfOneMeasure_IsOnePart_AndAnUnknownMeasureIsRefused()
    {
        Assert.That(Freeze(Row("G1", measure: "protein"), Row("G2", measure: "protein")).Parts.Single().Measure, Is.EqualTo("protein"));
        Assert.That(Freeze(Row("G1"), Row("G2", measure: "isoform_peptide"), Row("G3", measure: "uncut_peptide"), Row("G4", measure: "unmodified_site")).Parts.Single().Measure, Is.EqualTo("share"));
        Assert.That(() => Freeze(Row("G1", measure: "rna_peptide")), Throws.TypeOf<FormatException>().With.Message.Contains("Line 2: measure 'rna_peptide'"));
    }

    // ── the model ────────────────────────────────────────────────────────────

    /// <summary>
    /// Worked out here from the values: with one marker and two references valued everywhere, a sample's share is the marker less the
    /// references' mean; the test on them is the pooled two-sample t. A shift of a whole sample changes nothing.
    /// </summary>
    [Test]
    public void AShare_IsTheMarkerLessTheReferences_InEachSample_AndTheTestIsOnTheSamples()
    {
        var t = Toy(new[] { "Ga" }, "single", "down");
        double V(string peptide, string sample) => t.Table.Log2Intensity(Enumerable.Range(0, 3).Single(p => t.Table.Peptides[p].BaseSequence == peptide), t.Table.Samples.ToList().IndexOf(sample));
        double Share(string s) => V("QQFWSGR", s) - (V("AAPEGWK", s) + V("LLNWAMK", s)) / 2;
        double[] old = Old.Select(Share).ToArray(), young = Young.Select(Share).ToArray();

        var e = RunToy(t).Test!.Estimate;

        Assert.That(e.Log2Effect, Is.EqualTo(old.Mean() - young.Mean()).Within(1e-9));
        Assert.That(e.StandardError, Is.EqualTo(Math.Sqrt((old.Variance() + young.Variance()) / 2 * (2.0 / 5))).Within(1e-9));
        Assert.That((e.Df, e.DfMethod, e.ModelUsed, e.Terms, e.Peptides, e.Observations), Is.EqualTo((8.0, "residual", "share_summary", 1, 3, 10)));

        var shifted = Toy(new[] { "Ga" }, "single", "down", value: (_, p, s) => V(p, s) + (s == "o2" ? 3 : 0));
        Assert.That(RunToy(shifted).Test!.Estimate.Log2Effect, Is.EqualTo(e.Log2Effect).Within(1e-9));
    }

    /// <summary>Gb's marker has no value in o1. The set still weighs its members alike: they differ in level, and o1 is not pulled to Ga's and Gc's.</summary>
    [Test]
    public void ASetsSampleWithoutOneMembersMarker_IsNotShiftedByIt()
    {
        double Value(string m, string p, string s) => m == "Gb" && p == Marker(m) && s == "o1" ? double.NaN
            : 20 + (p == Marker(m) ? (m == "Gb" ? 4 : 0) + (s[0] == 'o' ? 1 : 0) + (s[1] - '3') * 0.1 : 0);
        var e = RunToy(Toy(new[] { "Ga", "Gb", "Gc" }, "set", "up", value: (m, p, s) => Value(m, p, s))).Test!.Estimate;
        Assert.That(e.Log2Effect, Is.EqualTo(1).Within(1e-9));
        Assert.That((e.ModelUsed, e.Terms, e.Observations), Is.EqualTo(("share_set_summary", 3, 29)));
    }

    [Test]
    public void AModelThatCannotBeFormed_IsNotRunNamingWhy()
    {
        // The marker is in samples 1 and 2 of each side and the references in 3 and 4, so no sample has a share.
        var apart = RunToy(Toy(new[] { "Ga" }, "single", "down", value: (m, p, s) => (p == Marker(m)) == (s[1] <= '2') && s[1] < '5' ? null : double.NaN));
        Assert.That(apart.ShareMembers.Single().Assignment.State, Is.EqualTo(SetMemberStateFromRow.Tested));
        Assert.That((apart.Untested, apart.UntestedReason, apart.Test), Is.EqualTo((SetVerdictName.NotRun, SetNotRunReason.NotLinked, (SetVerdict?)null)));

        var exact = RunToy(Toy(new[] { "Ga" }, "single", "down", value: (_, _, _) => 20));
        Assert.That((exact.Untested, exact.UntestedReason), Is.EqualTo((SetVerdictName.NotRun, SetNotRunReason.NoSpread)));
    }

    [Test]
    public void ASecondCopyOfAMember_ASetupNotRun_OrASampleOutsideTheTable_IsRefused()
    {
        var t = Toy(new[] { "Ga" }, "single", "down");
        var one = ("Ga", new SharePeptides { Markers = new[] { t.Table.Peptides[0] }, References = t.Table.Peptides.Skip(1).ToList() });
        Assert.That(() => ShareModel.Fit(t.Setup, new[] { one, one }, t.Table, out _), Throws.ArgumentException.With.Message.Contains("at most once"));
        Assert.That(() => ShareModel.Fit(new SetContrastSetup { NotRun = "spans_strata" }, new[] { one }, t.Table, out _), Throws.ArgumentException.With.Message.Contains("not run"));
        Assert.That(() => ShareModel.Fit(t.Setup, new[] { one }, t.Table.ForSamples(Old), out _), Throws.ArgumentException.With.Message.Contains("no sample 'y1'"));
    }

    /// <summary>The tables and the report name protein sets only, so a share part's result is refused, not written as one.</summary>
    [Test]
    public void AShareResult_IsNotReportedAsAProteinSets()
    {
        var freeze = Freeze(Row("Ga"));
        var part = freeze.Parts.Single();
        var untested = new SetContrastOutcome { Part = part, Contrast = part.Contrasts.Single(), Setup = new SetContrastSetup { NotRun = "x" }, Untested = "not_run", UntestedReason = "x" };
        var pooled = SetPooling.Run(freeze, QuantBasis.MsmsOnly, new[] { untested });
        Assert.That(() => SetTestReport.ToMarkdown(new[] { pooled }), Throws.ArgumentException.With.Message.Contains("H1 is a share part"));
    }

    // ── ShareTest.Run ────────────────────────────────────────────────────────
    //
    // Each member has two forms carrying its own residue t (W, Y, H or F), so its peptides are its own:
    //   C1: MStRK AAPEGtK VDLtEWNR QQFtSGR LLNtAMK TTPtWR   (the exon QQFtSGR at 21-27)
    //   I1: the same without the exon.
    // Markers QQFtSGR; references AAPEGtK and LLNtAMK. Five samples a side, so 2 of 5 is incomplete but not too few.
    private static readonly string[] Old = { "o1", "o2", "o3", "o4", "o5" };
    private static readonly string[] Young = { "y1", "y2", "y3", "y4", "y5" };
    private static readonly string[] Members4 = { "Ga", "Gb", "Gc", "Gd" };

    private static string Tag(string member) => "WYHF"[Array.IndexOf(Members4, member)].ToString();
    private static string Form(string member, bool exon) => "MS" + Tag(member) + "RK" + "AAPEG" + Tag(member) + "K" + "VDL" + Tag(member) + "EWNR"
        + (exon ? "QQF" + Tag(member) + "SGR" : "") + "LLN" + Tag(member) + "AMK" + "TTP" + Tag(member) + "WR";
    private static string Marker(string member) => "QQF" + Tag(member) + "SGR";

    private static string ShareRow(string member, string kind, string prediction, string mrna) =>
        string.Join('\t', "H1", kind, prediction, member, "mouse", "D1", "age group", "old", "young", "", mrna, "independent", "no",
            "exon_peptide", member + "_C1", member + "_C1:21-27");

    /// <summary>
    /// A toy contrast: <paramref name="value"/> gives each (member, peptide, sample) value, NaN for none; by default the
    /// references rise 1 with age and the marker 0.2, so the share effect is -0.8.
    /// </summary>
    private static (SetHypothesisPart Part, SetContrastSetup Setup, ObservationTable Table, ShareSequenceIndex Sequences, SetGeneIndex Genes,
        IReadOnlyList<SetMemberAssignment> Resolved) Toy(string[] members, string kind, string prediction, string mrna = "",
            Func<string, string, string, double?>? value = null)
    {
        var part = SetTestFreeze.Read(Encoding.UTF8.GetBytes(Header + "\n" + string.Join("\n", members.Select(m => ShareRow(m, kind, prediction, mrna))) + "\n"), "t")
            .Parts.Single();
        var samples = Old.Select(s => new AnalysisSample(s) { Factors = new Dictionary<string, string> { ["age group"] = "old" } })
            .Concat(Young.Select(s => new AnalysisSample(s) { Factors = new Dictionary<string, string> { ["age group"] = "young" } })).ToList();
        var setup = SetContrastSetup.Build(part.Contrasts.Single(), samples, AgeSpec);
        var sequences = ShareSequenceIndex.FromSequences(members.SelectMany(m => new[] { (m + "_C1", Form(m, true)), (m + "_I1", Form(m, false)) }));
        var genes = SetGeneIndex.FromPrimaryNames(members.SelectMany(m => new[] { (m + "_C1", (IEnumerable<string>)new[] { m }), (m + "_I1", new[] { m }) }));
        var rng = new Random(7);
        var rows = new List<PeptideRunValues>();
        foreach (var m in members)
            foreach (var peptide in new[] { "AAPEG" + Tag(m) + "K", "LLN" + Tag(m) + "AMK", Marker(m) })
            {
                bool marker = peptide == Marker(m);
                var cells = new Dictionary<string, RunValue>();
                foreach (var s in Old.Concat(Young))
                {
                    double noise = rng.NextDouble() * 0.1;
                    double v = value?.Invoke(m, peptide, s) ?? 20 + (s[0] == 'o' ? (marker ? 0.2 : 1.0) : 0) + noise;
                    if (double.IsFinite(v)) cells[s + ".raw"] = new RunValue(Math.Pow(2, v), ObservationState.Quantified);
                }
                rows.Add(new PeptideRunValues(peptide, peptide, new[] { m + "_C1" }, cells));
            }
        var runs = Old.Concat(Young).Select(s => new ObservationRun(s + ".raw", s)).ToList();
        var table = ObservationTable.Build(runs, runs.Select(r => r.FileName), rows,
            members.Select(m => new ProteinGroupInfo(m + "_C1", 0.001, false, false)), QuantBasis.MsmsOnly);
        return (part, setup, table, sequences, genes, members.Select(m => new SetMemberAssignment { Member = m, ProteinGroup = m + "_C1" }).ToList());
    }

    private static SetContrastOutcome RunToy((SetHypothesisPart Part, SetContrastSetup Setup, ObservationTable Table, ShareSequenceIndex Sequences,
        SetGeneIndex Genes, IReadOnlyList<SetMemberAssignment> Resolved) t) =>
        ShareTest.Run(t.Part, t.Part.Contrasts.Single(), t.Setup, t.Resolved, t.Table, t.Sequences, t.Genes);

    [Test]
    public void AShareSingle_IsTestedOnItsShareEffect()
    {
        var o = RunToy(Toy(new[] { "Ga" }, "single", "down"));

        Assert.That(o.Untested, Is.Null);
        Assert.That(o.Members, Is.Empty);
        var member = o.ShareMembers.Single();
        Assert.That(member.Assignment.State, Is.EqualTo(SetMemberStateFromRow.Tested));
        Assert.That(member.Peptides!.MarkerBaseSequences, Is.EqualTo(new[] { "QQFWSGR" }));
        Assert.That(o.Test!.Estimate.ModelUsed, Is.EqualTo(ShareModel.ShareSummary));
        Assert.That(o.Test.Estimate.Log2Effect, Is.EqualTo(-0.8).Within(0.1), "the marker rises 0.2 where the reference rises 1");
    }

    [Test]
    public void AShareSet_NeedsThreeTestedMembers_AndASingle_ItsOne()
    {
        var o = RunToy(Toy(new[] { "Ga", "Gb" }, "set", "down"));
        Assert.That((o.Untested, o.UntestedReason), Is.EqualTo((SetVerdictName.NotTestable, "fewer_than_3_tested")));
        Assert.That(o.ShareMembers, Has.Count.EqualTo(2), "each member's own result is kept");

        var tested = RunToy(Toy(new[] { "Ga", "Gb", "Gc" }, "set", "down"));
        Assert.That(tested.Test!.Estimate.ModelUsed, Is.EqualTo(ShareModel.ShareSetSummary));
        Assert.That(tested.Test.Estimate.Terms, Is.EqualTo(3));
        Assert.That(tested.Test.Estimate.Log2Effect, Is.EqualTo(-0.8).Within(0.1));

        var untested = RunToy(Toy(new[] { "Ga" }, "single", "down", value: (m, p, s) => p == Marker(m) ? double.NaN : 20));
        Assert.That((untested.Untested, untested.UntestedReason), Is.EqualTo((SetVerdictName.NotTestable, "no_tested_member")));
        Assert.That(untested.ShareMembers.Single().Assignment.State, Is.EqualTo(ShareMemberStates.TooFewMarkers));
    }

    /// <summary>Gd's marker is seen in old samples only: counted as agreeing with up, never folded into the effect.</summary>
    [Test]
    public void AOneSidedMember_IsCounted_NotFolded()
    {
        var o = RunToy(Toy(Members4, "set", "up",
            value: (m, p, s) => m == "Gd" && p == Marker(m) && s[0] == 'y' ? double.NaN : null));
        Assert.That(o.ShareMembers.Single(x => x.Assignment.Member == "Gd").Assignment.State, Is.EqualTo(SetMemberStateFromRow.SeenNumeratorOnly));
        Assert.That((o.OneSideAgree, o.OneSideDisagree), Is.EqualTo((1, 0)));
        Assert.That(o.Test!.Estimate.Terms, Is.EqualTo(3));
        Assert.That(o.BlockedBy, Is.Empty);
    }

    /// <summary>Gd's marker has values in 2 of 5 young samples: incomplete for unchanged, so in the effect and blocking (2026-11-15).</summary>
    [Test]
    public void AnIncompleteMember_StaysInTheEffect_AndBlocksSupported()
    {
        var o = RunToy(Toy(Members4, "set", "unchanged",
            value: (m, p, s) => m == "Gd" && p == Marker(m) && s is "y3" or "y4" or "y5" ? double.NaN : null));
        Assert.That(o.ShareMembers.Single(x => x.Assignment.Member == "Gd").Assignment.State, Is.EqualTo(SetMemberStateFromRow.Incomplete));
        Assert.That(o.Test!.Estimate.Terms, Is.EqualTo(4));
        Assert.That(o.BlockedBy, Is.EqualTo(new[] { "Gd" }));
    }

    [Test]
    public void AnAttenuatedPrediction_NeedsTheMembersMrna_OnItsSide()
    {
        var o = RunToy(Toy(new[] { "Ga" }, "single", "attenuated_down"));
        Assert.That((o.Untested, o.UntestedReason), Is.EqualTo((SetVerdictName.NotRun, "mrna_not_usable:missing")));

        o = RunToy(Toy(new[] { "Ga" }, "single", "attenuated_down", mrna: "1.5"));
        Assert.That((o.Untested, o.UntestedReason), Is.EqualTo((SetVerdictName.NotRun, "mrna_not_usable:direction")));
        o = RunToy(Toy(new[] { "Ga" }, "single", "attenuated_up", mrna: "-1.5"));
        Assert.That((o.Untested, o.UntestedReason), Is.EqualTo((SetVerdictName.NotRun, "mrna_not_usable:direction")));

        o = RunToy(Toy(new[] { "Ga", "Gb", "Gc" }, "set", "attenuated_down", mrna: "-2"));
        Assert.That(o.Test!.MrnaMean, Is.EqualTo(-2));
    }

    [Test]
    public void EachRunnerTestsOnlyItsOwnMeasure()
    {
        var t = Toy(new[] { "Ga" }, "single", "down");
        var protein = Freeze(Row("Ga", measure: "protein")).Parts.Single();
        Assert.That(() => ShareTest.Run(protein, protein.Contrasts.Single(), t.Setup, t.Resolved, t.Table, t.Sequences, t.Genes),
            Throws.ArgumentException.With.Message.Contains("is a protein part"));
        Assert.That(() => SetTest.Run(t.Part, t.Part.Contrasts.Single(), t.Setup, t.Resolved, t.Table, new Dictionary<string, DifferentialResult>()),
            Throws.ArgumentException.With.Message.Contains("is a share part"));
        var two = Toy(new[] { "Ga", "Gb" }, "single", "down");
        Assert.That(() => RunToy(two), Throws.ArgumentException.With.Message.Contains("is tested as a single but lists 2 members"));
        var notRun = ShareTest.Run(t.Part, t.Part.Contrasts.Single(), new SetContrastSetup { NotRun = "spans_strata" }, t.Resolved, t.Table, t.Sequences, t.Genes);
        Assert.That((notRun.Untested, notRun.UntestedReason), Is.EqualTo((SetVerdictName.NotRun, "spans_strata")));
    }
}
