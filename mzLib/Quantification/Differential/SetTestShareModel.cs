using System;
using System.Collections.Generic;
using System.Linq;

namespace Quantification.Differential;

/// <summary>
/// The share model (QuantProject <c>DEF-DIFF-SHARE-MODEL</c> v2): how much more, or less, a member's marker peptides change than
/// its reference peptides, in log2. The reference peptides are in every form of the protein, so it is the change of the marked
/// form's share of the whole protein. One value per member and sample, then the set model (<see cref="SetModel"/>) on those values.
/// </summary>
public static class ShareModel
{
    /// <summary>The <c>model_used</c> of one member alone.</summary>
    public const string ShareSummary = "share_summary";
    /// <summary>The <c>model_used</c> of a set.</summary>
    public const string ShareSetSummary = "share_set_summary";

    /// <summary>
    /// Fits the members' shares. In each sample a member's value is the median polish of its marker peptides less that of its
    /// reference peptides (<see cref="ProteinSummary"/>); a sample without both has none, and nothing is imputed. The sample's
    /// normalization and each peptide's own response cancel from the effect.
    /// </summary>
    /// <param name="setup">The contrast's setup; must be run.</param>
    /// <param name="members">The members in the estimate, each once, with their peptides classed on <paramref name="normalized"/>.</param>
    /// <param name="normalized">The stratum's normalized observation table; only <paramref name="setup"/>'s samples are read.</param>
    /// <param name="notRun">Why no estimate came out, when it is null: a <see cref="SetNotRunReason"/>, or <c>not_estimable:*</c>.</param>
    /// <exception cref="ArgumentException">The setup is not run; a member is listed twice; or the table lacks one of the setup's samples.</exception>
    public static SetEstimate? Fit(SetContrastSetup setup, IReadOnlyList<(string Member, SharePeptides Peptides)> members,
        ObservationTable normalized, out string? notRun)
    {
        ArgumentNullException.ThrowIfNull(setup);
        ArgumentNullException.ThrowIfNull(members);
        ArgumentNullException.ThrowIfNull(normalized);
        if (setup.NotRun is not null || setup.Design is null || setup.Contrast is null)
            throw new ArgumentException("The setup is not run, so there is no model to fit.", nameof(setup));
        if (members.Select(m => m.Member).Distinct(StringComparer.Ordinal).Count() != members.Count)
            throw new ArgumentException("A member enters a share set at most once.", nameof(members));
        var samples = setup.Design.Samples.ToDictionary(s => s.SampleId, StringComparer.Ordinal);
        if (samples.Keys.Except(normalized.Samples, StringComparer.Ordinal).FirstOrDefault() is { } absent)
            throw new ArgumentException($"The table has no sample '{absent}'.", nameof(normalized));

        var values = new List<(string Level, string Sample, double Log2)>();
        int peptides = 0;
        foreach (var (member, classes) in members)
        {
            var markers = classes.Markers.ToHashSet<ObservedPeptide>(ReferenceEqualityComparer.Instance);
            var references = classes.References.ToHashSet<ObservedPeptide>(ReferenceEqualityComparer.Instance);
            var usable = FeatureObservationBuilder.FromTable(normalized, samples, DifferentialAnalysis.UsableMinimumSamples,
                p => markers.Contains(p) ? "marker" : references.Contains(p) ? "reference" : null);
            var features = ProteinSummary.Summarize(usable, new[] { "marker", "reference" }, samples.Keys.ToDictionary(s => s, StringComparer.Ordinal), floor: 1, even: false).Features;
            if (!features.TryGetValue("marker", out var marker) || !features.TryGetValue("reference", out var reference)) continue;
            peptides += marker.PeptideCount + reference.PeptideCount;
            // Peptides summarized in parts (samples no chain of them links) make a level per part.
            values.AddRange(marker.Values.Join(reference.Values, m => m.SampleId, r => r.SampleId,
                (m, r) => (string.Join('\t', member, m.Nuisance, r.Nuisance), m.SampleId, m.Log2 - r.Log2)));
        }
        if (values.Count == 0)
        {
            notRun = SetNotRunReason.NotLinked;
            return null;
        }
        return SetModel.FitValues(setup, values, out notRun) is { } fit
            ? fit with { ModelUsed = members.Count == 1 ? ShareSummary : ShareSetSummary, Terms = members.Count, Peptides = peptides }
            : null;
    }
}

/// <summary>Runs one share part on one dataset contrast (<c>DEF-DIFF-SHARE-MODEL</c>, <c>-PART</c>; <c>DEF-DIFF-SET-VERDICT</c>).</summary>
public static class ShareTest
{
    /// <summary>
    /// Tests one share part on one dataset contrast: each member's share state (<see cref="ShareMemberStates"/>), <see cref="ShareModel"/>, the prediction's test on the share effect, and <c>DEF-DIFF-SET-VERDICT</c>'s guards. The
    /// outcome's <see cref="SetContrastOutcome.ShareMembers"/> carries the members; pooling and the family are as for a
    /// protein part.
    /// </summary>
    /// <param name="part">A share part (<see cref="SetHypothesisPart.Measure"/> is <see cref="SetTestFreeze.ShareMeasure"/>).</param>
    /// <param name="contrast">One of its dataset contrasts.</param>
    /// <param name="setup">The contrast's setup (<see cref="SetContrastSetup.Build"/>).</param>
    /// <param name="resolved">Its members, resolved (<see cref="SetMemberResolver.Resolve"/>) on the same samples.</param>
    /// <param name="normalized">The stratum's normalized observation table.</param>
    /// <param name="sequences">The search's databases' sequences.</param>
    /// <param name="genes">The same databases' gene names.</param>
    public static SetContrastOutcome Run(SetHypothesisPart part, SetDatasetContrast contrast, SetContrastSetup setup,
        IReadOnlyList<SetMemberAssignment> resolved, ObservationTable normalized, ShareSequenceIndex sequences, SetGeneIndex genes)
    {
        ArgumentNullException.ThrowIfNull(part);
        ArgumentNullException.ThrowIfNull(contrast);
        ArgumentNullException.ThrowIfNull(setup);
        if (!string.Equals(part.Measure, SetTestFreeze.ShareMeasure, StringComparison.Ordinal))
            throw new ArgumentException($"{part.HypothesisId} {SetTestFreeze.PredictionName(part.Prediction)} is a {part.Measure} part; SetTest.Run tests it.", nameof(part));
        var outcome = new SetContrastOutcome { Part = part, Contrast = contrast, Setup = setup };
        if (setup.NotRun is not null)
            return outcome with { Untested = SetVerdictName.NotRun, UntestedReason = setup.NotRun };

        var members = ShareMemberStates.Apply(contrast, part.Prediction, resolved, setup, normalized, sequences, genes);
        outcome = outcome with { ShareMembers = members };
        var tested = members.Where(x => x.InEstimate).ToList();

        double? margin = SetTest.OneMargin(contrast.Rows.Select(r => r.MarginLog2), "margin_log2", contrast);
        double? attenuation = SetTest.OneMargin(contrast.Rows.Select(r => r.AttenuationFraction), "attenuation_fraction", contrast);
        double? mrnaMean = null;
        if ((part.Prediction is SetPrediction.AttenuatedDown or SetPrediction.AttenuatedUp) && tested.Count > 0)
        {
            // m̄ over the tested members, each weighted 1/m as β̄ weighs them (v3.25's rule; a share member is its own unit).
            if (tested.Any(x => x.Row.MrnaLog2 is null))
                return outcome with { Untested = SetVerdictName.NotRun, UntestedReason = SetNotRunReason.MrnaNotUsablePrefix + "missing" };
            mrnaMean = tested.Average(x => x.Row.MrnaLog2!.Value);
            if (part.Prediction == SetPrediction.AttenuatedDown ? mrnaMean >= 0 : mrnaMean <= 0)
                return outcome with { Untested = SetVerdictName.NotRun, UntestedReason = SetNotRunReason.MrnaNotUsablePrefix + "direction" };
        }

        if (!part.IsSet)
        {
            if (members.Count != 1)
                throw new ArgumentException(
                    $"{part.HypothesisId} is tested as a single but lists {members.Count} members in {contrast.Dataset}.", nameof(contrast));
            if (tested.Count == 0)
                return outcome with { Untested = SetVerdictName.NotTestable, UntestedReason = "no_tested_member" };
        }
        else if (tested.Count < SetTest.MinimumTestedMembers)
            return outcome with { Untested = SetVerdictName.NotTestable, UntestedReason = "fewer_than_3_tested" };
        var estimate = ShareModel.Fit(setup, tested.Select(x => (x.Assignment.Member, x.Peptides!)).ToList(), normalized, out string? notRun);
        if (estimate is null)
            return outcome with { Untested = SetVerdictName.NotRun, UntestedReason = notRun };

        var test = SetVerdict.Test(part.Prediction, estimate, margin, attenuation, mrnaMean);
        var (blocked, agree, disagree) = SetTest.Guards(part.Prediction, members.Select(x => (x.Assignment.Member, x.Assignment.State)));
        return outcome with { Test = test, BlockedBy = blocked, OneSideAgree = agree, OneSideDisagree = disagree };
    }
}
