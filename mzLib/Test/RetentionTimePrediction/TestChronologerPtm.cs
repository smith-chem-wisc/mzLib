using System;
using System.Diagnostics.CodeAnalysis;
using System.Linq;
using Chromatography.RetentionTimePrediction;
using Chromatography.RetentionTimePrediction.Chronologer;
using NUnit.Framework;
using Omics.SequenceConversion;

namespace Test.RetentionTimePrediction;

/// <summary>
/// The shipped modification-aware Chronologer (fine-tuned on public reanalysed data, with user slots): it encodes the
/// modifications the published weights refuse, and it predicts unmodified peptides as the published weights do, since
/// its unmodified targets were the published model's own predictions.
/// </summary>
[TestFixture]
[ExcludeFromCodeCoverage]
public class TestChronologerPtm
{
    private sealed record SequenceOnly(string FullSequence, string BaseSequence) : IRetentionPredictable
    {
        public double MonoisotopicMass => 0;
        public string FullSequenceWithMassShifts => FullSequence;
    }

    [TestCase("PEPTIDEN[Common Artifact:Deamidation on N]K", "PEPTIDENK")]
    [TestCase("[Common Artifact:Carbamyl on X]PEPTIDEK", "PEPTIDEK")]
    [TestCase("[Multiplex Label:TMT18 on X]PEPTIDEK[Multiplex Label:TMT18 on K]", "PEPTIDEK")]
    [TestCase("PEPTIDER[Common Biological:Citrullination on R]K", "PEPTIDERK")]
    public void ItEncodesWhatThePublishedWeightsRefuse(string fullSequence, string baseSequence)
    {
        using var published = new ChronologerRetentionTimePredictor(SequenceConversionHandlingMode.ReturnNull);
        using var ptm = ChronologerRetentionTimePredictor.CreatePtm(SequenceConversionHandlingMode.ReturnNull);
        var peptide = new SequenceOnly(fullSequence, baseSequence);

        Assert.That(published.PredictRetentionTimeEquivalent(peptide, out _), Is.Null, "premise: the published weights refuse it");
        Assert.That(ptm.PredictRetentionTimeEquivalent(peptide, out _), Is.Not.Null.And.Matches<double?>(v => double.IsFinite(v!.Value)));
    }

    [Test]
    public void ItPredictsUnmodifiedPeptidesAsThePublishedWeightsDo()
    {
        var random = new Random(3);
        const string residues = "ADEFGHIKLMNPQRSTVWY";
        var peptides = Enumerable.Range(0, 300)
            .Select(_ => new string(Enumerable.Range(0, random.Next(8, 25)).Select(_ => residues[random.Next(residues.Length)]).ToArray()) + "K")
            .Distinct().Select(s => (IRetentionPredictable)new SequenceOnly(s, s)).ToList();
        using var published = new ChronologerRetentionTimePredictor(SequenceConversionHandlingMode.ReturnNull);
        using var ptm = ChronologerRetentionTimePredictor.CreatePtm(SequenceConversionHandlingMode.ReturnNull);

        var a = published.PredictRetentionTimeEquivalents(peptides).Select(r => r.PredictedValue!.Value).ToArray();
        var b = ptm.PredictRetentionTimeEquivalents(peptides).Select(r => r.PredictedValue!.Value).ToArray();
        var differences = a.Zip(b, (x, y) => Math.Abs(x - y)).Order().ToArray();

        Assert.That(differences[differences.Length / 2], Is.LessThan(0.5), "median |difference|, %ACN");
    }

    [Test]
    public void ItCanBeDisposedTwice()
    {
        var ptm = ChronologerRetentionTimePredictor.CreatePtm();
        ptm.Dispose();
        Assert.DoesNotThrow(() => ptm.Dispose());
    }

    /// <summary>
    /// On the iRT scale (for dia''s libraries, iRT 004/005): the shipped map applied to the model''s % acetonitrile, so its
    /// values rise strictly with the model''s, and its name and provenance say so.
    /// </summary>
    [Test]
    public void OnTheIrtScaleItIsTheModelThroughItsShippedMap()
    {
        var random = new Random(5);
        const string residues = "ADEFGHIKLMNPQRSTVWY";
        var peptides = Enumerable.Range(0, 200)
            .Select(_ => new string(Enumerable.Range(0, random.Next(7, 30)).Select(_ => residues[random.Next(residues.Length)]).ToArray()) + "K")
            .Distinct().Select(s => (IRetentionPredictable)new SequenceOnly(s, s)).ToList();
        using var ptm = ChronologerRetentionTimePredictor.CreatePtm(SequenceConversionHandlingMode.ReturnNull);
        using var onIrt = ChronologerRetentionTimePredictor.CreatePtmOnIrtScale(SequenceConversionHandlingMode.ReturnNull);

        var acn = ptm.PredictRetentionTimeEquivalents(peptides).ToDictionary(r => r.Peptide.FullSequence, r => r.PredictedValue!.Value);
        var irt = onIrt.PredictRetentionTimeEquivalents(peptides).ToDictionary(r => r.Peptide.FullSequence, r => r.PredictedValue!.Value);
        var ordered = acn.OrderBy(kv => kv.Value).Select(kv => irt[kv.Key]).ToArray();

        Assert.That(ordered.Zip(ordered.Skip(1)).All(p => p.Second >= p.First), Is.True, "iRT rises with % acetonitrile");
        Assert.That(irt.Values.Max() - irt.Values.Min(), Is.GreaterThan(3 * (acn.Values.Max() - acn.Values.Min())), "on iRT''s wider scale");
        Assert.That(onIrt.PredictorName, Does.Contain("iRT").And.Contain("Prosit 2025"));
        Assert.That(onIrt.Provenance, Does.Contain("Chronologer_PTM_20261204_TorchSharp.dat").And.Contain("Prosit_2025_irt_40PTM"));
    }
}