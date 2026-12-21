using System;
using System.Collections.Generic;
using System.Diagnostics.CodeAnalysis;
using System.IO;
using System.Linq;
using Chromatography.RetentionTimePrediction;
using Chromatography.RetentionTimePrediction.Chronologer;
using NUnit.Framework;
using Omics.SequenceConversion;

namespace Test.RetentionTimePrediction;

/// <summary>
/// A peptide's covariates for a run calibration fitted with them (IrtCalibration.FitWithCovariates): its length factor
/// L^-0.44, then a Chronologer's factors (the iRT project's steepness factors), refusals reported, never guessed.
/// </summary>
[TestFixture]
[ExcludeFromCodeCoverage]
public class TestChronologerSteepness
{
    private sealed record SequenceOnly(string FullSequence, string BaseSequence) : IRetentionPredictable
    {
        public double MonoisotopicMass => 0;
        public string FullSequenceWithMassShifts => FullSequence;
    }

    private string _dir = "";

    [SetUp]
    public void SetUp()
    {
        _dir = Path.Combine(Path.GetTempPath(), "TestChronologerSteepness_" + Guid.NewGuid().ToString("N"));
        Directory.CreateDirectory(_dir);
    }

    [TearDown]
    public void TearDown()
    {
        try { Directory.Delete(_dir, recursive: true); } catch (IOException) { }
    }

    /// <summary>A two-output model trained briefly on synthetic targets, so its factors are not zero.</summary>
    private string TrainedWeights(out List<IRetentionPredictable> peptides)
    {
        const string residues = "ADEFGHIKLMNPQRSTVWY";
        var random = new Random(31);
        peptides = Enumerable.Range(0, 64).Select(_ => new string(Enumerable.Range(0, random.Next(7, 20)).Select(_ => residues[random.Next(residues.Length)]).ToArray()) + "K")
            .Distinct().Select(s => (IRetentionPredictable)new SequenceOnly(s, s)).ToList();
        string weights = Path.Combine(_dir, "steepness.dat");
        ChronologerTrainer.FineTuneVectors(peptides.Select(p => new ChronologerVectorTrainingExample(p,
            new[] { p.BaseSequence.Length / 10.0, p.BaseSequence.Count(c => c == 'S') })).ToList(), weights,
            new ChronologerTrainingOptions(Epochs: 2, BatchSize: 16, Threads: 1));
        return weights;
    }

    [Test]
    public void CovariatesAreTheLengthFactorThenTheModelsFactors()
    {
        string weights = TrainedWeights(out var peptides);
        using var encoder = new ChronologerRetentionTimePredictor(SequenceConversionHandlingMode.ReturnNull); // encoding does not depend on the weights
        var expected = ChronologerTrainer.PredictVectors(peptides.Select(p => encoder.Encode(p, out _)!).ToList(), weights, outputs: 2);
        using var predictor = new ChronologerSteepnessPredictor(weights, latentFactors: 2);

        var results = predictor.PredictCovariates(peptides);

        Assert.That(results.Count, Is.EqualTo(peptides.Count));
        for (int i = 0; i < peptides.Count; i++)
        {
            var covariates = results[i].Covariates!;
            Assert.That(results[i].Peptide, Is.SameAs(peptides[i]));
            Assert.That(covariates.Count, Is.EqualTo(3));
            Assert.That(covariates[0], Is.EqualTo(Math.Pow(peptides[i].BaseSequence.Length, -0.44)).Within(1e-12));
            Assert.That(covariates[0], Is.EqualTo(ChronologerSteepnessPredictor.LengthFactor(peptides[i].BaseSequence)).Within(1e-12));
            Assert.That(covariates[1], Is.EqualTo(expected[i][0]).Within(1e-5));
            Assert.That(covariates[2], Is.EqualTo(expected[i][1]).Within(1e-5));
        }
        Assert.That(results.Select(r => r.Covariates![1]).Distinct().Count(), Is.GreaterThan(1), "trained factors vary");
    }

    [Test]
    public void ARefusalHasNoCovariates()
    {
        string weights = TrainedWeights(out _);
        using var predictor = new ChronologerSteepnessPredictor(weights, latentFactors: 2);

        var result = predictor.PredictCovariates([new SequenceOnly("PEPXIDEK", "PEPXIDEK")]).Single();

        Assert.That(result.Covariates, Is.Null);
        Assert.That(result.FailureReason, Is.Not.Null);
    }

    [Test]
    public void ItValidatesAndDisposes()
    {
        string weights = TrainedWeights(out var peptides);
        Assert.Throws<ArgumentNullException>(() => new ChronologerSteepnessPredictor(null!, 2));
        Assert.Throws<ArgumentOutOfRangeException>(() => new ChronologerSteepnessPredictor(weights, 0));

        var predictor = new ChronologerSteepnessPredictor(weights, latentFactors: 2);
        Assert.Throws<ArgumentNullException>(() => predictor.PredictCovariates(null!));
        predictor.Dispose();
        predictor.Dispose();
        Assert.Throws<ObjectDisposedException>(() => predictor.PredictCovariates(peptides));
        Assert.Throws<ArgumentNullException>(() => ChronologerSteepnessPredictor.LengthFactor(null!));
        Assert.Throws<ArgumentException>(() => ChronologerSteepnessPredictor.LengthFactor(""), "no residue, no length factor");
    }

    /// <summary>Only a complete row that says yes switches a class on; comments and the other columns are ignored.</summary>
    [Test]
    public void ASwitchTableNamesTheClassesSwitchedOn()
    {
        var on = ChronologerSteepnessPredictor.ParseAppliesTable(
            "# a comment\r\nlabel_class\tpeptidoform_class\ttest_rows\tapplies\r\n" +
            "TMT\tOxidation\t300\tyes\r\nTMT\tMethylation\t300\tno\r\nTMTpro\tOxidation\r\n");

        Assert.That(on, Is.EquivalentTo(new[] { ("TMT", "Oxidation") }));
    }

    [TestCase("")]
    [TestCase("peptidoform_class\tapplies\nOxidation\tyes")]
    [TestCase("label_class\tapplies\nTMT\tyes")]
    [TestCase("label_class\tpeptidoform_class\nTMT\tOxidation")]
    public void ASwitchTableWithoutItsColumnsIsRefused(string tsv)
    {
        Assert.Throws<FormatException>(() => ChronologerSteepnessPredictor.ParseAppliesTable(tsv));
    }

    /// <summary>
    /// The shipped steepness model goes with ChronologerPtm: the same encoder and slots, so it gives covariates wherever
    /// ChronologerPtm predicts and the model applies, the label and modifications the published weights refuse included.
    /// </summary>
    [TestCase("PEPTIDEK", "PEPTIDEK")]
    [TestCase("[Multiplex Label:TMT18 on X]PEPTIDEK[Multiplex Label:TMT18 on K]", "PEPTIDEK")]
    [TestCase("[Common Artifact:Carbamyl on X]PEPTIDEK", "PEPTIDEK")]
    public void TheShippedModelGivesCovariatesWhereChronologerPtmPredicts(string fullSequence, string baseSequence)
    {
        using var steepness = ChronologerSteepnessPredictor.CreatePtm();
        using var ptm = ChronologerRetentionTimePredictor.CreatePtm();
        var peptide = new SequenceOnly(fullSequence, baseSequence);

        var result = steepness.PredictCovariates([peptide]).Single();

        Assert.That(ptm.PredictRetentionTimeEquivalent(peptide, out _), Is.Not.Null, "premise: ChronologerPtm predicts it");
        Assert.That(steepness.LatentFactors, Is.EqualTo(2));
        Assert.That(result.Covariates, Is.Not.Null);
        Assert.That(result.Covariates!.Count, Is.EqualTo(3));
        Assert.That(result.Covariates.All(double.IsFinite), Is.True);
        Assert.That(result.Covariates[0], Is.EqualTo(ChronologerSteepnessPredictor.LengthFactor(baseSequence)));
    }

    /// <summary>
    /// The shipped steepness weights are paired with the slot map they were trained with, not with ChronologerPtm's
    /// current one. ChronologerPtm has gained slots since (formylation on K, N-ethylmaleimide on C, and the TMT-combined
    /// GG forms), and the steepness model's rows for those tokens were never trained, so it refuses such a peptide
    /// rather than read an untrained row. ChronologerPtm itself still predicts it, and the class here is one the switch
    /// turns on, so the refusal is the encoder's and not the switch's.
    /// </summary>
    [Test]
    public void TheShippedModelRefusesAModificationItsWeightsNeverLearned()
    {
        var peptide = new SequenceOnly("PEPTIDEK[Common Biological:Formylation on K]M[Common Variable:Oxidation on M]EK", "PEPTIDEKMEK");
        using var steepness = ChronologerSteepnessPredictor.CreatePtm();
        using var ptm = ChronologerRetentionTimePredictor.CreatePtm();

        var result = steepness.PredictCovariates([peptide]).Single();

        Assert.That(ptm.PredictRetentionTimeEquivalent(peptide, out _), Is.Not.Null, "premise: ChronologerPtm's slot map places it");
        Assert.That(PeptidoformClasses.PeptidoformClassOf(peptide.FullSequence), Is.EqualTo(PeptidoformClasses.TwoOrMoreTypes),
            "premise: a class the shipped switch turns on");
        Assert.That(result.Covariates, Is.Null);
        Assert.That(result.FailureReason, Is.EqualTo(RetentionTimeFailureReason.IncompatibleModifications));
    }

    [Test]
    public void TheShippedModelsFactorsDifferFromPeptideToPeptide()
    {
        using var steepness = ChronologerSteepnessPredictor.CreatePtm(SequenceConversionHandlingMode.ReturnNull);

        var results = steepness.PredictCovariates([new SequenceOnly("PEPTIDEK", "PEPTIDEK"), new SequenceOnly("LLGLLAWWFLLK", "LLGLLAWWFLLK"),
            new SequenceOnly("PEPXIDEK", "PEPXIDEK")]);

        Assert.That(results[0].Covariates![1], Is.Not.EqualTo(results[1].Covariates![1]));
        Assert.That(results[0].Covariates![2], Is.Not.EqualTo(results[1].Covariates![2]));
        Assert.That(results[2].Covariates, Is.Null, "what ChronologerPtm refuses");
    }
    /// <summary>
    /// A per-class switch (the iRT project's D25): unmodified peptides always have covariates; a modification class has
    /// them only when switched on, and one switched off has none and says why, so a consumer calibrates it plainly.
    /// </summary>
    [Test]
    public void AClassSwitchedOffHasNoCovariatesAndSaysWhy()
    {
        string weights = TrainedWeights(out _);
        var appliesTo = new HashSet<(string, string)> { (PeptidoformClasses.Unlabelled, "Oxidation") };
        using var predictor = new ChronologerSteepnessPredictor(weights, latentFactors: 2, appliesTo: appliesTo);

        var results = predictor.PredictCovariates([
            new SequenceOnly("PEPTIDEK", "PEPTIDEK"),
            new SequenceOnly("PEPM[Common Variable:Oxidation on M]TIDEK", "PEPMTIDEK"),
            new SequenceOnly("PEPS[Common Biological:Phosphorylation on S]IDEK", "PEPSIDEK")]);

        Assert.That(results[0].Covariates, Is.Not.Null, "unmodified: always");
        Assert.That(results[1].Covariates, Is.Not.Null, "switched on");
        Assert.That(results[2].Covariates, Is.Null, "switched off");
        Assert.That(results[2].FailureReason, Is.EqualTo(RetentionTimeFailureReason.NotApplicable));
    }

    /// <summary>
    /// The shipped switch: the classes the steepness covariates widened on the iRT project's test split keep the plain
    /// calibration (citrullination and phosphorylation unlabelled, phosphorylation with TMTpro among them).
    /// </summary>
    [TestCase("PEPTIDER[Common Biological:Citrullination on R]K", "PEPTIDERK")]
    [TestCase("PEPS[Common Biological:Phosphorylation on S]IDEK", "PEPSIDEK")]
    [TestCase("[Multiplex Label:TMT18 on X]PEPS[Common Biological:Phosphorylation on S]IDEK[Multiplex Label:TMT18 on K]", "PEPSIDEK")]
    // Switched off against the ChronologerPtm weights the model ships beside, where an earlier table read the same rule
    // against the round before them and switched both on
    [TestCase("[Multiplex Label:TMT18 on X]PEPTK[Common Biological:Acetylation on K]IDER", "PEPTKIDER")]
    [TestCase("PEPTIDEK[Trypsin Digested:GG (Ubiquitination Site) on K]GR", "PEPTIDEKGR")]
    public void TheShippedModelKeepsThePlainCalibrationWhereItsTestSplitSaidSo(string fullSequence, string baseSequence)
    {
        using var steepness = ChronologerSteepnessPredictor.CreatePtm();

        var result = steepness.PredictCovariates([new SequenceOnly(fullSequence, baseSequence)]).Single();

        Assert.That(result.Covariates, Is.Null);
        Assert.That(result.FailureReason, Is.EqualTo(RetentionTimeFailureReason.NotApplicable));
    }
}
