using System;
using System.Collections.Generic;
using System.Diagnostics.CodeAnalysis;
using System.Globalization;
using System.IO;
using System.Linq;
using Chromatography.RetentionTimePrediction;
using Chromatography.RetentionTimePrediction.Chronologer;
using NUnit.Framework;
using Omics.SequenceConversion;
using TorchSharp;

namespace Test.RetentionTimePrediction;

/// <summary>
/// The published Chronologer, as mzLib ships it, predicts what Chronologer's own code predicts: the same % acetonitrile
/// for the same peptide, to float32 precision, on 38 peptides covering every token the published weights know. The
/// reference values were produced by the original repository (searlelab/chronologer) with its own published weights, and
/// are committed with their provenance in <c>ReferenceData/PROVENANCE_chronologer_published.txt</c>; PyTorch is never run
/// by these tests.
/// <para>
/// This is what keeps a change to this library honest. mzLib's Chronologer is a port, it carries fine-tuned weights
/// (ChronologerPtm) and a wider output layer beside the published ones, and anyone extending it should be able to see,
/// from a test rather than from reading the diff, that the published model still behaves as the paper's does.
/// </para>
/// </summary>
[TestFixture]
[ExcludeFromCodeCoverage]
public class ChronologerPublishedReferenceTests
{
    /// <summary>
    /// The model computes in float32, and two libtorch builds do not have to choose the same convolution kernels:
    /// PyTorch's own batch-1 and batched predictions differ by up to 1.9e-6 % ACN on these peptides. Do not tighten this.
    /// </summary>
    private const double Tolerance = 1e-5;

    private sealed record SequenceOnly(string FullSequence, string BaseSequence) : IRetentionPredictable
    {
        public double MonoisotopicMass => 0;
        public string FullSequenceWithMassShifts => FullSequence;
    }

    private static readonly IReadOnlyList<(string Coded, double PercentAcetonitrile)> Reference = ReadReference();

    private static IEnumerable<string> CodedSequences => Reference.Select(r => r.Coded);

    [TestCaseSource(nameof(CodedSequences))]
    public void PublishedWeightsPredictWhatChronologersOwnCodeDoes(string coded)
    {
        double expected = Reference.Single(r => r.Coded == coded).PercentAcetonitrile;
        using var model = new Chronologer();

        Assert.That(Predict(model, coded), Is.EqualTo(expected).Within(Tolerance), $"{coded}, % ACN");
    }

    /// <summary>
    /// Fine-tuned weights with user slots have a wider embedding, so the published weights also load into a model of
    /// that width (their rows kept, the new ones started as the untrained slot '0'). A peptide written in the published
    /// alphabet must predict the same there as it does in the published width.
    /// </summary>
    [Test]
    public void TheExtendedVocabularyPredictsWhatThePublishedVocabularyDoes()
    {
        using var published = new Chronologer();
        using var extended = new Chronologer(null, evalMode: true, Chronologer.ExtendedVocabulary);

        foreach (var (coded, _) in Reference)
            Assert.That(Predict(extended, coded), Is.EqualTo(Predict(published, coded)).Within(1e-9), $"{coded}, % ACN");
    }

    /// <summary>
    /// The same, through the public predictor: a peptide, not a coded sequence, so the reference values hold for
    /// everything between a peptide and the model -- the sequence conversion, the token ids and the padding included.
    /// Unmodified peptides, whose coded form is the one Chronologer's code writes for them without a modification rule.
    /// </summary>
    [TestCase("LVNELTEFAK")]
    [TestCase("YLYEIAR")]
    [TestCase("HLVDEPQNLIK")]
    [TestCase("DLGEEHFK")]
    [TestCase("LGEYGFQNALIVR")]
    [TestCase("ELVISLIVESK")]
    public void APeptidePredictsWhatChronologersOwnCodeDoesForItsCodedSequence(string baseSequence)
    {
        double expected = Reference.Single(r => r.Coded == $"-{baseSequence}_").PercentAcetonitrile;
        using var predictor = new ChronologerRetentionTimePredictor(SequenceConversionHandlingMode.ReturnNull);

        var predicted = predictor.PredictRetentionTimeEquivalent(new SequenceOnly(baseSequence, baseSequence), out var failure);

        Assert.That(failure, Is.Null);
        Assert.That(predicted, Is.EqualTo(expected).Within(Tolerance), $"{baseSequence}, % ACN");
    }

    private static double Predict(Chronologer model, string coded)
    {
        var ids = ChronologerRetentionTimePredictor.Encode(coded);
        Assert.That(ids, Is.Not.Null, $"premise: the published alphabet holds every character of {coded}");
        using var scope = torch.NewDisposeScope();
        using var input = torch.tensor(ids!, dtype: torch.ScalarType.Int64)
            .reshape(1, ChronologerSequenceFormatSchema.EncodedLength);
        using var prediction = model.Predict(input).cpu();
        return prediction[0].ToDouble();
    }

    private static IReadOnlyList<(string, double)> ReadReference() =>
        File.ReadAllLines(Path.Combine(TestContext.CurrentContext.TestDirectory, "RetentionTimePrediction", "ReferenceData",
                "chronologer_published_percent_acn.tsv"))
            .Skip(1).Where(l => l.Length > 0).Select(l => l.Split('\t'))
            .Select(c => (c[0], double.Parse(c[1], CultureInfo.InvariantCulture))).ToList();
}
