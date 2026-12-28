using System;
using System.Collections.Generic;
using System.Diagnostics.CodeAnalysis;
using System.IO;
using System.Linq;
using Chromatography.RetentionTimePrediction;
using Chromatography.RetentionTimePrediction.Chronologer;
using NUnit.Framework;
using Omics.SequenceConversion;
using TorchSharp;

namespace Test.RetentionTimePrediction;

/// <summary>
/// Fine-tuning Chronologer in C#: the trainer must start exactly where the published model is, save weights the predictor
/// loads unchanged, learn what it is shown (a shift, a user-defined token), keep what it is told to keep, and refuse what
/// it cannot encode.
/// </summary>
[TestFixture]
[ExcludeFromCodeCoverage]
public class TestChronologerTrainer
{
    private const string Residues = "ADEFGHIKLMNPQRSTVWY"; // no C: carbamidomethylation is fixed chemistry elsewhere

    private sealed record SequenceOnly(string FullSequence, string BaseSequence) : IRetentionPredictable
    {
        public double MonoisotopicMass => 0;
        public string FullSequenceWithMassShifts => FullSequence;
    }

    private string _dir = "";

    [SetUp]
    public void SetUp()
    {
        _dir = Path.Combine(Path.GetTempPath(), "TestChronologerTrainer_" + Guid.NewGuid().ToString("N"));
        Directory.CreateDirectory(_dir);
    }

    [TearDown]
    public void TearDown()
    {
        try { Directory.Delete(_dir, recursive: true); } catch (IOException) { }
    }

    /// <summary>Tryptic-like peptides of 8 to 20 residues, each holding at least one S.</summary>
    private static List<IRetentionPredictable> Peptides(int count, int seed)
    {
        var random = new Random(seed);
        var peptides = new List<IRetentionPredictable>(count);
        var seen = new HashSet<string>();
        while (peptides.Count < count)
        {
            int length = random.Next(8, 21);
            var chars = Enumerable.Range(0, length - 1).Select(_ => Residues[random.Next(Residues.Length)]).ToList();
            chars[random.Next(chars.Count)] = 'S';
            chars.Add(random.Next(2) == 0 ? 'K' : 'R');
            string s = new(chars.ToArray());
            if (seen.Add(s))
                peptides.Add(new SequenceOnly(s, s));
        }
        return peptides;
    }

    private static ChronologerRetentionTimePredictor Predictor(string? weightsPath = null) =>
        new(SequenceConversionHandlingMode.ReturnNull, weightsPath);

    private static double[] Published(IReadOnlyList<IRetentionPredictable> peptides)
    {
        using var predictor = Predictor();
        return predictor.PredictRetentionTimeEquivalents(peptides, 4).Select(r => r.PredictedValue!.Value).ToArray();
    }

    private static List<long[]> Tokens(IReadOnlyList<IRetentionPredictable> peptides)
    {
        using var predictor = Predictor();
        return peptides.Select(p => predictor.Encode(p, out _)!).ToList();
    }

    [Test]
    public void UntrainedWeightsPredictAsThePredictorDoes()
    {
        var peptides = Peptides(300, 1);

        var trainer = ChronologerTrainer.Predict(Tokens(peptides), weightsPath: null);
        var predictor = Published(peptides);

        Assert.That(trainer.Zip(predictor, (a, b) => Math.Abs(a - b)).Max(), Is.LessThan(1e-4));
    }

    [Test]
    public void TrainedWeightsSaveAndReloadUnchanged()
    {
        var peptides = Peptides(64, 2);
        var published = Published(peptides);
        var examples = peptides.Select((p, i) => new ChronologerTrainingExample(p, published[i] + 3)).ToList();
        string weights = Path.Combine(_dir, "tuned.dat");

        ChronologerTrainer.FineTune(examples, weights, new ChronologerTrainingOptions(Epochs: 1, BatchSize: 16, Threads: 1));

        var fromTrainer = ChronologerTrainer.Predict(Tokens(peptides), weights);
        using var reloaded = Predictor(weights);
        var fromPredictor = reloaded.PredictRetentionTimeEquivalents(peptides, 4).Select(r => r.PredictedValue!.Value).ToArray();
        Assert.That(fromTrainer.Zip(fromPredictor, (a, b) => Math.Abs(a - b)).Max(), Is.LessThan(1e-4), "the predictor loads what was saved");
        Assert.That(fromTrainer.Zip(published, (a, b) => Math.Abs(a - b)).Max(), Is.GreaterThan(1e-3), "training changed the weights");
    }

    [Test]
    public void ErrorFallsWhenTargetsShift()
    {
        var peptides = Peptides(256, 3);
        var published = Published(peptides);
        var examples = peptides.Select((p, i) => new ChronologerTrainingExample(p, published[i] + 5)).ToList();

        var result = ChronologerTrainer.FineTune(examples, Path.Combine(_dir, "shift.dat"),
            new ChronologerTrainingOptions(Epochs: 30, BatchSize: 64, LearningRate: 1e-3, OutlierQuantile: 1, Threads: 1));

        Assert.That(result.Examples, Is.EqualTo(256));
        Assert.That(result.EpochMeanAbsoluteError[^1], Is.LessThan(0.5 * result.EpochMeanAbsoluteError[0]));
        var tuned = ChronologerTrainer.Predict(Tokens(peptides), result.WeightsPath);
        Assert.That(tuned.Zip(published, (a, b) => a - b).Average(), Is.EqualTo(5).Within(1.5));
    }

    [Test]
    public void FrozenParametersDoNotMove()
    {
        var peptides = Peptides(128, 4);
        var published = Published(peptides);
        var examples = peptides.Select((p, i) => new ChronologerTrainingExample(p, published[i] + 4)).ToList();
        string weights = Path.Combine(_dir, "frozen.dat");

        ChronologerTrainer.FineTune(examples, weights, new ChronologerTrainingOptions(Epochs: 3, BatchSize: 32, LearningRate: 1e-3,
            FrozenParameterPrefixes: ["seq_embed", "conv_layer_1."], Threads: 1));

        using var before = new Chronologer();
        using var after = new Chronologer(weights);
        var b = before.named_parameters().ToDictionary(p => p.name, p => p.parameter);
        var a = after.named_parameters().ToDictionary(p => p.name, p => p.parameter);
        Assert.That(a["seq_embed.weight"].allclose(b["seq_embed.weight"], 0, 0), Is.True);
        Assert.That(a["conv_layer_1.weight"].allclose(b["conv_layer_1.weight"], 0, 0), Is.True);
        Assert.That(a["output.weight"].allclose(b["output.weight"], 0, 0), Is.False, "an unfrozen layer trains");
    }

    /// <summary>
    /// A user-defined token (slots 0-9) learns the shift of the modification it stands for, from peptides that carry it
    /// mixed with their unmodified forms (rehearsal), while unmodified predictions barely move.
    /// </summary>
    [Test]
    public void AUserSlotLearnsItsShiftWhileUnmodifiedPredictionsHold()
    {
        var peptides = Peptides(400, 5);
        var published = Published(peptides);
        using var predictor = Predictor();
        var unmodified = Tokens(peptides);
        var slotted = peptides.Select(p =>
        {
            string formatted = predictor.GetFormattedSequence(p, out _)!;
            int s = formatted.IndexOf('S');
            return ChronologerRetentionTimePredictor.Encode(formatted[..s] + "0" + formatted[(s + 1)..])!;
        }).ToList();
        var encoded = unmodified.Select((t, i) => (t, published[i]))
            .Concat(slotted.Select((t, i) => (t, published[i] + 8))).ToList();

        ChronologerTrainer.FineTune(encoded, refused: 0, Path.Combine(_dir, "slot.dat"),
            new ChronologerTrainingOptions(Epochs: 20, BatchSize: 64, LearningRate: 1e-3, OutlierQuantile: 1, Threads: 1), startWeightsPath: null);

        var tunedUnmodified = ChronologerTrainer.Predict(unmodified, Path.Combine(_dir, "slot.dat"));
        var tunedSlotted = ChronologerTrainer.Predict(slotted, Path.Combine(_dir, "slot.dat"));
        Assert.That(tunedSlotted.Zip(tunedUnmodified, (s, u) => s - u).Average(), Is.EqualTo(8).Within(1.5), "the slot learned its shift");
        Assert.That(tunedUnmodified.Zip(published, (t, p) => Math.Abs(t - p)).Average(), Is.LessThan(0.5), "unmodified predictions held");
    }

    [Test]
    public void PeptidesTheModelCannotEncodeAreRefusedAndCounted()
    {
        var peptides = Peptides(40, 6);
        var published = Published(peptides);
        var examples = peptides.Select((p, i) => new ChronologerTrainingExample(p, published[i])).ToList();
        examples.Add(new ChronologerTrainingExample(new SequenceOnly("PEPTIDEXK", "PEPTIDEXK"), 20)); // X is not an amino acid

        var result = ChronologerTrainer.FineTune(examples, Path.Combine(_dir, "refused.dat"), new ChronologerTrainingOptions(Epochs: 1, Threads: 1));

        Assert.That(result.Refused, Is.EqualTo(1));
        Assert.That(result.Examples, Is.EqualTo(40));
    }

    [Test]
    public void InputsAreValidated()
    {
        var examples = new List<ChronologerTrainingExample> { new(new SequenceOnly("PEPTIDEK", "PEPTIDEK"), 10) };
        string weights = Path.Combine(_dir, "x.dat");
        Assert.Throws<ArgumentNullException>(() => ChronologerTrainer.FineTune(null!, weights));
        Assert.Throws<ArgumentNullException>(() => ChronologerTrainer.FineTune(examples, null!));
        Assert.Throws<ArgumentOutOfRangeException>(() => ChronologerTrainer.FineTune(examples, weights, new ChronologerTrainingOptions(Epochs: 0)));
        Assert.Throws<ArgumentOutOfRangeException>(() => ChronologerTrainer.FineTune(examples, weights, new ChronologerTrainingOptions(BatchSize: 0)));
        Assert.Throws<ArgumentOutOfRangeException>(() => ChronologerTrainer.FineTune(examples, weights, new ChronologerTrainingOptions(LearningRate: 0)));
        Assert.Throws<ArgumentOutOfRangeException>(() => ChronologerTrainer.FineTune(examples, weights, new ChronologerTrainingOptions(OutlierQuantile: 0)));
        Assert.Throws<ArgumentException>(() => ChronologerTrainer.FineTune(
            [new ChronologerTrainingExample(new SequenceOnly("PEPXIDEK", "PEPXIDEK"), 10)], weights));
    }

    /// <summary>
    /// Through the public API: a modification the published alphabet lacks (deamidation on N) is trained in a user slot,
    /// the slot map is saved beside the weights, and a predictor built from both predicts the learned shift.
    /// </summary>
    [TestCase('0')]
    [TestCase('f')] // an extended slot (D16): the weights grow to the extended vocabulary
    public void APublicFineTuneTrainsASlottedModificationAndSavesItsSlots(char slot)
    {
        var peptides = Peptides(300, 7).Where(p => p.BaseSequence.Contains('N')).Take(150).ToList();
        var published = Published(peptides);
        var slots = new ChronologerUserSlots([(0.98, 'N', slot)]);
        var examples = new List<ChronologerTrainingExample>();
        for (int i = 0; i < peptides.Count; i++)
        {
            string b = peptides[i].BaseSequence;
            int n = b.IndexOf('N');
            string deamidated = b[..(n + 1)] + "[Common Artifact:Deamidation on N]" + b[(n + 1)..];
            examples.Add(new ChronologerTrainingExample(peptides[i], published[i]));
            examples.Add(new ChronologerTrainingExample(new SequenceOnly(deamidated, b), published[i] + 6));
        }
        string weights = Path.Combine(_dir, "deamidation.dat");

        var result = ChronologerTrainer.FineTune(examples, weights,
            new ChronologerTrainingOptions(Epochs: 25, BatchSize: 32, LearningRate: 1e-3, OutlierQuantile: 1, Threads: 1), userSlots: slots);

        Assert.That(result.Refused, Is.EqualTo(0), "every deamidated peptide was encoded through its slot");
        string slotFile = ChronologerTrainer.SlotsPathFor(weights);
        Assert.That(ChronologerUserSlots.ParseTsv(File.ReadAllText(slotFile)).Entries, Is.EqualTo(slots.Entries));
        using var tuned = new ChronologerRetentionTimePredictor(SequenceConversionHandlingMode.ReturnNull, weights, slots);
        var predicted = tuned.PredictRetentionTimeEquivalents(examples.Select(e => e.Peptide), 4).Select(r => r.PredictedValue!.Value).ToArray();
        double shift = Enumerable.Range(0, peptides.Count).Average(i => predicted[2 * i + 1] - predicted[2 * i]);
        Assert.That(shift, Is.EqualTo(6).Within(1.5));
    }

    /// <summary>
    /// The device is checked before anything trains: a name that is not a device, or CUDA where libtorch has none (mzLib
    /// ships the CPU build), is refused and nothing is written.
    /// </summary>
    [Test]
    public void AnUnknownOrUnavailableDeviceIsRefused()
    {
        var examples = new List<ChronologerTrainingExample>
        {
            new(new SequenceOnly("PEPTIDEK", "PEPTIDEK"), 10),
            new(new SequenceOnly("PEPTIDER", "PEPTIDER"), 12),
        };
        string weights = Path.Combine(_dir, "device.dat");

        Assert.Throws<ArgumentException>(() => ChronologerTrainer.FineTune(examples, weights, new ChronologerTrainingOptions(Device: "abacus")));
        Assume.That(TorchSharp.torch.cuda.is_available(), Is.False, "the refusal needs a libtorch without CUDA, as mzLib ships");
        var refused = Assert.Throws<InvalidOperationException>(() =>
            ChronologerTrainer.FineTune(examples, weights, new ChronologerTrainingOptions(Device: "cuda")));
        Assert.That(refused!.Message, Does.Contain("CUDA"));
        Assert.That(File.Exists(weights), Is.False, "nothing was trained or written");
    }

    /// <summary>
    /// A slot starts as its residue: before any training, a peptide with a slotted modification is predicted exactly as
    /// its unmodified form, for an extended residue slot and for an N-terminal slot alike, so a new modification starts
    /// from its peptide and not from an untrained token.
    /// </summary>
    [Test]
    public void ASlotStartsAsItsResidue()
    {
        var slots = new ChronologerUserSlots([(0.98, 'N', 'f'), (43.01, ChronologerUserSlots.NTerminus, '0')]);
        using var model = ChronologerTrainer.StartModel(null, slots, evalMode: true);
        var plain = new List<long[]> { ChronologerRetentionTimePredictor.Encode("-PEPTIDENK_")!, ChronologerRetentionTimePredictor.Encode("-PEPTIDENK_")! };
        var slotted = new List<long[]> { ChronologerRetentionTimePredictor.Encode("-PEPTIDEfK_")!, ChronologerRetentionTimePredictor.Encode("0PEPTIDENK_")! };

        var expected = ChronologerTrainer.PredictWith(model, plain);
        var actual = ChronologerTrainer.PredictWith(model, slotted);

        Assert.That(actual[0], Is.EqualTo(expected[0]).Within(1e-5), "residue slot");
        Assert.That(actual[1], Is.EqualTo(expected[1]).Within(1e-5), "N-terminal slot");
    }

    /// <summary>
    /// A model with several outputs, started from a one-output model's backbone, as D22's steepness factors start from
    /// ChronologerPtm's: its new output layer learns each target.
    /// </summary>
    [Test]
    public void AVectorModelLearnsEachTargetFromAScalarBackbone()
    {
        var peptides = Peptides(256, 11);
        var examples = peptides.Select(p => new ChronologerVectorTrainingExample(p,
            new[] { 10.0 * p.BaseSequence.Count(c => c == 'S') / p.BaseSequence.Length, p.BaseSequence.Length / 5.0 })).ToList();
        string weights = Path.Combine(_dir, "vector.dat");

        var result = ChronologerTrainer.FineTuneVectors(examples, weights,
            new ChronologerTrainingOptions(Epochs: 30, BatchSize: 64, LearningRate: 1e-3, OutlierQuantile: 1, Threads: 1));

        Assert.That(result.Examples, Is.EqualTo(256));
        Assert.That(result.EpochMeanAbsoluteError[^1], Is.LessThan(0.5 * result.EpochMeanAbsoluteError[0]));
        var predicted = ChronologerTrainer.PredictVectors(Tokens(peptides), weights, outputs: 2);
        for (int k = 0; k < 2; k++)
            Assert.That(Pearson(predicted.Select(v => v[k]).ToArray(), examples.Select(e => e.Targets[k]).ToArray()), Is.GreaterThan(0.8), $"output {k}");
    }

    [Test]
    public void ANewOutputLayerStartsAtZero()
    {
        using var model = ChronologerTrainer.StartModel(null, null, evalMode: true, outputs: 2, newOutputLayer: true);

        var predicted = ChronologerTrainer.PredictVectorsWith(model, Tokens(Peptides(20, 12)));

        Assert.That(predicted.All(v => v.Length == 2 && v.All(x => x == 0)), Is.True);
    }

    [Test]
    public void VectorTargetsAreValidated()
    {
        var peptide = new SequenceOnly("PEPTIDEK", "PEPTIDEK");
        string weights = Path.Combine(_dir, "v.dat");
        Assert.Throws<ArgumentNullException>(() => ChronologerTrainer.FineTuneVectors(null!, weights));
        Assert.Throws<ArgumentException>(() => ChronologerTrainer.FineTuneVectors(
            [new(peptide, new[] { 1.0, 2.0 }), new(new SequenceOnly("PEPTIDER", "PEPTIDER"), new[] { 1.0 })], weights), "one width for every example");
        Assert.Throws<ArgumentException>(() => ChronologerTrainer.FineTuneVectors([new(peptide, Array.Empty<double>())], weights), "at least one output");
        Assert.Throws<ArgumentException>(() => ChronologerTrainer.FineTuneVectors([], weights), "no example");
        Assert.Throws<ArgumentException>(() => ChronologerTrainer.FineTuneVectors([new(peptide, null!)], weights), "no targets");
        Assert.Throws<ArgumentException>(() => ChronologerTrainer.FineTuneVectors(
            [new(peptide, new[] { 1.0 }), new(new SequenceOnly("PEPTIDER", "PEPTIDER"), null!)], weights), "no targets on a later example");
        Assert.Throws<ArgumentException>(() => ChronologerTrainer.FineTuneVectors(
            [new(new SequenceOnly("PEPXIDEK", "PEPXIDEK"), new[] { 1.0 })], weights), "nothing the encoder accepts");
        Assert.Throws<ArgumentOutOfRangeException>(() => new Chronologer(outputs: 0));
        Assert.That(File.Exists(weights), Is.False, "nothing was trained or written");
    }

    /// <summary>
    /// A vector model trained with a slot map encodes the slotted modification, saves the map beside its weights, and
    /// refuses an example whose target is not a number.
    /// </summary>
    [Test]
    public void AVectorModelTrainsASlottedModificationAndSavesItsSlots()
    {
        var slots = new ChronologerUserSlots([(0.98, 'N', 'f')]);
        var examples = Peptides(30, 13).Select(p => new ChronologerVectorTrainingExample(p, new[] { 1.0, 2.0 })).ToList();
        examples.Add(new ChronologerVectorTrainingExample(
            new SequenceOnly("PEPTIDEN[Common Artifact:Deamidation on N]K", "PEPTIDENK"), new[] { 1.0, 2.0 }));
        examples.Add(new ChronologerVectorTrainingExample(new SequenceOnly("PEPTIDEK", "PEPTIDEK"), new[] { 1.0, double.NaN }));
        string weights = Path.Combine(_dir, "vectorslots.dat");

        var result = ChronologerTrainer.FineTuneVectors(examples, weights,
            new ChronologerTrainingOptions(Epochs: 1, BatchSize: 16, Threads: 1), userSlots: slots);

        Assert.That(result.Examples, Is.EqualTo(31), "the slotted peptide was encoded");
        Assert.That(result.Refused, Is.EqualTo(1), "the target that is not a number");
        Assert.That(ChronologerUserSlots.ParseTsv(File.ReadAllText(ChronologerTrainer.SlotsPathFor(weights))).Entries, Is.EqualTo(slots.Entries));
        var predicted = ChronologerTrainer.PredictVectors(Tokens([examples[0].Peptide]), weights, outputs: 2, slots);
        Assert.That(predicted.Single(), Has.Length.EqualTo(2));
    }

    /// <summary>
    /// A vector model continues training from its own saved weights, keeping its output layer. The encoder must not load
    /// those weights: they have two outputs, and the predictor it is built from has one. With and without a slot map.
    /// </summary>
    [TestCase(false)]
    [TestCase(true)]
    public void AVectorModelContinuesTrainingFromItsSavedWeights(bool slotted)
    {
        var slots = slotted ? new ChronologerUserSlots([(0.98, 'N', 'f')]) : null;
        var examples = Peptides(32, 14).Select(p => new ChronologerVectorTrainingExample(p, new[] { 1.0, 2.0 })).ToList();
        string first = Path.Combine(_dir, "first.dat"), second = Path.Combine(_dir, "second.dat");
        var options = new ChronologerTrainingOptions(Epochs: 1, BatchSize: 16, LearningRate: 1e-3, OutlierQuantile: 1, Threads: 1);
        ChronologerTrainer.FineTuneVectors(examples, first, options, userSlots: slots);

        var result = ChronologerTrainer.FineTuneVectors(examples, second, options with { FrozenParameterPrefixes = ["output."] },
            startWeightsPath: first, userSlots: slots, newOutputLayer: false);

        Assert.That(result.Examples, Is.EqualTo(32));
        int vocabulary = Chronologer.VocabularyFor(slots);
        using var before = new Chronologer(first, vocabulary: vocabulary, outputs: 2);
        using var after = new Chronologer(second, vocabulary: vocabulary, outputs: 2);
        var b = before.named_parameters().ToDictionary(p => p.name, p => p.parameter);
        var a = after.named_parameters().ToDictionary(p => p.name, p => p.parameter);
        Assert.That(b["output.weight"].abs().sum().item<float>(), Is.GreaterThan(0), "premise: the first training moved its new layer off zero");
        Assert.That(a["output.weight"].allclose(b["output.weight"], 0, 0), Is.True, "the output layer was read from the saved model, not started again");
        Assert.That(a["conv_layer_1.weight"].allclose(b["conv_layer_1.weight"], 0, 0), Is.False, "training went on");
    }

    private static double Pearson(double[] x, double[] y)
    {
        double mx = x.Average(), my = y.Average();
        double sxy = x.Zip(y, (a, b) => (a - mx) * (b - my)).Sum();
        return sxy / Math.Sqrt(x.Sum(a => (a - mx) * (a - mx)) * y.Sum(b => (b - my) * (b - my)));
    }
}
