using System;
using System.Diagnostics.CodeAnalysis;
using System.Linq;
using Chromatography.RetentionTimePrediction;
using Chromatography.RetentionTimePrediction.Chronologer;
using NUnit.Framework;
using Omics.SequenceConversion;

namespace Test.RetentionTimePrediction;

/// <summary>
/// User-defined Chronologer tokens: a fine-tuned model's slot map turns modifications the published alphabet lacks into
/// its own tokens. The default predictor is untouched and still refuses them.
/// </summary>
[TestFixture]
[ExcludeFromCodeCoverage]
public class TestChronologerUserSlots
{
    private sealed record SequenceOnly(string FullSequence, string BaseSequence) : IRetentionPredictable
    {
        public double MonoisotopicMass => 0;
        public string FullSequenceWithMassShifts => FullSequence;
    }

    private static readonly ChronologerUserSlots Slots = new([
        (0.98, 'N', '0'),                              // deamidation on N
        (43.01, ChronologerUserSlots.NTerminus, '1'),  // carbamylation of the N-terminus
        (-17.03, 'N', '2'),                            // ammonia loss on N
        (15.99, 'M', '3'),                             // would be oxidation on M: the built-in token must win
    ]);

    private static string? Formatted(ChronologerRetentionTimePredictor predictor, string fullSequence, string baseSequence) =>
        predictor.GetFormattedSequence(new SequenceOnly(fullSequence, baseSequence), out _);

    [Test]
    public void SlotsAreValidated()
    {
        Assert.Throws<ArgumentException>(() => new ChronologerUserSlots([(0.98, 'N', 'a')]), "a slot is a digit");
        Assert.Throws<ArgumentException>(() => new ChronologerUserSlots([(0.98, 'n', '0')]), "a residue is uppercase");
        Assert.Throws<ArgumentException>(() => new ChronologerUserSlots([(0.98, 'N', '0'), (0.981, 'N', '1')]), "one key, one slot");
        Assert.Throws<ArgumentException>(() => new ChronologerUserSlots([(0.98, 'N', '0'), (0.98, 'Q', '0')]), "one slot, one key");
        Assert.Throws<ArgumentNullException>(() => new ChronologerUserSlots(null!));
    }

    [Test]
    public void ASlotMapRoundTripsThroughItsTable()
    {
        var again = ChronologerUserSlots.ParseTsv(Slots.ToTsv());

        Assert.That(again.Entries, Is.EqualTo(Slots.Entries));
        Assert.That(again.TryGetSlot(0.984016, 'N', out char slot) && slot == '0', "the mass is matched at 0.01 Da");
        Assert.Throws<FormatException>(() => ChronologerUserSlots.ParseTsv("mass_shift\tresidue\tslot\nnot-a-number\tN\t0\n"));
    }

    [Test]
    public void ASlottedModificationIsEncodedWhereTheDefaultRefusesIt()
    {
        using var standard = new ChronologerRetentionTimePredictor(SequenceConversionHandlingMode.ReturnNull);
        using var tuned = new ChronologerRetentionTimePredictor(SequenceConversionHandlingMode.ReturnNull, weightsPath: null, Slots);
        const string deamidated = "PEPTIDEN[Common Artifact:Deamidation on N]K";

        Assert.That(Formatted(standard, deamidated, "PEPTIDENK"), Is.Null, "the published alphabet has no deamidation");
        Assert.That(Formatted(tuned, deamidated, "PEPTIDENK"), Does.Contain("PEPTIDE0K"));
    }

    [Test]
    public void AnNTerminalSlotBecomesTheTerminusToken()
    {
        using var tuned = new ChronologerRetentionTimePredictor(SequenceConversionHandlingMode.ReturnNull, weightsPath: null, Slots);

        Assert.That(Formatted(tuned, "[Common Artifact:Carbamyl on X]PEPTIDEK", "PEPTIDEK"), Does.StartWith("1PEPTIDEK"));
    }

    [Test]
    public void ANegativeMassSlotIsUsedInsteadOfTheBareResidue()
    {
        using var standard = new ChronologerRetentionTimePredictor(SequenceConversionHandlingMode.ReturnNull);
        using var tuned = new ChronologerRetentionTimePredictor(SequenceConversionHandlingMode.ReturnNull, weightsPath: null, Slots);
        const string ammoniaLoss = "PEPTIDEN[Common Artifact:Ammonia loss on N]K";

        Assert.That(Formatted(standard, ammoniaLoss, "PEPTIDENK"), Does.Contain("PEPTIDENK"), "the published serializer drops it to the bare residue");
        Assert.That(Formatted(tuned, ammoniaLoss, "PEPTIDENK"), Does.Contain("PEPTIDE2K"));
    }

    [Test]
    public void BuiltInTokensWinAndSlotFreeSequencesFormatAsTheDefaultDoes()
    {
        using var standard = new ChronologerRetentionTimePredictor(SequenceConversionHandlingMode.ReturnNull);
        using var tuned = new ChronologerRetentionTimePredictor(SequenceConversionHandlingMode.ReturnNull, weightsPath: null, Slots);
        (string Full, string Base)[] sequences =
        [
            ("PEPTIDEK", "PEPTIDEK"),
            ("PEPM[Common Variable:Oxidation on M]TIDEK", "PEPMTIDEK"),
            ("PEPS[Common Biological:Phosphorylation on S]TIDEK", "PEPSTIDEK"),
            ("PEPK[Common Biological:Acetylation on K]TIDER", "PEPKTIDER"),
            ("[Common Biological:Acetylation on X]PEPTIDEK", "PEPTIDEK"),
            ("PEPC[Common Fixed:Carbamidomethyl on C]TIDEK", "PEPCTIDEK"),
        ];

        foreach (var (full, baseSequence) in sequences)
            Assert.That(Formatted(tuned, full, baseSequence), Is.EqualTo(Formatted(standard, full, baseSequence)), full);
        Assert.That(Formatted(tuned, sequences[1].Full, sequences[1].Base), Does.Contain("m"), "oxidation keeps its token");
    }

    /// <summary>
    /// Nine more user slots follow the ten digits (iRT D16): enough for the classes a public corpus needs. A map that uses
    /// one belongs with weights of the extended vocabulary.
    /// </summary>
    [Test]
    public void NineMoreSlotsFollowTheTenDigits()
    {
        Assert.That(ChronologerUserSlots.SlotCharacters, Is.EqualTo("0123456789fghijklvw"));
        var nineteen = new ChronologerUserSlots(ChronologerUserSlots.SlotCharacters.Select((slot, i) => (100.0 + i, 'K', slot)));

        Assert.That(nineteen.Entries, Has.Count.EqualTo(19));
        Assert.That(nineteen.UsesExtendedSlots, Is.True);
        Assert.That(Slots.UsesExtendedSlots, Is.False);
        Assert.Throws<ArgumentException>(() => new ChronologerUserSlots([(0.98, 'N', 'x')]), "a built-in token is not a slot");
    }

    [Test]
    public void AnExtendedSlotIsEncoded()
    {
        using var tuned = new ChronologerRetentionTimePredictor(SequenceConversionHandlingMode.ReturnNull, weightsPath: null,
            new ChronologerUserSlots([(0.98, 'N', 'f')]));

        Assert.That(Formatted(tuned, "PEPTIDEN[Common Artifact:Deamidation on N]K", "PEPTIDENK"), Does.Contain("PEPTIDEfK"));
    }
}