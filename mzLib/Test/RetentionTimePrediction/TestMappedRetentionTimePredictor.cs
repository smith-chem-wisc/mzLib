using System;
using System.Collections.Generic;
using System.Diagnostics.CodeAnalysis;
using System.Linq;
using Chromatography;
using Chromatography.RetentionTimeCalibration;
using Chromatography.RetentionTimePrediction;
using NUnit.Framework;

namespace Test.RetentionTimePrediction;

/// <summary>
/// A predictor read through a fixed monotone map: the inner predictor''s values mapped, beyond the map''s rows continued
/// by its end slopes (never clamped), refusals kept, and the inner predictor disposed only when it is owned.
/// </summary>
[TestFixture]
[ExcludeFromCodeCoverage]
public class TestMappedRetentionTimePredictor
{
    private sealed record SequenceOnly(string FullSequence, string BaseSequence) : IRetentionPredictable
    {
        public double MonoisotopicMass => 0;
        public string FullSequenceWithMassShifts => FullSequence;
    }

    /// <summary>Answers each peptide''s length, refuses "X", and counts disposals.</summary>
    private sealed class LengthPredictor : IRetentionTimePredictor
    {
        public int Disposals { get; private set; }
        public string PredictorName => "Length";
        public SeparationType SeparationType => SeparationType.HPLC;
        public double? PredictRetentionTimeEquivalent(IRetentionPredictable peptide, out RetentionTimeFailureReason? failureReason)
        {
            failureReason = peptide.BaseSequence == "X" ? RetentionTimeFailureReason.InvalidAminoAcid : null;
            return failureReason is null ? peptide.BaseSequence.Length : null;
        }
        public IReadOnlyList<(double? PredictedValue, IRetentionPredictable Peptide, RetentionTimeFailureReason? FailureReason)> PredictRetentionTimeEquivalents(
            IEnumerable<IRetentionPredictable> peptides, int maxThreads = 1) =>
            peptides.Select(p => (PredictRetentionTimeEquivalent(p, out var r), p, r)).ToList();
        public string? GetFormattedSequence(IRetentionPredictable peptide, out RetentionTimeFailureReason? failureReason)
        {
            failureReason = null;
            return peptide.BaseSequence;
        }
        public void Dispose() => Disposals++;
    }

    // x 2 -> 10, 4 -> 30, 6 -> 40: slope 10 before 4 and 5 after it
    private static IrtCalibrationModel Map() =>
        MappedRetentionTimePredictor.ParseMapTable("# a test map\npercent_acn\tirt\n2\t10\n4\t30\n6\t40\n", out _);

    [Test]
    public void ValuesAreMappedAndContinuedByTheEndSlopes()
    {
        using var mapped = new MappedRetentionTimePredictor(new LengthPredictor(), Map(), "Length on a test scale", "test", ownsInner: true);
        var peptides = new[] { "AAA", "AAAAA", "A", "AAAAAAAAAA" }.Select(s => (IRetentionPredictable)new SequenceOnly(s, s)).ToList();

        var values = mapped.PredictRetentionTimeEquivalents(peptides).ToDictionary(r => r.Peptide.BaseSequence, r => r.PredictedValue);

        Assert.That(values["AAA"], Is.EqualTo(20).Within(1e-12), "between rows: interpolated");
        Assert.That(values["AAAAA"], Is.EqualTo(35).Within(1e-12));
        Assert.That(values["A"], Is.EqualTo(0).Within(1e-12), "before the rows: the first slope, not clamped at 10");
        Assert.That(values["AAAAAAAAAA"], Is.EqualTo(60).Within(1e-12), "after the rows: the last slope, not clamped at 40");
        Assert.That(mapped.PredictRetentionTimeEquivalent(new SequenceOnly("AAA", "AAA"), out _), Is.EqualTo(20).Within(1e-12));
    }

    [Test]
    public void ARefusalStaysARefusal()
    {
        using var mapped = new MappedRetentionTimePredictor(new LengthPredictor(), Map(), "Length on a test scale", "test");

        Assert.That(mapped.PredictRetentionTimeEquivalent(new SequenceOnly("X", "X"), out var reason), Is.Null);
        Assert.That(reason, Is.EqualTo(RetentionTimeFailureReason.InvalidAminoAcid));
    }

    [TestCase(true, 1)]
    [TestCase(false, 0)]
    public void TheInnerPredictorIsDisposedOnlyWhenOwned(bool owns, int expected)
    {
        var inner = new LengthPredictor();
        var mapped = new MappedRetentionTimePredictor(inner, Map(), "Length on a test scale", "test", ownsInner: owns);

        mapped.Dispose();
        mapped.Dispose();

        Assert.That(inner.Disposals, Is.EqualTo(expected));
    }

    [Test]
    public void AMapTableMustRise()
    {
        Assert.Throws<FormatException>(() => MappedRetentionTimePredictor.ParseMapTable("percent_acn\tirt\n2\t10\n4\t5\n", out _), "not increasing");
        Assert.Throws<FormatException>(() => MappedRetentionTimePredictor.ParseMapTable("percent_acn\tirt\n2\t10\n", out _), "one row is no map");
    }
}