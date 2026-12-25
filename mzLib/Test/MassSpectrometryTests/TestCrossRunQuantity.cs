using System;
using System.Collections.Generic;
using System.Diagnostics.CodeAnalysis;
using System.Linq;
using MassSpectrometry;
using NUnit.Framework;

namespace Test.MassSpectrometryTests;

/// <summary>
/// Precursor amounts estimated over all runs together, on simulated experiments whose true amounts are known: two mixtures of three
/// runs, every fourth precursor 2-fold higher in the second.
/// </summary>
[TestFixture]
[ExcludeFromCodeCoverage]
public class TestCrossRunQuantity
{
    private const int Precursors = 480, Runs = 6, Signals = 12;

    private static bool Changes(int p) => p % 4 == 0;
    private static double Truth(int p, int r, int runs = Runs) => Changes(p) && r >= runs / 2 ? 1 : 0;

    /// <summary>Areas with a log-normal error on every MS1 value and fragment, the fragments' error falling with their height, and
    /// another peptide's signal on one fragment value in thirty.</summary>
    private static (double[] Fragments, double[] Ms1) Experiment(double ms1Error = 0.2, int runs = Runs, int precursors = Precursors)
    {
        var random = new Random(7);
        double Normal() => Math.Sqrt(-2 * Math.Log(1 - random.NextDouble())) * Math.Cos(2 * Math.PI * random.NextDouble());
        var fragments = new double[precursors * runs * Signals];
        var ms1 = new double[precursors * runs];
        for (int p = 0; p < precursors; p++)
        {
            double level = 12 + 6 * random.NextDouble();
            double[] height = Enumerable.Range(0, Signals).Select(_ => level - 4 * random.NextDouble()).ToArray();
            for (int r = 0; r < runs; r++)
            {
                ms1[p * runs + r] = Math.Pow(2, level + 2 + Truth(p, r, runs) + ms1Error * Normal());
                for (int f = 0; f < Signals; f++)
                {
                    double y = height[f] + Truth(p, r, runs);
                    fragments[(p * runs + r) * Signals + f] = Math.Pow(2, y + 0.4 * Math.Pow(2, (14 - y) / 4) * Normal())
                        + (random.Next(30) == 0 ? Math.Pow(2, level + random.NextDouble()) : 0);
                }
            }
        }
        return (fragments, ms1);
    }

    /// <summary>Mean error, over the precursors given, of the log2 change between the mixtures.</summary>
    private static double MeanError(double[] amounts, Func<int, bool>? which = null) =>
        Enumerable.Range(0, Precursors).Where(which ?? (_ => true)).Average(p => Math.Abs(
            Enumerable.Range(0, Runs).Average(r => (r < Runs / 2 ? -2 : 2) * (amounts[p * Runs + r] - Truth(p, r)))));

    private static readonly (double[] Fragments, double[] Ms1) Default = Experiment();
    private static readonly (double[] Log2Amounts, double[] StandardErrors) DefaultEstimate =
        Estimate(Default.Fragments, Default.Ms1);

    /// <summary>On one thread: with so little data more of them only cost time.</summary>
    private static (double[] Log2Amounts, double[] StandardErrors) Estimate(double[] fragments, double[] ms1, int[]? kind = null) =>
        CrossRunQuantity.Estimate(fragments, ms1, Runs, Signals, kind, maxThreads: 1);

    /// <summary><see cref="Default"/>, to be changed by a test.</summary>
    private static (double[] Fragments, double[] Ms1) Copy() => ((double[])Default.Fragments.Clone(), (double[])Default.Ms1.Clone());

    private static double[] LogSum(double[] fragments) => fragments.Chunk(Signals).Select(row => Math.Log2(row.Sum())).ToArray();

    [Test]
    public void AmountsAreCloserToTheTruthThanAnyReadingAlone()
    {
        var (fragments, ms1) = Default;
        var (amounts, errors) = DefaultEstimate;

        double error = MeanError(amounts);
        Assert.That(error, Is.LessThan(0.8 * MeanError(LogSum(fragments))), "the summed fragments");
        Assert.That(error, Is.LessThan(0.8 * MeanError(ms1.Select(Math.Log2).ToArray())), "MS1 alone");
        Assert.That(Enumerable.Range(0, Precursors).Where(Changes).Average(p =>
            Enumerable.Range(0, Runs).Average(r => (r < Runs / 2 ? -2 : 2) * amounts[p * Runs + r])), Is.EqualTo(1).Within(0.03), "the 2-fold change");
        Assert.That(errors, Is.All.GreaterThan(0));
    }

    /// <summary>A useless MS1 is given little weight, though nothing says it is useless.</summary>
    [Test]
    public void Ms1IsWeighedByHowWellItRepeats()
    {
        var (fragments, good) = Default;
        var (_, bad) = Experiment(ms1Error: 2);
        var without = Estimate(fragments, new double[good.Length]);

        double error = MeanError(Estimate(fragments, bad).Log2Amounts);

        Assert.That(error, Is.LessThan(1.1 * MeanError(without.Log2Amounts)));
        Assert.That(MeanError(bad.Select(Math.Log2).ToArray()), Is.GreaterThan(5 * error), "the MS1 given is bad");
        Assert.That(without.StandardErrors, Is.All.NaN, "with no MS1 there is nothing to tell the errors apart by");
    }

    /// <summary>Where one kind of MS1 value is poor and the other good, learning each kind's error apart is better than one for both.</summary>
    [Test]
    public void EachKindOfMs1HasItsOwnError()
    {
        var fragments = Default.Fragments;
        var (_, good) = Experiment(ms1Error: 0.1);
        var (_, bad) = Experiment(ms1Error: 1.5);
        int[] kind = Enumerable.Range(0, good.Length).Select(c => c / Runs % 2).ToArray();
        double[] ms1 = good.Select((v, c) => kind[c] == 0 ? v : bad[c]).ToArray();

        var together = Estimate(fragments, ms1);
        var apart = Estimate(fragments, ms1, kind);

        Assert.That(MeanError(apart.Log2Amounts), Is.LessThan(MeanError(together.Log2Amounts)));
        Assert.That(MeanError(apart.Log2Amounts, p => p % 2 == 0), Is.LessThan(0.97 * MeanError(together.Log2Amounts, p => p % 2 == 0)),
            "the good MS1 values are trusted more");
        double[] oneKind = Estimate(fragments, ms1, new int[ms1.Length]).Log2Amounts;
        Assert.That(oneKind, Is.EqualTo(together.Log2Amounts), "one kind is no kind");
    }

    /// <summary>Another peptide's signal, 30 times a fragment's own, on a third of a run's fragments: their sum is far off, the amount
    /// little, though there is no MS1 to help.</summary>
    [Test]
    public void InterferedFragmentsAreHeldDown()
    {
        var (fragments, ms1) = Copy();
        double[] before = Estimate(fragments, new double[ms1.Length]).Log2Amounts;
        int[] interfered = Enumerable.Range(0, Precursors / 20).Select(k => 20 * k * Runs + 1).ToArray();
        foreach (int c in interfered)
            foreach (int i in Enumerable.Range(c * Signals, Signals).OrderByDescending(i => Default.Fragments[i]).Take(Signals / 3))
                fragments[i] *= 30;

        double[] amounts = Estimate(fragments, new double[ms1.Length]).Log2Amounts;

        double Moved(double[] now, double[] then) => interfered.Average(c => Math.Abs(now[c] - then[c]));
        Assert.That(Moved(LogSum(fragments), LogSum(Default.Fragments)), Is.GreaterThan(4));
        Assert.That(Moved(amounts, before), Is.LessThan(0.2));
    }

    /// <summary>One MS1 value 30 times too high among many runs is set aside, and that run's stated error says something was wrong.
    /// (Among six runs it is only outweighed: it raises the precursor's own MS1 variance too far to stand out.)</summary>
    [Test]
    public void OneWrongMs1ValueIsSetAside()
    {
        const int runs = 18, precursors = 240;
        var (fragments, ms1) = Experiment(runs: runs, precursors: precursors);
        double[] before = CrossRunQuantity.Estimate(fragments, ms1, runs, Signals, maxThreads: 1).Log2Amounts;
        int[] wrong = Enumerable.Range(0, precursors / 20).Select(k => 20 * k * runs + 1).ToArray();
        foreach (int c in wrong)
            ms1[c] *= 30;

        var (amounts, errors) = CrossRunQuantity.Estimate(fragments, ms1, runs, Signals, maxThreads: 1);

        Assert.That(wrong.Average(c => Math.Abs(amounts[c] - before[c])), Is.LessThan(0.08));
        Assert.That(wrong.Average(c => errors[c]), Is.GreaterThan(2 * errors.Average()));
    }

    /// <summary>A few precursors whose MS1 never agrees with their fragments, among many whose does: they are read mostly from their
    /// fragments, with a somewhat larger stated error.</summary>
    [Test]
    public void APrecursorWhoseMs1NeverAgreesIsReadFromItsFragments()
    {
        var (fragments, ms1) = Copy();
        var (_, bad) = Experiment(ms1Error: 1.5);
        static bool Poor(int p) => p % 20 == 1;
        for (int c = 0; c < ms1.Length; c++)
            if (Poor(c / Runs))
                ms1[c] = bad[c];

        var (amounts, errors) = Estimate(fragments, ms1);

        Assert.That(MeanError(amounts, Poor), Is.LessThan(MeanError(LogSum(fragments), Poor)));
        Assert.That(errors.Where((_, c) => Poor(c / Runs)).Average(), Is.GreaterThan(errors.Average()).And.LessThan(0.35));
    }

    /// <summary>A constant signal under a fragment in every run squeezes its changes; with enough runs it is found and taken off.</summary>
    [Test]
    public void AConstantFloorUnderAFragmentIsTakenOff()
    {
        // one precursor over 8 runs of a 2-fold dilution, no noise, one of its three fragments on a floor
        const int runs = 8;
        double[] amount = Enumerable.Range(0, runs).Select(r => 1000 * Math.Pow(2, r % 4)).ToArray();
        double[] fragments = amount.SelectMany(a => new[] { a, 0.8 * a, 0.6 * a + 2000 }).ToArray();

        var (amounts, errors) = CrossRunQuantity.Estimate(fragments, new double[runs], runs, 3);

        double plain = Math.Log2(fragments[9..12].Sum() / fragments[..3].Sum());
        Assert.That(plain, Is.LessThan(2.3), "a sum sees less than the 8-fold change");
        Assert.That(amounts[3] - amounts[0], Is.GreaterThan(2.75));
        Assert.That(errors, Is.All.NaN, "one precursor is too few to state an error by");
    }

    /// <summary>The stated errors are of the size of the real ones, and larger where the real ones are.</summary>
    [Test]
    public void StatedErrorsAreTheSizeOfTheRealOnesAndRankThem()
    {
        var (amounts, errors) = DefaultEstimate;
        double[] miss = Enumerable.Range(0, Precursors).SelectMany(p =>
        {
            double[] off = Enumerable.Range(0, Runs).Select(r => amounts[p * Runs + r] - Truth(p, r)).ToArray();
            return off.Select(o => (o - off.Average()) * Math.Sqrt(Runs / (Runs - 1.0)));
        }).ToArray();
        static double Rms(IEnumerable<double> values) => Math.Sqrt(values.Average(v => v * v));

        Assert.That(Rms(errors) / Rms(miss), Is.InRange(0.8, 1.4));
        double middle = errors.Order().ElementAt(errors.Length / 2);
        Assert.That(Rms(miss.Where((_, c) => errors[c] > middle)), Is.GreaterThan(1.3 * Rms(miss.Where((_, c) => errors[c] <= middle))));
    }

    /// <summary>Zero, a negative area and NaN are all "not measured", and a run with nothing measured has no amount.</summary>
    [Test]
    public void WhatIsNotMeasuredIsLeftOut([Values(0, -5, double.NaN)] double nothing)
    {
        var (fragments, ms1) = Copy();
        fragments[0] = 0;
        Array.Fill(fragments, 0, Signals, Signals);
        ms1[1] = 0;
        var expected = Estimate(fragments, ms1);
        fragments[0] = nothing;
        Array.Fill(fragments, nothing, Signals, Signals);
        ms1[1] = nothing;

        var (amounts, errors) = Estimate(fragments, ms1);

        Assert.That(amounts, Is.EqualTo(expected.Log2Amounts));
        Assert.That(amounts[1], Is.NaN);
        Assert.That(errors[1], Is.NaN);
        Assert.That(amounts.Where((_, c) => c != 1), Has.None.NaN);
    }

    /// <summary>A run with an MS1 area but no fragments is read from MS1, on the fragments' scale.</summary>
    [Test]
    public void ARunWithoutFragmentsIsReadFromMs1()
    {
        var (fragments, ms1) = Copy();
        Array.Fill(fragments, 0, Signals, Signals);

        double[] amounts = Estimate(fragments, ms1).Log2Amounts;

        Assert.That(amounts[1], Is.EqualTo(DefaultEstimate.Log2Amounts[1]).Within(0.6));
    }

    [Test]
    public void OneRunIsThePlainSum()
    {
        double[] fragments = [100, 200, 212, 0, double.NaN, 64, 0, 0, 0];

        var (amounts, errors) = CrossRunQuantity.Estimate(fragments, [5, 5, 5], 1, 3);

        Assert.That(amounts, Is.EqualTo(new[] { 9, 6, double.NaN }));
        Assert.That(errors, Is.All.NaN);
    }

    [Test]
    public void OneFragmentIsReadAsItIs()
    {
        var (amounts, errors) = CrossRunQuantity.Estimate([4, 8, 32, 32], [1, 1, 1, 1], 2, 1);

        Assert.That(amounts[1] - amounts[0], Is.EqualTo(1).Within(1e-9));
        Assert.That(amounts[3] - amounts[2], Is.EqualTo(0).Within(1e-9));
        Assert.That(errors, Is.All.NaN);
    }

    /// <summary>The order of the precursors and of the runs carries no meaning, and the number of threads changes nothing.</summary>
    [Test]
    public void OrderAndThreadsDoNotMatter()
    {
        var (fragments, ms1) = Default;
        double[] expected = DefaultEstimate.Log2Amounts;
        int[] shuffled = Enumerable.Range(0, Precursors).SelectMany(p =>
            Enumerable.Range(0, Runs).Select(r => (Precursors - 1 - p) * Runs + (r * 5 + 2) % Runs)).ToArray();

        double[] amounts = CrossRunQuantity.Estimate(shuffled.SelectMany(c => fragments.Skip(c * Signals).Take(Signals)).ToArray(),
            shuffled.Select(c => ms1[c]).ToArray(), Runs, Signals).Log2Amounts;

        Assert.That(amounts, Is.EqualTo(shuffled.Select(c => expected[c])).Within(1e-9));
        Assert.That(CrossRunQuantity.Estimate(fragments, ms1, Runs, Signals).Log2Amounts, Is.EqualTo(expected), "to the last digit");
    }

    [Test]
    public void ArraysThatDoNotAgreeAreRefused()
    {
        Assert.Throws<ArgumentNullException>(() => CrossRunQuantity.Estimate(null!, [1], 1, 1));
        Assert.Throws<ArgumentNullException>(() => CrossRunQuantity.Estimate([1], null!, 1, 1));
        Assert.Throws<ArgumentOutOfRangeException>(() => CrossRunQuantity.Estimate([1], [1], 0, 1));
        Assert.Throws<ArgumentOutOfRangeException>(() => CrossRunQuantity.Estimate([1], [1], 1, 0));
        Assert.Throws<ArgumentException>(() => CrossRunQuantity.Estimate([1, 1, 1], [1, 1, 1], 2, 1), "three areas over two runs");
        Assert.Throws<ArgumentException>(() => CrossRunQuantity.Estimate([1, 1, 1], [1, 1], 2, 2), "a fragment short");
        Assert.Throws<ArgumentException>(() => CrossRunQuantity.Estimate([1, 1], [1, 1], 2, 1, [0]), "a kind short");
        Assert.That(CrossRunQuantity.Estimate([], [], 2, 3).Log2Amounts, Is.Empty);
    }
}
