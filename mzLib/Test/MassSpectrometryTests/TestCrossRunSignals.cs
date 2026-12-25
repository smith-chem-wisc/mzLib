using System;
using System.Collections.Generic;
using System.Diagnostics.CodeAnalysis;
using System.Linq;
using MassSpectrometry;
using NUnit.Framework;

namespace Test.MassSpectrometryTests;

/// <summary>
/// The place on the peak and the fragments a precursor is read from over several runs, on hand-built peaks whose place and heights are known.
/// </summary>
[TestFixture]
[ExcludeFromCodeCoverage]
public class TestCrossRunSignals
{
    private const int Scans = 31, Peak = 15, Wide = CrossRunSignals.FragmentCount;
    private const double MinutesPerScan = 0.02;

    private static readonly float[] Library = [100, 80, 60, 50, 40, 30];

    private static float[] Gaussian(double height, double middle = Peak, double sigma = 2) =>
        Enumerable.Range(0, Scans).Select(s => (float)(height * Math.Exp(-0.5 * Math.Pow((s - middle) / sigma, 2)))).ToArray();

    /// <summary>A run whose fragments follow the library, with the apex the search chose at <paramref name="apex"/>.</summary>
    private static PrecursorTraces Run(int apex = Peak, float[]? library = null, float[]? ms1 = null, bool[]? scored = null)
    {
        library ??= Library;
        return new PrecursorTraces(library.Select(h => Gaussian(h)).ToArray(), ms1 ?? Gaussian(500), apex, scored ?? library.Select(_ => true).ToArray());
    }

    private static double[] Times(params PrecursorTraces?[] runs) => runs.Select(r => r is null ? double.NaN : 30 + (r.Apex - Peak) * MinutesPerScan).ToArray();

    private static PrecursorSignals Read(float[] library, params PrecursorTraces?[] runs) => CrossRunSignals.Read(runs, library, Times(runs), MinutesPerScan);

    private static double Three(float[] trace, int at) => (double)trace[at - 1] + trace[at] + trace[at + 1];

    #region The place

    [Test]
    public void AnAreaIsTheApexAndAScanEitherSide()
    {
        var signals = Read(Library, Run());

        Assert.That(signals.Fragments[..Library.Length], Is.EqualTo(Library.Select(h => Three(Gaussian(h), Peak))).Within(1e-9));
        Assert.That(signals.Fragments[Library.Length..], Is.All.Zero, "no such fragments");
        Assert.That(signals.Ms1, Is.EqualTo(new[] { Three(Gaussian(500), Peak) }).Within(1e-9));
    }

    /// <summary>A search's apex two or more scans down the flank is moved to where the other runs have theirs, either way.</summary>
    [TestCase(-3, 3)]
    [TestCase(2, -2)]
    [TestCase(7, -7)]
    public void AReadingOnTheFlankIsMovedToThePeak(int off, int moved)
    {
        var signals = Read(Library, Run(), Run(Peak + off), Run());

        Assert.That(signals.Moved, Is.EqualTo(new[] { 0, moved, 0 }));
        Assert.That(signals.Fragments[Wide..(2 * Wide)], Is.EqualTo(signals.Fragments[..Wide]));
        Assert.That(signals.Ms1[1], Is.EqualTo(signals.Ms1[0]));
        Assert.That(signals.Ms1Follows, Is.All.True);
    }

    /// <summary>One scan off is not another place, and further than the traces reach cannot be judged.</summary>
    [TestCase(1)]
    [TestCase(-8)]
    public void ANearOrAVeryFarApexStays(int off) => Assert.That(Read(Library, Run(), Run(Peak + off), Run()).Moved, Is.All.Zero);

    [Test]
    public void TwoRunsCannotSayWhichIsRight() => Assert.That(Read(Library, Run(), Run(Peak + 6), null).Moved, Is.All.Zero);

    /// <summary>A run whose own peak really is elsewhere keeps it: nothing is moved to a weaker place.</summary>
    [Test]
    public void NothingIsMovedDownhill()
    {
        var early = new PrecursorTraces(Library.Select(h => Gaussian(h, Peak - 4)).ToArray(), Gaussian(500, Peak - 4), Peak - 4, Library.Select(_ => true).ToArray());

        Assert.That(Read(Library, Run(), early, Run()).Moved, Is.All.Zero);
    }

    /// <summary>The top may be a scan beside the expected place.</summary>
    [Test]
    public void TheTopWithinAScanOfTheExpectedPlaceIsTaken()
    {
        var late = new PrecursorTraces(Library.Select(h => Gaussian(h, Peak + 1)).ToArray(), Gaussian(500, Peak + 1), Peak - 3, Library.Select(_ => true).ToArray());

        Assert.That(Read(Library, Run(), late, Run()).Moved, Is.EqualTo(new[] { 0, 4, 0 }));
    }

    /// <summary>Only the fragments the run's search scored say where its signal is.</summary>
    [Test]
    public void AFragmentTheRunDidNotScoreDoesNotDecideThePlace()
    {
        bool[] scored = [true, true, true, true, true, false];
        var off = Run(Peak + 4, scored: scored);
        off.Fragments[5] = Gaussian(10_000, Peak + 4, 0.8);

        Assert.That(Read(Library, Run(scored: scored), off, Run(scored: scored)).Moved, Is.EqualTo(new[] { 0, -4, 0 }));
    }

    [Test]
    public void ScansBeyondATraceAreSilent()
    {
        var cut = new PrecursorTraces(Library.Select(h => Gaussian(h)[Peak..]).ToArray(), Gaussian(500)[Peak..], 0, Library.Select(_ => true).ToArray());

        var signals = CrossRunSignals.Read([cut], Library, [30], MinutesPerScan);

        Assert.That(signals.Ms1[0], Is.EqualTo((double)Gaussian(500)[Peak] + Gaussian(500)[Peak + 1]).Within(1e-9));
    }

    #endregion

    #region The fragments

    /// <summary>Fragments scored by most runs are read in every run, ties going to the library's stronger, in library order.</summary>
    [Test]
    public void EveryRunIsReadFromTheSameFragments()
    {
        float[] library = Enumerable.Range(0, 15).Select(i => 150f - 10 * i).ToArray();
        // 0 is scored by nobody; 1 and 2 by one run; the others by all but one or all: 12 are taken, 1 before 2
        bool[] Scored(int run) => library.Select((_, i) => i != 0 && (i > 2 || run == 0)).ToArray();

        var signals = Read(library, Enumerable.Range(0, 3).Select(r => (PrecursorTraces?)Run(library: library, scored: Scored(r))).ToArray());

        double[] expected = Enumerable.Range(3, 12).Select(i => Three(Gaussian(library[i]), Peak)).ToArray();
        Assert.That(signals.Fragments, Is.EqualTo(expected.Concat(expected).Concat(expected)).Within(1e-9));

        signals = Read(library[..14], Enumerable.Range(0, 3).Select(r => (PrecursorTraces?)Run(library: library[..14], scored: Scored(r)[..14])).ToArray());
        Assert.That(signals.Fragments[..2], Is.EqualTo(new[] { 1, 3 }.Select(i => Three(Gaussian(library[i]), Peak))).Within(1e-9), "1 fills the last place, not 2");
    }

    /// <summary>A fragment three times what the library predicts in every run is another peptide's too, and is left out of every run;
    /// one 1.5 times is within what a prediction misses by.</summary>
    [Test]
    public void AFragmentFarAboveItsPredictionIsLeftOut()
    {
        PrecursorTraces Contaminated()
        {
            var run = Run();
            run.Fragments[2] = Gaussian(3 * Library[2]);
            run.Fragments[4] = Gaussian(1.5 * Library[4]);
            return run;
        }

        var signals = Read(Library, Contaminated(), Contaminated());

        foreach (int r in new[] { 0, 1 })
            Assert.That(Enumerable.Range(0, Library.Length).Where(i => signals.Fragments[r * Wide + i] > 0), Is.EqualTo(new[] { 0, 1, 3, 4, 5 }));
    }

    /// <summary>However badly a library predicts, the four fragments nearest it are kept.</summary>
    [Test]
    public void FourFragmentsAreAlwaysKept()
    {
        float[] library = [100, 100, 100, 100, 100];
        double[] times = [1, 1.1, 1, 8, 16];
        var run = Run(library: library);
        for (int i = 0; i < library.Length; i++)
            run.Fragments[i] = Gaussian(100 * times[i]);

        var signals = Read(library, run);

        Assert.That(Enumerable.Range(0, Wide).Where(i => signals.Fragments[i] > 0), Is.EqualTo(new[] { 0, 1, 2, 3 }));
    }

    [Test]
    public void Ms1FollowsWhenItRisesAndFallsWithTheFragments()
    {
        float[] flat = Enumerable.Repeat(500f, Scans).ToArray();

        var signals = Read(Library, Run(), Run(ms1: flat), Run(ms1: Gaussian(500, Peak + 5)), Run(ms1: new float[Scans]), Run(ms1: Gaussian(500, Peak + 1)));

        Assert.That(signals.Ms1Follows, Is.EqualTo(new[] { true, false, false, false, true }));
    }

    #endregion

    [Test]
    public void ARunWithoutThePrecursorIsZero()
    {
        var signals = Read(Library, Run(), null, Run());

        Assert.That(signals.Fragments[Wide..(2 * Wide)], Is.All.Zero);
        Assert.That(signals.Ms1[1], Is.Zero);
        Assert.That(signals.Ms1Follows[1], Is.False);
        Assert.That(Read(Library, null, null).Fragments, Is.All.Zero);
    }

    [Test]
    public void WhatDoesNotAgreeIsRefused()
    {
        Assert.Throws<ArgumentNullException>(() => CrossRunSignals.Read(null!, Library, [], 1));
        Assert.Throws<ArgumentNullException>(() => CrossRunSignals.Read([], null!, [], 1));
        Assert.Throws<ArgumentException>(() => CrossRunSignals.Read([Run()], Library, [1, 2], 1), "a time too many");
        Assert.Throws<ArgumentException>(() => CrossRunSignals.Read([Run()], Library[1..], [1], 1), "a fragment too many");
        Assert.Throws<ArgumentException>(() => CrossRunSignals.Read([Run(scored: [true])], Library, [1], 1), "a mark short");
        foreach (double bad in new[] { 0, -1, double.NaN, double.PositiveInfinity })
            Assert.Throws<ArgumentOutOfRangeException>(() => CrossRunSignals.Read([Run()], Library, [1], bad));
        Assert.Throws<ArgumentNullException>(() => CrossRunSignals.WithoutDrift(null!, 1));
        Assert.Throws<ArgumentOutOfRangeException>(() => CrossRunSignals.WithoutDrift([1], 0));
        Assert.Throws<ArgumentException>(() => CrossRunSignals.WithoutDrift([1, 2, 3], 2));
    }

    #region Drift

    private const int Precursors = 2000, Runs = 4;

    /// <summary>Precursors over a 60-minute gradient, with a run that is late by up to a minute, more so as it goes on.</summary>
    private static double[] Drifting() => Enumerable.Range(0, Precursors).SelectMany(p =>
    {
        double t = 60.0 * p / Precursors;
        return new[] { t, t, t + t / 60, t };
    }).ToArray();

    [Test]
    public void ARunsOwnDriftIsTakenOff()
    {
        double[] minutes = Drifting();
        minutes[101 * Runs + 2] += 0.3;    // one apex that is off for itself
        minutes[102 * Runs + 2] = double.NaN;

        double[] result = CrossRunSignals.WithoutDrift(minutes, Runs);

        for (int p = 100; p < Precursors - 100; p++)
            if (p is not (101 or 102))
                Assert.That(result[p * Runs + 2], Is.EqualTo(result[p * Runs]).Within(0.01), $"precursor {p}");
        Assert.That(result[101 * Runs + 2] - result[101 * Runs], Is.EqualTo(0.3).Within(0.02), "its own error stays, to be seen");
        Assert.That(result[102 * Runs + 2], Is.NaN);
    }

    [Test]
    public void AFewPrecursorsShowNoDrift()
    {
        double[] few = Drifting()[..(19 * Runs)];

        Assert.That(CrossRunSignals.WithoutDrift(few, Runs), Is.EqualTo(few));
        Assert.That(CrossRunSignals.WithoutDrift(Drifting()[^(20 * Runs)..], Runs), Is.Not.EqualTo(Drifting()[^(20 * Runs)..]), "twenty do");
    }

    /// <summary>Apexes share times, as scans do; the order of the precursors must not decide between them.</summary>
    [Test]
    public void OrderAndThreadsDoNotMatter()
    {
        var random = new Random(3);
        double[][] rows = Enumerable.Range(0, Precursors).Select(p => Enumerable.Range(0, Runs)
            .Select(_ => Math.Round((60.0 * p / Precursors + random.NextDouble()) / 0.1) * 0.1).ToArray()).ToArray();
        int[] order = Enumerable.Range(0, Precursors).OrderBy(_ => random.Next()).ToArray();

        double[] result = CrossRunSignals.WithoutDrift(rows.SelectMany(r => r).ToArray(), Runs);
        double[] shuffled = CrossRunSignals.WithoutDrift(order.SelectMany(p => rows[p]).ToArray(), Runs, maxThreads: 1);

        Assert.That(shuffled, Is.EqualTo(order.SelectMany(p => result[(p * Runs)..((p + 1) * Runs)])));
    }

    #endregion
}
