#nullable enable
using System;
using System.Collections.Generic;
using System.Linq;
using System.Threading.Tasks;
using MathNet.Numerics.Statistics;

namespace MassSpectrometry;

/// <summary>
/// A precursor's traces in one run, round the apex a search chose. Every run gives the same fragments in the same order, and a scan
/// beyond a trace's end counts as silent.
/// </summary>
/// <param name="Fragments">One trace per fragment, over the same consecutive scans; 0 where the fragment was not seen.</param>
/// <param name="Ms1">The precursor's MS1 trace over those scans.</param>
/// <param name="Apex">The index of the apex in the traces.</param>
/// <param name="Scored">Per fragment, whether this run's search scored it.</param>
public sealed record PrecursorTraces(float[][] Fragments, float[] Ms1, int Apex, bool[] Scored);

/// <summary>What <see cref="CrossRunSignals.Read"/> gives for one precursor.</summary>
/// <param name="Fragments">Fragment areas, [run * <see cref="CrossRunSignals.FragmentCount"/>]; 0 for a fragment left out or not there.</param>
/// <param name="Ms1">MS1 areas, one per run.</param>
/// <param name="Ms1Follows">Per run, whether the MS1 trace follows the fragments' profile.</param>
/// <param name="Moved">Per run, how many scans from its apex it was read.</param>
public sealed record PrecursorSignals(double[] Fragments, double[] Ms1, bool[] Ms1Follows, int[] Moved);

/// <summary>
/// Which signals a precursor's quantity is read from when several runs are compared: one place on the peak and one set of fragments
/// for all of them. A run's own search may put the apex on the flank of the right peak, and may score other fragments than the next
/// run's; either makes the runs differ where the sample does not.
/// </summary>
public static class CrossRunSignals
{
    /// <summary>Scans to give either side of the apex; more are not read.</summary>
    public const int ScansEachSide = 8;

    /// <summary>The most fragments a precursor is read from.</summary>
    public const int FragmentCount = 12;

    private const int LeastFragments = 4;                      // kept however far above the library's prediction
    private const int ProfileReach = 4;                        // scans to each side over which MS1 is compared with the fragments
    private const int RunsToPlace = 3, ScansToMove = 2;        // a median place needs three runs; one scan off is not another place
    private const int DriftBins = 20, PerDriftBin = 100, FewestForDrift = 20;
    private const double MostExcess = 0.75;                    // log2 above the library's prediction, relative to the median fragment
    private const double LeastCorrelation = 0.5;               // of MS1 with the fragments' profile, to follow it

    /// <summary>
    /// Apex times less each run's own drift: the running median, along the run, of their distance from the precursors' median times.
    /// A run with few precursors is left as it is.
    /// </summary>
    /// <param name="apexMinutes">[precursor * runs], the last index fastest; NaN where a run does not have the precursor.</param>
    /// <param name="runs">Runs per precursor.</param>
    /// <param name="maxThreads">Most threads to use, -1 for all; the output does not depend on it.</param>
    /// <exception cref="ArgumentNullException"><paramref name="apexMinutes"/> is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="runs"/> is below 1.</exception>
    /// <exception cref="ArgumentException">The times are not precursors x runs.</exception>
    public static double[] WithoutDrift(double[] apexMinutes, int runs, int maxThreads = -1)
    {
        ArgumentNullException.ThrowIfNull(apexMinutes);
        ArgumentOutOfRangeException.ThrowIfLessThan(runs, 1);
        int precursors = apexMinutes.Length / runs;
        if (precursors * runs != apexMinutes.Length)
            throw new ArgumentException("The apex times must be precursors x runs.", nameof(apexMinutes));
        var threads = new ParallelOptions { MaxDegreeOfParallelism = maxThreads };
        var result = (double[])apexMinutes.Clone();
        var middle = new double[precursors];
        Parallel.For(0, precursors, threads, p => middle[p] = Median(apexMinutes.AsSpan(p * runs, runs)));
        Parallel.For(0, runs, threads, r =>
        {
            // Ties in time are put in order too, so that the order of the precursors changes nothing
            var points = Enumerable.Range(0, precursors).Select(p => (Time: apexMinutes[p * runs + r], Off: apexMinutes[p * runs + r] - middle[p]))
                .Where(q => double.IsFinite(q.Off)).OrderBy(q => q.Time).ThenBy(q => q.Off).ToArray();
            if (points.Length < FewestForDrift)
                return;
            int bins = Math.Clamp(points.Length / PerDriftBin, 1, DriftBins), from = 0;
            double[] at = new double[bins], drift = new double[bins];
            for (int b = 0; b < bins; b++)
            {
                int n = points.Length / bins + (b < points.Length % bins ? 1 : 0);
                at[b] = points.Skip(from).Take(n).Select(q => q.Time).Median();
                drift[b] = points.Skip(from).Take(n).Select(q => q.Off).Median();
                from += n;
            }
            for (int c = r; c < result.Length; c += runs)
                if (double.IsFinite(apexMinutes[c]))
                    result[c] -= Line(at, drift, apexMinutes[c]);
        });
        return result;
    }

    /// <summary>
    /// One precursor's areas in every run, each summed over the scan it is read at and one scan either side.
    /// <list type="bullet">
    /// <item>The place: a run whose apex stands two scans or more from the median time of at least three runs is read there instead,
    /// if its own scored fragments have more signal there. It is never moved to a weaker place.</item>
    /// <item>The fragments: those scored in most runs, ties going to the library's stronger, the same in every run. One far stronger
    /// over the runs than the library predicts, relative to the median fragment, carries another peptide's signal and is left out.
    /// If it does so in every run, no comparison between runs could show it.</item>
    /// </list>
    /// </summary>
    /// <param name="runs">The traces in each run; null where the run does not have the precursor.</param>
    /// <param name="libraryIntensities">The library's intensity of each fragment.</param>
    /// <param name="minutes">The apex time in each run (<see cref="WithoutDrift"/>), NaN where it does not have the precursor.</param>
    /// <param name="minutesPerScan">Time from one scan of a trace to the next.</param>
    /// <exception cref="ArgumentNullException"><paramref name="runs"/> or <paramref name="libraryIntensities"/> is null.</exception>
    /// <exception cref="ArgumentException">The runs, times or fragments do not agree in number.</exception>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="minutesPerScan"/> is not above 0.</exception>
    public static PrecursorSignals Read(IReadOnlyList<PrecursorTraces?> runs, IReadOnlyList<float> libraryIntensities, ReadOnlySpan<double> minutes,
        double minutesPerScan)
    {
        ArgumentNullException.ThrowIfNull(runs);
        ArgumentNullException.ThrowIfNull(libraryIntensities);
        if (!(minutesPerScan > 0) || !double.IsFinite(minutesPerScan))
            throw new ArgumentOutOfRangeException(nameof(minutesPerScan), minutesPerScan, "The time between scans must be above 0.");
        if (minutes.Length != runs.Count)
            throw new ArgumentException("There must be one apex time per run.", nameof(minutes));
        if (runs.Any(t => t is not null && (t.Fragments.Length != libraryIntensities.Count || t.Scored.Length != libraryIntensities.Count)))
            throw new ArgumentException("Every run must give one trace per library fragment.", nameof(runs));

        int[] chosen = Choose(runs, libraryIntensities), moved = Places(runs, minutes, minutesPerScan);
        var fragments = new double[runs.Count * FragmentCount];
        var ms1 = new double[runs.Count];
        var follows = new bool[runs.Count];
        for (int r = 0; r < runs.Count; r++)
        {
            if (runs[r] is not { } traces)
                continue;
            for (int k = moved[r] - 1; k <= moved[r] + 1; k++)
            {
                ms1[r] += At(traces, traces.Ms1, k);
                for (int i = 0; i < chosen.Length; i++)
                    fragments[r * FragmentCount + i] += At(traces, traces.Fragments[chosen[i]], k);
            }
            double[] profile = Profile(traces, chosen, moved[r]);
            double[] own = Enumerable.Range(moved[r] - ProfileReach, profile.Length).Select(k => At(traces, traces.Ms1, k)).ToArray();
            follows[r] = FragmentCoElution.CorrelationsTo([own], profile, 0, profile.Length - 1)[0] >= LeastCorrelation;
        }
        bool[] keep = AsPredicted(fragments, chosen.Select(i => (double)libraryIntensities[i]).ToArray());
        for (int c = 0; c < fragments.Length; c++)
            if (c % FragmentCount >= keep.Length || !keep[c % FragmentCount])
                fragments[c] = 0;
        return new PrecursorSignals(fragments, ms1, follows, moved);
    }

    /// <summary>A trace <paramref name="scans"/> from the apex: 0 beyond its end, and beyond <see cref="ScansEachSide"/>.</summary>
    private static double At(PrecursorTraces traces, float[] trace, int scans)
    {
        int s = traces.Apex + scans;
        return Math.Abs(scans) > ScansEachSide || s < 0 || s >= trace.Length ? 0 : trace[s];
    }

    /// <summary>The fragments most runs scored, ties by the library's intensity; in library order.</summary>
    private static int[] Choose(IReadOnlyList<PrecursorTraces?> runs, IReadOnlyList<float> library)
    {
        double[] votes = library.Select((intensity, i) => (double)runs.Count(t => t is not null && t.Scored[i])).ToArray();
        return Enumerable.Range(0, library.Count).OrderByDescending(i => votes[i]).ThenByDescending(i => library[i]).ThenBy(i => i).Take(FragmentCount).Order().ToArray();
    }

    /// <summary>Which fragments to keep: those not far stronger over the runs than the library predicts.</summary>
    private static bool[] AsPredicted(double[] areas, double[] library)
    {
        double[] above = library.Select((intensity, i) =>
        {
            double[] logs = areas.Where((area, c) => c % FragmentCount == i && area > 0).Select(Math.Log2).ToArray();
            return logs.Length > 0 && intensity > 0 ? logs.Average() - Math.Log2(intensity) : double.PositiveInfinity;
        }).ToArray();
        double middle = above.Where(double.IsFinite).Median();
        bool[] keep = above.Select(a => a - middle <= MostExcess).ToArray();
        foreach (int i in Enumerable.Range(0, above.Length).OrderBy(i => above[i]).Take(LeastFragments))
            keep[i] = true;
        return keep;
    }

    private static int[] Places(IReadOnlyList<PrecursorTraces?> runs, ReadOnlySpan<double> minutes, double minutesPerScan)
    {
        const int furthest = ScansEachSide - 1;
        var moved = new int[runs.Count];
        int seen = 0;
        foreach (double m in minutes)
            if (double.IsFinite(m)) seen++;
        if (seen < RunsToPlace)
            return moved;
        double expected = Median(minutes);
        for (int r = 0; r < runs.Count; r++)
        {
            double away = Math.Round((expected - minutes[r]) / minutesPerScan);
            if (runs[r] is not { } traces || !(Math.Abs(away) is >= ScansToMove and <= furthest))
                continue;
            double[] sum = Enumerable.Range(-ScansEachSide, 2 * ScansEachSide + 1)
                .Select(k => traces.Fragments.Where((_, i) => traces.Scored[i]).Sum(trace => At(traces, trace, k))).ToArray();
            double Signal(int k) => sum[ScansEachSide + k];
            double Around(int k) => Signal(k - 1) + Signal(k) + Signal(k + 1);
            int to = (int)away;
            foreach (int k in new[] { (int)away - 1, (int)away + 1 })
                if (Math.Abs(k) <= furthest && Signal(k) > Signal(to))
                    to = k;
            if (Around(to) > Around(0))
                moved[r] = to;
        }
        return moved;
    }

    /// <summary>The fragments' summed trace round a scan, each scaled to its own maximum there.</summary>
    private static double[] Profile(PrecursorTraces traces, int[] fragments, int middle)
    {
        var sum = new double[2 * ProfileReach + 1];
        foreach (int i in fragments)
        {
            double[] trace = Enumerable.Range(middle - ProfileReach, sum.Length).Select(k => At(traces, traces.Fragments[i], k)).ToArray();
            double top = trace.Max();
            for (int s = 0; s < sum.Length && top > 0; s++)
                sum[s] += trace[s] / top;
        }
        return sum;
    }

    /// <summary>y at a point of the line through (x, y), x ascending, held flat beyond its ends.</summary>
    private static double Line(double[] x, double[] y, double at)
    {
        if (at <= x[0]) return y[0];
        if (at >= x[^1]) return y[^1];
        int j = 1;
        while (at > x[j]) j++;
        return y[j - 1] + (y[j] - y[j - 1]) * (at - x[j - 1]) / (x[j] - x[j - 1]);
    }

    /// <summary>The median of the finite values, NaN when there are none.</summary>
    private static double Median(ReadOnlySpan<double> values) => values.ToArray().Where(double.IsFinite).Median();
}
