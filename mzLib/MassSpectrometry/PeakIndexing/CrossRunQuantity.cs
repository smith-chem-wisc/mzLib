#nullable enable
using System;
using System.Collections.Generic;
using System.Linq;
using System.Threading.Tasks;
using MathNet.Numerics.Statistics;

namespace MassSpectrometry;

/// <summary>
/// Every precursor's amount in every run, from its MS1 area and its fragments' areas in all runs together. A precursor's fragments are
/// brought to one level per run, each weighed by a noise learned from the runs, with outliers held down. Then three readings (MS1,
/// every other fragment, the fragments between) tell each reading's own error apart from the disagreement between them, and MS1 and the
/// fragments are averaged by inverse variance. It is not told which runs are replicates. Areas are flat, the last index fastest; an
/// area of 0 or less, or NaN, is not measured. The areas come from traces a search has already extracted, over the same fragments in
/// every run. <see cref="FragmentQuantity"/> gives one run's quantity.
/// </summary>
public static class CrossRunQuantity
{
    private const int NoiseBins = 12, FewestForNoise = 240, FewestForVariance = 400, PrecursorsPerVarianceBin = 400, MostVarianceBins = 10;
    private const double SmallestNoise = 1e-3, SmallestVariance = 0.03 * 0.03, OutlierLimit = 1.5, SmallestWeight = 1e-3, PriorRuns = 4;
    private const double Disagreement = 3; // a reading starts to lose its weight at this many standard errors, and has none left 2 later

    /// <summary>log2 amounts and their standard errors, [precursor * runs], NaN where nothing was measured. Amounts are
    /// comparable between the runs of one precursor, not between precursors. With one run, or
    /// too few precursors with an MS1 area, there is nothing to weigh MS1 by: the fragments alone, with no stated error.</summary>
    /// <param name="fragments">Fragment areas, [precursor * runs * signals], the same fragments in every run of a precursor.</param>
    /// <param name="ms1">MS1 areas, [precursor * runs].</param>
    /// <param name="runs">Runs per precursor.</param>
    /// <param name="signals">Fragments per precursor; one with fewer has 0 or NaN for the rest.</param>
    /// <param name="ms1Group">Optional kind of each MS1 value (say, whether it follows the fragments' profile): its error variance is
    /// learned within its kind. A kind with too few values shares the curve of all.</param>
    /// <param name="maxThreads">Most threads to use, -1 for all; the output does not depend on it.</param>
    /// <exception cref="ArgumentNullException"><paramref name="fragments"/> or <paramref name="ms1"/> is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="runs"/> or <paramref name="signals"/> is below 1.</exception>
    /// <exception cref="ArgumentException">The arrays' lengths do not agree.</exception>
    public static (double[] Log2Amounts, double[] StandardErrors) Estimate(double[] fragments, double[] ms1, int runs, int signals,
        int[]? ms1Group = null, int maxThreads = -1)
    {
        ArgumentNullException.ThrowIfNull(fragments);
        ArgumentNullException.ThrowIfNull(ms1);
        ArgumentOutOfRangeException.ThrowIfLessThan(runs, 1);
        ArgumentOutOfRangeException.ThrowIfLessThan(signals, 1);
        int cells = ms1.Length, precursors = cells / runs;
        if (precursors * runs != cells || fragments.LongLength != (long)cells * signals)
            throw new ArgumentException("The MS1 areas must be precursors x runs, and the fragment areas precursors x runs x signals.", nameof(fragments));
        if (ms1Group is not null && ms1Group.Length != cells)
            throw new ArgumentException("There must be one kind per MS1 area.", nameof(ms1Group));
        var threads = new ParallelOptions { MaxDegreeOfParallelism = maxThreads };
        var none = Enumerable.Repeat(double.NaN, cells).ToArray();
        var sum = new double[cells];
        Parallel.For(0, cells, threads, c =>
        {
            double s = 0;
            for (int f = 0; f < signals; f++)
                if (fragments[c * signals + f] > 0) s += fragments[c * signals + f];
            sum[c] = Log(s);
        });
        if (runs == 1)
            return (sum, none);

        double[] all = FromFragments(fragments, runs, signals, threads);
        if (signals == 1)
            return (all, none);
        double[] first = FromFragments(EveryOther(fragments, signals, 0, threads), runs, (signals + 1) / 2, threads);
        double[] second = FromFragments(EveryOther(fragments, signals, 1, threads), runs, signals / 2, threads);
        double[] m = ms1.Select(Log).ToArray();

        // each reading about its own mean over the runs that have all of them
        double[] dM = new double[cells], dAll = new double[cells], dFirst = new double[cells], dSecond = new double[cells];
        var used = new bool[cells];
        Parallel.For(0, precursors, threads, p =>
        {
            int n = 0;
            double sM = 0, sAll = 0, sFirst = 0, sSecond = 0;
            for (int c = p * runs; c < (p + 1) * runs; c++)
                if (used[c] = double.IsFinite(m[c] + all[c] + first[c] + second[c]))
                {
                    n++; sM += m[c]; sAll += all[c]; sFirst += first[c]; sSecond += second[c];
                }
            double grow = n > 1 ? Math.Sqrt(n / (n - 1.0)) : 0;
            for (int c = p * runs; c < (p + 1) * runs; c++)
                if (used[c] &= n > 1)
                {
                    dM[c] = (m[c] - sM / n) * grow; dAll[c] = (all[c] - sAll / n) * grow;
                    dFirst[c] = (first[c] - sFirst / n) * grow; dSecond[c] = (second[c] - sSecond / n) * grow;
                }
        });
        int[] cellsUsed = Enumerable.Range(0, cells).Where(c => used[c]).ToArray();
        if (cellsUsed.Length < FewestForVariance)
            return (all, none);

        double[] vM = VarianceByHeight(m, dM, dFirst, dSecond, cellsUsed, threads);
        foreach (var kind in cellsUsed.Where(_ => ms1Group is not null).GroupBy(c => ms1Group![c]).Where(k => k.Count() >= FewestForVariance).ToArray())
        {
            double[] own = VarianceByHeight(m, dM, dFirst, dSecond, kind.ToArray(), threads);
            for (int c = 0; c < cells; c++)
                if (ms1Group![c] == kind.Key) vM[c] = own[c];
        }
        double[] vF1 = VarianceByHeight(sum, dFirst, dM, dSecond, cellsUsed, threads), vF2 = VarianceByHeight(sum, dSecond, dM, dFirst, cellsUsed, threads);
        double[] amount = new double[cells], error = new double[cells];
        Parallel.For(0, precursors, threads, p =>
        {
            int from = p * runs;
            var f = new double[runs];
            for (int r = 0; r < runs; r++) f[r] = (vF1[from + r] + vF2[from + r]) / 4; // the mean of two halves
            Raise(f, from, c => Square(dFirst[c] - dSecond[c]) / 4 - f[c - from]);
            var v = vM.AsSpan(from, runs).ToArray();
            Raise(v, from, c => Square(dM[c] - dAll[c]) - v[c - from] - f[c - from]);
            Combine(from, v, f);
        });
        return (amount, error);

        // a precursor whose readings disagree over its runs by more than their variances allow has the variance raised by the excess
        void Raise(double[] variance, int from, Func<int, double> excess)
        {
            int n = 0;
            double s = 0;
            for (int c = from; c < from + runs; c++)
                if (used[c]) { n++; s += excess(c); }
            if (n == 0 || s <= 0) return;
            double add = s / (n + PriorRuns);
            for (int r = 0; r < runs; r++) variance[r] += add;
        }

        void Combine(int from, double[] varianceMs1, double[] varianceFragments)
        {
            double offsetF = 0, offsetM = 0;
            double[] wF = new double[runs], wM = new double[runs], cut = new double[runs], t = new double[runs];
            for (int r = 0; r < runs; r++)
            {
                wF[r] = double.IsFinite(all[from + r]) ? 1 / varianceFragments[r] : 0;
                wM[r] = double.IsFinite(m[from + r]) ? 1 / varianceMs1[r] : 0;
                cut[r] = 1;
            }
            double F(int r) => wF[r] > 0 ? all[from + r] - offsetF : 0;
            double M(int r) => wM[r] > 0 ? m[from + r] - offsetM : 0;
            for (int round = 0; round < 12; round++)
            {
                double sF = 0, sM = 0, tF = 0, tM = 0;
                for (int r = 0; r < runs; r++)
                {
                    double w = wM[r] * cut[r], total = wF[r] + w;
                    if (total <= 0) continue;
                    double level = (wF[r] * F(r) + w * M(r)) / total;
                    sF += wF[r] * (all[from + r] is var y && wF[r] > 0 ? y - level : 0); tF += wF[r];
                    sM += w * (wM[r] > 0 ? m[from + r] - level : 0); tM += w;
                }
                offsetF = tF > 0 ? sF / tF : 0; offsetM = tM > 0 ? sM / tM : 0;
                if (round < 4) continue;
                for (int r = 0; r < runs; r++)
                    if (wF[r] > 0 && wM[r] > 0)
                    {
                        t[r] = (M(r) - F(r)) / Math.Sqrt(varianceMs1[r] + varianceFragments[r]);
                        cut[r] = Math.Clamp((Disagreement + 2 - Math.Abs(t[r])) / 2, SmallestWeight, 1);
                    }
            }
            for (int r = 0; r < runs; r++)
            {
                double w = wM[r] * cut[r], total = wF[r] + w;
                amount[from + r] = total > 0 ? (wF[r] * F(r) + w * M(r)) / total + offsetF : double.NaN;
                error[from + r] = total > 0 ? Math.Sqrt(Math.Max(1, t[r] * t[r]) / total) : double.NaN;
            }
        }
    }

    /// <summary>The fragments' own estimate: their consensus over the runs, once more after each fragment's constant floor is taken off.</summary>
    private static double[] FromFragments(double[] areas, int runs, int signals, ParallelOptions threads) =>
        Consensus(WithoutFloor(areas, Consensus(areas, runs, signals, threads), runs, signals, threads), runs, signals, threads);

    /// <summary>log2 area = signal + run + error, each value weighed by a noise learned from the errors by height, outliers held down,
    /// and a value that disagrees with the rest of its run losing its weight.</summary>
    private static double[] Consensus(double[] areas, int runs, int signals, ParallelOptions threads)
    {
        int size = runs * signals, precursors = areas.Length / size;
        double[] y = new double[areas.Length], w = new double[areas.Length], t = new double[areas.Length];
        double[] a = new double[precursors * signals], b = new double[precursors * runs];
        var several = new bool[precursors * signals]; // a signal seen in one run has no error to learn from
        Parallel.For(0, precursors, threads, p =>
        {
            for (int f = 0; f < signals; f++)
            {
                int n = 0;
                for (int r = 0; r < runs; r++)
                {
                    int i = p * size + r * signals + f;
                    if (areas[i] > 0) { y[i] = Math.Log2(areas[i]); w[i] = 1; n++; }
                }
                several[p * signals + f] = n > 1;
            }
        });
        // what the noise is learned from: measured values of signals seen in more than one run
        int[] learn = Enumerable.Range(0, areas.Length).Where(i => areas[i] > 0 && several[i / size * signals + i % signals]).ToArray();
        for (int round = 0; round < 16; round++)
        {
            Parallel.For(0, precursors, threads, p =>
            {
                RunLevels(p, 0);
                for (int f = 0; f < signals; f++)
                {
                    double s = 0, total = 0;
                    for (int r = 0; r < runs; r++)
                    {
                        int i = p * size + r * signals + f;
                        s += w[i] * (y[i] - b[p * runs + r]); total += w[i];
                    }
                    a[p * signals + f] = total > 0 ? s / total : 0;
                }
            });
            if (round < 4) continue;
            var noise = Noise();
            bool check = round >= 8;
            Parallel.For(0, precursors, threads, p =>
            {
                for (int r = 0; r < runs; r++)
                {
                    int row = p * size + r * signals;
                    double level = b[p * runs + r], sum = 0, total = 0;
                    for (int f = 0; f < signals; f++)
                        if (areas[row + f] > 0)
                        {
                            double mine = a[p * signals + f], s2 = noise(mine + level), e = Math.Abs(y[row + f] - mine - level) / Math.Sqrt(s2);
                            w[row + f] = 1 / s2 * Math.Min(1, OutlierLimit / Math.Max(e, 1e-9));
                            sum += w[row + f] * (y[row + f] - mine); total += w[row + f];
                        }
                    if (!check) continue;
                    for (int f = 0; f < signals; f++)
                    {
                        t[row + f] = double.NaN;
                        double rest = total - w[row + f];
                        if (!(areas[row + f] > 0) || rest <= 0) continue;
                        double x = y[row + f] - a[p * signals + f];
                        t[row + f] = (x - (sum - w[row + f] * x) / rest) / Math.Sqrt(noise(a[p * signals + f] + level) + 1 / Math.Max(rest, 1e-9));
                    }
                }
            });
            if (!check) continue;
            double[] seen = t.AsParallel().WithDegreeOfParallelism(Degree(threads)).Where(double.IsFinite).Select(Math.Abs).ToArray();
            double scale = seen.Length >= FewestForNoise ? Math.Max(1, 1.4826 * Median(seen)) : 1;
            Parallel.For(0, w.Length, threads, i =>
            {
                if (double.IsFinite(t[i])) w[i] *= Math.Clamp((Disagreement + 2 - Math.Abs(t[i]) / scale) / 2, SmallestWeight, 1);
            });
        }
        Parallel.For(0, precursors, threads, p => RunLevels(p, double.NaN));
        return b;

        void RunLevels(int p, double absent)
        {
            for (int r = 0; r < runs; r++)
            {
                double s = 0, total = 0;
                for (int f = 0; f < signals; f++)
                {
                    int i = p * size + r * signals + f;
                    s += w[i] * (y[i] - a[p * signals + f]); total += w[i];
                }
                b[p * runs + r] = total > 0 ? s / total : absent;
            }
        }

        // the noise variance of a value by its expected height, from the errors of equal-count bins
        Func<double, double> Noise()
        {
            if (learn.Length < FewestForNoise) return _ => 1;
            double[] height = new double[learn.Length], miss = new double[learn.Length];
            Parallel.For(0, learn.Length, threads, k =>
            {
                int i = learn[k], p = i / size;
                height[k] = a[p * signals + i % signals] + b[p * runs + i % size / signals];
                miss[k] = Math.Abs(y[i] - a[p * signals + i % signals] - b[p * runs + i % size / signals]);
            });
            var curve = ByHeight(height, NoiseBins, bin => Square(1.4826 * Median(bin.Select(k => miss[k]).ToArray())), threads);
            return h => Math.Max(curve(h), SmallestNoise);
        }
    }

    /// <summary>A signal's constant part is what it keeps when the consensus amount goes to zero: a line of area on amount over the
    /// runs, by relative error. It is taken off only where it is surely there (five runs, a rising line, twice its standard error).</summary>
    private static double[] WithoutFloor(double[] areas, double[] consensus, int runs, int signals, ParallelOptions threads)
    {
        int size = runs * signals;
        var result = (double[])areas.Clone();
        Parallel.For(0, areas.Length / size, threads, p =>
        {
            double[] finite = consensus.AsSpan(p * runs, runs).ToArray().Where(double.IsFinite).ToArray();
            if (finite.Length == 0) return;
            double middle = Median(finite);
            for (int f = 0; f < signals; f++)
            {
                int n = 0;
                double S = 0, sx = 0, sy = 0, least = double.PositiveInfinity;
                IEnumerable<(double X, double Y, double W)> Points()
                {
                    for (int r = 0; r < runs; r++)
                        if (areas[p * size + r * signals + f] is > 0 and var y && double.IsFinite(consensus[p * runs + r]))
                            yield return (Math.Pow(2, consensus[p * runs + r] - middle), y, 1 / (y * y));
                }
                foreach (var (x, y, w) in Points()) { n++; S += w; sx += w * x; sy += w * y; least = Math.Min(least, y); }
                if (n < 5) continue;
                double mx = sx / S, my = sy / S, sxx = 0, sxy = 0, left = 0;
                foreach (var (x, y, w) in Points()) { sxx += w * Square(x - mx); sxy += w * (x - mx) * (y - my); }
                double slope = sxy / sxx, floor = my - slope * mx;
                foreach (var (x, y, w) in Points()) left += w * Square(y - floor - slope * x);
                if (!(slope > 0) || !(floor > 2 * Math.Sqrt(left / (n - 2) * (1 / S + mx * mx / sxx)))) continue;
                for (int r = 0; r < runs; r++)
                    if (areas[p * size + r * signals + f] > 0) result[p * size + r * signals + f] -= Math.Min(floor, .9 * least);
            }
        });
        return result;
    }

    /// <summary>A reading's error variance by its height: the robust covariance of its differences from two others that share no error,
    /// ((SD of the sum)^2 - (SD of the difference)^2) / 4, never rising with height.</summary>
    private static double[] VarianceByHeight(double[] height, double[] reading, double[] other, double[] another, int[] cells, ParallelOptions threads)
    {
        int bins = Math.Clamp(cells.Length / PrecursorsPerVarianceBin, 1, MostVarianceBins);
        double H(int c) => double.IsFinite(height[c]) ? height[c] : 0;
        var curve = ByHeight(cells.Select(H).ToArray(), bins, bin =>
        {
            double sum = Spread(bin.Select(k => 2 * reading[cells[k]] - other[cells[k]] - another[cells[k]]).ToArray());
            double difference = Spread(bin.Select(k => another[cells[k]] - other[cells[k]]).ToArray());
            return Math.Max((sum * sum - difference * difference) / 4, SmallestVariance);
        }, threads, falling: true);
        return height.Select((_, c) => curve(H(c))).ToArray();
    }

    /// <summary>A statistic in equal-count bins of height, read off by straight lines between the bins' centres and held flat beyond.</summary>
    private static Func<double, double> ByHeight(double[] height, int bins, Func<List<int>, double> statistic, ParallelOptions threads, bool falling = false)
    {
        double[] sorted = height.AsParallel().WithDegreeOfParallelism(Degree(threads)).OrderBy(h => h).ToArray();
        double[] edge = Enumerable.Range(0, bins + 1).Select(k => SortedArrayStatistics.QuantileCustom(sorted, (double)k / bins, QuantileDefinition.R7)).ToArray();
        var members = Enumerable.Range(0, bins).Select(_ => new List<int>(height.Length / bins + 1)).ToArray();
        for (int k = 0; k < height.Length; k++)
        {
            int j = 0;
            while (j < bins - 1 && height[k] > edge[j + 1]) j++;
            members[j].Add(k);
        }
        var value = new double[bins];
        Parallel.For(0, bins, threads, j => value[j] = members[j].Count > 0 ? statistic(members[j]) : double.NaN);
        for (int j = 1; j < bins; j++)
            if (double.IsNaN(value[j]) || falling && value[j] > value[j - 1]) value[j] = value[j - 1];
        double[] centre = Enumerable.Range(0, bins).Select(j => (edge[j] + edge[j + 1]) / 2).ToArray();
        return h =>
        {
            if (h <= centre[0]) return value[0];
            if (h >= centre[^1]) return value[^1];
            int j = 1;
            while (h > centre[j]) j++;
            return value[j - 1] + (value[j] - value[j - 1]) * (h - centre[j - 1]) / (centre[j] - centre[j - 1]);
        };
    }

    private static double[] EveryOther(double[] areas, int signals, int start, ParallelOptions threads)
    {
        int kept = (signals + 1 - start) / 2;
        var result = new double[areas.Length / signals * kept];
        Parallel.For(0, areas.Length / signals, threads, c =>
        {
            for (int k = 0; k < kept; k++) result[c * kept + k] = areas[c * signals + start + 2 * k];
        });
        return result;
    }

    private static double Log(double area) => area > 0 ? Math.Log2(area) : double.NaN;
    private static double Square(double x) => x * x;

    /// <summary>The median; the values given are reordered.</summary>
    private static double Median(double[] values) => ArrayStatistics.MedianInplace(values);

    /// <summary>PLINQ's own form of the thread limit, which it caps at 512.</summary>
    private static int Degree(ParallelOptions threads) =>
        Math.Min(threads.MaxDegreeOfParallelism < 0 ? Environment.ProcessorCount : threads.MaxDegreeOfParallelism, 512);

    /// <summary>The SD the values' median absolute deviation gives.</summary>
    private static double Spread(double[] values)
    {
        double middle = Median(values);
        return 1.4826 * Median(values.Select(v => Math.Abs(v - middle)).ToArray());
    }
}
