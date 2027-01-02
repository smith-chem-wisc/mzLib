using System.Text.RegularExpressions;
using MassSpectrometry;

namespace Readers
{
    /// <summary>
    /// Corrects the precursor scan numbers of a Thermo file that lost scans while it was recorded (#1474). The
    /// instrument writes each MSn scan's "Master Scan Number" from its own scan counter. When scans are missing from the
    /// file, the counter and the stored scan numbers part by a constant, so every later link names the wrong scan.
    /// </summary>
    /// <remarks>
    /// The constant is read from the links themselves: it is the shift at which the scans that follow name possible
    /// precursors. Taking the nearest earlier scan of the order above instead is not enough, because an instrument that
    /// fills its analyzers in parallel runs several MS2 scans before the first one's MS3.
    /// </remarks>
    internal static class MasterScanRepair
    {
        /// <summary>Linked scans, from the one in question on, that a shift is judged by.</summary>
        private const int Window = 200;

        /// <summary>The fewest linked scans that can establish a shift.</summary>
        private const int MinimumEvidence = 10;

        /// <summary>The part of the window's links a shift must make possible. Below 1 because a second loss can fall inside it.</summary>
        private const double RequiredFraction = 0.9;

        /// <summary>Scans before a scan searched for its possible precursors.</summary>
        private const int LookBack = 500;

        private static readonly Regex FirstPrecursor = new(@"\bms\d+ (\d+(?:\.\d+)?)", RegexOptions.Compiled | RegexOptions.CultureInvariant);

        /// <summary>
        /// Rewrites the shifted links of <paramref name="scans"/>, which are in file order with scan n at n - 1. A link
        /// that is possible as it stands is kept unless a loss was found before it. One that no shift explains is kept
        /// too, unless it names its own scan, a later one or none: it then becomes the nearest possible precursor.
        /// </summary>
        /// <returns>How many links were changed.</returns>
        internal static int Repair(MsDataScan[] scans)
        {
            // The links as the instrument wrote them: the scans' own are rewritten below while later ones are judged.
            var links = scans.Select(s => s.MsnOrder > 1 ? s.OneBasedPrecursorScanNumber : null).ToArray();
            var precursors = new string[scans.Length];
            int shift = 0, changed = 0, nextSearch = 0;

            for (int i = 0; i < scans.Length; i++)
            {
                if (links[i] is not int link)
                {
                    continue;
                }

                if (!IsPossible(i, link - shift) && i >= nextSearch)
                {
                    shift = FindShift(i, shift);
                    nextSearch = IsPossible(i, link - shift) ? i : i + Window;
                }

                int precursor = link - shift;
                if (precursor < 1 || precursor > i)
                {
                    precursor = PossiblePrecursors(i).FirstOrDefault(link);
                }

                if (precursor != link)
                {
                    scans[i].SetOneBasedPrecursorScanNumber(precursor);
                    changed++;
                }
            }

            return changed;

            // The shift that makes the most of the coming links possible, or the current one when none is clearly better.
            int FindShift(int from, int current)
            {
                var window = new List<int>(Window);
                for (int i = from; i < scans.Length && window.Count < Window; i++)
                {
                    if (links[i].HasValue)
                    {
                        window.Add(i);
                    }
                }

                if (window.Count < MinimumEvidence)
                {
                    return current;
                }

                int best = current, bestCount = CountPossible(current);
                foreach (int candidate in window.Take(MinimumEvidence)
                             .SelectMany(i => PossiblePrecursors(i).Select(p => links[i].Value - p))
                             .Distinct().OrderBy(d => Math.Abs(d - current)).ThenBy(d => d))
                {
                    int count = CountPossible(candidate);
                    if (count > bestCount)
                    {
                        (best, bestCount) = (candidate, count);
                    }
                }

                return bestCount >= RequiredFraction * window.Count ? best : current;

                int CountPossible(int d) => window.Count(i => IsPossible(i, links[i].Value - d));
            }

            // Possible precursors of the scan at an index, nearest first.
            IEnumerable<int> PossiblePrecursors(int index)
            {
                for (int n = index; n >= 1 && n >= index - LookBack; n--)
                {
                    if (scans[n - 1].MsnOrder == scans[index].MsnOrder - 1 && IsPossible(index, n))
                    {
                        yield return n;
                    }
                }
            }

            // An earlier scan of the order above, or of the same order (a second fragmentation of one precursor). From
            // MS3 on, and for the same order, both must come from the same MS1 m/z, as their scan filters give it.
            bool IsPossible(int index, int scanNumber)
            {
                if (scanNumber < 1 || scanNumber > index)
                {
                    return false;
                }

                int order = scans[index].MsnOrder, above = scans[scanNumber - 1].MsnOrder;
                return (above == order - 1 && above == 1)
                       || ((above == order - 1 || above == order) && Precursor(index) == Precursor(scanNumber - 1));
            }

            string Precursor(int index) => precursors[index] ??= FirstPrecursor.Match(scans[index].ScanFilter ?? "").Groups[1].Value;
        }
    }
}
