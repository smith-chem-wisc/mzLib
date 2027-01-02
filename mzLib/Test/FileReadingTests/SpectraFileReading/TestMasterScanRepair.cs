using System;
using System.Collections.Generic;
using System.Linq;
using MassSpectrometry;
using MzLibUtil;
using NUnit.Framework;
using Readers;

namespace Test.FileReadingTests.SpectraFileReading
{
    /// <summary>
    /// The precursor links of a Thermo file that lost scans (#1474). The runs here are laid out as an instrument that fills
    /// its analyzers in parallel writes them: an MS2's MS3 comes several scans later, with other MS2 scans between.
    /// </summary>
    [TestFixture]
    [System.Diagnostics.CodeAnalysis.ExcludeFromCodeCoverage]
    public static class TestMasterScanRepair
    {
        private sealed record Recorded(int Order, string Filter, int? Parent);

        /// <summary>Cycles of one MS1, three to five MS2 scans and then their MS3 scans, numbered by the instrument from 1.</summary>
        private static List<Recorded> Run(int cycles, bool withMs3 = true)
        {
            var scans = new List<Recorded>();
            for (int c = 0; c < cycles; c++)
            {
                scans.Add(new Recorded(1, "FTMS + p NSI Full ms [400.0000-1500.0000]", null));
                int ms1 = scans.Count, ms2s = 3 + c * 7 % 3;
                var mzs = Enumerable.Range(0, ms2s).Select(k => $"{400 + (c * 13 + k * 101) % 900}.{1000 + c}").ToList();
                foreach (string mz in mzs)
                {
                    scans.Add(new Recorded(2, $"ITMS + c NSI t d Full ms2 {mz}@cid35.00 [132.0000-1009.0000]", ms1));
                }
                for (int k = 0; withMs3 && k < ms2s; k++)
                {
                    scans.Add(new Recorded(3, $"FTMS + p NSI sps d Full ms3 {mzs[k]}@cid35.00 409.8526@hcd65.00 [100.0000-500.0000]", ms1 + 1 + k));
                }
            }
            return scans;
        }

        /// <summary>
        /// The file left when the instrument's scans numbered <paramref name="lost"/> are missing from it: the rest are
        /// numbered anew, and keep the links the instrument wrote. Also the true parents, null where the parent was lost.
        /// </summary>
        private static (MsDataScan[] Scans, int?[] Truth) Store(List<Recorded> run, params Range[] lost)
        {
            var gone = lost.SelectMany(r => Enumerable.Range(r.Start.Value, r.End.Value - r.Start.Value)).ToHashSet();
            var kept = Enumerable.Range(1, run.Count).Where(n => !gone.Contains(n)).ToList();
            var stored = kept.Select((n, i) => (n, i)).ToDictionary(x => x.n, x => x.i + 1);
            var scans = kept.Select((n, i) => Scan(i + 1, run[n - 1].Order, run[n - 1].Filter, run[n - 1].Parent)).ToArray();
            var truth = kept.Select(n => run[n - 1].Parent is int p && stored.TryGetValue(p, out int s) ? s : (int?)null).ToArray();
            return (scans, truth);
        }

        private static MsDataScan Scan(int number, int order, string filter, int? parent) =>
            new(new MzSpectrum(new[] { 500.0 }, new[] { 1.0 }, false), number, order, true, Polarity.Positive, number / 100.0,
                new MzRange(100, 1500), filter, MZAnalyzerType.Orbitrap, 1, 1, null, $"scan={number}", oneBasedPrecursorScanNumber: parent);

        private static int?[] Links(IEnumerable<MsDataScan> scans) => scans.Select(s => s.OneBasedPrecursorScanNumber).ToArray();

        [TestCase(true)]
        [TestCase(false)]
        public static void AFileThatLostNothingKeepsEveryLink(bool withMs3)
        {
            var (scans, truth) = Store(Run(60, withMs3));
            Assert.That(MasterScanRepair.Repair(scans), Is.Zero);
            Assert.That(Links(scans), Is.EqualTo(truth));
        }

        [TestCase(true, 200, 202)]  // a short loss: most links still name an earlier scan, but the wrong one
        [TestCase(true, 200, 320)]
        [TestCase(false, 100, 102)]
        [TestCase(false, 100, 160)] // a long loss: links name later scans, and past the file at its end
        public static void LinksAfterLostScansNameTheirOwnPrecursor(bool withMs3, int from, int to)
        {
            var (scans, truth) = Store(Run(120, withMs3), from..to);
            Assert.That(Links(scans).Zip(truth).Count(x => x.Second.HasValue && x.First != x.Second), Is.GreaterThan(100), "the file is damaged");

            Assert.That(MasterScanRepair.Repair(scans), Is.GreaterThan(100));

            var wrong = Enumerable.Range(0, scans.Length)
                .Where(i => truth[i].HasValue && scans[i].OneBasedPrecursorScanNumber != truth[i]).Select(i => i + 1);
            Assert.That(wrong, Is.Empty);
            Assert.That(scans.Where(s => s.MsnOrder > 1).All(s => s.OneBasedPrecursorScanNumber < s.OneBasedScanNumber));
        }

        [Test]
        public static void EachOfSeveralLossesIsCorrected()
        {
            var (scans, truth) = Store(Run(240), 300..304, 1100..1163);
            MasterScanRepair.Repair(scans);
            // The links just after a loss are judged in a window that holds the next one too.
            Assert.That(Enumerable.Range(0, scans.Length).Count(i => truth[i].HasValue && scans[i].OneBasedPrecursorScanNumber != truth[i]), Is.Zero);
        }

        [Test]
        public static void ASecondFragmentationOfOnePrecursorKeepsItsLinkToTheFirst()
        {
            var scans = new[]
            {
                Scan(1, 1, "FTMS + p NSI Full ms [400.0000-1500.0000]", null),
                Scan(2, 2, "FTMS + c NSI d Full ms2 600.5000@hcd28.00 [100.0000-1500.0000]", 1),
                Scan(3, 2, "FTMS + c NSI d Full ms2 600.5000@etd50.00 [100.0000-1500.0000]", 2)
            };
            Assert.That(MasterScanRepair.Repair(scans), Is.Zero);
            Assert.That(scans[2].OneBasedPrecursorScanNumber, Is.EqualTo(2));
        }

        [Test]
        public static void WithTooFewScansToFindAShiftOnlyAnImpossibleLinkChanges()
        {
            var scans = new[]
            {
                Scan(1, 1, "FTMS + p NSI Full ms [400.0000-1500.0000]", null),
                Scan(2, 2, "ITMS + c NSI d Full ms2 600.5000@cid35.00 [100.0000-1500.0000]", 1),
                Scan(3, 2, "ITMS + c NSI d Full ms2 700.5000@cid35.00 [100.0000-1500.0000]", 99), // past the file
                Scan(4, 3, "FTMS + p NSI d Full ms3 600.5000@cid35.00 400.0000@hcd65.00 [100.0000-500.0000]", 3), // another precursor's MS2
                Scan(5, 3, "FTMS + p NSI d Full ms3 600.5000@cid35.00 400.0000@hcd65.00 [100.0000-500.0000]", 5), // itself
                Scan(6, 3, null, 77) // no filter, no possible precursor: nothing better is known
            };
            Assert.That(MasterScanRepair.Repair(scans), Is.EqualTo(2));
            Assert.That(Links(scans), Is.EqualTo(new int?[] { null, 1, 1, 3, 2, 77 }));
        }
    }
}
