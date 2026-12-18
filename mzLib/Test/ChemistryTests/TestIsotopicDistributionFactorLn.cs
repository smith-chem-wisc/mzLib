using System.Collections.Generic;
using System.Diagnostics.CodeAnalysis;
using System.Linq;
using System.Threading.Tasks;
using Chemistry;
using NUnit.Framework;
using Assert = NUnit.Framework.Legacy.ClassicAssert;

namespace Test.ChemistryTests
{
    /// <summary>
    /// IsotopicDistribution.FactorLn used to fill its ln(n!) cache lazily from GetDistribution, which
    /// raced under parallel callers (an entry could be read before it was written) and threw for more
    /// than 50,002 atoms of one element.
    /// </summary>
    [TestFixture]
    [ExcludeFromCodeCoverage]
    public static class TestIsotopicDistributionFactorLn
    {
        private const double FineRes = 0.125;
        private const double MinProb = 1e-8;

        private static double Centroid(IsotopicDistribution d)
        {
            double[] m = d.Masses, i = d.Intensities;
            return m.Zip(i, (x, w) => x * w).Sum() / i.Sum();
        }

        /// <summary>
        /// Exact mean mass of the distribution, from the same isotope abundances GetDistribution uses
        /// (ChemicalFormula.AverageMass uses standard atomic weights, which differ slightly).
        /// </summary>
        private static double ExpectedMean(IEnumerable<(string symbol, int count)> composition) =>
            composition.Sum(e =>
            {
                var isotopes = PeriodicTable.GetElement(e.symbol).Isotopes.ToList();
                double total = isotopes.Sum(i => i.RelativeAbundance);
                return e.count * isotopes.Sum(i => i.RelativeAbundance / total * i.AtomicMass);
            });

        private static ChemicalFormula ToFormula(IEnumerable<(string symbol, int count)> composition)
        {
            var f = new ChemicalFormula();
            foreach (var (symbol, count) in composition) f.Add(symbol, count);
            return f;
        }

        private static IEnumerable<TestCaseData> LargeCompositions()
        {
            // Single-element formulas isolate FactorLn: the mean must be exact.
            yield return new TestCaseData(new[] { ("C", 50002) }, 0.01).SetName("C50002 (last table entry)");
            yield return new TestCaseData(new[] { ("C", 50003) }, 0.01).SetName("C50003 (first Stirling value)");
            yield return new TestCaseData(new[] { ("C", 60000) }, 0.01).SetName("C60000");
            // Multi-element formulas lose ~0.02 Da of mean at 1 MDa to the algorithm's probability pruning
            // (the same happens with every element count inside the table), hence the wider tolerance.
            yield return new TestCaseData(new[] { ("C", 60000), ("H", 95000), ("N", 16000), ("O", 18000), ("S", 500) }, 0.05)
                .SetName("Titin-sized protein");
        }

        [Test]
        [TestCaseSource(nameof(LargeCompositions))]
        public static void ElementCountsBeyondTheTableGiveTheExactMeanMass((string, int)[] composition, double toleranceDa)
        {
            // Before the fix these threw IndexOutOfRangeException (ln(n!) table capped at n = 50,002).
            var d = IsotopicDistribution.GetDistribution(ToFormula(composition), FineRes, MinProb);

            // A wrong ln(n!) distorts the multinomial probabilities and moves the mean.
            Assert.That(Centroid(d), Is.EqualTo(ExpectedMean(composition)).Within(toleranceDa));
        }

        [Test]
        public static void ParallelCallsMatchSerialCalls()
        {
            // Formulas spanning a wide range of atom counts, so that every call touches many ln(n!) entries.
            var compositions = Enumerable.Range(1, 200)
                .Select(k => new[] { ("C", 50 * k), ("H", 80 * k), ("N", 14 * k), ("O", 15 * k), ("S", k / 2 + 1) })
                .ToList();
            var formulas = compositions.Select(ToFormula).ToList();

            var serial = formulas.Select(f => IsotopicDistribution.GetDistribution(f, FineRes, MinProb)).ToList();
            var parallel = new IsotopicDistribution[formulas.Count];
            Parallel.For(0, formulas.Count, new ParallelOptions { MaxDegreeOfParallelism = 8 },
                k => parallel[k] = IsotopicDistribution.GetDistribution(formulas[k], FineRes, MinProb));

            for (int k = 0; k < formulas.Count; k++)
            {
                Assert.That(parallel[k].Masses, Is.EqualTo(serial[k].Masses));
                Assert.That(parallel[k].Intensities, Is.EqualTo(serial[k].Intensities));
                Assert.That(Centroid(serial[k]), Is.EqualTo(ExpectedMean(compositions[k])).Within(0.01));
            }
        }
    }
}
