using MassSpectrometry;
using NUnit.Framework;
using System.Collections.Generic;
using System.Linq;

namespace Test.Deconvolution
{
    [TestFixture]
    public class TestTheoreticalEnvelope
    {
        private static IEnumerable<AverageResidue> Models()
        {
            yield return new Averagine();
            yield return new OxyriboAveragine();
            yield return new DecoyAveragine(new Averagine());
        }

        private static readonly double[] Masses = { 300, 1_000, 5_000, 12_345.678, 30_000, 50_000, 100_000 };

        [Test]
        public void GetTheoreticalEnvelope_IsMassAscendingAndAnchoredAtMonoisotopicMass(
            [ValueSource(nameof(Models))] AverageResidue model, [ValueSource(nameof(Masses))] double monoMass)
        {
            var (masses, intensities) = model.GetTheoreticalEnvelope(monoMass);
            int index = model.GetMostIntenseMassIndex(monoMass);

            Assert.That(masses.Length, Is.EqualTo(intensities.Length));
            Assert.That(masses, Is.Ordered.Ascending);

            // The apex lands GetDiffToMonoisotopic above the requested monoisotopic mass.
            int apex = System.Array.IndexOf(intensities, intensities.Max());
            Assert.That(masses[apex], Is.EqualTo(monoMass + model.GetDiffToMonoisotopic(index)).Within(1e-6));
        }

        [Test]
        public void GetTheoreticalEnvelope_LightestPeakIsMonoisotopicBelow30kDa()
        {
            var (masses, _) = new Averagine().GetTheoreticalEnvelope(5_000);
            Assert.That(masses[0], Is.EqualTo(5_000).Within(1e-6));
        }

        [Test]
        public void GetTheoreticalEnvelope_ReturnsCopies()
        {
            var model = new Averagine();
            int index = model.GetMostIntenseMassIndex(5_000);
            double[] modelMasses = model.GetAllTheoreticalMasses(index).ToArray();
            double[] modelIntensities = model.GetAllTheoreticalIntensities(index).ToArray();

            var (masses, intensities) = model.GetTheoreticalEnvelope(5_000);
            masses[0] = -1;
            intensities[0] = -1;

            Assert.That(model.GetAllTheoreticalMasses(index), Is.EqualTo(modelMasses));
            Assert.That(model.GetAllTheoreticalIntensities(index), Is.EqualTo(modelIntensities));
        }

        /// <summary>
        /// DeconvolutionScorer reads only the mass-ascending intensities. They must be exactly what its
        /// previous inline lookup produced, for every precomputed entry.
        /// </summary>
        [Test]
        public void GetTheoreticalEnvelope_IntensitiesMatchScorerPreviousAlignment(
            [ValueSource(nameof(Models))] AverageResidue model)
        {
            for (double monoMass = 50; monoMass < 85_000; monoMass += 17.3)
            {
                int index = model.GetMostIntenseMassIndex(monoMass);
                double[] expected = model.GetAllTheoreticalMasses(index).Zip(model.GetAllTheoreticalIntensities(index))
                    .OrderBy(pair => pair.First)
                    .Select(pair => pair.Second)
                    .ToArray();

                var (_, intensities) = model.GetTheoreticalEnvelope(monoMass);

                Assert.That(intensities, Is.EqualTo(expected), $"mass {monoMass}");
            }
        }
    }
}
