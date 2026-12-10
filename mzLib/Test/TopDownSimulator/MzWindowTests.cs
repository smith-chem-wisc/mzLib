using System;
using System.Linq;
using MzLibUtil;
using NUnit.Framework;
using TopDownSimulator.Model;
using TopDownSimulator.Simulation;

namespace Test.TopDownSimulator;

/// <summary>
/// An instrument records only its scan window. Without one, the profile grid spans every isotopologue of every charge
/// state of every species: a 50 kDa protein at z = 1 alone extends it to m/z 50,000, which makes mixtures of proteins of
/// different sizes impractical to render, and the centroider reports peaks no instrument scanning m/z 500-3000 would.
/// With a window, both stop at its edges and the values inside are unchanged.
/// </summary>
[TestFixture]
public class MzWindowTests
{
    private static readonly IPeakWidthModel R17k = OrbitrapPeakWidth.FromSigmaAt(200, 200.0 / 17_500 / OrbitrapPeakWidth.FwhmPerSigma);

    private static ProteoformModel Model(double mass, double muZ) =>
        new(mass, 1.0e7, new EmgProfile(Mu: 20.0, Sigma: 0.22, Tau: 0.08), new GaussianChargeDistribution(muZ, 3), "A");

    [Test]
    public void WindowedGridStaysInsideTheWindow_AndAgreesWithTheFullGridThere()
    {
        var models = new[] { Model(12_000, 12) };
        var window = new MzRange(900, 1100);
        var full = new GridRasterizer().Rasterize(models, 8, 16, R17k, new[] { 20.0 }, pointsPerSigma: 5);
        var cut = new GridRasterizer().Rasterize(models, 8, 16, R17k, new[] { 20.0 }, pointsPerSigma: 5, mzWindow: window);

        Assert.That(cut.MzGrid.First(), Is.GreaterThanOrEqualTo(900));
        Assert.That(cut.MzGrid.Last(), Is.LessThanOrEqualTo(1100));
        Assert.That(cut.MzGrid.Length, Is.LessThan(full.MzGrid.Length));

        // Every windowed grid value is the forward model at that point.
        var model = new ForwardModel(models, 8, 16, R17k);
        for (int b = 0; b < cut.MzGrid.Length; b += 7)
        {
            double expected = model.Evaluate(20.0, cut.MzGrid[b]);
            Assert.That(cut.Intensities[0, b], Is.EqualTo(expected).Within(1e-9 * (1 + expected)), $"m/z {cut.MzGrid[b]}");
        }
    }

    [Test]
    public void ProteinsOfVeryDifferentSizesAreCentroidedTogetherInsideAWindow()
    {
        // 3 kDa and 50 kDa share charges 1-100; without a window the 50 kDa protein's low charges land above m/z 3,000.
        var models = new[] { Model(3_000, 3), Model(50_000, 45) };
        var window = new MzRange(500, 3000);
        var all = new ProfileCentroider(models, 1, 100, R17k).Centroid(20.0);
        var cut = new ProfileCentroider(models, 1, 100, R17k, mzWindow: window).Centroid(20.0);

        Assert.That(all.Mz.Any(x => x > 3000), Is.True);
        Assert.That(cut.Mz.All(x => x >= 500 && x <= 3000), Is.True);
        // both proteins are there: the 3 kDa protein at z 2 and the 50 kDa protein at z 45, clear of each other
        Assert.That(cut.Mz.Any(x => x > 1501 && x < 1503), Is.True, "3 kDa, z 2");
        Assert.That(cut.Mz.Any(x => x > 1111 && x < 1113.5), Is.True, "50 kDa, z 45");
        // inside the window the centroids are the unwindowed ones
        var inside = Enumerable.Range(0, all.Mz.Length).Where(i => window.Contains(all.Mz[i])).ToArray();
        Assert.That(cut.Mz, Is.EqualTo(inside.Select(i => all.Mz[i]).ToArray()).Within(1e-6));
        Assert.That(cut.Intensity, Is.EqualTo(inside.Select(i => all.Intensity[i]).ToArray()).Within(1e-4).Percent);
    }

    [Test]
    public void AWindowThatMissesEverySpeciesIsAnError()
    {
        var models = new[] { Model(12_000, 12) };
        var window = new MzRange(5000, 6000);
        Assert.Throws<InvalidOperationException>(() =>
            new GridRasterizer().Rasterize(models, 8, 16, R17k, new[] { 20.0 }, mzWindow: window));
        Assert.Throws<InvalidOperationException>(() => new ProfileCentroider(models, 8, 16, R17k, mzWindow: window));
    }
}
