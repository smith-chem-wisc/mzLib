using System;
using System.Linq;
using NUnit.Framework;
using TopDownSimulator.Model;
using TopDownSimulator.Simulation;

namespace Test.TopDownSimulator;

/// <summary>
/// Real low-resolution Orbitrap spectra of intact proteins show each isotopically unresolved charge state as one peak
/// narrower than the averagine envelope (Pierce standards at R 17,500: 0.38–0.64× the envelope ⊕ instrument width,
/// MassIVE MSV000084001). A sum of isotopologue Gaussians cannot produce that, so the model can instead render such a
/// charge state as one Gaussian of data-calibrated width, at the apex the isotopologue sum would have. These tests pin
/// that option, and that nothing changes without it.
/// </summary>
[TestFixture]
public class ChargeStateCoalescenceTests
{
    private const double Proton = Chemistry.Constants.ProtonMass;
    private static readonly IPeakWidthModel R17k = OrbitrapPeakWidth.FromSigmaAt(200, 200.0 / 17_500 / OrbitrapPeakWidth.FwhmPerSigma);

    private static ProteoformModel Model(double mass, double muZ) =>
        new(mass, 1.0e7, new EmgProfile(Mu: 20.0, Sigma: 0.22, Tau: 0.08), new GaussianChargeDistribution(muZ, 3), "A");

    private static (double MeanMz, double SigmaEnvelopeMz) Envelope(double mono, int z)
    {
        var k = new IsotopeEnvelopeKernel(mono);
        double mean = 0, sum = 0;
        for (int i = 0; i < k.IsotopologueCount; i++) { mean += k.Intensity(i) * k.NeutralMass(i); sum += k.Intensity(i); }
        mean /= sum;
        double var = 0;
        for (int i = 0; i < k.IsotopologueCount; i++) var += k.Intensity(i) * Math.Pow(k.NeutralMass(i) - mean, 2);
        return ((mean + z * Proton) / z, Math.Sqrt(var / sum) / z);
    }

    [Test]
    public void AppliesOnlyWhereIsotopologuesMergeUnderTheInstrumentWidth()
    {
        var c = new ChargeStateCoalescence(WidthScale: ChargeStateCoalescence.PierceFittedWidthScale);

        Assert.That(c.Applies(new IsotopeEnvelopeKernel(29_000), 31, R17k), Is.True, "1.003/31 = 0.032 Th spacing, instrument FWHM ≈ 0.12 Th");
        Assert.That(c.Applies(new IsotopeEnvelopeKernel(9_100), 7, R17k), Is.False, "1.003/7 = 0.143 Th spacing, instrument FWHM ≈ 0.19 Th");
    }

    [Test]
    public void TheCoalescedPeakSitsAtTheIsotopologueSumsApexWithTheScaledWidth()
    {
        const double mono = 29_000; const int z = 31; const double scale = 0.412;
        var (meanMz, sigmaEnv) = Envelope(mono, z);
        double sigmaInst = R17k.SigmaAt(meanMz);

        var (mu, sigma) = new ChargeStateCoalescence(scale).Peak(new IsotopeEnvelopeKernel(mono), z, R17k);
        // Without coalescence the instrument reports one merged centroid for this charge state, at the sum's maximum.
        var plain = new ProfileCentroider(new[] { Model(mono, z) }, z, z, R17k).Centroid(20.0);

        Assert.That(plain.Mz, Has.Length.EqualTo(1));
        Assert.That(mu, Is.EqualTo(plain.Mz[0]).Within(1e-5), "the centre is where the isotopologue sum peaks");
        Assert.That(sigma, Is.EqualTo(scale * Math.Sqrt(sigmaEnv * sigmaEnv + sigmaInst * sigmaInst)).Within(1e-12));
    }

    [Test]
    public void TheApexOfASkewedEnvelopeSitsBelowItsMean()
    {
        // A protein's isotope envelope is right-skewed, so the merged apex lies below the average-mass m/z: about 0.5 Da
        // (in mass) at 29 kDa and R 17,500. Real Pierce apexes sit further below still (median about 1.3 Da); that extra
        // part is not modelled.
        const double mono = 29_000; const int z = 31;
        var (meanMz, _) = Envelope(mono, z);

        var (mu, _) = new ChargeStateCoalescence(0.412).Peak(new IsotopeEnvelopeKernel(mono), z, R17k);

        Assert.That((mu - meanMz) * z, Is.InRange(-0.9, -0.2));
    }

    [Test]
    public void TheRenderedProfileHasTheCoalescedWidthAndKeepsTheChargeStatesSignal()
    {
        var model = Model(29_000, 31);
        var times = new[] { 20.0 };
        var coalescence = new ChargeStateCoalescence(0.412);
        var coalesced = new GridRasterizer().Rasterize(new[] { model }, 31, 31, R17k, times, pointsPerSigma: 10, coalescence: coalescence);
        var plain = new GridRasterizer().Rasterize(new[] { model }, 31, 31, R17k, times, pointsPerSigma: 10);

        double Area(RasterizedScanGrid g) => Enumerable.Range(1, g.MzGrid.Length - 1)
            .Sum(b => 0.5 * (g.Intensities[0, b] + g.Intensities[0, b - 1]) * (g.MzGrid[b] - g.MzGrid[b - 1]));
        Assert.That(Area(coalesced), Is.EqualTo(Area(plain)).Within(Area(plain) * 0.01), "coalescence moves no signal in or out");

        var (_, sigma) = coalescence.Peak(new IsotopeEnvelopeKernel(29_000), 31, R17k);
        double fwhm = Fwhm(coalesced.MzGrid, Enumerable.Range(0, coalesced.MzGrid.Length).Select(b => coalesced.Intensities[0, b]).ToArray());
        Assert.That(fwhm, Is.EqualTo(OrbitrapPeakWidth.FwhmPerSigma * sigma).Within(0.02 * OrbitrapPeakWidth.FwhmPerSigma * sigma));
    }

    [Test]
    public void WithoutCoalescenceTheModelIsUnchangedAndUnmergedChargeStatesKeepTheirIsotopologues()
    {
        var model = Model(9_100, 7);
        var times = new[] { 20.0 };
        var a = new GridRasterizer().Rasterize(new[] { model }, 5, 9, R17k, times, pointsPerSigma: 6);
        var b = new GridRasterizer().Rasterize(new[] { model }, 5, 9, R17k, times, pointsPerSigma: 6,
            coalescence: new ChargeStateCoalescence(0.412));

        // At 9.1 kDa and R 17.5k no charge state 5–9 is merged (spacing ≥ 0.11 Th vs FWHM ≤ 0.2 Th), so the option is inert.
        Assert.That(b.MzGrid, Is.EqualTo(a.MzGrid));
        Assert.That(b.Intensities, Is.EqualTo(a.Intensities));
    }

    [Test]
    public void TheCentroidOfACoalescedChargeStateIsAtTheSameApexButTaller()
    {
        // Same signal in a narrower peak: the reported centroid keeps its position and gains height.
        var model = Model(29_000, 31);
        var plain = new ProfileCentroider(new[] { model }, 31, 31, R17k).Centroid(20.0);
        var coalesced = new ProfileCentroider(new[] { model }, 31, 31, R17k, new ChargeStateCoalescence(0.412)).Centroid(20.0);

        Assert.That(coalesced.Mz, Has.Length.EqualTo(1));
        Assert.That(coalesced.Mz[0], Is.EqualTo(plain.Mz[0]).Within(1e-5));
        Assert.That(coalesced.Intensity[0], Is.GreaterThan(1.5 * plain.Intensity[0]));
    }

    [Test]
    public void TheSimulatorPassesTheOptionToItsCentroidedOutput()
    {
        var model = Model(29_000, 31);
        var times = new[] { 20.0 };
        var plain = new Simulator().SimulateCentroided(new[] { model }, 31, 31, R17k, times);
        var coalesced = new Simulator().SimulateCentroided(new[] { model }, 31, 31, R17k, times, new ChargeStateCoalescence(0.412));

        Assert.That(coalesced.Scans[0].MassSpectrum.YArray.Max(), Is.GreaterThan(1.5 * plain.Scans[0].MassSpectrum.YArray.Max()));
    }

    [Test]
    public void AProteoformsWidthFactorMultipliesItsCoalescedWidth()
    {
        // Real merged peaks vary by protein (0.45-0.83x on Pierce and an Exploris 240), so each proteoform can carry its
        // own factor on the coalescence scale; 1 renders exactly as before.
        var c = new ChargeStateCoalescence(0.45);
        var kernel = new IsotopeEnvelopeKernel(29_000);
        var (mu1, sigma1) = c.Peak(kernel, 31, R17k);
        var (mu2, sigma2) = c.Peak(kernel, 31, R17k, widthFactor: 1.6);

        Assert.That(mu2, Is.EqualTo(mu1));
        Assert.That(sigma2, Is.EqualTo(1.6 * sigma1).Within(1e-12));
        Assert.Throws<ArgumentOutOfRangeException>(() => c.Peak(kernel, 31, R17k, widthFactor: 0));
        Assert.Throws<ArgumentOutOfRangeException>(() => _ = Model(29_000, 31) with { CoalescenceWidthFactor = -1 });
    }

    [Test]
    public void TheRenderedProfileAndTheCentroidUseEachProteoformsOwnWidth()
    {
        var narrow = Model(29_000, 31);
        var wide = Model(29_000, 31) with { CoalescenceWidthFactor = 1.6 };
        var times = new[] { 20.0 };
        var coalescence = new ChargeStateCoalescence(0.45);
        double Rendered(ProteoformModel m)
        {
            var g = new GridRasterizer().Rasterize(new[] { m }, 31, 31, R17k, times, pointsPerSigma: 10, coalescence: coalescence);
            return Fwhm(g.MzGrid, Enumerable.Range(0, g.MzGrid.Length).Select(b => g.Intensities[0, b]).ToArray());
        }

        Assert.That(Rendered(wide) / Rendered(narrow), Is.EqualTo(1.6).Within(0.03));

        // The centroid comes from the same rendering: one peak at the same apex, its height down by the factor (same area).
        var narrowCentroid = new ProfileCentroider(new[] { narrow }, 31, 31, R17k, coalescence).Centroid(20.0);
        var wideCentroid = new ProfileCentroider(new[] { wide }, 31, 31, R17k, coalescence).Centroid(20.0);
        Assert.That(wideCentroid.Mz, Has.Length.EqualTo(1));
        Assert.That(wideCentroid.Mz[0], Is.EqualTo(narrowCentroid.Mz[0]).Within(1e-5));
        Assert.That(narrowCentroid.Intensity[0] / wideCentroid.Intensity[0], Is.EqualTo(1.6).Within(1e-3));
    }

    private static double Fwhm(double[] x, double[] y)
    {
        int top = Array.IndexOf(y, y.Max());
        double half = y[top] / 2;
        int l = top; while (y[l] > half) l--;
        int r = top; while (y[r] > half) r++;
        double xl = x[l] + (half - y[l]) * (x[l + 1] - x[l]) / (y[l + 1] - y[l]);
        double xr = x[r - 1] + (half - y[r - 1]) * (x[r] - x[r - 1]) / (y[r] - y[r - 1]);
        return xr - xl;
    }
}
