#nullable enable
using System;
using Chemistry;

namespace TopDownSimulator.Model;

/// <summary>
/// Renders an isotopically unresolved charge state as one Gaussian peak, narrower than the isotopologue sum, at that
/// sum's apex. Off unless supplied.
/// </summary>
/// <remarks>
/// <para>
/// <b>Why.</b> Real low-resolution Orbitrap spectra of intact proteins show merged charge states narrower than the
/// averagine envelope combined with the instrument width. A sum of isotopologue Gaussians can never be narrower than the
/// envelope, at any resolving power. Measured on the Pierce Intact Protein Standard Mix at R 17,500 (MassIVE
/// MSV000084001, runs FD1–FD3, profile data): merged charge states are 0.38–0.64 times that width, depending on the
/// protein (thioredoxin 0.53–0.64, Protein G 0.45–0.51, carbonic anhydrase II 0.38–0.41, Protein A/G 0.42–0.46).
/// </para>
/// <para>
/// <b>Calibration.</b> One <see cref="WidthScale"/> of 0.412 was fitted through the forward model on FD1. It was then
/// checked per protein and run against a ±10% realism tolerance, with FD2 and FD3 held out:
/// <list type="bullet">
/// <item>carbonic anhydrase II passes in all three runs;</item>
/// <item>Protein A/G passes in two of three (FD2 at −10.0%);</item>
/// <item>Protein G passes only in FD3;</item>
/// <item>thioredoxin passes in none.</item>
/// </list>
/// Real ratios vary by protein, and mass does not explain the spread, so a per-proteoform scale drawn from the
/// observed range would be the next step. The mechanism (peak coalescence in the trap, transient processing) is not
/// modelled; the width comes from data.
/// </para>
/// <para>
/// <b>Where the peak sits.</b> The coalesced peak is centred on the apex of the isotopologue sum this model would
/// otherwise render, not on the envelope's mean. Because protein isotope envelopes are right-skewed, that apex sits
/// about 0.5 Da (× 1/z in m/z) below the mean at R 17,500, for 10–70 kDa. The real Pierce apexes sit further below
/// still, a median of about 1.3 Da. That extra part is still being separated from calibration and truth-mass
/// effects, so this option changes only the width, where the evidence is firm.
/// </para>
/// <para>
/// The peak keeps unit area, as the isotopologue sum has, so a charge state's total signal is unchanged.
/// σ = <see cref="WidthScale"/> · √(σ_envelope² + σ_instrument²), with σ_envelope the envelope's mass standard deviation
/// divided by z, and σ_instrument the width model's σ at the mean m/z. It applies only where the isotopologue spacing
/// 1.00335/z is below <see cref="MergeSpacingFraction"/> times the instrument FWHM. Resolved and partly resolved charge
/// states keep their isotopologues.
/// </para>
/// </remarks>
public sealed record ChargeStateCoalescence(double WidthScale, double MergeSpacingFraction = 0.5)
{
    /// <summary>13C − 12C, in daltons.</summary>
    public const double IsotopeSpacing = 1.00335483507;

    /// <summary>The single width scale fitted on Pierce FD1 at R 17,500 (see remarks for where it holds).</summary>
    public const double PierceFittedWidthScale = 0.412;

    private const double FwhmPerSigma = 2.354820045030949;

    public double WidthScale { get; init; } = WidthScale > 0 && double.IsFinite(WidthScale)
        ? WidthScale
        : throw new ArgumentOutOfRangeException(nameof(WidthScale), WidthScale, "The width scale must be finite and positive.");

    public double MergeSpacingFraction { get; init; } = MergeSpacingFraction > 0 && double.IsFinite(MergeSpacingFraction)
        ? MergeSpacingFraction
        : throw new ArgumentOutOfRangeException(nameof(MergeSpacingFraction), MergeSpacingFraction, "The merge fraction must be finite and positive.");

    /// <summary>True when this charge state's isotopologues merge under the instrument width, so it is coalesced.</summary>
    public bool Applies(IsotopeEnvelopeKernel kernel, int charge, IPeakWidthModel widthModel)
    {
        ArgumentNullException.ThrowIfNull(kernel);
        ArgumentNullException.ThrowIfNull(widthModel);
        if (kernel.IsotopologueCount == 0) return false;
        var (meanMz, _) = Moments(kernel, charge);
        return IsotopeSpacing / charge < MergeSpacingFraction * FwhmPerSigma * widthModel.SigmaAt(meanMz);
    }

    /// <summary>Centre and σ (both m/z) of the coalesced peak: the isotopologue sum's apex, and the scaled width.</summary>
    public (double Mu, double Sigma) Peak(IsotopeEnvelopeKernel kernel, int charge, IPeakWidthModel widthModel)
    {
        ArgumentNullException.ThrowIfNull(kernel);
        ArgumentNullException.ThrowIfNull(widthModel);
        var (meanMz, sigmaEnvelope) = Moments(kernel, charge);
        double sigmaInstrument = widthModel.SigmaAt(meanMz);
        double sigma = WidthScale * Math.Sqrt(sigmaEnvelope * sigmaEnvelope + sigmaInstrument * sigmaInstrument);
        return (SumApex(kernel, charge, widthModel, meanMz, sigmaEnvelope, sigmaInstrument), sigma);
    }

    /// <summary>The unit-area Gaussian of the coalesced peak, evaluated at <paramref name="mz"/>.</summary>
    public static double Evaluate(double mz, double mu, double sigma)
    {
        double d = (mz - mu) / sigma;
        return Math.Exp(-0.5 * d * d) / (sigma * Math.Sqrt(2 * Math.PI));
    }

    /// <summary>
    /// The m/z of the maximum of the isotopologue sum (<see cref="IsotopeEnvelopeKernel.Evaluate(double, int, IPeakWidthModel)"/>):
    /// a grid of σ_instrument/20 over the mean ± 4 combined σ, refined by golden-section search within one step.
    /// </summary>
    private static double SumApex(IsotopeEnvelopeKernel kernel, int charge, IPeakWidthModel widthModel, double meanMz,
        double sigmaEnvelope, double sigmaInstrument)
    {
        double half = 4 * Math.Sqrt(sigmaEnvelope * sigmaEnvelope + sigmaInstrument * sigmaInstrument);
        double step = sigmaInstrument / 20;
        int n = (int)Math.Ceiling(2 * half / step) + 1;
        double best = meanMz, bestY = double.NegativeInfinity;
        for (int i = 0; i < n; i++)
        {
            double x = meanMz - half + i * step;
            double y = kernel.Evaluate(x, charge, widthModel);
            if (y > bestY) { bestY = y; best = x; }
        }
        double a = best - step, b = best + step, g = (Math.Sqrt(5) - 1) / 2;
        double c = b - g * (b - a), d = a + g * (b - a);
        double fc = kernel.Evaluate(c, charge, widthModel), fd = kernel.Evaluate(d, charge, widthModel);
        for (int it = 0; it < 60; it++)
        {
            if (fc > fd) { b = d; d = c; fd = fc; c = b - g * (b - a); fc = kernel.Evaluate(c, charge, widthModel); }
            else { a = c; c = d; fc = fd; d = a + g * (b - a); fd = kernel.Evaluate(d, charge, widthModel); }
        }
        double refined = 0.5 * (a + b);
        return kernel.Evaluate(refined, charge, widthModel) >= bestY ? refined : best;
    }

    private static (double MeanMz, double SigmaMz) Moments(IsotopeEnvelopeKernel kernel, int charge)
    {
        if (charge < 1) throw new ArgumentOutOfRangeException(nameof(charge));
        double sum = 0, mean = 0;
        for (int i = 0; i < kernel.IsotopologueCount; i++) { sum += kernel.Intensity(i); mean += kernel.Intensity(i) * kernel.NeutralMass(i); }
        mean /= sum;
        double variance = 0;
        for (int i = 0; i < kernel.IsotopologueCount; i++)
        {
            double d = kernel.NeutralMass(i) - mean;
            variance += kernel.Intensity(i) * d * d;
        }
        return (mean.ToMz(charge), Math.Sqrt(variance / sum) / charge);
    }
}
