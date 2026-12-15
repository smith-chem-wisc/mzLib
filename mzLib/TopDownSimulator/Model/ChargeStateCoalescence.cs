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
/// MSV000084001, runs FD1–FD3, profile data), from a merged peak's first rise above half height to its last fall below
/// it (real merged peaks are lobed, so the tallest lobe alone reads narrower), merged charge states are 0.45–0.78 times
/// that width, median per protein (thioredoxin 0.63–0.78, Protein G 0.69–0.76, carbonic anhydrase II 0.50–0.52,
/// Protein A/G 0.45–0.55).
/// </para>
/// <para>
/// <b>Calibration.</b> <see cref="PierceFittedWidthScale"/> is the median ratio over every merged charge state of FD1:
/// 0.475 (FD2 0.471, FD3 0.440; an Exploris 240 at R 15,000, PXD059108, 0.512–0.535). An earlier 0.412 was the same
/// median over tallest-lobe widths, and is too narrow. Real ratios vary by protein, and mass does not explain the
/// spread. Downstream, the spread matters more than the scale: a deconvolution engine run on simulated spectra at
/// 0.475 gave the results it gave at 0.412, while at 0.83 a proteoform and its +16 Da oxidised form overlapped at
/// R 7,500 and their average masses moved by more than 1 Da. A per-proteoform scale drawn from the observed range would
/// be the next step. The mechanism (peak coalescence in the trap, transient processing) is not
/// modelled; the width comes from data.
/// </para>
/// <para>
/// <b>Where the peak sits.</b> The coalesced peak is centred on the apex of the isotopologue sum this model would
/// otherwise render, not on the envelope's mean. Because protein isotope envelopes are right-skewed, that apex sits
/// about 0.5 Da (× 1/z in m/z) below the mean at R 17,500, for 10–70 kDa. The real Pierce apexes sit further below
/// still, a median of about 1.3 Da. That is neither calibration nor the truth masses (both checked): real merged peaks
/// are lobed and their heavy tail is clipped, so the apex reads light while the whole peak's intensity-weighted mean
/// reads about 0.6 Da light. This option changes only the width; the position stays at the model's apex.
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

    /// <summary>The single width scale fitted on Pierce FD1 at R 17,500 over whole merged peaks (see remarks for where it holds).</summary>
    public const double PierceFittedWidthScale = 0.475;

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
    /// <param name="widthFactor">The proteoform's own factor on <see cref="WidthScale"/>
    /// (<see cref="ProteoformModel.CoalescenceWidthFactor"/>); 1 for the scale alone.</param>
    public (double Mu, double Sigma) Peak(IsotopeEnvelopeKernel kernel, int charge, IPeakWidthModel widthModel, double widthFactor = 1)
    {
        ArgumentNullException.ThrowIfNull(kernel);
        ArgumentNullException.ThrowIfNull(widthModel);
        if (!(widthFactor > 0) || !double.IsFinite(widthFactor))
            throw new ArgumentOutOfRangeException(nameof(widthFactor), widthFactor, "The width factor must be finite and positive.");
        var (meanMz, sigmaEnvelope) = Moments(kernel, charge);
        double sigmaInstrument = widthModel.SigmaAt(meanMz);
        double sigma = widthFactor * WidthScale * Math.Sqrt(sigmaEnvelope * sigmaEnvelope + sigmaInstrument * sigmaInstrument);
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
