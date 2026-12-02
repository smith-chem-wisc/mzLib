using System;

namespace TopDownSimulator.Model;

/// <summary>
/// Exponentially-modified Gaussian RT elution profile g_p(t).
/// Parameters: μ (center), σ (Gaussian width), τ (exponential tail).
/// PDF is normalized so ∫ g(t) dt = 1; callers scale by abundance A_p.
/// </summary>
public sealed record EmgProfile(double Mu, double Sigma, double Tau)
{
    public double Evaluate(double t)
    {
        if (Tau <= 0)
        {
            double z0 = (t - Mu) / Sigma;
            return Math.Exp(-0.5 * z0 * z0) / (Sigma * Math.Sqrt(2 * Math.PI));
        }

        // EMG(t) = 1/(2τ) · exp(σ²/2τ² + (μ−t)/τ) · erfc(w),  w = (σ²/τ − (t−μ)) / (σ√2).
        // For w > 0 the exponential overflows once τ ≪ σ while erfc(w) underflows (∞·0 = NaN), so that side uses the
        // identical form 1/(2τ) · exp(−(t−μ)²/2σ²) · erfcx(w), with erfcx(w) = exp(w²)·erfc(w) evaluated directly.
        // For w ≤ 0 the textbook exponent is ≤ −σ²/2τ², so it cannot overflow there.
        double d = t - Mu;
        double w = (Sigma * Sigma / Tau - d) / (Sigma * Math.Sqrt(2));
        if (w > 0)
            return Math.Exp(-d * d / (2 * Sigma * Sigma)) * Erfcx(w) / (2 * Tau);

        double arg = (Mu - t) / Tau + Sigma * Sigma / (2 * Tau * Tau);
        return Math.Exp(arg) * (2.0 - Erfcx(-w) * Math.Exp(-w * w)) / (2 * Tau);
    }

    /// <summary>
    /// Scaled complementary error function exp(x²)·erfc(x) for x ≥ 0, with fractional error below 1.2e-7 everywhere
    /// (Numerical Recipes' Chebyshev erfc, erfc(x) = t·exp(−x² + P(t)), t = 1/(1 + x/2), so erfcx(x) = t·exp(P(t))
    /// without forming exp(x²)).
    /// </summary>
    private static double Erfcx(double x)
    {
        double t = 1.0 / (1.0 + 0.5 * x);
        return t * Math.Exp(-1.26551223 + t * (1.00002368 + t * (0.37409196 + t * (0.09678418 + t * (-0.18628806 +
            t * (0.27886807 + t * (-1.13520398 + t * (1.48851587 + t * (-0.82215223 + t * 0.17087277)))))))));
    }
}
