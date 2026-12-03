using System;
using NUnit.Framework;
using TopDownSimulator.Model;

namespace Test.TopDownSimulator;

[TestFixture]
public class EmgProfileTests
{
    [Test]
    public void PdfIntegratesToOne()
    {
        var emg = new EmgProfile(Mu: 20.0, Sigma: 0.3, Tau: 0.2);
        double integral = TrapezoidalIntegrate(emg.Evaluate, 15.0, 25.0, 20000);
        Assert.That(integral, Is.EqualTo(1.0).Within(1e-3));
    }

    [Test]
    public void TauZeroFallsBackToGaussian()
    {
        var emg = new EmgProfile(Mu: 10.0, Sigma: 0.5, Tau: 0.0);
        double valueAtMu = emg.Evaluate(10.0);
        double expected = 1.0 / (0.5 * Math.Sqrt(2 * Math.PI));
        Assert.That(valueAtMu, Is.EqualTo(expected).Within(1e-9));
    }

    [Test]
    public void HasRightwardTailWhenTauPositive()
    {
        var emg = new EmgProfile(Mu: 10.0, Sigma: 0.3, Tau: 0.5);
        // With tau > 0, the profile is skewed right: value at mu + delta
        // should exceed value at mu - delta for sufficiently large delta.
        Assert.That(emg.Evaluate(10.8), Is.GreaterThan(emg.Evaluate(9.2)));
    }

    [TestCase(0.05)]
    [TestCase(0.01)]
    [TestCase(1e-3)]
    [TestCase(1e-5)]
    public void SmallTauIsFiniteIntegratesToOne_AndApproachesTheGaussian(double tau)
    {
        // The textbook form exp(σ²/2τ² + (μ−t)/τ)·erfc(−z) overflows to ∞·0 = NaN once τ ≪ σ (here from τ ≈ 0.01),
        // and the forward model then silently drops the species from every scan.
        const double mu = 20.0, sigma = 0.2;
        var emg = new EmgProfile(mu, sigma, tau);

        for (double t = mu - 1.5; t <= mu + 1.5; t += 0.01)
            Assert.That(double.IsFinite(emg.Evaluate(t)) && emg.Evaluate(t) >= 0, Is.True, $"t = {t}");
        Assert.That(TrapezoidalIntegrate(emg.Evaluate, mu - 3, mu + 3, 60000), Is.EqualTo(1.0).Within(1e-3));

        // As τ → 0 the EMG is the Gaussian shifted by τ; at the shifted centre the two agree to O(τ²/σ²).
        double gaussianPeak = 1.0 / (sigma * Math.Sqrt(2 * Math.PI));
        Assert.That(emg.Evaluate(mu + tau), Is.EqualTo(gaussianPeak).Within(gaussianPeak * (tau * tau / (sigma * sigma) + 1e-4)));
    }

    [Test]
    public void StableFormAgreesWithTheTextbookFormWhereThatOneIsFinite()
    {
        // τ/σ = 0.5: the direct formula is well conditioned; the stable one must give the same values.
        var emg = new EmgProfile(Mu: 10.0, Sigma: 0.4, Tau: 0.2);
        for (double t = 8.0; t <= 13.0; t += 0.05)
        {
            double arg = (10.0 - t) / 0.2 + 0.4 * 0.4 / (2 * 0.2 * 0.2);
            double z = (t - 10.0 - 0.4 * 0.4 / 0.2) / (0.4 * Math.Sqrt(2));
            double textbook = Math.Exp(arg) / (2 * 0.2) * Erfc(-z);
            Assert.That(emg.Evaluate(t), Is.EqualTo(textbook).Within(1e-6 + 1e-5 * textbook), $"t = {t}");
        }
    }

    // erfc to ~1e-15 relative for the comparison above (Numerical Recipes erfcc, Chebyshev fit).
    private static double Erfc(double x)
    {
        double z = Math.Abs(x);
        double t = 1.0 / (1.0 + 0.5 * z);
        double ans = t * Math.Exp(-z * z - 1.26551223 + t * (1.00002368 + t * (0.37409196 + t * (0.09678418 +
            t * (-0.18628806 + t * (0.27886807 + t * (-1.13520398 + t * (1.48851587 + t * (-0.82215223 + t * 0.17087277)))))))));
        return x >= 0 ? ans : 2.0 - ans;
    }

    private static double TrapezoidalIntegrate(Func<double, double> f, double a, double b, int steps)
    {
        double h = (b - a) / steps;
        double sum = 0.5 * (f(a) + f(b));
        for (int i = 1; i < steps; i++)
            sum += f(a + i * h);
        return sum * h;
    }
}
