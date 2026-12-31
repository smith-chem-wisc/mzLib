using MathNet.Numerics;
using MathNet.Numerics.Distributions;

namespace StatisticalModels
{
    /// <summary>
    /// The quantile of Student's t at any positive degrees of freedom. MathNet's <see cref="StudentT.InvCDF"/> searches for
    /// its answer between -800 and 800 and throws <see cref="NonConvergenceException"/> when it lies outside, as the 0.975
    /// quantile does below about 0.4 degrees of freedom; at about 1e12 degrees of freedom and above its answer is wrong.
    /// </summary>
    public static class StudentTDistribution
    {
        /// <summary>Just inside the bounds of MathNet's search.</summary>
        private const double MathNetSearchLimit = 799;

        /// <summary>From here on t is taken as the normal: at p = 0.975 the two differ by 2.4/df.</summary>
        private const double NormalDf = 1e10;

        /// <summary>
        /// The <paramref name="probability"/> quantile of Student's t on <paramref name="df"/> degrees of freedom. Infinite
        /// when it is larger than a double can hold (the 0.975 quantile below about 0.004 degrees of freedom), so an interval
        /// built on it is unbounded.
        /// </summary>
        /// <param name="probability">Strictly between 0 and 1.</param>
        /// <param name="df">Positive; infinity gives the normal quantile.</param>
        public static double Quantile(double probability, double df)
        {
            if (!(probability > 0 && probability < 1)) throw new ArgumentOutOfRangeException(nameof(probability));
            if (!(df > 0)) throw new ArgumentOutOfRangeException(nameof(df), "The degrees of freedom must be positive.");
            if (df >= NormalDf) return Normal.InvCDF(0, 1, probability);

            double tail = Math.Min(probability, 1 - probability);
            if (StudentT.CDF(0, 1, df, -MathNetSearchLimit) <= tail) return StudentT.InvCDF(0, 1, df, probability);

            // Far in the tail: 2 * tail = I_h(a, 1/2), with a = df/2 and h = df / (df + t^2) near 0. There
            // I_h(a, 1/2) = h^a / (a B(a, 1/2)) * (1 + a h / (2 (a + 1)) + O(h^2)), solved for ln h.
            double a = df / 2;
            double logPower = Math.Log(2 * tail) + SpecialFunctions.GammaLn(a + 1) + SpecialFunctions.GammaLn(0.5)
                              - SpecialFunctions.GammaLn(a + 0.5);
            double h = Math.Exp(logPower / a);
            double logH = (logPower - a * h / (2 * (a + 1))) / a;
            double t = Math.Exp((Math.Log(df) - logH) / 2) * Math.Sqrt(1 - h);
            return probability < 0.5 ? -t : t;
        }
    }
}
