using System;
using System.Diagnostics.CodeAnalysis;
using System.Linq;
using MathNet.Numerics;
using MathNet.Numerics.Distributions;
using NUnit.Framework;
using StatisticalModels;

namespace Test.StatisticalModels;

/// <summary>
/// The Student-t quantile where MathNet's own throws or is wrong, against R 4.6.1's <c>qt</c>, and what an interval is on
/// a feature with that few degrees of freedom.
/// </summary>
[TestFixture]
[ExcludeFromCodeCoverage]
public class StudentTDistributionTests
{
    [TestCase(0.95, 0.007, 3.0192960345075638e+141)]
    [TestCase(0.95, 0.3, 653.02052102908146)]
    [TestCase(0.975, 0.007, 3.049234265455596e+184)]
    [TestCase(0.975, 0.05, 1.1958337585474908e+25)]
    [TestCase(0.975, 0.1, 1682362288745.0776)]
    [TestCase(0.975, 0.2, 768848.47970124753)]
    [TestCase(0.975, 0.3, 6582.0356994007961)]
    [TestCase(0.975, 0.37, 1126.1153099019948)]
    [TestCase(0.975, 0.4, 642.82724615655252)]
    [TestCase(0.975, 1, 12.706204736174694)]
    [TestCase(0.975, 10, 2.2281388519862739)]
    [TestCase(0.975, 1e8, 1.9599640082627663)]
    [TestCase(0.975, 1e12, 1.9599639845424257)]
    [TestCase(0.975, 1e15, 1.9599639845400563)]
    [TestCase(0.9995, 0.5, 411396.46252640733)]
    public void TheQuantileIsRs(double probability, double df, double expected)
    {
        Assert.That(StudentTDistribution.Quantile(probability, df), Is.EqualTo(expected).Within(1e-6).Percent);
        Assert.That(StudentTDistribution.Quantile(1 - probability, df), Is.EqualTo(-expected).Within(1e-6).Percent);
    }

    /// <summary>A result that did not throw before this class existed does not change, to the last bit.</summary>
    [Test]
    public void WhereMathNetFindsTheQuantileItIsMathNets()
    {
        foreach (double df in new[] { 0.4, 0.5, 1, 2.7, 10, 1000, 1e6 })
            foreach (double p in new[] { 0.025, 0.5, 0.95, 0.975 })
                Assert.That(StudentTDistribution.Quantile(p, df), Is.EqualTo(StudentT.InvCDF(0, 1, df, p)), $"df {df}, p {p}");
    }

    [Test]
    public void TheQuantileIsInfiniteWhenNoDoubleHoldsIt_AndNormalOnInfiniteDf()
    {
        Assert.That(StudentTDistribution.Quantile(0.975, 0.0007), Is.EqualTo(double.PositiveInfinity));
        Assert.That(StudentTDistribution.Quantile(0.025, 0.0007), Is.EqualTo(double.NegativeInfinity));
        Assert.That(StudentTDistribution.Quantile(0.975, double.PositiveInfinity), Is.EqualTo(Normal.InvCDF(0, 1, 0.975)));
    }

    [TestCase(0, 5)]
    [TestCase(1, 5)]
    [TestCase(double.NaN, 5)]
    [TestCase(0.975, 0)]
    [TestCase(0.975, double.NaN)]
    public void AProbabilityOrDfOutsideItsRangeIsRefused(double probability, double df) =>
        Assert.That(() => StudentTDistribution.Quantile(probability, df), Throws.TypeOf<ArgumentOutOfRangeException>());

    /// <summary>One feature on 0.1 df used to end the moderation of every feature. It now has its own very wide interval,
    /// a feature on 0.0007 df an unbounded one, and the others are as they were.</summary>
    [Test]
    public void AFeatureWithTinyDfDoesNotEndTheOthersModeration()
    {
        double[] contrastDf = { 6, 0.1, 0.0007 };
        var prior = new VariancePrior(0, new[] { 1.0, 1, 1 }, false, 1);
        var r = EmpiricalBayes.ModerateContrastsCore(new[] { new ContrastWeights("x", new[] { 1.0 }) }, prior,
            new[] { 0.04, 0.04, 0.04 }, new[] { 6.0, 6, 6 }, new[] { 0, 1, 2 },
            Enumerable.Repeat(FeatureFitStatus.Fitted, 3).ToArray(), 0.95, (f, _) => new FeatureContrast(1, 1, contrastDf[f])).Single();

        Assert.That(r.DfTotal, Is.EqualTo(contrastDf));
        Assert.That(r.ConfidenceHigh[0], Is.EqualTo(1 + 0.2 * 2.4469118511449692).Within(1e-9)); // qt(0.975, 6)
        Assert.That(r.ConfidenceLow[1], Is.EqualTo(1 - 0.2 * 1682362288745.0776).Within(1e-6).Percent);
        Assert.That(r.ConfidenceLow[2], Is.EqualTo(double.NegativeInfinity));
        Assert.That(r.ConfidenceHigh[2], Is.EqualTo(double.PositiveInfinity));
        Assert.That(r.PValue, Is.All.InRange(0, 1));
        Assert.That(r.PValue[0], Is.LessThan(r.PValue[1]));
    }
}
