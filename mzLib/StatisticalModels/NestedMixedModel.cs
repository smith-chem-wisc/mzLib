using System;
using System.Collections.Concurrent;
using System.Collections.Generic;
using System.Linq;
using System.Threading.Tasks;
using MathNet.Numerics.LinearAlgebra;
using MathNet.Numerics.LinearAlgebra.Factorization;
using MathNet.Numerics.Optimization;
using MathNet.Numerics.Statistics;

namespace StatisticalModels
{
    /// <summary>The random intercepts a feature's model carries.</summary>
    public enum RandomStructure
    {
        /// <summary>One random intercept per sample: <c>(1 | sample)</c>. No individual was given.</summary>
        Sample,
        /// <summary>
        /// One random intercept per individual: <c>(1 | individual)</c>. Individuals were given but each has a single
        /// sample among the feature's values, so a sample-within-individual intercept would be the same grouping; or, when
        /// only estimable terms are fitted, the sample-within-individual term could not be estimated (e.g. one value per
        /// sample) and was left out.
        /// </summary>
        Individual,
        /// <summary>
        /// Individual, and sample within individual: <c>(1 | individual) + (1 | individual:sample)</c> (QuantProject
        /// GR-6), so comparisons within and between individuals are both estimable.
        /// </summary>
        IndividualAndSample,
        /// <summary>
        /// No random intercept: only estimable terms were to be fitted (<see cref="NestedMixedModel.Fit"/>) and none of the
        /// feature's is, so its fixed part is fitted alone by (weighted) least squares. σ² is the REML estimate, the residual
        /// sum of squares over n − p, and every Satterthwaite df is the residual df n − p, as R's <c>lm</c>.
        /// </summary>
        None,
    }

    /// <summary>
    /// One feature's data for <see cref="NestedMixedModel"/>: a response per observation (e.g. a log2 intensity per
    /// peptide and sample), the design columns every feature shares, the feature's own nuisance columns (e.g. its
    /// peptides, treatment-coded), and the sample and individual each observation came from. The arrays are held, not
    /// copied.
    /// </summary>
    public sealed class NestedMixedModelProblem
    {
        /// <param name="response">One value per observation. A non-finite value is missing and omitted.</param>
        /// <param name="common">[observation, column] in the order of the fit's common names; finite.</param>
        /// <param name="nuisance">[observation, column] fitted but not reported (e.g. peptide effects); finite; or null.</param>
        /// <param name="sample">The sample of each observation; non-empty.</param>
        /// <param name="individual">The individual of each observation, all non-empty; or null when none is known.</param>
        public NestedMixedModelProblem(IReadOnlyList<double> response, double[,] common, double[,]? nuisance,
            IReadOnlyList<string> sample, IReadOnlyList<string?>? individual)
        {
            ArgumentNullException.ThrowIfNull(response);
            ArgumentNullException.ThrowIfNull(common);
            ArgumentNullException.ThrowIfNull(sample);
            int n = response.Count;
            if (common.GetLength(0) != n)
                throw new ArgumentException($"The common design has {common.GetLength(0)} rows but there are {n} responses.", nameof(common));
            if (nuisance is not null && nuisance.GetLength(0) != n)
                throw new ArgumentException($"The nuisance design has {nuisance.GetLength(0)} rows but there are {n} responses.", nameof(nuisance));
            if (sample.Count != n)
                throw new ArgumentException($"There are {sample.Count} sample labels for {n} responses.", nameof(sample));
            if (individual is not null && individual.Count != n)
                throw new ArgumentException($"There are {individual.Count} individual labels for {n} responses.", nameof(individual));
            CheckFinite(common, nameof(common));
            if (nuisance is not null) CheckFinite(nuisance, nameof(nuisance));
            for (int i = 0; i < n; i++)
            {
                if (string.IsNullOrEmpty(sample[i]))
                    throw new ArgumentException($"Observation {i} has no sample.", nameof(sample));
                if (individual is not null && string.IsNullOrEmpty(individual[i]))
                    throw new ArgumentException($"Observation {i} has no individual; give one for every observation, or none.", nameof(individual));
            }
            Response = response;
            Common = common;
            Nuisance = nuisance;
            Sample = sample;
            Individual = individual;
        }

        /// <summary>
        /// One feature's problem from a nuisance label per observation (e.g. its peptide), coded as the reference fits
        /// code it, so no caller has to build the nuisance columns. Observations whose response is not finite are dropped
        /// first: a label seen only in missing values gets no column, where it would be an all-zero column that leaves the
        /// feature rank deficient. The labels that remain are treatment-coded against the first in ordinal order
        /// (<see cref="NuisanceLevels"/>[0]), one 0/1 column per other label; a single label gives no nuisance column.
        /// When no remaining observation has an individual, none is known.
        /// </summary>
        /// <param name="response">One value per observation. A non-finite value is missing and dropped.</param>
        /// <param name="common">[observation, column] in the order of the fit's common names; finite.</param>
        /// <param name="nuisanceLabel">The nuisance level of each observation (e.g. its peptide); non-empty.</param>
        /// <param name="sample">The sample of each observation; non-empty.</param>
        /// <param name="individual">The individual of each observation, or null when none is known.</param>
        public static NestedMixedModelProblem FromNuisanceLabels(IReadOnlyList<double> response, double[,] common,
            IReadOnlyList<string> nuisanceLabel, IReadOnlyList<string> sample, IReadOnlyList<string?>? individual)
        {
            ArgumentNullException.ThrowIfNull(response);
            ArgumentNullException.ThrowIfNull(common);
            ArgumentNullException.ThrowIfNull(nuisanceLabel);
            ArgumentNullException.ThrowIfNull(sample);
            int n = response.Count;
            if (nuisanceLabel.Count != n)
                throw new ArgumentException($"There are {nuisanceLabel.Count} nuisance labels for {n} responses.", nameof(nuisanceLabel));
            if (common.GetLength(0) != n)
                throw new ArgumentException($"The common design has {common.GetLength(0)} rows but there are {n} responses.", nameof(common));
            if (sample.Count != n)
                throw new ArgumentException($"There are {sample.Count} sample labels for {n} responses.", nameof(sample));
            if (individual is not null && individual.Count != n)
                throw new ArgumentException($"There are {individual.Count} individual labels for {n} responses.", nameof(individual));
            for (int i = 0; i < n; i++)
                if (string.IsNullOrEmpty(nuisanceLabel[i]))
                    throw new ArgumentException($"Observation {i} has no nuisance label.", nameof(nuisanceLabel));

            var kept = Enumerable.Range(0, n).Where(i => double.IsFinite(response[i])).ToArray();
            var levels = kept.Select(i => nuisanceLabel[i]).Distinct(StringComparer.Ordinal)
                .OrderBy(l => l, StringComparer.Ordinal).ToArray();
            var column = levels.Select((l, k) => (l, k)).ToDictionary(t => t.l, t => t.k - 1, StringComparer.Ordinal);
            int m = kept.Length, p = common.GetLength(1);
            var y = new double[m];
            var x = new double[m, p];
            var nuisance = levels.Length > 1 ? new double[m, levels.Length - 1] : null;
            var s = new string[m];
            var ind = individual is null ? null : new string?[m];
            for (int r = 0; r < m; r++)
            {
                int i = kept[r];
                y[r] = response[i];
                for (int j = 0; j < p; j++) x[r, j] = common[i, j];
                int c = column[nuisanceLabel[i]];
                if (c >= 0) nuisance![r, c] = 1;
                s[r] = sample[i];
                if (ind is not null) ind[r] = individual![i];
            }
            if (ind is not null && ind.All(string.IsNullOrEmpty)) ind = null;
            return new NestedMixedModelProblem(y, x, nuisance, s, ind) { NuisanceLevels = levels };
        }

        /// <summary>
        /// The nuisance labels <see cref="FromNuisanceLabels"/> coded, the first being the reference, which has no
        /// column; the k-th nuisance column is label k. Null for a problem built from nuisance columns directly.
        /// </summary>
        public IReadOnlyList<string>? NuisanceLevels { get; private init; }

        internal IReadOnlyList<double> Response { get; }
        internal double[,] Common { get; }
        internal double[,]? Nuisance { get; }
        internal IReadOnlyList<string> Sample { get; }
        internal IReadOnlyList<string?>? Individual { get; }

        private static void CheckFinite(double[,] m, string name)
        {
            for (int i = 0; i < m.GetLength(0); i++)
                for (int j = 0; j < m.GetLength(1); j++)
                    if (!double.IsFinite(m[i, j]))
                        throw new ArgumentException($"The design is not finite at observation {i}, column {j}.", name);
        }
    }

    /// <summary>
    /// Per-feature linear mixed model fits (<see cref="NestedMixedModel.Fit"/>). A value that could not be computed is
    /// NaN and the reason is in <see cref="Status"/>. Read-only to callers.
    /// </summary>
    public sealed class NestedMixedModelFit
    {
        internal NestedMixedModelFit(int features, IReadOnlyList<string> commonNames)
        {
            CommonNames = commonNames;
            int p = commonNames.Count;
            double[] Nan(int n) => Enumerable.Repeat(double.NaN, n).ToArray();
            CoefficientValues = Nan(features * p);
            UnscaledValues = Nan(features * p * p);
            ResidualVarianceValues = Nan(features);
            IndividualVarianceValues = Nan(features);
            SampleVarianceValues = Nan(features);
            RemlValues = Nan(features);
            ObservedValues = new int[features];
            StatusValues = new FeatureFitStatus[features];
            StructureValues = new RandomStructure?[features];
            Jacobians = new double[features][];
            VarParCovariances = new double[features][];
            WeightValues = new double[features][];
            RobustIterationsValues = new int[features];
            RobustConvergedValues = new bool?[features];
            RobustFellBackValues = new bool?[features];
            NuisanceValues = new double[features][];
            RobustAppliedValues = new bool?[features];
            RobustDegenerateValues = new bool?[features];
            RobustAtNoiseFloorValues = new bool?[features];
            WithinLevelDfValues = new int?[features];
            TermLeftOutAtWithinLevelDfValues = new int?[features];
        }

        internal double[]?[] NuisanceValues { get; }
        internal double[]?[] WeightValues { get; }
        internal int[] RobustIterationsValues { get; }
        internal bool?[] RobustConvergedValues { get; }
        internal bool?[] RobustFellBackValues { get; }
        internal bool?[] RobustAppliedValues { get; }
        internal bool?[] RobustDegenerateValues { get; }
        internal bool?[] RobustAtNoiseFloorValues { get; }
        internal int?[] WithinLevelDfValues { get; }
        internal int?[] TermLeftOutAtWithinLevelDfValues { get; }

        /// <summary>
        /// The weight each observation of <paramref name="feature"/> carried in the final fit, in the problem's order: 1 when
        /// the fit was not robust, the Huber weight when it was, NaN for a missing response. For a robust fit that fell back
        /// to one round (<see cref="RobustFellBack"/>), the first round's weights; for one whose first round could not be
        /// formed (<see cref="FeatureFitStatus.NotConverged"/>), the weights that round left. Null when the feature was not
        /// fitted far enough to have weights.
        /// </summary>
        public IReadOnlyList<double>? Weights(int feature) => WeightValues[feature];
        /// <summary>
        /// Reweighting rounds run per feature, counting a round that could not be formed; 0 when the fit was not robust. A
        /// feature that fell back (<see cref="RobustFellBack"/>) shows the rounds run before it did, although its fit is
        /// the first round's.
        /// </summary>
        public IReadOnlyList<int> RobustIterations => RobustIterationsValues;
        /// <summary>
        /// Whether reweighting converged within its round limit; null when the fit was not robust. False for a feature that
        /// fell back to one round (<see cref="RobustFellBack"/>), whose reweighting did not converge. True for one that
        /// settled at its noise floor at the round limit (<see cref="RobustAtNoiseFloor"/>).
        /// </summary>
        public IReadOnlyList<bool?> RobustConverged => RobustConvergedValues;
        /// <summary>
        /// Whether reweighting fell back to msqrob2's default of one round (QuantProject GR-22, amended 2026-11-03); null
        /// when the fit was not robust. True when reweighting did not settle, because it reached its round limit away from
        /// its noise floor (<see cref="RobustAtNoiseFloor"/>) or a later round's weights or refit could not be formed, or
        /// when it settled on a degenerate point (<see cref="RobustDegenerate"/>): the feature is then fitted on its first
        /// round's weights, as msqrob2 with <c>maxitRob = 1</c>, and is an ordinary fit that enters moderation (<see cref="Status"/> is
        /// <see cref="FeatureFitStatus.Fitted"/> unless its df cannot be computed). <see cref="RobustConverged"/> stays
        /// false for it, so this flag is how a report counts such features. False when reweighting converged, or when even
        /// its first round could not be formed (then <see cref="FeatureFitStatus.NotConverged"/>).
        /// </summary>
        public IReadOnlyList<bool?> RobustFellBack => RobustFellBackValues;
        /// <summary>
        /// Whether the feature's fit was reweighted; null when the fit was not robust or the feature was not fitted. False
        /// when robust reweighting was asked for but not applied, because the fit has fewer than
        /// <see cref="NestedMixedModel.RobustMinimumWithinLevelDf"/> within-level residual df
        /// (<see cref="WithinLevelDf"/>): a robust scale (MAD) cannot be estimated from so few (QuantProject ROBUSTSTAB,
        /// ruled 2026-11-30). Such a fit is an ordinary unweighted fit; <see cref="RobustConverged"/> and
        /// <see cref="RobustFellBack"/> are null for it and <see cref="RobustIterations"/> is 0.
        /// </summary>
        public IReadOnlyList<bool?> RobustApplied => RobustAppliedValues;
        /// <summary>
        /// Whether reweighting settled on a degenerate point (QuantProject ROBUSTSTAB, ruled 2026-11-30 and 2026-12-01): with
        /// a weight below <see cref="NestedMixedModel.RobustDegenerateWeight"/>. Such a fit is not counted as settled: it
        /// falls back to one round (<see cref="RobustFellBack"/> true). Null when the fit was not reweighted.
        /// </summary>
        public IReadOnlyList<bool?> RobustDegenerate => RobustDegenerateValues;
        /// <summary>
        /// Whether reweighting was judged settled by the noise-floor test rather than by
        /// <see cref="NestedMixedModel.RobustWeightTolerance"/> (QuantProject ROBUSTSTAB, ruled 2026-12-02): it reached its
        /// round limit, and no weight changed by more than <see cref="NestedMixedModel.RobustNoiseFloorTolerance"/> in any of
        /// its last <see cref="NestedMixedModel.RobustNoiseFloorRounds"/> rounds, so it is fitted on its last round's weights.
        /// True also for one that then fell back on a degenerate point (<see cref="RobustDegenerate"/>). Null when the fit was
        /// not reweighted.
        /// </summary>
        public IReadOnlyList<bool?> RobustAtNoiseFloor => RobustAtNoiseFloorValues;
        /// <summary>
        /// The within-level residual df of the model each feature was fitted with: n - p - q + b with one random term
        /// (n observations, p fixed columns, q levels of the term, b common columns constant within every level, so that
        /// each level's own intercept is counted once); n - p with none; null with two random terms, where it is not
        /// defined. Null when the feature was not fitted far enough to have a model.
        /// </summary>
        public IReadOnlyList<int?> WithinLevelDf => WithinLevelDfValues;
        /// <summary>
        /// For a feature whose one random term was left out because its within-level residual df was at most 0 (the
        /// level and residual variances cannot be separated: <see cref="Fit"/> with only estimable terms), that df;
        /// otherwise null.
        /// </summary>
        public IReadOnlyList<int?> TermLeftOutAtWithinLevelDf => TermLeftOutAtWithinLevelDfValues;

        internal double[] CoefficientValues { get; }
        internal double[] UnscaledValues { get; }
        internal double[] ResidualVarianceValues { get; }
        internal double[] IndividualVarianceValues { get; }
        internal double[] SampleVarianceValues { get; }
        internal double[] RemlValues { get; }
        internal int[] ObservedValues { get; }
        internal FeatureFitStatus[] StatusValues { get; }
        internal RandomStructure?[] StructureValues { get; }
        /// <summary>Per feature: ∂Cov(β_common)/∂φ_k for each variance parameter φ = (θ…, σ), k-major, p×p each.</summary>
        internal double[]?[] Jacobians { get; }
        /// <summary>Per feature: the asymptotic covariance of φ, 2·H⁺ (H = Hessian of the REML deviance), k×k.</summary>
        internal double[]?[] VarParCovariances { get; }

        /// <summary>Names of the common design columns, in order.</summary>
        public IReadOnlyList<string> CommonNames { get; }

        /// <summary>Number of features (problems).</summary>
        public int FeatureCount => ObservedValues.Length;

        /// <summary>REML estimate of common coefficient <paramref name="coefficient"/> of <paramref name="feature"/>.</summary>
        public double Coefficient(int feature, int coefficient) => CoefficientValues[feature * CommonNames.Count + coefficient];

        /// <summary>
        /// REML estimates of <paramref name="feature"/>'s nuisance coefficients (e.g. each peptide's offset from the
        /// reference peptide), in the order of its problem's nuisance columns: for a problem from
        /// <see cref="NestedMixedModelProblem.FromNuisanceLabels"/>, the labels <see cref="NestedMixedModelProblem.NuisanceLevels"/>
        /// [1..], the first being the reference with no column. With <see cref="Coefficient"/> they give the feature's
        /// fitted fixed part, so an average over its peptides (an estimated marginal mean) can be formed. Empty for a
        /// fitted problem with no nuisance column; null for a feature that was not fitted
        /// (<see cref="Status"/> is not <see cref="FeatureFitStatus.Fitted"/>).
        /// </summary>
        public IReadOnlyList<double>? NuisanceCoefficients(int feature) => NuisanceValues[feature];

        /// <summary>
        /// Element (i, j) of (XᵀV⁻¹X)⁻¹ for the common columns, with V the observations' covariance divided by the residual
        /// variance: Cov(β) / σ². lme4's <c>unsc()</c>, and what moderation rescales (GR-21).
        /// </summary>
        public double UnscaledCovariance(int feature, int i, int j)
        {
            int p = CommonNames.Count;
            return UnscaledValues[(feature * p + i) * p + j];
        }

        /// <summary>REML residual variance σ² per feature.</summary>
        public IReadOnlyList<double> ResidualVariance => ResidualVarianceValues;
        /// <summary>Variance of the individual intercept; NaN when the structure has none.</summary>
        public IReadOnlyList<double> IndividualVariance => IndividualVarianceValues;
        /// <summary>Variance of the sample (or sample-within-individual) intercept; NaN when the structure has none.</summary>
        public IReadOnlyList<double> SampleVariance => SampleVarianceValues;
        /// <summary>The REML criterion (−2 × restricted log-likelihood), as lme4's <c>REMLcrit</c>.</summary>
        public IReadOnlyList<double> RemlCriterion => RemlValues;
        /// <summary>Observations with a finite response, per feature.</summary>
        public IReadOnlyList<int> Observed => ObservedValues;
        /// <summary>Whether each feature was fitted, and if not, why.</summary>
        public IReadOnlyList<FeatureFitStatus> Status => StatusValues;
        /// <summary>The random intercepts each fitted feature carried; null when it was not fitted.</summary>
        public IReadOnlyList<RandomStructure?> Structure => StructureValues;

        /// <summary>
        /// Satterthwaite degrees of freedom of the contrast c′β (lmerTest's <c>contest1D</c>):
        /// 2·(c′Cc)² / (g′Ag), with C = Cov(β), g_k = c′(∂C/∂φ_k)c, A the asymptotic covariance of the variance
        /// parameters. Not moderated. NaN for a feature that was not fitted.
        /// </summary>
        public double SatterthwaiteDf(int feature, IReadOnlyList<double> contrast)
        {
            Check(contrast, nameof(contrast));
            if (StatusValues[feature] != FeatureFitStatus.Fitted) return double.NaN;
            return Satterthwaite(feature, contrast.ToArray(), out _);
        }

        /// <summary>
        /// Denominator degrees of freedom of the joint F-test of several contrasts (lmerTest's <c>contestMD</c>): the
        /// contrasts are rotated to the eigenvectors of L C L′ (eigenvalues above √ε of the largest), each direction gets
        /// its Satterthwaite ν, and the F df is 2E/(E − q) with E = Σ ν/(ν − 2), or 2 if any ν ≤ 2. NaN when not fitted.
        /// </summary>
        public double JointSatterthwaiteDf(int feature, IReadOnlyList<IReadOnlyList<double>> rows)
        {
            ArgumentNullException.ThrowIfNull(rows);
            if (rows.Count == 0) throw new ArgumentException("No contrast rows were given.", nameof(rows));
            foreach (var r in rows) Check(r, nameof(rows));
            if (StatusValues[feature] != FeatureFitStatus.Fitted) return double.NaN;
            int p = CommonNames.Count, q = rows.Count;
            var cov = CovarianceMatrix(feature);
            var l = Matrix<double>.Build.Dense(q, p, (i, j) => rows[i][j]);
            var vll = l * cov * l.Transpose();
            var evd = vll.Evd(Symmetricity.Symmetric);
            var values = evd.EigenValues.Select(z => z.Real).ToArray();
            double largest = values.Max();
            double tol = Math.Sqrt(2.220446049250313e-16) * largest;
            var nu = new List<double>();
            for (int k = 0; k < values.Length; k++)
            {
                if (!(values[k] > Math.Max(tol, 0))) continue;
                var direction = evd.EigenVectors.Column(k) * l; // a row of the rotated contrast matrix
                nu.Add(Satterthwaite(feature, direction.ToArray(), out _));
            }
            if (nu.Count == 0) return double.NaN;
            if (nu.Count == 1) return nu[0];
            if (nu.Max() - nu.Min() < 1e-8) return nu.Average();
            if (nu.Any(v => v <= 2)) return 2;
            double e = nu.Sum(v => v / (v - 2));
            return 2 * e / (e - nu.Count);
        }

        internal Matrix<double> CovarianceMatrix(int feature)
        {
            int p = CommonNames.Count;
            double s2 = ResidualVarianceValues[feature];
            return Matrix<double>.Build.Dense(p, p, (i, j) => s2 * UnscaledCovariance(feature, i, j));
        }

        internal double Satterthwaite(int feature, double[] c, out double variance)
        {
            int p = CommonNames.Count;
            var jac = Jacobians[feature]!;
            var a = VarParCovariances[feature]!;
            int k = a.Length == 0 ? 0 : (int)Math.Round(Math.Sqrt(a.Length));
            var cov = CovarianceMatrix(feature);
            var cv = Vector<double>.Build.DenseOfArray(c);
            variance = cv * cov * cv;
            var g = new double[k];
            for (int t = 0; t < k; t++)
            {
                double s = 0;
                for (int i = 0; i < p; i++)
                    for (int j = 0; j < p; j++) s += c[i] * c[j] * jac[t * p * p + i * p + j];
                g[t] = s;
            }
            double denominator = 0;
            for (int i = 0; i < k; i++)
                for (int j = 0; j < k; j++) denominator += g[i] * a[i * k + j] * g[j];
            return denominator > 0 ? 2 * variance * variance / denominator : double.NaN;
        }

        private void Check(IReadOnlyList<double> contrast, string name)
        {
            ArgumentNullException.ThrowIfNull(contrast, name);
            if (contrast.Count != CommonNames.Count)
                throw new ArgumentException(
                    $"The contrast has {contrast.Count} weights but there are {CommonNames.Count} common coefficients " +
                    $"({string.Join(", ", CommonNames)}).", name);
            if (contrast.Any(w => !double.IsFinite(w)))
                throw new ArgumentException("A contrast weight is not finite.", name);
        }
    }

    /// <summary>
    /// One mixed-model fit, the contrasts tested on it and the condition terms that give its features' variance df, as a
    /// part of a pooled moderation
    /// (<see cref="NestedMixedModel.ModerateContrasts(IReadOnlyList{MixedModelModerationPart}, double)"/>).
    /// </summary>
    /// <param name="Fit">Output of <see cref="NestedMixedModel.Fit"/>.</param>
    /// <param name="Contrasts">Weights on this fit's common columns; names unique within the part; may be empty.</param>
    /// <param name="VarianceDfRows">The condition terms, as weights on this fit's common columns, whose joint
    /// Satterthwaite F df is each feature's variance df; at least one.</param>
    public sealed record MixedModelModerationPart(NestedMixedModelFit Fit, IReadOnlyList<ContrastWeights> Contrasts,
        IReadOnlyList<IReadOnlyList<double>> VarianceDfRows);

    /// <summary>
    /// A linear mixed model fitted separately for each feature, each with its own design: the response (e.g. every
    /// peptide's log2 intensity in every sample) on common fixed effects (the experimental design) plus the feature's own
    /// nuisance fixed effects (e.g. its peptides), with random intercepts for the sample, or the individual, or both
    /// nested (<see cref="RandomStructure"/>). Fitted by REML; degrees of freedom by Satterthwaite's approximation; variance
    /// moderated across features by <see cref="ModerateContrasts"/>.
    /// </summary>
    /// <remarks>
    /// <para>
    /// <b>Fit.</b> lme4's formulation (Bates, Mächler, Bolker &amp; Walker 2015, J. Stat. Softw. 67:1): with relative
    /// standard deviations θ (one per random term) and Λ = diag(θ), the REML criterion is
    /// log|ΛZ′ZΛ + I| + log|X′V⁻¹X| + (m − p)(1 + log(2π r²/(m − p))), V = I + ZΛΛZ′, r² the penalised residual sum of
    /// squares, σ² = r²/(m − p). It is minimised over θ ≥ 0 by a grid, MathNet's Nelder–Mead (two random terms) or Brent
    /// (one), and Newton polishing, with every boundary (θ = 0) tried explicitly. It reproduces
    /// <c>lme4::lmer(REML = TRUE)</c> to 1e-6.
    /// </para>
    /// <para>
    /// <b>Degrees of freedom.</b> lmerTest's Satterthwaite method (Kuznetsova, Brockhoff &amp; Christensen 2017,
    /// J. Stat. Softw. 82:13): the variance parameters are φ = (θ…, σ); A = 2·H⁺, H the Hessian of the REML deviance in φ
    /// (eigenvalues ≤ 1e-8 dropped, as lmerTest); H and ∂Cov(β)/∂φ by Richardson-extrapolated central differences with
    /// numDeriv's defaults, which lmerTest uses (relative step 0.1 for the Hessian, 1e-4 for the Jacobian; 4 halvings),
    /// so the df carry the same numerical error and match lmerTest. r² is computed from the residuals, as lme4 does:
    /// the df are sensitive to the optimum near a small variance component. Never the containment rule (QuantProject GR-7).
    /// </para>
    /// <para>
    /// <b>Not fittable.</b> Too few observations for the fixed effects (<see cref="FeatureFitStatus.TooFewObservations"/>);
    /// fixed effects not of full rank on the observed values (<see cref="FeatureFitStatus.RankDeficient"/>); a random
    /// term with fewer than 2 levels or as many levels as observations, e.g. a protein with one peptide
    /// (<see cref="FeatureFitStatus.TooFewGroups"/>; lme4 refuses the same), unless only estimable terms are fitted, when
    /// such a term is left out instead (see <see cref="Fit"/>); a criterion that cannot be evaluated, or a
    /// simplex search that does not converge (<see cref="FeatureFitStatus.NotConverged"/>). Robust reweighting that does
    /// not settle, because it reaches its round limit away from its noise floor or a later round's refit fails or its
    /// residuals' MAD is zero, falls back to msqrob2's default of one round and is fitted on the first round's weights
    /// (<see cref="NestedMixedModelFit.RobustFellBack"/>). A robust fit is <see cref="FeatureFitStatus.NotConverged"/>
    /// only when its first round cannot be formed: the first reweighted refit fails, or the unweighted fit's residuals
    /// have a MAD of zero (more than half of them exactly 0), so that no Huber weight exists; such a feature keeps its
    /// robust diagnostics and is left out of moderation. Output does not depend on the thread count.
    /// </para>
    /// </remarks>
    public static class NestedMixedModel
    {
        /// <summary>
        /// The fewest within-level residual df (<see cref="NestedMixedModelFit.WithinLevelDf"/>) at which a fit is
        /// reweighted (QuantProject ROBUSTSTAB, ruled 2026-11-30: none at 4 or fewer). Below it the residuals that MAD reads
        /// span too few dimensions: the scale collapses towards 0 and the weights with it.
        /// </summary>
        public const int RobustMinimumWithinLevelDf = 5;

        /// <summary>
        /// Reweighting has settled when no observation's weight changes by more than this between two rounds
        /// (QuantProject ROBUSTSTAB). A rule on the weights, unlike msqrob2's relative change in the penalised residual sum
        /// of squares, is not steered by rounding when that sum is near 0, and takes a slowly converging fit to its fixed
        /// point rather than one round short of it.
        /// </summary>
        public const double RobustWeightTolerance = 1e-8;

        /// <summary>
        /// Reweighting that settles with any weight below this has collapsed onto a few observations (the MAD scale of the
        /// rest near 0): it is treated as not settled and falls back to one round (QuantProject ROBUSTSTAB, ruled
        /// 2026-11-30, the rule's only test since 2026-12-01; one round is msqrob2's own default, and MASS's rlm stops when
        /// its MAD scale reaches 0).
        /// </summary>
        public const double RobustDegenerateWeight = 1e-6;

        /// <summary>
        /// Reweighting that reaches its round limit without settling has reached its noise floor, and so has settled, when no
        /// observation's weight changed by more than this between two rounds in any of its last
        /// <see cref="RobustNoiseFloorRounds"/> rounds (QuantProject ROBUSTSTAB, ruled 2026-12-02). Near its fixed point a
        /// fit's own refit arithmetic moves the weights by about 1e-7 per round, above <see cref="RobustWeightTolerance"/>,
        /// so whether one round happens to dip below that test is decided by rounding (and so by row order). This bound is
        /// far above that noise and far below a fit that cycles between weight sets (changes of about 0.1). The test is
        /// made only at the limit, so a fit that settles earlier is unchanged; one that passes it is fitted on its last
        /// round's weights, unless it is degenerate (<see cref="RobustDegenerateWeight"/>).
        /// </summary>
        public const double RobustNoiseFloorTolerance = 1e-5;

        /// <summary>
        /// The rounds, counted back from the round limit, over which no weight may change by more than
        /// <see cref="RobustNoiseFloorTolerance"/> for reweighting to have settled at its noise floor (QuantProject
        /// ROBUSTSTAB, ruled 2026-12-02): a sustained quiet stretch, never one round. Each is compared with the round
        /// before it, so the first round, compared with no weights at all, never counts.
        /// </summary>
        public const int RobustNoiseFloorRounds = 100;

        /// <summary>
        /// Every <see cref="FeatureFitStatus"/> that <see cref="Fit"/> can report, in enum order. A caller that summarises
        /// outcomes, e.g. one count per status, reads this instead of the whole enum.
        /// </summary>
        public static IReadOnlyList<FeatureFitStatus> ReportedStatuses { get; } = Array.AsReadOnly(new[]
        {
            FeatureFitStatus.Fitted, FeatureFitStatus.TooFewObservations, FeatureFitStatus.RankDeficient,
            FeatureFitStatus.NotConverged, FeatureFitStatus.TooFewGroups,
        });

        /// <summary>Fits every problem.</summary>
        /// <param name="problems">One per feature.</param>
        /// <param name="commonNames">One name per common design column; every problem has these columns.</param>
        /// <param name="maxThreads">As <see cref="LinearModel.Fit"/>: -1 uses all cores but one. Results are identical for every value.</param>
        /// <param name="robust">
        /// Down-weight outlying observations (QuantProject GR-22): msqrob2 1.20.0's weights — Huber weights
        /// min(1, 1.345 / |r / MAD₀(r)|) on the response residuals r, MAD about zero — refitted until no weight changes by
        /// more than <see cref="RobustWeightTolerance"/> between rounds, within 1,000 rounds (QuantProject ROBUSTSTAB; msqrob2
        /// stops on a 1e-6 relative change in the penalised residual sum of squares, after one round by default), then
        /// REML, Satterthwaite and moderation on the weighted model. Off by default here; QuantProject's differential
        /// framework turns it on (GR-8). At the round limit, reweighting at its noise floor (no weight changed by more than
        /// <see cref="RobustNoiseFloorTolerance"/> in its last <see cref="RobustNoiseFloorRounds"/> rounds) has settled, on
        /// its last round's weights (<see cref="NestedMixedModelFit.RobustAtNoiseFloor"/>). A feature whose reweighting does
        /// not settle within the round limit falls back to msqrob2's default, one round, and is flagged
        /// (<see cref="NestedMixedModelFit.RobustFellBack"/>; GR-22 amended
        /// 2026-11-03); one whose first round cannot be formed is <see cref="FeatureFitStatus.NotConverged"/>. A feature
        /// with fewer than <see cref="RobustMinimumWithinLevelDf"/> within-level residual df is not reweighted
        /// (<see cref="NestedMixedModelFit.RobustApplied"/> false).
        /// </param>
        /// <param name="estimableRandomTermsOnly">
        /// Fit each feature with only the random terms its data can estimate (QuantProject STAT1 ruling 16), instead of
        /// refusing it as <see cref="FeatureFitStatus.TooFewGroups"/>. A term is estimable by lme4's own two checks, which
        /// refuse the model otherwise: at least 2 levels, and fewer levels than observations. The sample-within-individual
        /// term is left out first (<see cref="RandomStructure.Individual"/>), then the individual
        /// (<see cref="RandomStructure.Sample"/>, the sample within it), and with none left the fixed part is fitted alone
        /// (<see cref="RandomStructure.None"/>). E.g. a TMT protein with one ion in each plex run has one value per channel
        /// sample in each run, so only its individual (animal) term is estimable. And a single random term whose
        /// within-level residual df (<see cref="NestedMixedModelFit.WithinLevelDf"/>) is at most 0 is left out too: with no
        /// residual df within its levels, its variance cannot be separated from the residual's (the REML criterion is flat
        /// in it or falls towards an infinite ratio), so the fixed part is fitted alone (QuantProject ROBUSTSTAB, ruled
        /// 2026-11-30, extending ruling 16; <see cref="NestedMixedModelFit.TermLeftOutAtWithinLevelDf"/>). Off by default:
        /// every feature then gets its full structure or is refused, as lme4.
        /// </param>
        public static NestedMixedModelFit Fit(IReadOnlyList<NestedMixedModelProblem> problems, IReadOnlyList<string> commonNames,
            int maxThreads = -1, bool robust = false, bool estimableRandomTermsOnly = false) =>
            Fit(problems, commonNames, maxThreads, robust, FeatureModel.MaxRobustIterations, estimableRandomTermsOnly);

        /// <summary>
        /// The random structure <see cref="Fit"/> gives <paramref name="problem"/>'s observations with a finite response,
        /// with or without <paramref name="estimableRandomTermsOnly"/>, before anything is fitted; null when it has no
        /// observation, or when a term it needs cannot be estimated (fewer than 2 levels or as many levels as observations),
        /// so that <see cref="Fit"/> reports <see cref="FeatureFitStatus.TooFewGroups"/>. A caller compares the two to tell
        /// a feature fitted with fewer random terms than its labels call for (QuantProject STAT1 ruling 17 moderates
        /// such features in a family of their own).
        /// </summary>
        public static RandomStructure? StructureOf(NestedMixedModelProblem problem, bool estimableRandomTermsOnly = false)
        {
            ArgumentNullException.ThrowIfNull(problem);
            var rows = Enumerable.Range(0, problem.Response.Count).Where(i => double.IsFinite(problem.Response[i])).ToArray();
            if (rows.Length == 0) return null;
            var (structure, terms, _) = FeatureModel.ChooseStructure(problem, rows, estimableRandomTermsOnly);
            foreach (var t in terms)
            {
                int levels = t.Distinct(StringComparer.Ordinal).Count();
                if (levels < 2 || levels >= rows.Length) return null;
            }
            return structure;
        }

        /// <summary>As the public overload, with the reweighting round limit set (tests reach the limit with it).</summary>
        internal static NestedMixedModelFit Fit(IReadOnlyList<NestedMixedModelProblem> problems, IReadOnlyList<string> commonNames,
            int maxThreads, bool robust, int maxRobustIterations, bool estimableRandomTermsOnly = false)
        {
            ArgumentNullException.ThrowIfNull(problems);
            ArgumentNullException.ThrowIfNull(commonNames);
            if (commonNames.Count == 0) throw new ArgumentException("There are no common columns.", nameof(commonNames));
            for (int f = 0; f < problems.Count; f++)
            {
                ArgumentNullException.ThrowIfNull(problems[f], nameof(problems));
                if (problems[f].Common.GetLength(1) != commonNames.Count)
                    throw new ArgumentException(
                        $"Problem {f} has {problems[f].Common.GetLength(1)} common columns but {commonNames.Count} names were given.",
                        nameof(commonNames));
            }
            var fit = new NestedMixedModelFit(problems.Count, commonNames);
            var options = new ParallelOptions { MaxDegreeOfParallelism = LinearModel.ResolveThreads(maxThreads) };
            Parallel.ForEach(Partitioner.Create(0, Math.Max(problems.Count, 1)), options, range =>
            {
                for (int f = range.Item1; f < Math.Min(range.Item2, problems.Count); f++)
                    new FeatureModel(problems[f], commonNames.Count, robust, maxRobustIterations, estimableRandomTermsOnly).Fit(f, fit);
            });
            return fit;
        }

        /// <summary>
        /// Moderated contrasts with confidence intervals, as MSstatsTMT 2.20.0 combines moderation with Satterthwaite df,
        /// extended to several condition terms (QuantProject GR-21). Per fitted feature: s² = σ²; its df = the joint
        /// Satterthwaite F df of <paramref name="varianceDfRows"/> (the condition terms); the prior is fitted from (s², df)
        /// across features as <see cref="EmpiricalBayes.FitPrior"/> with <see cref="VariancePriorEstimator.MomentsLegacy"/>
        /// (limma <c>squeezeVar(legacy = TRUE)</c>). For each contrast c: SE = s̃ · sqrt(c′Uc) with U the unscaled
        /// covariance; df = the contrast's unmoderated Satterthwaite df + d0, capped at the sum of the features' variance df;
        /// t, p and a t-based interval on that df; Benjamini–Hochberg over the features with a result. Everything after the
        /// prior is the moderation <see cref="EmpiricalBayes.ModerateContrasts"/> applies, from the same code; only the
        /// variance's df and the contrast's df differ.
        /// </summary>
        /// <param name="fit">Output of <see cref="Fit"/>.</param>
        /// <param name="contrasts">At least one; names unique; one finite weight per common coefficient, not all zero.</param>
        /// <param name="varianceDfRows">The condition terms whose joint F-test gives each feature's variance df.</param>
        /// <param name="confidenceLevel">Two-sided interval level, strictly between 0 and 1.</param>
        public static IReadOnlyList<ModeratedContrast> ModerateContrasts(NestedMixedModelFit fit,
            IReadOnlyList<ContrastWeights> contrasts, IReadOnlyList<IReadOnlyList<double>> varianceDfRows,
            double confidenceLevel = 0.95)
        {
            ArgumentNullException.ThrowIfNull(fit);
            ArgumentNullException.ThrowIfNull(contrasts);
            ArgumentNullException.ThrowIfNull(varianceDfRows);
            int p = fit.CommonNames.Count;
            EmpiricalBayes.CheckContrasts(contrasts, confidenceLevel, c =>
            {
                if (c.Weights is null || c.Weights.Count != p || c.Weights.Any(w => !double.IsFinite(w)))
                    throw new ArgumentException($"Contrast '{c.Name}' needs {p} finite weights.", nameof(contrasts));
            });
            if (varianceDfRows.Count == 0) throw new ArgumentException("No variance-df rows were given.", nameof(varianceDfRows));
            foreach (var r in varianceDfRows)
                if (r is null || r.Count != p || r.Any(w => !double.IsFinite(w)))
                    throw new ArgumentException($"Each variance-df row needs {p} finite weights.", nameof(varianceDfRows));

            int n = fit.FeatureCount;
            var s2 = new double[n];
            var df = new double[n];
            var usable = new List<int>();
            for (int f = 0; f < n; f++)
            {
                s2[f] = double.NaN;
                if (fit.Status[f] != FeatureFitStatus.Fitted) continue;
                double d = fit.JointSatterthwaiteDf(f, varianceDfRows);
                if (!(double.IsFinite(d) && d > 0)) continue;
                s2[f] = fit.ResidualVariance[f];
                df[f] = d;
                usable.Add(f);
            }
            if (usable.Count < 2)
                throw new ArgumentException($"Moderation needs at least 2 fitted features with a variance df; this fit has {usable.Count}.", nameof(fit));
            var prior = EmpiricalBayes.FitPrior(s2, df, null, null, VariancePriorEstimator.MomentsLegacy);
            return EmpiricalBayes.ModerateContrastsCore(contrasts, prior, s2, df, usable, fit.Status, confidenceLevel, (f, w) =>
            {
                double unscaled = 0, estimate = 0;
                for (int i = 0; i < p; i++)
                {
                    estimate += w[i] * fit.Coefficient(f, i);
                    for (int j = 0; j < p; j++) unscaled += w[i] * w[j] * fit.UnscaledCovariance(f, i, j);
                }
                return new FeatureContrast(estimate, Math.Sqrt(unscaled), fit.Satterthwaite(f, w, out _));
            });
        }

        /// <summary>
        /// Moderated contrasts over several mixed-model fits that share one variance prior: exactly
        /// <see cref="ModerateContrasts(NestedMixedModelFit, IReadOnlyList{ContrastWeights}, IReadOnlyList{IReadOnlyList{double}}, double)"/>,
        /// with the prior, the df cap and Benjamini–Hochberg taken over every part together. Use it when features are fitted
        /// on different common columns (each on the columns its own observed samples can estimate, so a feature missing
        /// a group or batch is not refused as a whole), so they cannot share one fit, but their variances still share one
        /// prior, as limma's do across genes with different missing values.
        /// </summary>
        /// <remarks>
        /// <para>
        /// <b>Pooled.</b> Each part's fitted features with a finite, positive joint Satterthwaite df of its
        /// <see cref="MixedModelModerationPart.VarianceDfRows"/> enter the prior, in part order. The df cap is the sum of
        /// those df. Benjamini–Hochberg runs per contrast name over the features of every part that tests it. A part's
        /// contrasts and variance-df rows are weights on its own common columns; parts may test different contrasts, and a
        /// part with none still informs the prior.
        /// </para>
        /// <para>
        /// <b>Few features.</b> The prior counts those usable features only: with fewer than 3, no prior is fitted
        /// (d0 = 0), so each keeps its own variance and its contrasts their own Satterthwaite df; with none, every value is
        /// NaN. Nothing is thrown for too few features (QuantProject STAT1 ruling 5, 2026-11-10). The single-fit overload
        /// is unchanged: it counts every feature of its fit and throws below 2 usable ones.
        /// </para>
        /// <para>
        /// <b>Same numbers as one fit.</b> With one part and at least 3 usable features this gives exactly what the
        /// single-fit overload gives; features split over several parts in their original order give the same numbers as
        /// one fit of them all.
        /// </para>
        /// </remarks>
        /// <param name="parts">At least one: each a fit, its contrasts and the condition terms of its variance df.</param>
        /// <param name="confidenceLevel">Two-sided interval level, strictly between 0 and 1.</param>
        /// <returns>Per part, in order, one result per contrast of that part, in its order.</returns>
        public static IReadOnlyList<IReadOnlyList<ModeratedContrast>> ModerateContrasts(
            IReadOnlyList<MixedModelModerationPart> parts, double confidenceLevel = 0.95)
        {
            ArgumentNullException.ThrowIfNull(parts);
            EmpiricalBayes.CheckLevel(confidenceLevel);
            if (parts.Count == 0) throw new ArgumentException("No part was given.", nameof(parts));
            var pooled = new List<EmpiricalBayes.PooledPart>(parts.Count);
            for (int i = 0; i < parts.Count; i++)
            {
                var part = parts[i] ?? throw new ArgumentException($"Part {i} is null.", nameof(parts));
                var fit = part.Fit ?? throw new ArgumentException($"Part {i} has no fit.", nameof(parts));
                var contrasts = part.Contrasts ?? throw new ArgumentException($"Part {i} has no contrast list.", nameof(parts));
                var rows = part.VarianceDfRows ?? throw new ArgumentException($"Part {i} has no variance-df rows.", nameof(parts));
                int p = fit.CommonNames.Count;
                if (contrasts.Count > 0)
                    EmpiricalBayes.CheckContrasts(contrasts, confidenceLevel, c =>
                    {
                        if (c.Weights is null || c.Weights.Count != p || c.Weights.Any(w => !double.IsFinite(w)))
                            throw new ArgumentException($"Contrast '{c.Name}' of part {i} needs {p} finite weights.", nameof(parts));
                    });
                if (rows.Count == 0) throw new ArgumentException($"Part {i} has no variance-df rows.", nameof(parts));
                foreach (var r in rows)
                    if (r is null || r.Count != p || r.Any(w => !double.IsFinite(w)))
                        throw new ArgumentException($"Each variance-df row of part {i} needs {p} finite weights.", nameof(parts));

                int n = fit.FeatureCount;
                var s2 = new double[n];
                var df = new double[n];
                var usable = new List<int>();
                for (int f = 0; f < n; f++)
                {
                    s2[f] = double.NaN;
                    if (fit.Status[f] != FeatureFitStatus.Fitted) continue;
                    double d = fit.JointSatterthwaiteDf(f, rows);
                    if (!(double.IsFinite(d) && d > 0)) continue;
                    s2[f] = fit.ResidualVariance[f];
                    df[f] = d;
                    usable.Add(f);
                }
                pooled.Add(new EmpiricalBayes.PooledPart(contrasts, s2, df, usable, fit.Status, (f, w) =>
                {
                    double unscaled = 0, estimate = 0;
                    for (int a = 0; a < p; a++)
                    {
                        estimate += w[a] * fit.Coefficient(f, a);
                        for (int b = 0; b < p; b++) unscaled += w[a] * w[b] * fit.UnscaledCovariance(f, a, b);
                    }
                    return new FeatureContrast(estimate, Math.Sqrt(unscaled), fit.Satterthwaite(f, w, out _));
                }));
            }
            return EmpiricalBayes.ModeratePooled(pooled, confidenceLevel);
        }

        /// <summary>
        /// Huber weights min(1, k / |r / MAD₀(r)|) into <paramref name="weights"/>, MAD₀ = 1.4826 · median |r| (R's
        /// <c>mad(r, 0)</c>). False, leaving the weights as they were, when MAD₀ is zero or not finite: with more than
        /// half the residuals exactly 0 no observation can be scaled (msqrob2 would divide by zero).
        /// </summary>
        internal static bool HuberWeights(IReadOnlyList<double> residual, double[] weights)
        {
            double mad = 1.4826 * residual.Select(Math.Abs).Median();
            if (!(mad > 0 && double.IsFinite(mad))) return false;
            for (int i = 0; i < residual.Count; i++)
            {
                double scaled = Math.Abs(residual[i] / mad);
                weights[i] = scaled > FeatureModel.HuberK ? FeatureModel.HuberK / scaled : 1;
            }
            return true;
        }

        /// <summary>One feature's fit: data reduced to cross-products, the REML criterion, its optimum and derivatives.</summary>
        private sealed class FeatureModel
        {
            /// <summary>Huber's tuning constant, as <c>MASS::psi.huber</c> (msqrob2's weight function).</summary>
            internal const double HuberK = 1.345;
            /// <summary>
            /// The most reweighting rounds. msqrob2 defaults to 1; GR-22 iterates to convergence. Under the weights rule
            /// (<see cref="RobustWeightTolerance"/>) slow features take a few hundred rounds (208 on the slowest of
            /// QuantProject ROBUSTSTAB's replays), so the limit is about five times that. Reweighting that has not settled by
            /// then has settled if it is at its noise floor (<see cref="RobustNoiseFloorTolerance"/>), and otherwise falls
            /// back to msqrob2's one round (GR-22 amended 2026-11-03): some features cycle and never settle.
            /// </summary>
            internal const int MaxRobustIterations = 1000;

            private readonly NestedMixedModelProblem _problem;
            private readonly int _common;
            private readonly bool _robust;
            private readonly int _maxRobustIterations;
            private readonly bool _estimableOnly;
            private int _m, _p, _q;
            private int[] _termOfColumn = Array.Empty<int>();
            private Matrix<double> _ztz = null!, _ztx = null!, _xtx = null!, _x = null!;
            private Vector<double> _zty = null!, _xty = null!, _y = null!;
            private List<int[]> _columns = new();
            private double[] _w = Array.Empty<double>();
            private double _sumLogW;

            public FeatureModel(NestedMixedModelProblem problem, int common, bool robust, int maxRobustIterations,
                bool estimableOnly = false)
            {
                _problem = problem;
                _common = common;
                _robust = robust;
                _maxRobustIterations = maxRobustIterations;
                _estimableOnly = estimableOnly;
            }

            public void Fit(int f, NestedMixedModelFit fit)
            {
                var rows = Enumerable.Range(0, _problem.Response.Count).Where(i => double.IsFinite(_problem.Response[i])).ToArray();
                _m = rows.Length;
                fit.ObservedValues[f] = _m;
                int nuisance = _problem.Nuisance?.GetLength(1) ?? 0;
                _p = _common + nuisance;
                if (_m <= _p) { fit.StatusValues[f] = FeatureFitStatus.TooFewObservations; return; }

                var x = Matrix<double>.Build.Dense(_m, _p, (i, j) =>
                    j < _common ? _problem.Common[rows[i], j] : _problem.Nuisance![rows[i], j - _common]);
                if (!LinearModel.IsFullRank(x)) { fit.StatusValues[f] = FeatureFitStatus.RankDeficient; return; }
                var y = Vector<double>.Build.Dense(_m, i => _problem.Response[rows[i]]);

                var (structure, terms, leftOutAt) = ChooseStructure(_problem, rows, _estimableOnly);
                fit.TermLeftOutAtWithinLevelDfValues[f] = leftOutAt;
                int? withinDf = WithinLevelDf(_problem, rows, terms);
                fit.WithinLevelDfValues[f] = withinDf;
                var columns = new List<int[]>(); // per term: column index (within Z) of each observation
                var termOfColumn = new List<int>();
                int q = 0;
                for (int t = 0; t < terms.Count; t++)
                {
                    var levels = terms[t].Distinct(StringComparer.Ordinal).OrderBy(s => s, StringComparer.Ordinal).ToList();
                    if (levels.Count < 2 || levels.Count >= _m) { fit.StatusValues[f] = FeatureFitStatus.TooFewGroups; return; }
                    var index = levels.Select((l, i) => (l, i)).ToDictionary(z => z.l, z => q + z.i, StringComparer.Ordinal);
                    columns.Add(terms[t].Select(l => index[l]).ToArray());
                    termOfColumn.AddRange(Enumerable.Repeat(t, levels.Count));
                    q += levels.Count;
                }
                _q = q;
                _termOfColumn = termOfColumn.ToArray();
                _x = x;
                _y = y;
                _columns = columns;
                _w = Enumerable.Repeat(1.0, _m).ToArray();
                BuildCrossProducts();

                var theta = Minimise(terms.Count);
                if (theta is null) { fit.StatusValues[f] = FeatureFitStatus.NotConverged; return; }
                var best = Evaluate(theta);
                if (!best.Ok) { fit.StatusValues[f] = FeatureFitStatus.NotConverged; return; }

                // Too few within-level residual df to estimate a robust scale: an ordinary fit (QuantProject ROBUSTSTAB).
                bool reweight = _robust && (withinDf is null || withinDf >= RobustMinimumWithinLevelDf);
                if (_robust) fit.RobustAppliedValues[f] = reweight;
                if (reweight)
                {
                    // msqrob2 1.20.0's weights, iterated to convergence (QuantProject GR-22): Huber weights from the response
                    // residuals scaled by their MAD about zero, refit, until no weight changes by more than
                    // RobustWeightTolerance between rounds (ROBUSTSTAB: msqrob2's relative change in the penalised residual
                    // sum of squares is steered by rounding when that sum is near 0, and stops slow features short).
                    // Reweighting that does not settle (round limit; a later round's zero MAD or failed refit) falls back to
                    // msqrob2's default of one round, the first round's weights and fit (GR-22 amended 2026-11-03), and is
                    // flagged. So does reweighting that settles on a degenerate point (ROBUSTSTAB, ruled 2026-11-30 and
                    // 2026-12-01): with a weight below RobustDegenerateWeight. Reweighting that reaches the round limit at its
                    // noise floor, no weight changed by more than RobustNoiseFloorTolerance in its last RobustNoiseFloorRounds
                    // rounds, has settled on its last round (ROBUSTSTAB, ruled 2026-12-02); that test is made only at the
                    // limit, so no fit that settles earlier changes. Only a first round that cannot be formed leaves
                    // the feature NotConverged, out of moderation, with its rounds and weights kept so it can be told from a
                    // plain fit.
                    int iteration = 0;
                    int quietRounds = 0; // consecutive rounds, up to the last, whose largest change is within the noise floor
                    bool converged = false, degenerate = false, atNoiseFloor = false, lastRoundFormed = false;
                    var previous = (double[])_w.Clone();
                    (double[] Theta, Result Best, double[] Weights)? firstRound = null;
                    while (iteration < _maxRobustIterations)
                    {
                        iteration++;
                        lastRoundFormed = false;
                        if (!HuberWeights(Residuals(best), _w)) break;
                        double largestChange = 0;
                        for (int i = 0; i < _m; i++) largestChange = Math.Max(largestChange, Math.Abs(_w[i] - previous[i]));
                        Array.Copy(_w, previous, _m);
                        BuildCrossProducts();
                        var next = Minimise(terms.Count);
                        if (next is null) break;
                        var result = Evaluate(next);
                        if (!result.Ok) break;
                        theta = next;
                        best = result;
                        lastRoundFormed = true;
                        if (iteration == 1) firstRound = (next, result, (double[])_w.Clone());
                        // The first round's weights are compared with no weights at all; from the second on, with the last.
                        if (iteration > 1 && largestChange <= RobustWeightTolerance)
                        {
                            degenerate = _w.Min() < RobustDegenerateWeight;
                            converged = !degenerate;
                            break;
                        }
                        quietRounds = iteration > 1 && largestChange <= RobustNoiseFloorTolerance ? quietRounds + 1 : 0;
                    }
                    // At the round limit, a fit at its noise floor has settled on its last round's weights and fit (theta,
                    // best and _w as that round left them), unless that point is degenerate.
                    if (!converged && !degenerate && lastRoundFormed && iteration == _maxRobustIterations
                        && quietRounds >= RobustNoiseFloorRounds)
                    {
                        atNoiseFloor = true;
                        degenerate = _w.Min() < RobustDegenerateWeight;
                        converged = !degenerate;
                    }
                    bool fellBack = !converged && firstRound is not null;
                    if (fellBack)
                    {
                        (theta, best, _w) = firstRound!.Value;
                        BuildCrossProducts();
                    }
                    fit.RobustIterationsValues[f] = iteration;
                    fit.RobustConvergedValues[f] = converged;
                    fit.RobustFellBackValues[f] = fellBack;
                    fit.RobustDegenerateValues[f] = degenerate;
                    fit.RobustAtNoiseFloorValues[f] = atNoiseFloor;
                }
                var weights = Enumerable.Repeat(double.NaN, _problem.Response.Count).ToArray();
                for (int i = 0; i < _m; i++) weights[rows[i]] = _w[i];
                fit.WeightValues[f] = weights;
                if (reweight && fit.RobustConvergedValues[f] != true && fit.RobustFellBackValues[f] != true)
                {
                    fit.StatusValues[f] = FeatureFitStatus.NotConverged;
                    return;
                }
                double sigma2 = best.R2 / (_m - _p);
                int p = _common;
                for (int i = 0; i < p; i++)
                {
                    fit.CoefficientValues[f * p + i] = best.Beta![i];
                    for (int j = 0; j < p; j++) fit.UnscaledValues[(f * p + i) * p + j] = best.AInverse![i, j];
                }
                fit.ResidualVarianceValues[f] = sigma2;
                fit.RemlValues[f] = best.Criterion;
                if (structure == RandomStructure.Sample) fit.SampleVarianceValues[f] = theta[0] * theta[0] * sigma2;
                else if (structure != RandomStructure.None)
                {
                    fit.IndividualVarianceValues[f] = theta[0] * theta[0] * sigma2;
                    if (structure == RandomStructure.IndividualAndSample) fit.SampleVarianceValues[f] = theta[1] * theta[1] * sigma2;
                }

                double[] jac, a2;
                if (structure == RandomStructure.None)
                {
                    // Least squares, φ = (σ): Cov(β) = σ²(X′WX)⁻¹, so ∂Cov/∂σ = 2σ(X′WX)⁻¹; the REML deviance
                    // r²/σ² + (n − p)·log(2πσ²) + … has second derivative 4(n − p)/σ² at its optimum, so 2·H⁻¹ is
                    // σ²/(2(n − p)), and every Satterthwaite df comes out as the residual df n − p, as lm's.
                    double sigma = Math.Sqrt(sigma2);
                    jac = new double[p * p];
                    for (int i = 0; i < p; i++)
                        for (int j = 0; j < p; j++) jac[i * p + j] = 2 * sigma * best.AInverse![i, j];
                    a2 = new[] { sigma2 / (2.0 * (_m - _p)) };
                }
                else
                {
                    // Satterthwaite pieces in φ = (θ…, σ), as lmerTest.
                    int k = theta.Length + 1;
                    var phi = theta.Append(Math.Sqrt(sigma2)).ToArray();
                    var h = Richardson.Hessian(DevianceInPhi, phi);
                    var evd = Matrix<double>.Build.DenseOfArray(h).Evd(Symmetricity.Symmetric);
                    a2 = new double[k * k];
                    for (int e = 0; e < k; e++)
                    {
                        double lambda = evd.EigenValues[e].Real;
                        if (!(lambda > 1e-8)) continue;
                        var v = evd.EigenVectors.Column(e);
                        for (int i = 0; i < k; i++)
                            for (int j = 0; j < k; j++) a2[i * k + j] += 2 * v[i] * v[j] / lambda;
                    }
                    jac = new double[k * p * p];
                    for (int t = 0; t < k; t++)
                    {
                        var d = Richardson.Derivative(CovarianceInPhi, phi, t);
                        Array.Copy(d, 0, jac, t * p * p, p * p);
                    }
                }
                if (jac.Any(z => !double.IsFinite(z)) || a2.Any(z => !double.IsFinite(z)))
                {
                    fit.StatusValues[f] = FeatureFitStatus.NotConverged;
                    return;
                }
                fit.Jacobians[f] = jac;
                fit.VarParCovariances[f] = a2;
                fit.StructureValues[f] = structure;
                var nuisanceCoefficients = new double[_p - _common];
                for (int i = 0; i < nuisanceCoefficients.Length; i++) nuisanceCoefficients[i] = best.Beta![_common + i];
                fit.NuisanceValues[f] = nuisanceCoefficients;
                fit.StatusValues[f] = FeatureFitStatus.Fitted;
            }

            /// <summary>
            /// The random terms of a problem's observations <paramref name="rows"/>, as labels per observation, and their
            /// structure: individual and/or sample (within individual). With <paramref name="estimableOnly"/>, a term that
            /// fails lme4's two checks (at least 2 levels, fewer levels than observations) is left out, the inner term
            /// first, then the individual; with none left, <see cref="RandomStructure.None"/> (STAT1 ruling 16).
            /// </summary>
            internal static (RandomStructure Structure, List<string[]> Terms, int? LeftOutAtWithinLevelDf) ChooseStructure(
                NestedMixedModelProblem problem, int[] rows, bool estimableOnly)
            {
                var sample = rows.Select(i => problem.Sample[i]).ToArray();
                var terms = new List<string[]>();
                RandomStructure structure;
                if (problem.Individual is null)
                {
                    terms.Add(sample);
                    structure = RandomStructure.Sample;
                }
                else
                {
                    var individual = rows.Select(i => problem.Individual[i]!).ToArray();
                    bool oneSampleEach = individual.Zip(sample).GroupBy(t => t.First, StringComparer.Ordinal)
                        .All(g => g.Select(t => t.Second).Distinct(StringComparer.Ordinal).Count() == 1);
                    terms.Add(individual);
                    structure = RandomStructure.Individual;
                    if (!oneSampleEach)
                    {
                        terms.Add(individual.Zip(sample, (a, b) => a + "\u001f" + b).ToArray());
                        structure = RandomStructure.IndividualAndSample;
                    }
                }
                if (!estimableOnly) return (structure, terms, null);
                int m = rows.Length;
                bool Estimable(string[] labels)
                {
                    int levels = labels.Distinct(StringComparer.Ordinal).Count();
                    return levels >= 2 && levels < m;
                }
                if (structure == RandomStructure.IndividualAndSample && !Estimable(terms[1]))
                {
                    terms.RemoveAt(1);
                    structure = RandomStructure.Individual;
                }
                else if (structure == RandomStructure.IndividualAndSample && !Estimable(terms[0]))
                {
                    terms.RemoveAt(0);
                    structure = RandomStructure.Sample;
                }
                if (structure != RandomStructure.IndividualAndSample && !Estimable(terms[0]))
                {
                    terms.Clear();
                    structure = RandomStructure.None;
                }
                // ROBUSTSTAB (ruled 2026-11-30, extending ruling 16): one random term with no residual df within its levels
                // cannot be separated from the residual, so it is left out and the fixed part fitted alone.
                if (terms.Count == 1 && WithinLevelDf(problem, rows, terms) is int w && w <= 0)
                {
                    terms.Clear();
                    structure = RandomStructure.None;
                    return (structure, terms, w);
                }
                return (structure, terms, null);
            }

            /// <summary>
            /// The within-level residual df of <paramref name="terms"/> on <paramref name="rows"/> (see
            /// <see cref="NestedMixedModelFit.WithinLevelDf"/>): n - p with no term; with one, n - p - q + b, b the common
            /// columns constant within every level of the term; null with two.
            /// </summary>
            internal static int? WithinLevelDf(NestedMixedModelProblem problem, int[] rows, List<string[]> terms)
            {
                int n = rows.Length, common = problem.Common.GetLength(1);
                int p = common + (problem.Nuisance?.GetLength(1) ?? 0);
                if (terms.Count == 0) return n - p;
                if (terms.Count > 1) return null;
                var labels = terms[0];
                int levels = labels.Distinct(StringComparer.Ordinal).Count(), between = 0;
                for (int j = 0; j < common; j++)
                {
                    var seen = new Dictionary<string, double>(StringComparer.Ordinal);
                    bool constant = true;
                    for (int i = 0; i < n && constant; i++)
                    {
                        double v = problem.Common[rows[i], j];
                        if (seen.TryGetValue(labels[i], out double first)) constant = first == v;
                        else seen[labels[i]] = v;
                    }
                    if (constant) between++;
                }
                return n - p - levels + between;
            }

            private readonly record struct Result(bool Ok, double Criterion, double LogDetL, double LogDetRx, double R2,
                Vector<double>? Beta, Matrix<double>? AInverse, Vector<double>? LambdaU);

            /// <summary>Weighted cross-products: Z′WZ, Z′WX, Z′Wy, X′WX, X′Wy, with W = diag(<see cref="_w"/>).</summary>
            private void BuildCrossProducts()
            {
                if (_q > 0)
                {
                    _ztz = Matrix<double>.Build.Dense(_q, _q);
                    _ztx = Matrix<double>.Build.Dense(_q, _p);
                    _zty = Vector<double>.Build.Dense(_q);
                    for (int i = 0; i < _m; i++)
                        foreach (var a in _columns)
                        {
                            int ca = a[i];
                            _zty[ca] += _w[i] * _y[i];
                            for (int j = 0; j < _p; j++) _ztx[ca, j] += _w[i] * _x[i, j];
                            foreach (var b in _columns) _ztz[ca, b[i]] += _w[i];
                        }
                }
                var wx = Matrix<double>.Build.Dense(_m, _p, (i, j) => _w[i] * _x[i, j]);
                _xtx = wx.TransposeThisAndMultiply(_x);
                _xty = wx.TransposeThisAndMultiply(_y);
                _sumLogW = _w.Sum(Math.Log);
            }

            /// <summary>Response residuals y − Xβ − ZΛu, unweighted (lme4's <c>resid</c>, which msqrob2 reweights on).</summary>
            private double[] Residuals(Result r)
            {
                var e = _y - _x * r.Beta!;
                var residual = new double[_m];
                for (int i = 0; i < _m; i++)
                {
                    double ri = e[i];
                    foreach (var c in _columns) ri -= r.LambdaU![c[i]];
                    residual[i] = ri;
                }
                return residual;
            }

            private Result Evaluate(double[] theta)
            {
                if (_q == 0) return EvaluateLeastSquares();
                try
                {
                    var lambda = Vector<double>.Build.Dense(_q, j => theta[_termOfColumn[j]]);
                    var m = Matrix<double>.Build.Dense(_q, _q, (i, j) => lambda[i] * _ztz[i, j] * lambda[j] + (i == j ? 1 : 0));
                    var chol = m.Cholesky();
                    var lztx = Matrix<double>.Build.Dense(_q, _p, (i, j) => lambda[i] * _ztx[i, j]);
                    var lzty = Vector<double>.Build.Dense(_q, i => lambda[i] * _zty[i]);
                    var s = chol.Solve(lztx);
                    var sv = chol.Solve(lzty);
                    var a = _xtx - lztx.TransposeThisAndMultiply(s);
                    var b = _xty - lztx.TransposeThisAndMultiply(sv);
                    var cholA = a.Cholesky();
                    var beta = cholA.Solve(b);
                    // The penalised residual sum of squares from the residuals themselves, as lme4 computes it:
                    // r² = Σ wᵢ(y − Xβ − ZΛu)ᵢ² + |u|², u = (ΛZ′WZΛ + I)⁻¹ΛZ′W(y − Xβ). Subtracting cross-products instead
                    // loses ~1e-10 of the criterion to cancellation (log2 intensities near 22), enough to move the optimum.
                    var e = _y - _x * beta;
                    var lzte = Vector<double>.Build.Dense(_q);
                    for (int i = 0; i < _m; i++) foreach (var c in _columns) lzte[c[i]] += _w[i] * e[i];
                    lzte = lzte.PointwiseMultiply(lambda);
                    var u = chol.Solve(lzte);
                    var lu = u.PointwiseMultiply(lambda);
                    double r2 = u.DotProduct(u);
                    for (int i = 0; i < _m; i++)
                    {
                        double ri = e[i];
                        foreach (var c in _columns) ri -= lu[c[i]];
                        r2 += _w[i] * ri * ri;
                    }
                    if (!(r2 > 0)) return default;
                    int dfr = _m - _p;
                    // lme4's REMLcrit subtracts Σ log wᵢ (0 without weights); it moves no optimum and no derivative.
                    double criterion = chol.DeterminantLn + cholA.DeterminantLn + dfr * (1 + Math.Log(2 * Math.PI * r2 / dfr))
                        - _sumLogW;
                    if (!double.IsFinite(criterion)) return default;
                    return new Result(true, criterion, chol.DeterminantLn, cholA.DeterminantLn, r2, beta,
                        cholA.Solve(Matrix<double>.Build.DenseIdentity(_p)), lu);
                }
                catch (Exception e) when (e is ArgumentException or InvalidOperationException)
                {
                    return default; // not positive definite: never an exception out of the parallel fit
                }
            }

            /// <summary>
            /// <see cref="Evaluate"/> with no random term (<see cref="RandomStructure.None"/>): weighted least squares, and the
            /// REML criterion of that model, so the same σ², deviance and derivative code applies.
            /// </summary>
            private Result EvaluateLeastSquares()
            {
                try
                {
                    var cholA = _xtx.Cholesky();
                    var beta = cholA.Solve(_xty);
                    var e = _y - _x * beta;
                    double r2 = 0;
                    for (int i = 0; i < _m; i++) r2 += _w[i] * e[i] * e[i];
                    if (!(r2 > 0)) return default;
                    int dfr = _m - _p;
                    double criterion = cholA.DeterminantLn + dfr * (1 + Math.Log(2 * Math.PI * r2 / dfr)) - _sumLogW;
                    if (!double.IsFinite(criterion)) return default;
                    return new Result(true, criterion, 0, cholA.DeterminantLn, r2, beta,
                        cholA.Solve(Matrix<double>.Build.DenseIdentity(_p)), null);
                }
                catch (Exception e) when (e is ArgumentException or InvalidOperationException)
                {
                    return default;
                }
            }

            private double Criterion(double[] theta)
            {
                var r = Evaluate(theta);
                return r.Ok ? r.Criterion : double.PositiveInfinity;
            }

            /// <summary>lmerTest's <c>devfun_vp</c>: the REML deviance with σ as a free parameter.</summary>
            private double DevianceInPhi(double[] phi)
            {
                var r = Evaluate(phi[..^1]);
                double s2 = phi[^1] * phi[^1];
                return r.LogDetL + r.LogDetRx + r.R2 / s2 + (_m - _p) * Math.Log(2 * Math.PI * s2);
            }

            /// <summary>lmerTest's <c>get_covbeta</c>, common block only, row-major.</summary>
            private double[] CovarianceInPhi(double[] phi)
            {
                var r = Evaluate(phi[..^1]);
                double s2 = phi[^1] * phi[^1];
                var c = new double[_common * _common];
                for (int i = 0; i < _common; i++)
                    for (int j = 0; j < _common; j++)
                        c[i * _common + j] = r.Ok ? s2 * r.AInverse![i, j] : double.NaN;
                return c;
            }

            /// <summary>Whether <paramref name="candidate"/> is no worse than <paramref name="best"/> beyond rounding and a flat criterion's noise (1e-8 relative; QuantProject ROBUSTSTAB).</summary>
            private static bool AtLeastAsGood(double candidate, double best) =>
                candidate <= best + 1e-8 * Math.Max(1, Math.Abs(best));

            private static readonly double[] Grid = { 0, 1e-3, 1e-2, 3e-2, 0.1, 0.2, 0.4, 0.7, 1, 1.5, 2.5, 4, 7, 12, 25, 60, 150 };

            /// <summary>θ minimising the REML criterion; null when the simplex search did not converge.</summary>
            private double[]? Minimise(int k)
            {
                if (k == 0) return Array.Empty<double>();
                if (k == 1)
                {
                    int bestI = 0;
                    double bestF = double.PositiveInfinity;
                    for (int i = 0; i < Grid.Length; i++)
                    {
                        double v = Criterion(new[] { Grid[i] });
                        if (v < bestF) { bestF = v; bestI = i; }
                    }
                    double lo = bestI == 0 ? 0 : Grid[bestI - 1], hi = bestI == Grid.Length - 1 ? Grid[^1] * 4 : Grid[bestI + 1];
                    var t = Polish(new[] { MixedModel.Brent(z => Criterion(new[] { z }), lo, hi, 1e-12) });
                    return AtLeastAsGood(Criterion(new[] { 0.0 }), Criterion(t)) ? new[] { 0.0 } : t;
                }

                var start = new[] { 1.0, 1.0 };
                double startF = double.PositiveInfinity;
                foreach (double a in Grid)
                    foreach (double b in Grid)
                    {
                        double v = Criterion(new[] { a, b });
                        if (v < startF) { startF = v; start = new[] { a, b }; }
                    }
                var simplexMinimum = NelderMead(start);
                if (simplexMinimum is null) return null;
                var candidates = new List<double[]> { Polish(simplexMinimum) };
                // Each boundary, explicitly: one component at zero, the other optimised in one dimension.
                for (int fixedAt = 0; fixedAt < 2; fixedAt++)
                {
                    int free = 1 - fixedAt;
                    double Along(double z) { var v = new double[2]; v[free] = z; return Criterion(v); }
                    double t = MixedModel.Brent(Along, 0, Grid[^1] * 4, 1e-12);
                    var c = new double[2]; c[free] = AtLeastAsGood(Along(0), Along(t)) ? 0 : t;
                    candidates.Add(c);
                }
                candidates.Add(new[] { 0.0, 0.0 });
                // Fewer non-zero components wins a tie: within rounding, a boundary is kept (as MixedModel keeps θ = 0).
                var ranked = candidates.Select(c => (c, f: Criterion(c), zeros: c.Count(z => z == 0))).ToList();
                double lowest = ranked.Min(r => r.f);
                return ranked.Where(r => AtLeastAsGood(r.f, lowest)).OrderByDescending(r => r.zeros).ThenBy(r => r.f).First().c;
            }

            /// <summary>
            /// The simplex stops when the criterion at its best and worst vertices agrees to this relative difference, twice
            /// running (MathNet's rule). It must sit well above the criterion's rounding noise, about 1e-14 relative: at 1e-15
            /// a simplex collapsed to adjacent floating-point θ cycled until the evaluation limit. <see cref="Polish"/>
            /// finishes from the simplex's minimum.
            /// </summary>
            private const double SimplexTolerance = 1e-10;
            /// <summary>
            /// The most criterion evaluations the simplex may take (the reference fixtures need at most 64); a search still
            /// going then is not converged.
            /// </summary>
            private const int SimplexEvaluations = 4000;

            /// <summary>
            /// MathNet's Nelder–Mead from <paramref name="start"/>, first steps max(0.1, 0.2·θᵢ). The criterion is taken at |θ|:
            /// it depends on each θ only through θ², so a component and its negative are the same model. Reflecting keeps the
            /// surface smooth across θ = 0, where clamping at 0 made every negative θ equal to the boundary: a flat region in
            /// which the simplex could see equal values at all its vertices and stop on the boundary with a worse criterion
            /// than an interior optimum beside it (two real proteins, ReferenceComparisonNestedLmmTests). A θ the criterion
            /// cannot be evaluated at counts as the worst value. Null when the search has not converged within
            /// <see cref="SimplexEvaluations"/>.
            /// </summary>
            private double[]? NelderMead(double[] start)
            {
                double F(Vector<double> v)
                {
                    double c = Criterion(v.Select(Math.Abs).ToArray());
                    return double.IsFinite(c) ? c : double.MaxValue;
                }
                var step = Vector<double>.Build.Dense(start.Length, i => Math.Max(0.1, 0.2 * start[i]));
                try
                {
                    var result = NelderMeadSimplex.Minimum(ObjectiveFunction.Value(F), Vector<double>.Build.DenseOfArray(start),
                        step, SimplexTolerance, SimplexEvaluations);
                    return result.MinimizingPoint.Select(Math.Abs).ToArray();
                }
                catch (MaximumIterationsException)
                {
                    return null;
                }
            }

            /// <summary>Newton steps on the interior components (Richardson derivatives), each accepted only if it lowers the criterion.</summary>
            private double[] Polish(double[] theta)
            {
                var current = (double[])theta.Clone();
                double fc = Criterion(current);
                for (int iteration = 0; iteration < 30; iteration++)
                {
                    var free = Enumerable.Range(0, current.Length).Where(i => current[i] > 1e-8).ToArray();
                    if (free.Length == 0) break;
                    double Sub(double[] z) { var v = (double[])current.Clone(); for (int i = 0; i < free.Length; i++) v[free[i]] = z[i]; return Criterion(v); }
                    var z0 = free.Select(i => current[i]).ToArray();
                    var g = Enumerable.Range(0, free.Length).Select(i => Richardson.Derivative(v => new[] { Sub(v) }, z0, i)[0]).ToArray();
                    var hm = Matrix<double>.Build.DenseOfArray(Richardson.Hessian(Sub, z0));
                    Vector<double> step;
                    try { step = hm.Cholesky().Solve(Vector<double>.Build.DenseOfArray(g)); }
                    catch (Exception e) when (e is ArgumentException or InvalidOperationException) { break; }
                    bool improved = false;
                    for (double s = 1; s > 1e-6; s /= 2)
                    {
                        var trial = (double[])current.Clone();
                        for (int i = 0; i < free.Length; i++) trial[free[i]] = Math.Max(0, current[free[i]] - s * step[i]);
                        double ft = Criterion(trial);
                        if (ft < fc) { current = trial; improved = fc - ft > 1e-15 * Math.Abs(fc); fc = ft; break; }
                    }
                    if (!improved || step.AbsoluteMaximum() < 1e-12) break;
                }
                return current;
            }
        }
    }

    /// <summary>
    /// Richardson-extrapolated central differences with numDeriv's defaults (4 halvings; relative step 1e-4 for a
    /// derivative and 0.1 for a Hessian, plus 1e-4 where |x| is near zero), the derivatives lmerTest's Satterthwaite
    /// method takes.
    /// </summary>
    internal static class Richardson
    {
        private const double RelativeStep = 1e-4, HessianRelativeStep = 0.1, AbsoluteStep = 1e-4, ZeroTolerance = 1.7818416954376e-5;
        private const int Levels = 4;

        private static double Step(double x) => Math.Abs(RelativeStep * x) + (Math.Abs(x) < ZeroTolerance ? AbsoluteStep : 0);

        /// <summary>∂f/∂x_k, elementwise for a vector-valued f.</summary>
        public static double[] Derivative(Func<double[], double[]> f, double[] x, int k)
        {
            double h0 = Step(x[k]);
            var table = new double[Levels][];
            for (int j = 0; j < Levels; j++)
            {
                double h = h0 / Math.Pow(2, j);
                var up = (double[])x.Clone(); up[k] += h;
                var down = (double[])x.Clone(); down[k] -= h;
                var fu = f(up); var fd = f(down);
                table[j] = fu.Zip(fd, (a, b) => (a - b) / (2 * h)).ToArray();
            }
            return Extrapolate(table);
        }

        /// <summary>
        /// The Hessian of a scalar f exactly as numDeriv's <c>hessian</c> (<c>genD</c>) computes it, because lmerTest's
        /// Satterthwaite df inherit its truncation error: relative step 0.1 (not the 1e-4 of the gradient), 4 halvings,
        /// diagonals from second differences, off-diagonals from (f(x+hᵢ+hⱼ) − 2f(x) + f(x−hᵢ−hⱼ) − Hᵢᵢhᵢ² − Hⱼⱼhⱼ²)/(2hᵢhⱼ)
        /// with the extrapolated diagonals, each Richardson-extrapolated.
        /// </summary>
        public static double[,] Hessian(Func<double[], double> f, double[] x)
        {
            int n = x.Length;
            double f0 = f(x);
            var h0 = x.Select(v => Math.Abs(HessianRelativeStep * v) + (Math.Abs(v) < ZeroTolerance ? AbsoluteStep : 0)).ToArray();
            var diagonal = new double[n];
            for (int i = 0; i < n; i++)
            {
                var table = new double[Levels][];
                double h = h0[i];
                for (int k = 0; k < Levels; k++)
                {
                    var up = (double[])x.Clone(); up[i] += h;
                    var down = (double[])x.Clone(); down[i] -= h;
                    table[k] = new[] { (f(up) - 2 * f0 + f(down)) / (h * h) };
                    h /= 2;
                }
                diagonal[i] = Extrapolate(table)[0];
            }
            var hessian = new double[n, n];
            for (int i = 0; i < n; i++)
            {
                hessian[i, i] = diagonal[i];
                for (int j = 0; j < i; j++)
                {
                    var table = new double[Levels][];
                    double hi = h0[i], hj = h0[j];
                    for (int k = 0; k < Levels; k++)
                    {
                        var up = (double[])x.Clone(); up[i] += hi; up[j] += hj;
                        var down = (double[])x.Clone(); down[i] -= hi; down[j] -= hj;
                        table[k] = new[] { (f(up) - 2 * f0 + f(down) - diagonal[i] * hi * hi - diagonal[j] * hj * hj) / (2 * hi * hj) };
                        hi /= 2; hj /= 2;
                    }
                    hessian[i, j] = hessian[j, i] = Extrapolate(table)[0];
                }
            }
            return hessian;
        }
        private static double[] Extrapolate(double[][] table)
        {
            var t = table.Select(r => (double[])r.Clone()).ToArray();
            for (int m = 1; m < t.Length; m++)
            {
                double factor = Math.Pow(4, m);
                for (int j = t.Length - 1; j >= m; j--)
                    for (int e = 0; e < t[j].Length; e++)
                        t[j][e] = (factor * t[j][e] - t[j - 1][e]) / (factor - 1);
            }
            return t[^1];
        }
    }
}
