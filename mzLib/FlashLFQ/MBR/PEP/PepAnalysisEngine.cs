using Microsoft.ML;
using Microsoft.ML.Data;
using Microsoft.ML.Trainers.FastTree;
using System;
using System.Collections.Concurrent;
using System.Collections.Generic;
using System.IO;
using System.Linq;
using System.Text;
using System.Threading.Tasks;
using Omics;
using System.Collections;
using System.Security.Policy;
using System.Text.RegularExpressions;
using System.Reflection;

namespace FlashLFQ.PEP
{
    public class PepAnalysisEngine
    {
        /// <summary> Rounds of training after the first. Each takes its positive examples from the round before </summary>
        private const int TrainingIterations = 3;

        /// <summary> The positive examples reach down to this q-value, the one MetaMorpheus keeps transfers at by default </summary>
        private const double TrainingQValueCutoff = 0.01;

        private const string TrainingFailed = "Posterior error probability analysis failed. This can occur for small data sets when some sample groups are missing positive or negative training examples.";

        private static int _randomSeed = 42;

        /// <summary>
        /// This method contains the hyper-parameters that will be used when training the machine learning model
        /// </summary>
        /// <returns> Options object to be passed in to the FastTree constructor </returns>
        public FastTreeBinaryTrainer.Options BGDTreeOptions =>
            new FastTreeBinaryTrainer.Options
            {
                NumberOfThreads = 1,
                NumberOfTrees = 100,
                MinimumExampleCountPerLeaf = 10,
                NumberOfLeaves = 20,
                LearningRate = 0.2,
                LabelColumnName = "Label",
                FeatureColumnName = "Features",
                Seed = _randomSeed,
                FeatureSelectionSeed = _randomSeed,
                RandomStart = false,
                UnbalancedSets = true
            };
        
        public List<MbrChromatographicPeak> Peaks { get;  }
        public string OutputFolder { get; set; }
        public int MaxThreads { get; set; }
        public double PepTrainingFraction { get; set; }

        public PepAnalysisEngine(List<MbrChromatographicPeak> peaks, string outputFolder, int maxThreads, double pepTrainingFraction = 0.25)
        {
            Peaks = peaks;
            OutputFolder = outputFolder;
            MaxThreads = maxThreads;
            PepTrainingFraction = pepTrainingFraction;
        }

        public string ComputePEPValuesForAllPeaks()
        {
            string[] trainingVariables = ChromatographicPeakData.trainingInfos["standard"];

            #region Construct Donor Groups
            // this is target peak not target peptide
            List<DonorGroup> donors= new();
            foreach(var donorGroup in Peaks
                .Where(peak => peak.DetectionType == DetectionType.MBR)
                .OrderByDescending(peak => peak.MbrScore)
                .GroupBy(peak => peak.Identifications.First())) //Group by donor peptide
            {
                var donorId = donorGroup.Key;
                var targetAcceptors = donorGroup.Where(peak => !peak.RandomRt).ToList();
                var decoyAcceptors = donorGroup.Where(peak => peak.RandomRt).ToList();
                donors.Add(new DonorGroup(donorId, targetAcceptors, decoyAcceptors));
            }

            // Fix the order
            donors = OrderDonorGroups(donors);

            MLContext mlContext = new MLContext(_randomSeed);
            //the number of groups used for cross-validation is hard-coded at three. Do not change this number without changing other areas of effected code.
            const int numGroups = 3;

            List<int>[] donorGroupIndices = GetDonorGroupIndices(donors, numGroups);
            if (donorGroupIndices.Any(group => group.Count == 0)) // only possible with a handful of donor peptides
            {
                return TrainingFailed;
            }

            #endregion

            #region Create Groups and Model
            IEnumerable<ChromatographicPeakData>[] ChromatographicPeakDataGroups = new IEnumerable<ChromatographicPeakData>[numGroups];
            for (int i = 0; i < numGroups; i++)
            {
                ChromatographicPeakDataGroups[i] = CreateChromatographicPeakData(donors, donorGroupIndices[i], MaxThreads);

                if (!ChromatographicPeakDataGroups[i].Any(p => p.Label == true) 
                    || !ChromatographicPeakDataGroups[i].Any(p => p.Label == false))
                {
                    return TrainingFailed;
                }
            }

            TransformerChain<BinaryPredictionTransformer<Microsoft.ML.Calibrators.CalibratedModelParametersBase<Microsoft.ML.Trainers.FastTree.FastTreeBinaryModelParameters, Microsoft.ML.Calibrators.PlattCalibrator>>>[] trainedModels 
                = new TransformerChain<BinaryPredictionTransformer<Microsoft.ML.Calibrators.CalibratedModelParametersBase<Microsoft.ML.Trainers.FastTree.FastTreeBinaryModelParameters, Microsoft.ML.Calibrators.PlattCalibrator>>>[numGroups];

            var trainer = mlContext.BinaryClassification.Trainers.FastTree(BGDTreeOptions);
            var pipeline = mlContext.Transforms.Concatenate("Features", trainingVariables)
                .Append(trainer);

            List<CalibratedBinaryClassificationMetrics> allMetrics = new List<CalibratedBinaryClassificationMetrics>();

            #endregion

            #region Training and Cross Validation First iteration

            for (int groupIndexNumber = 0; groupIndexNumber < numGroups; groupIndexNumber++)
            {

                List<int> allGroupIndexes = Enumerable.Range(0, numGroups).ToList();
                allGroupIndexes.RemoveAt(groupIndexNumber);

                //concat doesn't work in a loop, therefore I had to hard code the concat to group 3 out of 4 lists. if the const int numGroups value is changed, then the concat has to be changed accordingly.
                IDataView dataView = mlContext.Data.LoadFromEnumerable(
                    ChromatographicPeakDataGroups[allGroupIndexes[0]]
                    .Concat(ChromatographicPeakDataGroups[allGroupIndexes[1]]));

                trainedModels[groupIndexNumber] = pipeline.Fit(dataView);
                var myPredictions = trainedModels[groupIndexNumber].Transform(mlContext.Data.LoadFromEnumerable(ChromatographicPeakDataGroups[groupIndexNumber]));
                CalibratedBinaryClassificationMetrics metrics = mlContext.BinaryClassification.Evaluate(data: myPredictions, labelColumnName: "Label", scoreColumnName: "Score");

                //Parallel operation of the following code requires the method to be stored and then read, once for each thread
                //if not output directory is specified, the model cannot be stored, and we must force single-threaded operation
                if (OutputFolder != null)
                {
                    mlContext.Model.Save(trainedModels[groupIndexNumber], dataView.Schema, Path.Combine(OutputFolder, "model.zip"));
                }

                Compute_PEP_For_All_Peaks(donors, donorGroupIndices[groupIndexNumber], mlContext, trainedModels[groupIndexNumber], OutputFolder, MaxThreads);

                allMetrics.Add(metrics);
            }

            #endregion
            #region Iterative Training

            for(int trainingIteration = 0; trainingIteration < TrainingIterations; trainingIteration++)
            {
                ChromatographicPeakDataGroups = new IEnumerable<ChromatographicPeakData>[numGroups];
                for (int i = 0; i < numGroups; i++)
                {
                    ChromatographicPeakDataGroups[i] = CreateChromatographicPeakDataIteration(donors, donorGroupIndices[i], MaxThreads);

                    if (!ChromatographicPeakDataGroups[i].Any(p => p.Label == true)
                        || !ChromatographicPeakDataGroups[i].Any(p => p.Label == false))
                    {
                        return TrainingFailed;
                    }
                }

                for (int groupIndexNumber = 0; groupIndexNumber < numGroups; groupIndexNumber++)
                {
                    List<int> allGroupIndexes = Enumerable.Range(0, numGroups).ToList();
                    allGroupIndexes.RemoveAt(groupIndexNumber);

                    IDataView dataView = mlContext.Data.LoadFromEnumerable(
                        ChromatographicPeakDataGroups[allGroupIndexes[0]]
                        .Concat(ChromatographicPeakDataGroups[allGroupIndexes[1]]));

                    trainedModels[groupIndexNumber] = pipeline.Fit(dataView);
                    var myPredictions = trainedModels[groupIndexNumber].Transform(mlContext.Data.LoadFromEnumerable(ChromatographicPeakDataGroups[groupIndexNumber]));
                    CalibratedBinaryClassificationMetrics metrics = mlContext.BinaryClassification.Evaluate(data: myPredictions, labelColumnName: "Label", scoreColumnName: "Score");

                    //Parallel operation of the following code requires the method to be stored and then read, once for each thread
                    //if not output directory is specified, the model cannot be stored, and we must force single-threaded operation
                    if (OutputFolder != null)
                    {
                        mlContext.Model.Save(trainedModels[groupIndexNumber], dataView.Schema, Path.Combine(OutputFolder, "model.zip"));
                    }

                    Compute_PEP_For_All_Peaks(donors, donorGroupIndices[groupIndexNumber], mlContext, trainedModels[groupIndexNumber], OutputFolder, MaxThreads);

                    allMetrics.Add(metrics);
                }
            }
            #endregion

            return AggregateMetricsForOutput(allMetrics);
        }

        public static List<DonorGroup> OrderDonorGroups(List<DonorGroup> donors)
        {
            return donors.OrderByDescending(donor => donor.TargetAcceptors.Count)
                .ThenByDescending(donor => donor.DecoyAcceptors.Count)
                .ThenByDescending(donor => donor.BestTargetMbrScore)
                .ToList();
        }

        /// <summary>
        /// Deals the donors into the groups used for cross-validation. A donor's group depends on its peptide's sequence and on
        /// nothing else, so one donor more or less leaves every other donor where it was, and a peptide is never scored by a model
        /// that was trained on it.
        /// </summary>
        public static List<int>[] GetDonorGroupIndices(List<DonorGroup> donors, int numGroups)
        {
            List<int>[] groupsOfIndices = Enumerable.Range(0, numGroups).Select(_ => new List<int>()).ToArray();
            for (int i = 0; i < donors.Count; i++)
            {
                groupsOfIndices[StableHash(donors[i].DonorId.ModifiedSequence) % (uint)numGroups].Add(i);
            }
            return groupsOfIndices;
        }

        /// <summary> FNV-1a with a final mix. string.GetHashCode differs from one process to the next, so it cannot be used here </summary>
        private static uint StableHash(string sequence)
        {
            uint hash = 2166136261;
            foreach (char c in sequence)
            {
                hash = unchecked((hash ^ c) * 16777619);
            }
            hash ^= hash >> 16;
            hash = unchecked(hash * 0x85ebca6b);
            return hash ^ (hash >> 13);
        }

        /// <summary>
        /// Creates chromatographic peak data that will be used to train the machine learning model
        /// Classifies peaks as positive or negative training examples
        /// Positive training examples are the best PepTrainingFraction (a quarter) of peaks by MBR score,
        /// Negative training examples are peaks with random retention times
        /// </summary>
        /// <param name="donors">The list of donor groups.</param>
        /// <param name="donorIndices">The list of donor indices.</param>
        /// <param name="maxThreads">The maximum number of threads.</param>
        /// <returns>The enumerable of chromatographic peak data.</returns>
        public IEnumerable<ChromatographicPeakData> CreateChromatographicPeakData(List<DonorGroup> donors, List<int> donorIndices, int maxThreads)
        {
            List<double> pipScores = new();
            foreach(int i in donorIndices)
            {
                pipScores.AddRange(donors[i].Select(peak => peak.MbrScore));
            }
            pipScores.Sort((a, b) => b.CompareTo(a)); // This is a descending sort
            double groupSpecificPipScoreCutoff = pipScores[(int)Math.Floor(pipScores.Count * PepTrainingFraction)];

            // One slot per donor, filled in place, then flattened in donor order. Appending each thread's
            // chunk under a lock instead made the row order depend on which chunk finished first, and the
            // trainer is sensitive to row order: FastTree runs single-threaded from a fixed seed, but the
            // order rows arrive in changes its binning and split choices, so the model - and every PEP it
            // predicts - differed between runs. Those PEPs order the target-decoy walk that assigns
            // MbrQValue, and the peptide roll-up keeps an MBR peak only while its q-value is under the
            // threshold, so a peptide whose only peak is an MBR transfer flipped between its real intensity
            // and zero from one run to the next.
            List<ChromatographicPeakData>[] rowsByDonor = new List<ChromatographicPeakData>[donorIndices.Count];

            Parallel.ForEach(Partitioner.Create(0, donorIndices.Count),
                new ParallelOptions { MaxDegreeOfParallelism = maxThreads },
                (range, loopState) =>
                {
                    for (int i = range.Item1; i < range.Item2; i++)
                    {
                        List<ChromatographicPeakData> rowsForThisDonor = new();
                        var donor = donors[donorIndices[i]];
                        foreach (var peak in donor)
                        {
                            if (peak.RandomRt)
                            {
                                rowsForThisDonor.Add(CreateOneChromatographicPeakDataEntry(peak, label: false));
                            }
                            else if (!peak.RandomRt & peak.MbrScore >= groupSpecificPipScoreCutoff)
                            {
                                rowsForThisDonor.Add(CreateOneChromatographicPeakDataEntry(peak, label: true));
                            }
                        }
                        rowsByDonor[i] = rowsForThisDonor;
                    }
                });

            return rowsByDonor.Where(rows => rows != null).SelectMany(rows => rows).ToArray();
        }

        /// <summary>
        /// Creates chromatographic peak data, but uses the PEP values of the round before to select the positive training examples:
        /// every transfer that passes the q-value cutoff. The model has to be trained on the transfers near the cutoff to rank them;
        /// trained on the best quarter alone, it gave those near the cutoff PEPs of 0.998 to 0.999, in an order that any small
        /// change of the input reshuffled.
        /// </summary>
        /// <param name="donors">The list of donor groups.</param>
        /// <param name="donorIndices">The list of donor indices.</param>
        /// <param name="maxThreads">The maximum number of threads.</param>
        /// <returns>The enumerable of chromatographic peak data.</returns>
        public IEnumerable<ChromatographicPeakData> CreateChromatographicPeakDataIteration(List<DonorGroup> donors, List<int> donorIndices, int maxThreads)
        {
            double groupSpecificPepCutoff = GetPepCutoff(donorIndices.SelectMany(i => donors[i]).ToList(), PepTrainingFraction);

            // Filled in place and flattened in donor order, for the reason given in
            // CreateChromatographicPeakData. This builder feeds every iterative training round, so an
            // order that varied here reached the trainer once per round.
            List<ChromatographicPeakData>[] rowsByDonor = new List<ChromatographicPeakData>[donorIndices.Count];

            Parallel.ForEach(Partitioner.Create(0, donorIndices.Count),
                new ParallelOptions { MaxDegreeOfParallelism = maxThreads },
                (range, loopState) =>
                {
                    for (int i = range.Item1; i < range.Item2; i++)
                    {
                        List<ChromatographicPeakData> rowsForThisDonor = new();
                        var donor = donors[donorIndices[i]];
                        foreach (var peak in donor)
                        {
                            if (peak.RandomRt)
                            {
                                rowsForThisDonor.Add(CreateOneChromatographicPeakDataEntry(peak, label: false));
                            }
                            else if (!peak.RandomRt & peak.MbrPep <= groupSpecificPepCutoff)
                            {
                                rowsForThisDonor.Add(CreateOneChromatographicPeakDataEntry(peak, label: true));
                            }
                        }
                        rowsByDonor[i] = rowsForThisDonor;
                    }
                });

            return rowsByDonor.Where(rows => rows != null).SelectMany(rows => rows).ToArray();
        }

        /// <summary>
        /// The highest PEP at which the peaks, taken from the best PEP down, still pass the q-value cutoff. The q-value is
        /// (1 + random-time peaks) / peaks. Where none passes (fewer than 100 peaks, for one), the best fallbackFraction is taken.
        /// </summary>
        public static double GetPepCutoff(List<MbrChromatographicPeak> peaks, double fallbackFraction)
        {
            List<MbrChromatographicPeak> sorted = peaks.OrderBy(peak => peak.MbrPep ?? 1).ToList();
            int randomPeaks = 0;
            int lastPassing = -1;
            for (int i = 0; i < sorted.Count; i++)
            {
                if (sorted[i].RandomRt)
                {
                    randomPeaks++;
                }
                if ((1.0 + randomPeaks) / (i + 1) <= TrainingQValueCutoff)
                {
                    lastPassing = i;
                }
            }
            int cutoffIndex = lastPassing >= 0 ? lastPassing : (int)Math.Floor(sorted.Count * fallbackFraction);
            return sorted[cutoffIndex].MbrPep ?? 1;
        }

        public static void Compute_PEP_For_All_Peaks(
            List<DonorGroup> donors,
            List<int> donorIndices,
            MLContext mLContext,
            TransformerChain<BinaryPredictionTransformer<Microsoft.ML.Calibrators.CalibratedModelParametersBase<Microsoft.ML.Trainers.FastTree.FastTreeBinaryModelParameters, Microsoft.ML.Calibrators.PlattCalibrator>>> trainedModel,
            string outputFolder, int maxThreads)
        {
            object lockObject = new object();

            //the trained model is not threadsafe. Therefore, to use the same model for each thread saved the model to disk. Then each thread reads its own copy of the model back from disk.
            //If there is no output folder specified, then this can't happen. We set maxthreads eqaul to one and use the model that gets passed into the method.
            if (String.IsNullOrEmpty(outputFolder))
            {
                maxThreads = 1;
            }

            Parallel.ForEach(Partitioner.Create(0, donorIndices.Count),
                new ParallelOptions { MaxDegreeOfParallelism = maxThreads },
                (range, loopState) =>
                {

                    ITransformer threadSpecificTrainedModel;
                    if (maxThreads == 1)
                    {
                        threadSpecificTrainedModel = trainedModel;
                    }
                    else
                    {
                        threadSpecificTrainedModel = mLContext.Model.Load(Path.Combine(outputFolder, "model.zip"), out DataViewSchema savedModelSchema);
                    }

                    // one prediction engine per thread, because the prediction engine is not thread-safe
                    var threadPredictionEngine = mLContext.Model.CreatePredictionEngine<ChromatographicPeakData, TruePositivePrediction>(threadSpecificTrainedModel);

                    for (int i = range.Item1; i < range.Item2; i++)
                    {
                        DonorGroup donor = donors[donorIndices[i]];

                        foreach(MbrChromatographicPeak peak in donor)
                        {
                            ChromatographicPeakData pd = CreateOneChromatographicPeakDataEntry(peak, label: !peak.RandomRt);
                            var pepValuePrediction = threadPredictionEngine.Predict(pd);
                            peak.MbrPep = 1 - pepValuePrediction.Probability;
                        }
                    }
                });
        }

        public static string AggregateMetricsForOutput(List<CalibratedBinaryClassificationMetrics> allMetrics)
        {
            List<double> accuracy = allMetrics.Select(m => m.Accuracy).ToList();
            List<double> areaUnderRocCurve = allMetrics.Select(m => m.AreaUnderRocCurve).ToList();
            List<double> areaUnderPrecisionRecallCurve = allMetrics.Select(m => m.AreaUnderPrecisionRecallCurve).ToList();
            List<double> F1Score = allMetrics.Select(m => m.F1Score).ToList();
            List<double> logLoss = allMetrics.Select(m => m.LogLoss).ToList();
            List<double> logLossReduction = allMetrics.Select(m => m.LogLossReduction).ToList();
            List<double> positivePrecision = allMetrics.Select(m => m.PositivePrecision).ToList();
            List<double> positiveRecall = allMetrics.Select(m => m.PositiveRecall).ToList();
            List<double> negativePrecision = allMetrics.Select(m => m.NegativePrecision).ToList();
            List<double> negativeRecall = allMetrics.Select(m => m.NegativeRecall).ToList();

            // log-loss can stochastically take on a value of infinity.
            // correspondingly, log-loss reduction can be negative infinity.
            // when this happens for one or more of the metrics, it can lead to uninformative numbers.
            // so, unless they are all infinite, we remove them from the average. If they are all infinite, we report that.

            logLoss.RemoveAll(x => x == Double.PositiveInfinity);
            logLossReduction.RemoveAll(x => x == Double.NegativeInfinity);

            double logLossAverage = Double.PositiveInfinity;
            double logLossReductionAverage = Double.NegativeInfinity;

            if ((logLoss != null) && (logLoss.Any()))
            {
                logLossAverage = logLoss.Average();
            }

            if ((logLossReduction != null) && (logLossReduction.Any()))
            {
                logLossReductionAverage = logLossReduction.Average();
            }

            StringBuilder s = new StringBuilder();
            s.AppendLine();
            s.AppendLine("************************************************************");
            s.AppendLine("*       Metrics for Determination of PEP Using Binary Classification      ");
            s.AppendLine("*-----------------------------------------------------------");
            s.AppendLine("*       Accuracy:  " + accuracy.Average().ToString());
            s.AppendLine("*       Area Under Curve:  " + areaUnderRocCurve.Average().ToString());
            s.AppendLine("*       Area under Precision recall Curve:  " + areaUnderPrecisionRecallCurve.Average().ToString());
            s.AppendLine("*       F1Score:  " + F1Score.Average().ToString());
            s.AppendLine("*       LogLoss:  " + logLossAverage.ToString());
            s.AppendLine("*       LogLossReduction:  " + logLossReductionAverage.ToString());
            s.AppendLine("*       PositivePrecision:  " + positivePrecision.Average().ToString());
            s.AppendLine("*       PositiveRecall:  " + positiveRecall.Average().ToString());
            s.AppendLine("*       NegativePrecision:  " + negativePrecision.Average().ToString());
            s.AppendLine("*       NegativeRecall:  " + negativeRecall.Average().ToString());
            s.AppendLine("************************************************************");
            return s.ToString();
        }

        public static ChromatographicPeakData CreateOneChromatographicPeakDataEntry(MbrChromatographicPeak peak,bool label)
        {

            peak.PepPeakData = new ChromatographicPeakData
            {
                PpmErrorScore = (float)peak.PpmScore,
                IntensityScore = (float)peak.IntensityScore,
                RtScore = (float)peak.RtScore,
                ScanCountScore = (float)peak.ScanCountScore,
                IsotopicDistributionScore = (float)peak.IsotopicDistributionScore,

                PpmErrorRaw = (float)Math.Abs(peak.MassError),
                IntensityRaw = (float)Math.Log2(peak.Intensity),
                RtPredictionErrorRaw = (float)Math.Abs(peak.RtPredictionError),
                ScanCountRaw = (float)peak.IsotopicEnvelopes.Count,
                IsotopicPearsonCorrelation = (float)(peak.IsotopicPearsonCorrelation),

                Label = label,

            };

            return peak.PepPeakData;
        }
    }
}