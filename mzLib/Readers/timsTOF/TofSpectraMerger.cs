using Easy.Common.Extensions;
using MassSpectrometry;
using MzLibUtil;

namespace Readers
{
    public static class TofSpectraMerger
    {
        public static readonly double DefaultPpmTolerance = 10;

        #region IndexLevelOperations
        // The following methods are used to merge and collapse index arrays and intensity arrays
        // The timsTOF data format doesn't store m/z values directly, but rather indices in a lookup table where the mz values are stored 
        // Keeping these indices as ints allows for more efficient storage and processing of the data

        /// <summary>
        /// Merges two index and intensity arrays using a two-pointer technique.
        /// The merged arrays are sorted by index, ascending
        /// </summary>
        /// <param name="indexArray1">First index array.</param>
        /// <param name="indexArray2">Second index array.</param>
        /// <param name="intensityArray1">First intensity array.</param>
        /// <param name="intensityArray2">Second intensity array.</param>
        /// <returns>A tuple containing the merged indices and intensities.</returns>
        public static (uint[] Indices, int[] Intensities) TwoPointerMerge(uint[] indexArray1, uint[] indexArray2, int[] intensityArray1, int[] intensityArray2)
        {
            int p1 = 0;
            int p2 = 0;

            uint[] mergedIndices = new uint[indexArray1.Length + indexArray2.Length];
            int[] mergedIntensities = new int[intensityArray1.Length + intensityArray2.Length];

            while (p1 < indexArray1.Length || p2 < indexArray2.Length)
            {
                if (p1 == indexArray1.Length)
                {
                    while (p2 < indexArray2.Length)
                    {
                        mergedIndices[p1 + p2] = indexArray2[p2];
                        mergedIntensities[p1 + p2] = intensityArray2[p2];
                        p2++;
                    }
                }
                else if (p2 == indexArray2.Length)
                {
                    while (p1 < indexArray1.Length)
                    {
                        mergedIndices[p1 + p2] = indexArray1[p1];
                        mergedIntensities[p1 + p2] = intensityArray1[p1];
                        p1++;
                    }
                }
                else if (indexArray1[p1] < indexArray2[p2])
                {
                    mergedIndices[p1 + p2] = indexArray1[p1];
                    mergedIntensities[p1 + p2] = intensityArray1[p1];
                    p1++;
                }
                else
                {
                    mergedIndices[p1 + p2] = indexArray2[p2];
                    mergedIntensities[p1 + p2] = intensityArray2[p2];
                    p2++;
                }
            }

            return (mergedIndices, mergedIntensities);
        }

        /// <summary>
        /// Collapses the given index and intensity arrays. 
        /// Adjacent index values (and their corresponding intensity values) are merged. 
        /// The idea here is to centroid a spectrum
        /// </summary>
        /// <param name="indexArray">The index array to collapse.</param>
        /// <param name="intensityArray">The intensity array to collapse.</param>
        /// <returns>A tuple containing the collapsed indices and intensities.</returns>
        public static (uint[] Indices, int[] Intensities) CollapseArrays(uint[] indexArray, int[] intensityArray)
        {
            // Define lists to store the collapsed indices and intensities
            List<uint> collapsedIndices = new List<uint>(indexArray.Length);
            List<int> collapsedIntensities = new List<int>(intensityArray.Length);

            // Initialize pointers to the first two elements in the index array
            int p1 = 0;
            int p2 = 1;
            while (p1 < indexArray.Length)
            {
                uint currentIdx = indexArray[p1];

                // Find clusters of indices that are close together
                // increment pointer 2 until the cluster ends and we're further than 3 indices away
                while (p2 < indexArray.Length && (2 + currentIdx) >= indexArray[p2])
                {
                    p2++;
                }
                p2--; // Move the pointer back by one
                int medianPointer = (p1 + p2) / 2;
                // Use the median index in each cluster as the collapsed index
                collapsedIndices.Add(indexArray[medianPointer]);

                // Sum the intensities in each cluster to get the collapsed intensity
                int summedIntensity = 0;
                for (int i = p1; i <= p2; i++)
                {
                    summedIntensity += intensityArray[i];
                }
                collapsedIntensities.Add(summedIntensity);

                // Move the pointers forward
                p1 = p2 + 1;
                p2 = p1 + 1;
            }

            collapsedIndices.TrimExcess();
            collapsedIntensities.TrimExcess();

            return (collapsedIndices.ToArray(), collapsedIntensities.ToArray());
        }

        #endregion
        #region MzLevelOperations

        internal static MzSpectrum CreateFilteredSpectrum(IList<double> mzs, IList<int> intensities,
            FilteringParams filteringParams = null, int msnLevel = 1)
        {
            double[] mzsArray;
            if (mzs is double[])
                mzsArray = (double[])mzs;
            else
                mzsArray = mzs.ToArray();

            // Convert the intensities to an array
            double[] intensitiesArray = intensities.Select(intensity => (double)intensity).ToArray();

            if (mzsArray.Length != intensitiesArray.Length)
                throw new Exception("Collapsed m/z and intensity arrays are not the same length.");

            if (filteringParams != null
                && mzsArray.Length > 0
                && ((filteringParams.ApplyTrimmingToMs1 && msnLevel == 1)
                    || (filteringParams.ApplyTrimmingToMsMs && msnLevel > 1)))
            {
                WindowModeHelper.Run(ref intensitiesArray,
                    ref mzsArray, filteringParams,
                    mzsArray[0], mzsArray[^1]);
            }
            // TODO: This would be more performant if we kept the intensities as ints
            return new MzSpectrum(mzsArray, intensitiesArray, shouldCopy: false);
        }

        /// <summary>
        /// Merges multiple index and intensity arrays into an MS1 spectrum.
        /// This operation is somewhere between averaging and centroiding
        /// In the TimsTofFileReader, MS1 scans and MRM scans are kept as index arrays and intensity arrays.
        /// </summary>
        /// <param name="indexArrays">List of index arrays.</param>
        /// <param name="intensityArrays">List of intensity arrays.</param>
        /// <param name="proxyFactory">Frame proxy factory.</param>
        /// <param name="filteringParams">Filtering parameters (optional).</param>
        /// <param name="msnLevel">MSn level (default is 1). Used to determine filtering for spectrum </param>
        /// <returns>A merged MS1 spectrum.</returns>
        internal static MzSpectrum MergeArraysToSpectrum(
            List<uint[]> indexArrays, 
            List<int[]> intensityArrays, 
            FrameProxyFactory proxyFactory,
            FilteringParams filteringParams = null,
            int msnLevel = 1)
        {
            if (!indexArrays.IsNotNullOrEmpty() || intensityArrays == null || intensityArrays.Count() != indexArrays.Count())
                return null;

            // Merge all index arrays and intensity arrays into a single array
            uint[] combinedIndices = indexArrays[0];
            int[] combinedIntensities = intensityArrays[0];
            for (int i = 1; i < indexArrays.Count(); i++)
            {
                var mergeResults = TwoPointerMerge(combinedIndices, indexArrays[i], combinedIntensities, intensityArrays[i]);
                combinedIndices = mergeResults.Indices;
                combinedIntensities = mergeResults.Intensities;
            }

            // Collapse the combined arrays into a single array (centroiding, more or less)
            var centroidedResults = CollapseArrays(proxyFactory.ConvertIndicesToMz(combinedIndices), combinedIntensities);

            return CreateFilteredSpectrum(
                centroidedResults.Mzs,
                centroidedResults.Intensities,
                filteringParams,
                msnLevel: 1);
        }

        /// <summary>
        /// Sums a range of one frame's mobility scans into one spectrum, centroided by <see cref="CentroidAroundApexes"/>.
        /// </summary>
        /// <param name="scanStart">First mobility scan, zero-based</param>
        /// <param name="scanEnd">Last mobility scan, exclusive</param>
        /// <returns>The spectrum, or null if the scans hold no peaks</returns>
        internal static MzSpectrum MergeFrameScansToSpectrum(FrameProxy frame, int scanStart, int scanEnd, FrameProxyFactory proxyFactory,
            FilteringParams filteringParams = null, int msnLevel = 1)
        {
            var indexList = new List<uint>();
            var intensityList = new List<int>();
            for (int scan = scanStart; scan < scanEnd; scan++)
            {
                indexList.AddRange(frame.GetScanIndices(scan));
                intensityList.AddRange(frame.GetScanIntensities(scan));
            }
            if (indexList.Count == 0)
                return null;

            uint[] indices = indexList.ToArray();
            int[] intensities = intensityList.ToArray();
            Array.Sort(indices, intensities);

            var centroided = CentroidAroundApexes(indices, intensities, proxyFactory.MzLookupArray);
            return CreateFilteredSpectrum(centroided.Mzs, centroided.Intensities, filteringParams, msnLevel);
        }

        /// <summary>
        /// How many TOF indices on each side of an apex belong to its peak. An index is 5 to 8 ppm wide.
        /// </summary>
        internal const int ApexHalfWidth = 2;

        /// <summary>
        /// Centroids a dense spectrum: from the most intense index down, each index not yet taken becomes a peak together
        /// with its untaken neighbours within <see cref="ApexHalfWidth"/>. The m/z is the intensity-weighted mean.
        /// CollapseArrays joins every run of peaks less than 10 ppm apart, which suits the few scans of a DDA precursor. A
        /// whole diaPASEF frame fills most TOF indices, so there those runs join unrelated ions over hundreds of ppm.
        /// </summary>
        /// <param name="sortedIndices">TOF indices, ascending; an index may repeat</param>
        /// <param name="intensities">The intensity at each index</param>
        /// <param name="mzLookup">The m/z of each TOF index</param>
        internal static (double[] Mzs, int[] Intensities) CentroidAroundApexes(uint[] sortedIndices, int[] intensities, double[] mzLookup)
        {
            // Sum the repeats of each index
            var indices = new List<uint>();
            var summed = new List<int>();
            for (int i = 0; i < sortedIndices.Length; i++)
            {
                if (indices.Count > 0 && indices[^1] == sortedIndices[i])
                {
                    summed[^1] += intensities[i];
                }
                else
                {
                    indices.Add(sortedIndices[i]);
                    summed.Add(intensities[i]);
                }
            }

            // Most intense first; ties by index, so the result does not depend on the sort
            int[] byIntensity = Enumerable.Range(0, indices.Count).ToArray();
            Array.Sort(byIntensity, (a, b) => summed[a] != summed[b] ? summed[b].CompareTo(summed[a]) : a.CompareTo(b));

            var taken = new bool[indices.Count];
            var mzs = new List<double>();
            var peakIntensities = new List<int>();
            foreach (int apex in byIntensity)
            {
                if (taken[apex]) continue;

                int first = apex;
                while (first > 0 && !taken[first - 1] && indices[apex] - indices[first - 1] <= ApexHalfWidth) first--;
                int last = apex;
                while (last < indices.Count - 1 && !taken[last + 1] && indices[last + 1] - indices[apex] <= ApexHalfWidth) last++;

                int total = 0;
                double weightedMz = 0;
                for (int i = first; i <= last; i++)
                {
                    taken[i] = true;
                    total += summed[i];
                    weightedMz += summed[i] * mzLookup[indices[i]];
                }
                mzs.Add(weightedMz / total);
                peakIntensities.Add(total);
            }

            double[] mzArray = mzs.ToArray();
            int[] intensityArray = peakIntensities.ToArray();
            Array.Sort(mzArray, intensityArray);
            return (mzArray, intensityArray);
        }

        /// <summary>
        /// Merges multiple m/z and intensity arrays into an MS2 spectrum.
        /// This operation is somewhere between averaging and centroiding.
        /// In the TimsTofFileReader, MS2 component spectrum are stored as 
        /// double[] m/z arrays and int[] intensity arrays.
        /// Each component scan 
        /// </summary>
        /// <param name="mzArrays">List of m/z arrays.</param>
        /// <param name="intensityArrays">List of intensity arrays.</param>
        /// <param name="filteringParams">Filtering parameters (optional).</param>
        /// <param name="ppmTolerance">PPM tolerance value (default is -1).</param>
        /// <returns>A merged MS2 spectrum.</returns>
        internal static MzSpectrum MergeArraysToMs2Spectrum(
            List<double[]> mzArrays,
            List<int[]> intensityArrays,
            FilteringParams filteringParams = null,
            double ppmTolerance = -1)
        {
            if (!mzArrays.IsNotNullOrEmpty() || intensityArrays == null || intensityArrays.Count() != mzArrays.Count())
                return null;

            // Merge all index arrays and intensity arrays into a single array
            double[] combinedMzs = mzArrays[0];
            int[] combinedIntensities = intensityArrays[0];
            for (int i = 1; i < mzArrays.Count(); i++)
            {
                var mergeResults = TwoPointerMerge(combinedMzs, mzArrays[i], combinedIntensities, intensityArrays[i]);
                combinedMzs = mergeResults.Mzs;
                combinedIntensities = mergeResults.Intensities;
            }

            // Collapse the combined arrays into a single array (centroiding, more or less)
            var centroidedResults = CollapseArrays(combinedMzs, combinedIntensities, ppmTolerance);

            return CreateFilteredSpectrum(
                centroidedResults.Mzs,
                centroidedResults.Intensities,
                filteringParams,
                msnLevel: 2);
        }

        /// <summary>
        /// Merges two m/z and intensity arrays using a two-pointer technique.
        /// Used when merging component spectra into one MS2 spectrum
        /// </summary>
        /// <param name="mzArray1">First m/z array.</param>
        /// <param name="mzArray2">Second m/z array.</param>
        /// <param name="intensityArray1">First intensity array.</param>
        /// <param name="intensityArray2">Second intensity array.</param>
        /// <returns>A tuple containing the merged m/z values and intensities.</returns>
        public static (double[] Mzs, int[] Intensities) TwoPointerMerge(double[] mzArray1, double[] mzArray2, int[] intensityArray1, int[] intensityArray2)
        {
            int p1 = 0;
            int p2 = 0;

            double[] mergedMzs = new double[mzArray1.Length + mzArray2.Length];
            int[] mergedIntensities = new int[intensityArray1.Length + intensityArray2.Length];

            while (p1 < mzArray1.Length || p2 < mzArray2.Length)
            {
                if (p1 == mzArray1.Length)
                {
                    while (p2 < mzArray2.Length)
                    {
                        mergedMzs[p1 + p2] = mzArray2[p2];
                        mergedIntensities[p1 + p2] = intensityArray2[p2];
                        p2++;
                    }
                }
                else if (p2 == mzArray2.Length)
                {
                    while (p1 < mzArray1.Length)
                    {
                        mergedMzs[p1 + p2] = mzArray1[p1];
                        mergedIntensities[p1 + p2] = intensityArray1[p1];
                        p1++;
                    }
                }
                else if (mzArray1[p1] < mzArray2[p2])
                {
                    mergedMzs[p1 + p2] = mzArray1[p1];
                    mergedIntensities[p1 + p2] = intensityArray1[p1];
                    p1++;
                }
                else
                {
                    mergedMzs[p1 + p2] = mzArray2[p2];
                    mergedIntensities[p1 + p2] = intensityArray2[p2];
                    p2++;
                }
            }

            return (mergedMzs, mergedIntensities);
        }

        /// <summary>
        /// Collapses the given mz and intensity arrays. 
        /// mz values within ppmTolerance (and their corresponding intensity values) are merged. 
        /// The idea here is to centroid a spectrum
        /// </summary>
        /// <param name="mzArray">The mz array to collapse.</param>
        /// <param name="intensityArray">The intensity array to collapse.</param>
        /// /// <param name="ppmTolerance">PPM tolerance value (default is 10).</param>
        /// <returns>A tuple containing the collapsed mz and intensities.</returns>
        internal static (double[] Mzs, int[] Intensities) CollapseArrays(double[] mzArray, int[] intensityArray, double ppmTolerance = 10)
        {
            // Define lists to store the collapsed indices and intensities
            List<double> collapsedMzs = new();
            List<int> collapsedIntensities = new();

            PpmTolerance tol = new(ppmTolerance < 1 ? DefaultPpmTolerance : ppmTolerance);

            // Initialize pointers to the first two elements in the index array
            int p1 = 0;
            int p2 = 1;
            while (p1 < mzArray.Length)
            {
                double currentMz = mzArray[p1];
                double upperBoundMz = tol.GetMaximumValue(currentMz);

                // Find clusters of indices that are close together
                // increment pointer 2 until the cluster ends and we're further than 3 indices away
                while (p2 < mzArray.Length && upperBoundMz >= mzArray[p2])
                {
                    upperBoundMz = tol.GetMaximumValue(mzArray[p2]);
                    p2++;
                }
                p2--; // Move the pointer back by one

                if(p1 == p2)
                {
                    collapsedIntensities.Add(intensityArray[p1]);
                    collapsedMzs.Add(mzArray[p1]);
                }
                else
                {
                    // Calculate the summed intensity in the cluster
                    int summedIntensity = 0;
                    for (int i = p1; i <= p2; i++)
                    {
                        summedIntensity += intensityArray[i];
                    }
                    collapsedIntensities.Add(summedIntensity);

                    // weighted averaging to determine the collapsed m/z of the cluster
                    double collapsedMz = 0;
                    for (int i = p1; i <= p2; i++)
                    {
                        double weight = (double)intensityArray[i] / (double)summedIntensity;
                        collapsedMz += weight * mzArray[i];
                    }
                    collapsedMzs.Add(collapsedMz);
                }

                // Move the pointers forward
                p1 = p2 + 1;
                p2 = p1 + 1;
            }

            return (collapsedMzs.ToArray(), collapsedIntensities.ToArray());
        }

        /// <summary>
        /// Merges multiple index and intensity arrays into an m/z array.
        /// Used when building the component spectra for an MS2 scan
        /// </summary>
        /// <param name="indexArrays">List of index arrays.</param>
        /// <param name="intensityArrays">List of intensity arrays.</param>
        /// <param name="proxyFactory">Frame proxy factory.</param>
        /// <returns>A tuple containing the merged m/z values and intensities.</returns>
        internal static (double[] Mzs, int[] Intensities) MergeArraysToMzArray(List<uint[]> indexArrays, List<int[]> intensityArrays, FrameProxyFactory proxyFactory)
        {
            if (!indexArrays.IsNotNullOrEmpty() || intensityArrays == null || intensityArrays.Count() != indexArrays.Count())
                return (new double[0], new int[0]);

            // Merge all index arrays and intensity arrays into a single array
            uint[] combinedIndices = indexArrays[0];
            int[] combinedIntensities = intensityArrays[0];
            for (int i = 1; i < indexArrays.Count(); i++)
            {
                var mergeResults = TwoPointerMerge(combinedIndices, indexArrays[i], combinedIntensities, intensityArrays[i]);
                combinedIndices = mergeResults.Indices;
                combinedIntensities = mergeResults.Intensities;
            }
            double[] mzsArray = proxyFactory.ConvertIndicesToMz(combinedIndices);

            // Collapse the combined arrays into a single array (centroiding, more or less)
            return CollapseArrays(mzsArray, combinedIntensities);
        }

        #endregion

    }
}