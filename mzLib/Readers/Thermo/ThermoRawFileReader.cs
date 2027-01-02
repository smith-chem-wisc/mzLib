using Easy.Common.Extensions;
using MassSpectrometry;
using MzLibUtil;
using System.Collections.Concurrent;
using System.Globalization;
using System.Security.Cryptography;
using ThermoFisher.CommonCore.Data.Business;
using ThermoFisher.CommonCore.Data.FilterEnums;
using ThermoFisher.CommonCore.Data.Interfaces;
using ThermoFisher.CommonCore.RawFileReader;

// old namespace to ensure backwards compatibility
namespace IO.ThermoRawFileReader
{
    public class ThermoRawFileReader : Readers.ThermoRawFileReader
    {
        public ThermoRawFileReader(string path) : base(path) { }
    }

    public class ThermoRawFileReaderLicence : Readers.ThermoRawFileReaderLicence
    {

    }
}

// This .cs file uses:
// RawFileReader reading tool. Copyright © 2016 by Thermo Fisher Scientific, Inc. All rights reserved.
// See the full Software Licence Agreement for detailed requirements for use.
namespace Readers
{
    // I think that ThermoRawFileReader should be used to store the data from the files, 
    // but the actual implementation details should be completely hidden. 
    public class ThermoRawFileReader : MsDataFile
    {
        private IRawDataPlus? dynamicConnection;
        private int[] MsOrdersByScan;
        public ThermoRawFileReader(string path) : base(path) { }

        public override MsDataFile LoadAllStaticData(FilteringParams filteringParams = null, int maxThreads = 1)
        {
            if (!File.Exists(FilePath))
            {
                throw new FileNotFoundException();
            }

            // I don't know why this line needs to be here, but it does...
            var temp = RawFileReaderAdapter.FileFactory(FilePath);

            // GetSourceFile computes a SHA-1 over the entire raw file, which is roughly half of the total load
            // time and does not touch the Thermo reader. It is started below - after the file has been validated
            // - so that it overlaps the scan reading: one thread reads the scans, one thread hashes the file.
            // It runs on a dedicated long-running thread rather than a pooled one (Task.Run) so the blocking
            // join at the end cannot starve the thread pool when LoadAllStaticData is itself invoked from a
            // parallel loop over files.
            Task<SourceFile> sourceFileTask = null;

            try
            {
                using (var threadManager = RawFileReaderFactory.CreateThreadManager(FilePath))
                {
                    var rawFileAccessor = threadManager.CreateThreadAccessor();

                    ThrowIfNotReadable(rawFileAccessor.IsError, rawFileAccessor.IsOpen, rawFileAccessor.InAcquisition);

                    // Start hashing only now that the file is known to be readable and not mid-acquisition.
                    // Hashing before these guards would checksum a file we are about to refuse - and for an
                    // in-acquisition file, a checksum of a target that is still being written.
                    sourceFileTask = Task.Factory.StartNew(GetSourceFile, CancellationToken.None,
                        TaskCreationOptions.LongRunning, TaskScheduler.Default);

                    rawFileAccessor.SelectInstrument(Device.MS, 1);
                    var msDataScans = new MsDataScan[rawFileAccessor.RunHeaderEx.LastSpectrum];

                    // Read the scans on a single accessor. The Thermo reader serializes internally, so once the
                    // SHA-1 above is overlapped, spreading the scan reads across more threads only adds contention
                    // and is no faster than reading sequentially (benchmarked - see BenchmarkFileReading). The
                    // maxThreads parameter is retained for API compatibility with the MsDataFile signature.
                    for (int s = 0; s < msDataScans.Length; s++)
                    {
                        msDataScans[s] = GetOneBasedScan(rawFileAccessor, filteringParams, s + 1);
                    }

                    rawFileAccessor.Dispose();
                    MasterScanRepair.Repair(msDataScans);
                    Scans = msDataScans;
                }

                SourceFile = sourceFileTask.GetAwaiter().GetResult();
            }
            finally
            {
                // If we are leaving via an exception (e.g. a scan failed to read), the hash may still be running
                // on its dedicated thread, holding an open read handle that would block the caller from
                // retrying/deleting/moving the file, and any exception it raised would go unobserved. Join it
                // here and swallow its exception so it cannot mask the original failure.
                if (sourceFileTask != null)
                {
                    try { sourceFileTask.GetAwaiter().GetResult(); }
                    catch { /* observed; the original exception from the try block propagates */ }
                }

                temp.Dispose();
            }

            return this;
        }

        /// <summary>
        /// Refuses a raw file whose accessor is not in a state we can read from, in the order the
        /// states are meaningful: an outright open failure first, then a handle that never opened,
        /// then a file that is still being written by the instrument.
        /// </summary>
        /// <remarks>
        /// Takes the three accessor flags as primitives rather than the <c>IRawDataPlus</c> itself so
        /// the guard can be exercised directly by unit tests - these states cannot be provoked through
        /// Thermo's static <c>RawFileReaderFactory</c>, and the Test project deliberately carries no
        /// reference to any ThermoFisher assembly.
        /// </remarks>
        /// <exception cref="MzLibException">The file cannot be read.</exception>
        internal static void ThrowIfNotReadable(bool isError, bool isOpen, bool inAcquisition)
        {
            if (isError)
            {
                throw new MzLibException("Error opening RAW file!");
            }

            if (!isOpen)
            {
                throw new MzLibException("Unable to access RAW file!");
            }

            if (inAcquisition)
            {
                throw new MzLibException("RAW file still being acquired!");
            }
        }

        public override SourceFile GetSourceFile()
        {
            string sendCheckSum = GetSha1Checksum(FilePath);

            var (instrumentModel, serialNumber, acquisitionStartTime) = GetInstrumentMetadata();

            SourceFile sourceFile = new SourceFile(
                @"Thermo nativeID format",
                @"Thermo RAW format",
                sendCheckSum,
                @"SHA-1",
                FilePath,
                Path.GetFileNameWithoutExtension(FilePath))
            {
                InstrumentModel = instrumentModel,
                InstrumentSerialNumber = serialNumber,
                AcquisitionStartTime = acquisitionStartTime
            };

            return sourceFile;
        }

        /// <summary>
        /// The file a checksum was computed for, as far as the file system can tell without reading it: a
        /// file at the same full path, with the same length and the same last-write time, is taken to hold
        /// the same bytes.
        /// </summary>
        internal readonly record struct RawFileIdentity(string FullPath, long Length, DateTime LastWriteTimeUtc);

        /// <summary>
        /// SHA-1 checksums already computed in this process. A raw file is loaded several times in one
        /// MetaMorpheus run - by each task that reads it, a second time by calibration, again by FlashLFQ to
        /// index its peaks - and every load used to hash all of it again: about 1.4 s a GB, and 1.9 GB
        /// top-down files were hashed three times each. The hash is the same every time the bytes are, so it
        /// is computed once per file. Lazy, so loads of one file that overlap hash it once between them.
        /// </summary>
        private static readonly ConcurrentDictionary<RawFileIdentity, Lazy<string>> Sha1ChecksumByFile = new();

        /// <summary>
        /// The SHA-1 of the whole file at <paramref name="filePath"/>, as upper-case hex, computed once per
        /// file per process. A file whose length or last-write time has changed since is hashed again, under
        /// a new key. A failed hash is not kept, so the next call tries again.
        /// </summary>
        internal static string GetSha1Checksum(string filePath)
        {
            var file = new FileInfo(filePath);
            var key = new RawFileIdentity(file.FullName, file.Length, file.LastWriteTimeUtc);
            Lazy<string> checksum = Sha1ChecksumByFile.GetOrAdd(key,
                _ => new Lazy<string>(() => ComputeSha1Checksum(filePath), LazyThreadSafetyMode.ExecutionAndPublication));

            try
            {
                return checksum.Value;
            }
            catch
            {
                Sha1ChecksumByFile.TryRemove(new KeyValuePair<RawFileIdentity, Lazy<string>>(key, checksum));
                throw;
            }
        }

        /// <summary>
        /// The SHA-1 of every byte of the file, as upper-case hex - the same string the reader always wrote
        /// (BitConverter.ToString without the dashes). Read in 1 MB blocks rather than the 4 KB a default
        /// FileStream uses, which made a 1.9 GB hash take 3.4-4.2 s instead of 2.7 s; the bytes hashed, and
        /// so the digest, are the same.
        /// </summary>
        internal static string ComputeSha1Checksum(string filePath)
        {
            using var stream = new FileStream(filePath, FileMode.Open, FileAccess.Read, FileShare.Read,
                1 << 20, FileOptions.SequentialScan);
            return Convert.ToHexString(SHA1.HashData(stream));
        }

        /// <summary>
        /// The run-level metadata a RAW file records, read on one connection: the instrument model,
        /// the instrument serial number, and the file's creation date, which is when acquisition
        /// started.
        ///
        /// The model comes back as a NAME-only CvParam (e.g. NT=Orbitrap Fusion Lumos with an empty
        /// accession). Unlike mzML -- which stores the instrument as an already-accessioned PSI-MS
        /// cvParam -- a RAW file records only free text, so no accession can be produced here without
        /// a controlled-vocabulary lookup. Doing that lookup is a separate concern from reading the
        /// file, and forcing it here would put an ontology dependency into the raw reader. Callers
        /// that need the accession resolve the name themselves; the empty Accession is the signal
        /// that they must, and is documented on <see cref="SourceFile.InstrumentModel"/>.
        ///
        /// Every value is null rather than an exception when it cannot be read: this is metadata,
        /// and failing to obtain it must not stop a file being opened. The creation date is read
        /// separately so that a file whose header cannot be read still reports its instrument.
        /// </summary>
        private (CvParam? Model, string? SerialNumber, DateTime? AcquisitionStartTime) GetInstrumentMetadata()
        {
            try
            {
                using var connection = RawFileReaderAdapter.FileFactory(FilePath);
                if (connection == null || !connection.IsOpen || connection.IsError)
                    return (null, null, null);

                DateTime? created = null;
                try
                {
                    created = connection.FileHeader?.CreationDate;
                }
                catch (Exception)
                {
                    // The header is metadata too; losing it must not lose the instrument.
                }

                connection.SelectInstrument(Device.MS, 1);
                var instrument = connection.GetInstrumentData();

                return (BuildInstrumentModel(instrument?.Model, instrument?.Name),
                    BuildSerialNumber(instrument?.SerialNumber),
                    BuildAcquisitionStartTime(created));
            }
            catch (Exception)
            {
                return (null, null, null);
            }
        }

        /// <summary>
        /// Which of the two names a RAW file records is the instrument, as a name-only CvParam.
        /// Model is the specific instrument ("Orbitrap Fusion Lumos"); Name is often just the
        /// generic device family ("MS"), so Model is preferred and Name is the fallback. Null when
        /// the file names no instrument at all -- an empty CvParam would claim to have read one.
        ///
        /// Internal rather than private so this choice can be driven directly: every committed
        /// .raw fixture populates Model, so through a file the fallback is unreachable. The
        /// parameters are strings rather than IInstrumentData deliberately -- the Test project has
        /// no ThermoFisher reference and reads the vendor version off the deployed file instead
        /// (see TestRawFileReaderVersionCompat), which a vendor-typed seam would break.
        /// </summary>
        internal static CvParam BuildInstrumentModel(string model, string name)
        {
            if (string.IsNullOrWhiteSpace(model))
                model = name;

            // Empty Accession: a RAW file records no CV term, only the name. See the remarks above.
            return string.IsNullOrWhiteSpace(model) ? null : new CvParam("MS", "", model.Trim(), "");
        }

        /// <summary>
        /// The serial number a RAW file records, trimmed, or null when it records none. Internal and
        /// string-typed for the same reason as <see cref="BuildInstrumentModel"/>.
        /// </summary>
        internal static string? BuildSerialNumber(string? serialNumber) =>
            string.IsNullOrWhiteSpace(serialNumber) ? null : serialNumber.Trim();

        /// <summary>
        /// The acquisition start time from a RAW file's creation date, as a wall-clock time with
        /// <see cref="DateTimeKind.Unspecified"/>, or null when the file records none.
        ///
        /// The Thermo library returns the value with Kind Utc, but it is the acquisition computer's
        /// LOCAL time: for both committed .raw fixtures that have a ProteoWizard mzML beside them
        /// (sliced_ethcd, sliced-raw), the value read here is exactly five hours earlier than the
        /// mzML's startTimeStamp, which is US Central daylight time. ProteoWizard converts assuming
        /// the converting machine's time zone. The RAW file does not record the offset, so the
        /// instant is unknown and the Kind is cleared rather than trusted. Internal and primitive-
        /// typed for the same reason as <see cref="BuildInstrumentModel"/>.
        /// </summary>
        internal static DateTime? BuildAcquisitionStartTime(DateTime? created) =>
            created is { } value && value != default
                ? DateTime.SpecifyKind(value, DateTimeKind.Unspecified)
                : null;

        /// <summary>
        /// Initiates a dynamic connection with a Thermo .raw file. Data can be "streamed" instead of loaded all at once. Use 
        /// GetOneBasedScanFromDynamicConnection to get data from a particular scan. Use CloseDynamicConnection to close the 
        /// dynamic connection after all desired data has been retrieved from the dynamic connection.
        /// </summary>
        public override void InitiateDynamicConnection()
        {
            if (!File.Exists(FilePath))
            {
                throw new FileNotFoundException();
            }

            if (dynamicConnection != null)
            {
                dynamicConnection.Dispose();
            }

            dynamicConnection = RawFileReaderAdapter.FileFactory(FilePath);

            if (!dynamicConnection.IsOpen)
            {
                throw new MzLibException("Unable to access RAW file!");
            }

            if (dynamicConnection.IsError)
            {
                throw new MzLibException("Error opening RAW file!");
            }

            if (dynamicConnection.InAcquisition)
            {
                throw new MzLibException("RAW file still being acquired!");
            }

            dynamicConnection.SelectInstrument(Device.MS, 1);

            GetMsOrdersByScanInDynamicConnection();
        }

        /// <summary>
        /// Allows access to a .raw file one scan at a time via an open dynamic connection. Returns null if the raw file does not contain the 
        /// scan number specified. Use InitiateDynamicConnection to open a dynamic connection before using this method.
        /// </summary>
        public override MsDataScan GetOneBasedScanFromDynamicConnection(int oneBasedScanNumber, IFilteringParams filterParams = null)
        {
            if (CheckIfScansLoaded())
                return oneBasedScanNumber > 0 && oneBasedScanNumber <= Scans.Length
                    ? GetOneBasedScan(oneBasedScanNumber)
                    : null;

            // IRawDataPlus is stateful and not thread-safe, but the dynamicConnection field is shared across
            // callers (e.g. MetaDraw reads scans from multiple threads over one MsDataFile). Serialize reads
            // through the connection so concurrent calls can't interleave header/peak retrieval for different
            // scans. Matches the DynamicReadingLock usage in the Mzml, MsAlign, Mgf and Bruker readers.
            lock (DynamicReadingLock)
            {
                if (dynamicConnection == null || !dynamicConnection.IsOpen)
                {
                    throw new MzLibException("The dynamic connection has not been created yet!");
                }

                if (oneBasedScanNumber > dynamicConnection.RunHeaderEx.LastSpectrum ||
                    oneBasedScanNumber < dynamicConnection.RunHeaderEx.FirstSpectrum)
                {
                    return null;
                }

                return ThermoRawFileReader.GetOneBasedScan(dynamicConnection, filterParams, oneBasedScanNumber);
            }
        }

        /// <summary>
        /// Disposes of the dynamic connection, if one is open.
        /// </summary>
        public override void CloseDynamicConnection()
        {
            if (dynamicConnection != null)
            {
                dynamicConnection.Dispose();
            }
        }

        public override int[] GetMsOrderByScanInDynamicConnection()
        {

            if (dynamicConnection != null)
            {

                int lastSpectrum = dynamicConnection.RunHeaderEx.LastSpectrum;
                var scanEvents = dynamicConnection.GetScanEvents(1, lastSpectrum);

                int[] msorders = scanEvents.Select(p => (int)p.MSOrder).ToArray();

                return msorders;
            }

            return null;
        }

        /// <summary>
        /// This method ensures backwards compatibility with previous mzLib implementations
        /// </summary>
        /// <param name="filePath"></param>
        /// <param name="filteringParams"></param>
        /// <param name="maxThreads"></param>
        /// <returns></returns>
        public static MsDataFile LoadAllStaticData(string filePath, FilteringParams filteringParams = null,
            int maxThreads = 1)
        {
            return MsDataFileReader.GetDataFile(filePath).LoadAllStaticData(filteringParams, maxThreads);
        }

        private static MsDataScan GetOneBasedScan(IRawDataPlus rawFile, IFilteringParams filteringParams,
            int scanNumber)
        {
            var filter = rawFile.GetFilterForScanNumber(scanNumber);

            string scanFilterString = filter.ToString();

            int msOrder = (int)filter.MSOrder;
            if (msOrder < 1 || msOrder > 10)
            {
                throw new MzLibException("Unknown MS Order (" + msOrder + ") for scan number " + scanNumber);
            }

            string nativeId = "controllerType=0 controllerNumber=1 scan=" + scanNumber;
            MzSpectrum spectrum = GetSpectrum(rawFile, filteringParams, scanNumber, scanFilterString, msOrder);

            var scanStats = rawFile.GetScanStatsForScanNumber(scanNumber);
            double scanRangeHigh = scanStats.HighMass;
            double scanRangeLow = scanStats.LowMass;
            MzRange scanWindowRange = new(scanRangeLow, scanRangeHigh);

            double? ionInjectionTime = null;
            double? precursorSelectedMonoisotopicIonMz = null;
            int? selectedIonChargeState = null;
            double? ms2IsolationWidth = null;
            int? precursorScanNumber = null;
            double? isolationMz = null;
            string HcdEnergy = null;
            string scanDescript = null;
            double? compensationVoltage = null; 
            ActivationType activationType = ActivationType.Any; // thermo enum
            DissociationType dissociationType = DissociationType.Unknown; // mzLib enum

            var trailer = rawFile.GetTrailerExtraInformation(scanNumber);
            string[] labels = trailer.Labels;
            string[] values = trailer.Values;

            // Parse collision energy from scan filter (e.g. "FTMS + c NSI d Full ms2 591.20@hcd42.00 [100.00-1195.00]") if present
            var relevantPart = scanFilterString.Split('@', '[').FirstOrDefault(p => p.Contains("hcd", StringComparison.OrdinalIgnoreCase) || p.Contains("cid", StringComparison.OrdinalIgnoreCase));
            if (relevantPart is not null)
            {
                var parts = relevantPart.Split(' ');
                foreach (var part in parts)
                {
                    if (part.StartsWith("hcd", StringComparison.OrdinalIgnoreCase) || part.StartsWith("cid", StringComparison.OrdinalIgnoreCase))
                    {
                        string energyString = new string(part.Where(c => char.IsDigit(c) || char.IsPunctuation(c)).ToArray());
                        HcdEnergy = energyString;
                        break;
                    }
                }
            }

            for (int i = 0; i < trailer.Labels.Length; i++)
            {
                if (labels[i].StartsWith("Ion Injection Time (ms)", StringComparison.Ordinal))
                {
                    ionInjectionTime = double.Parse(values[i], CultureInfo.InvariantCulture) == 0 ?
                        (double?)null :
                        double.Parse(values[i], CultureInfo.InvariantCulture);
                }
                if (labels[i].StartsWith("FAIMS CV", StringComparison.Ordinal))
                {
                    compensationVoltage = double.Parse(values[i]); 
                }

                if (msOrder < 2)
                {
                    continue;
                }

                if (labels[i].StartsWith("MS" + msOrder + " Isolation Width", StringComparison.Ordinal))
                {
                    ms2IsolationWidth = double.Parse(values[i], CultureInfo.InvariantCulture) == 0 ?
                        (double?)null :
                        double.Parse(values[i], CultureInfo.InvariantCulture);
                }

                if (labels[i].StartsWith("Monoisotopic M/Z", StringComparison.Ordinal))
                {
                    precursorSelectedMonoisotopicIonMz = double.Parse(values[i], CultureInfo.InvariantCulture) == 0 ?
                        (double?)null :
                        double.Parse(values[i], CultureInfo.InvariantCulture);
                }

                if (labels[i].StartsWith("Charge State", StringComparison.Ordinal))
                {
                    selectedIonChargeState = int.Parse(values[i], CultureInfo.InvariantCulture) == 0 ?
                        (int?)null :
                        int.Parse(values[i], CultureInfo.InvariantCulture);
                }

                if (labels[i].StartsWith("Master Scan Number", StringComparison.Ordinal)
                    || labels[i].StartsWith("Master Index", StringComparison.Ordinal))
                {
                    precursorScanNumber = int.Parse(values[i], CultureInfo.InvariantCulture) <= 1 ?
                        (int?)null :
                        int.Parse(values[i], CultureInfo.InvariantCulture);
                }

                if (labels[i].StartsWith("HCD Energy:", StringComparison.Ordinal) && HcdEnergy is null)
                {
                    HcdEnergy = values[i];
                }

                if (labels[i].StartsWith("Scan Description", StringComparison.Ordinal))
                {
                    scanDescript = values[i].TrimEnd();
                }
            }

            if (msOrder > 1)
            {
                var scanEvent = rawFile.GetScanEventForScanNumber(scanNumber);
                var reaction = scanEvent.GetReaction(0);
                isolationMz = reaction.PrecursorMass;
                activationType = reaction.ActivationType;

                dissociationType = GetDissociationType(activationType);

                // thermo does not have an enum value for ETHcD, so this needs to be detected from the scan filter
                if (scanFilterString.Contains("@etd", StringComparison.OrdinalIgnoreCase)
                    && scanFilterString.Contains("@hcd", StringComparison.OrdinalIgnoreCase))
                {
                    dissociationType = DissociationType.EThcD;
                }

                if (ms2IsolationWidth == null)
                {
                    ms2IsolationWidth = reaction.IsolationWidth;
                }

                if (precursorScanNumber == null)
                {
                    // we weren't able to get the precursor scan number, so we'll have to guess;
                    // loop back to find precursor scan
                    // (assumed to be the first scan before this scan with an MS order of this scan's MS order - 1)
                    // e.g., if this is an MS2 scan, find the first MS1 scan before this and assume that's the precursor scan
                    for (int i = scanNumber; i >= 1; i--)
                    {
                        var possiblePrecursorScanFilter = rawFile.GetFilterForScanNumber(i);
                        int order = (int)possiblePrecursorScanFilter.MSOrder;
                        if (order == msOrder - 1)
                        {
                            precursorScanNumber = i;
                            break;
                        }
                    }

                    if (precursorScanNumber == null)
                    {
                        throw new MzLibException("Could not get precursor for scan #" + scanNumber);
                    }
                }
            }

            // at this point, we have the m/z value of the species that got fragmented, from the scan header
            (isolationMz, double? selectedIonIntensity) = RefineIsolationMz(isolationMz, spectrum, filter.Dependent == TriState.On);

            

            return new MsDataScan(
                massSpectrum: spectrum,
                oneBasedScanNumber: scanNumber,
                msnOrder: msOrder,
                isCentroid: true,
                polarity: GetPolarity(filter.Polarity),
                retentionTime: rawFile.RetentionTimeFromScanNumber(scanNumber),
                scanWindowRange: scanWindowRange,
                scanFilter: scanFilterString,
                mzAnalyzer: GetMassAnalyzerType(filter.MassAnalyzer),
                totalIonCurrent: spectrum.SumOfAllY,
                injectionTime: ionInjectionTime,
                noiseData: GetNoiseData(rawFile, scanNumber),
                nativeId: nativeId,
                selectedIonMz: isolationMz,
                selectedIonChargeStateGuess: selectedIonChargeState,
                selectedIonIntensity: selectedIonIntensity,
                isolationMZ: isolationMz,
                isolationWidth: ms2IsolationWidth,
                dissociationType: dissociationType,
                oneBasedPrecursorScanNumber: precursorScanNumber,
                selectedIonMonoisotopicGuessMz: precursorSelectedMonoisotopicIonMz,
                hcdEnergy: HcdEnergy,
                scanDescription: scanDescript, 
                compensationVoltage: compensationVoltage);
        }

        /// <summary>
        /// An MSn scan's isolation m/z and its selected ion's intensity, from the header's isolation m/z. A data-dependent
        /// scan's m/z moves onto the nearest peak of its own spectrum within 0.1 m/z, which removes the rounding between
        /// the header and what the spectrum shows, and that peak's intensity becomes the selected ion's. Any other scan
        /// (DIA, targeted) keeps the header's m/z, as msconvert and ThermoRawFileParser do: its isolation window is fixed
        /// by the method, and the nearest peak is only whatever fragment sits near the window's centre. Moving it splits
        /// one DIA window into many.
        /// </summary>
        internal static (double? IsolationMz, double? SelectedIonIntensity) RefineIsolationMz(double? headerIsolationMz,
            MzSpectrum spectrum, bool isDataDependent)
        {
            if (!isDataDependent || !headerIsolationMz.HasValue || spectrum.Size == 0)
            {
                return (headerIsolationMz, null);
            }

            int closest = spectrum.GetClosestPeakIndex(headerIsolationMz.Value);
            double mz = spectrum.XArray[closest];
            return Math.Abs(mz - headerIsolationMz.Value) < 0.1
                ? (mz, spectrum.YArray[closest])
                : (headerIsolationMz, null);
        }

        /// <summary>
        /// The scan's sampled noise table (<see cref="MsDataScan.NoiseData"/>): the noise and baseline Thermo records
        /// at a few dozen m/z across an Orbitrap scan (40 per scan in the files measured), from which it interpolates
        /// each centroid's noise. Read whole, so the peak filtering in <see cref="GetSpectrum"/> cannot misalign it.
        /// Null for a scan with no table (ion-trap scans have none) or when the file cannot give one, as for the
        /// other optional values this reader reads.
        /// </summary>
        private static double[,] GetNoiseData(IRawDataPlus rawFile, int scanNumber)
        {
            try
            {
                var points = rawFile.GetAdvancedPacketData(scanNumber)?.NoiseData;
                if (points == null || points.Length == 0)
                {
                    return null;
                }
                return MsDataScan.CreateNoiseData(
                    points.Select(p => (double)p.Mass).ToArray(),
                    points.Select(p => (double)p.Noise).ToArray(),
                    points.Select(p => (double)p.Baseline).ToArray());
            }
            catch (Exception)
            {
                return null;
            }
        }

        private static MzSpectrum GetSpectrum(IRawDataPlus rawFile, IFilteringParams filterParams,
            int scanNumber, string scanFilter, int scanOrder)
        {
            MzSpectrum spectrum;
            double[] xArray;
            double[] yArray;

            if (string.IsNullOrEmpty(scanFilter))
            {
                return new MzSpectrum(new double[0], new double[0], false);
            }

            var centroidStream = rawFile.GetCentroidStream(scanNumber, false);

            // PreferredMasses should be used if centroidStream data is null; it's probably ITMS data
            if (centroidStream.Masses == null || centroidStream.Intensities == null)
            {
                var scan = Scan.FromFile(rawFile, scanNumber);

                var mzs = scan.PreferredMasses;
                xArray = scan.PreferredMasses;
                yArray = scan.PreferredIntensities;

                if (xArray == null || yArray == null)
                {
                    throw new MzLibException("Could not centroid data from scan " + scanNumber);
                }
            }
            else
            {
                xArray = centroidStream.Masses;
                yArray = centroidStream.Intensities;
            }

            //Remove Zero Intensity Peaks
            double zeroEquivalentIntensity = 0.01;
            int zeroIntensityCount = yArray.Count(i => i < zeroEquivalentIntensity);
            int intensityValueCount = yArray.Count();
            if (zeroIntensityCount > 0 && zeroIntensityCount < intensityValueCount)
            {
                Array.Sort(yArray, xArray);
                double[] nonZeroIntensities = new double[intensityValueCount - zeroIntensityCount];
                double[] nonZeroMzs = new double[intensityValueCount - zeroIntensityCount];
                yArray = yArray.SubArray(zeroIntensityCount, intensityValueCount - zeroIntensityCount);
                xArray = xArray.SubArray(zeroIntensityCount, intensityValueCount - zeroIntensityCount);
                Array.Sort(xArray, yArray);
            }

            if (filterParams != null
                && xArray.Length > 0
                && (filterParams.MinimumAllowedIntensityRatioToBasePeakM.HasValue || filterParams.NumberOfPeaksToKeepPerWindow.HasValue)
                && ((filterParams.ApplyTrimmingToMs1 && scanOrder == 1) || (filterParams.ApplyTrimmingToMsMs && scanOrder == 2) || (filterParams.ApplyTrimmingToMsN && scanOrder > 2)))
            {
                var count = xArray.Length;

                var mzArray = new double[count];
                var intensityArray = new double[count];
                Array.Copy(xArray, mzArray, count);
                Array.Copy(yArray, intensityArray, count);

                var scanStats = rawFile.GetScanStatsForScanNumber(scanNumber);
                double scanRangeHigh = scanStats.HighMass;
                double scanRangeLow = scanStats.LowMass;

                WindowModeHelper.Run(ref intensityArray, ref mzArray, filterParams,
                     scanRangeLow, scanRangeHigh);

                Array.Sort(mzArray, intensityArray);
                spectrum = new MzSpectrum(mzArray, intensityArray, false);
            }
            else
            {
                spectrum = new MzSpectrum(xArray, yArray, false);
            }

            return spectrum;
        }

        private static MZAnalyzerType GetMassAnalyzerType(MassAnalyzerType massAnalyzerType)
        {
            switch (massAnalyzerType)
            {
                case MassAnalyzerType.MassAnalyzerFTMS: return MZAnalyzerType.Orbitrap;
                case MassAnalyzerType.MassAnalyzerITMS: return MZAnalyzerType.IonTrap2D;
                case MassAnalyzerType.MassAnalyzerSector: return MZAnalyzerType.Sector;
                case MassAnalyzerType.MassAnalyzerTOFMS: return MZAnalyzerType.TOF;

                default: return MZAnalyzerType.Unknown;
            }
        }

        private static MassSpectrometry.Polarity GetPolarity(PolarityType polarity)
        {
            switch (polarity)
            {
                case PolarityType.Positive: return MassSpectrometry.Polarity.Positive;
                case PolarityType.Negative: return MassSpectrometry.Polarity.Negative;

                default: throw new MzLibException("Cannot interpret polarity type: " + polarity);
            }
        }

        private static DissociationType GetDissociationType(ActivationType activationType)
        {
            switch (activationType)
            {
                case ActivationType.CollisionInducedDissociation: return DissociationType.CID;
                case ActivationType.ElectronTransferDissociation: return DissociationType.ETD;
                case ActivationType.HigherEnergyCollisionalDissociation: return DissociationType.HCD;
                case ActivationType.ElectronCaptureDissociation: return DissociationType.ECD;
                case ActivationType.MultiPhotonDissociation: return DissociationType.MPD;
                case ActivationType.PQD: return DissociationType.PQD;
                case ActivationType.UltraVioletPhotoDissociation: return DissociationType.UVPD;
                case ActivationType.NegativeElectronTransferDissociation: return DissociationType.NETD;

                default: return DissociationType.Unknown;
            }
        }

        /// <summary>
        /// Gets all the MS orders of all scans in a dynamic connection. This is useful if you want to open all MS1 scans
        /// without loading all of the other MSn scans.
        /// </summary>
        private int[] GetMsOrdersByScanInDynamicConnection()
        {
            if (MsOrdersByScan.IsNotNullOrEmpty())
            {
                return MsOrdersByScan;
            }

            if (dynamicConnection != null)
            {
                int lastSpectrum = dynamicConnection.RunHeaderEx.LastSpectrum;
                var scanEvents = dynamicConnection.GetScanEvents(1, lastSpectrum);

                int[] msorders = scanEvents.Select(p => (int)p.MSOrder).ToArray();

                MsOrdersByScan = msorders;

                return msorders;
            }

            return null;
        }
    }
}
