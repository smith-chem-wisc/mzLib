using MzLibUtil;
using Readers.DeNovoMapping;
using Readers.ExternalResults.ResultFiles;

namespace Readers
{
    public enum SupportedFileType
    {
        Ms1Feature,
        Ms2Feature,
        TopFDMzrt,
        Ms1Tsv_FlashDeconv,
        Tsv_FlashDeconv,
        Tsv_Dinosaur,
        ThermoRaw,
        MzML,
        Mgf,
        Ms1Align,
        Ms2Align,
        psmtsv,
        osmtsv,
        ToppicPrsm,
        ToppicPrsmSingle,
        ToppicProteoform,
        ToppicProteoformSingle,
        MsFraggerPsm,
        MsFraggerPeptide,
        MsFraggerProtein,
        FlashLFQQuantifiedPeak,
        MsPathFinderTTargets,
        MsPathFinderTDecoys,
        MsPathFinderTAllResults,
        CruxResult,
        ExperimentAnnotation,
        BrukerD,
        BrukerTimsTof,
        CasanovoMzTab,
        DiaNnReport,
        Sdrf,
        PytheasResult,
        MzIdentML,
        MzIdentMLGz,
        MetaMorpheusQuantifiedProteinGroups,
        FlashLFQQuantifiedPeptide,
        MetaMorpheusQuantifiedTranscriptGroups,
        FlashLFQQuantifiedOligo,
        DiaNnReportParquet,
        DiaPrecursorTsv,
        DiaPeptideTsv,
        DenovoMappingResult,
        SiteOccupancyTsv,
        MzTab,
        MzTabGz,
        SpectronautProteinGroupReport,
        SpectronautPrecursorReport,
        SpectronautTricReport,
        SpectronautPivotReport,
        SpectronautPtmSiteReport,
        SpectronautConditionSetup,
        MaxQuantMsms,
        MaxQuantEvidence
    }

    public static class SupportedFileTypeExtensions
    {
        /// <summary>
        /// The suffix every MetaMorpheus protein-group table name shares. <see cref="GetFileExtension"/> gives
        /// the quantified name, which is the one written back out.
        /// </summary>
        private const string MetaMorpheusProteinGroupsSuffix = "ProteinGroups.tsv";
        private const string MetaMorpheusTranscriptGroupsSuffix = "TranscriptGroups.tsv";

        /// <summary>
        /// Returns the extension for the file type
        /// </summary>
        /// <param name="type"></param>
        /// <returns></returns>
        /// <exception cref="ArgumentOutOfRangeException"></exception>
        public static string GetFileExtension(this SupportedFileType type)
        {
            return type switch
            {
                SupportedFileType.Ms1Feature => "_ms1.feature",
                SupportedFileType.Ms2Feature => "_ms2.feature",
                SupportedFileType.TopFDMzrt => ".mzrt.csv",
                SupportedFileType.Ms1Tsv_FlashDeconv => "_ms1.tsv",
                SupportedFileType.Tsv_Dinosaur => ".feature.tsv",
                SupportedFileType.Tsv_FlashDeconv => ".tsv",
                SupportedFileType.ThermoRaw => ".raw",
                SupportedFileType.MzML => ".mzML",
                SupportedFileType.Mgf => ".mgf",
                SupportedFileType.BrukerD => ".d",
                SupportedFileType.BrukerTimsTof => ".d",
                SupportedFileType.Ms1Align => "_ms1.msalign",
                SupportedFileType.Ms2Align => "_ms2.msalign",
                SupportedFileType.psmtsv => ".psmtsv",
                SupportedFileType.osmtsv => ".osmtsv",
                SupportedFileType.ToppicPrsm => "_prsm.tsv",
                SupportedFileType.ToppicPrsmSingle => "_prsm_single.tsv",
                SupportedFileType.ToppicProteoform => "_proteoform.tsv",
                SupportedFileType.ToppicProteoformSingle => "_proteoform_single.tsv",
                SupportedFileType.MsFraggerPsm => "psm.tsv",
                SupportedFileType.MsFraggerPeptide => "peptide.tsv",
                SupportedFileType.MsFraggerProtein => "protein.tsv",
                SupportedFileType.FlashLFQQuantifiedPeak => "Peaks.tsv",
                SupportedFileType.MsPathFinderTTargets => "_IcTarget.tsv",
                SupportedFileType.MsPathFinderTDecoys => "_IcDecoy.tsv",
                SupportedFileType.MsPathFinderTAllResults => "_IcTDA.tsv",
                SupportedFileType.CruxResult => ".txt",
                SupportedFileType.PytheasResult => ".txt",
                SupportedFileType.ExperimentAnnotation => "experiment_annotation.tsv",
                SupportedFileType.CasanovoMzTab => ".mztab",
                // Unlike the other .tsv members, this is a conventional whole-name rather than a
                // suffix ParseFileType keys on: DIA-NN reports are detected by their header, so the
                // extension round-trip ("anything" + GetFileExtension()).ParseFileType() == type that
                // holds for the others does not hold here. This value is only what WriteResults
                // appends when naming an output file.
                SupportedFileType.DiaNnReport => "report.tsv",
                SupportedFileType.Sdrf => ".sdrf.tsv",
                SupportedFileType.MzIdentML => ".mzid",
                SupportedFileType.MzIdentMLGz => ".mzid.gz",
                SupportedFileType.MetaMorpheusQuantifiedProteinGroups => "QuantifiedProteinGroups.tsv",
                SupportedFileType.FlashLFQQuantifiedPeptide => "QuantifiedPeptides.tsv",
                SupportedFileType.MetaMorpheusQuantifiedTranscriptGroups => "QuantifiedTranscriptGroups.tsv",
                SupportedFileType.FlashLFQQuantifiedOligo => "QuantifiedOligos.tsv",
                // As with DiaNnReport, only the conventional name WriteResults would use: the report is
                // recognized by its columns, whatever it is called.
                SupportedFileType.DiaNnReportParquet => "report.parquet",
                // MetaMorpheus's DIA precursor and peptide tables, recognized by the names MetaMorpheus gives them
                SupportedFileType.DiaPrecursorTsv => "AllDiaPrecursors.tsv",
                SupportedFileType.DiaPeptideTsv => "AllDiaPeptides.tsv",
                // mzLib's de novo mapping summary (Readers.DeNovoMapping). Older MetaCurator/DeNovoMapper
                // output was named MappingSummary.tsv, which this suffix also matches; a renamed file is
                // recognized by its header instead.
                SupportedFileType.DenovoMappingResult => "MappingSummary.tsv",
                // The site-occupancy table, under either of MetaMorpheus's names for it: AllSiteOccupancy.tsv (DDA)
                // and AllDiaSiteOccupancy.tsv (DIA).
                SupportedFileType.SiteOccupancyTsv => "SiteOccupancy.tsv",
                // The same extension as CasanovoMzTab: ParseFileType tells them apart by content
                SupportedFileType.MzTab => ".mztab",
                SupportedFileType.MzTabGz => ".mztab.gz",
                // MaxQuant's own names, but authors rename tables in deposits, so they are recognized by the header
                SupportedFileType.MaxQuantMsms => "msms.txt",
                SupportedFileType.MaxQuantEvidence => "evidence.txt",
                // Spectronaut writes several report grains under the same "_Report.tsv" name (and as tab-text .xls or,
                // from Spectronaut 10, comma .csv), so like DIA-NN's these are conventional names only: the grain is
                // recognized by the header, never by the name. The TRIC, PTM site and condition setup names are
                // Spectronaut's own and are also recognized as suffixes.
                SupportedFileType.SpectronautProteinGroupReport => "_Report.tsv",
                SupportedFileType.SpectronautPrecursorReport => "_Report.tsv",
                SupportedFileType.SpectronautPivotReport => "_Report.tsv",
                SupportedFileType.SpectronautTricReport => "_TRICReport.tsv",
                SupportedFileType.SpectronautPtmSiteReport => "PTMSiteReport.tsv",
                SupportedFileType.SpectronautConditionSetup => "_ConditionSetup.tsv",
                _ => throw new MzLibException("File type not supported")
            };
        }

        /// <summary>
        /// The Spectronaut report type a header belongs to, or null when no Spectronaut reader claims it. Shared by the
        /// .tsv, .xls and .csv branches of <see cref="ParseFileType"/>, because Spectronaut has written all three.
        /// </summary>
        private static SupportedFileType? SpectronautReportType(IReadOnlyCollection<string> header) => SpectronautReports.Sniff(header) switch
        {
            SpectronautGrain.Tric => SupportedFileType.SpectronautTricReport,
            SpectronautGrain.PtmSite => SupportedFileType.SpectronautPtmSiteReport,
            SpectronautGrain.Precursor => SupportedFileType.SpectronautPrecursorReport,
            SpectronautGrain.ProteinGroup => SupportedFileType.SpectronautProteinGroupReport,
            SpectronautGrain.Pivot => SupportedFileType.SpectronautPivotReport,
            _ => null,
        };
        public static SupportedFileType ParseFileType(this string filePath)
        {
            switch (Path.GetExtension(filePath).ToLower())
            {
                case ".raw": return SupportedFileType.ThermoRaw;
                case ".mzml": return SupportedFileType.MzML;
                case ".mgf": return SupportedFileType.Mgf;
                case ".d":
                    if(!Directory.Exists(filePath)) throw new FileNotFoundException();
                    var fileList = Directory.GetFiles(filePath).Select(p => Path.GetFileName(p));
                    if (fileList.Any(file => file == "analysis.baf"))
                        return SupportedFileType.BrukerD;
                    if (fileList.Any(file => file == "analysis.tdf" || file == "analysis.tsf"))
                        return SupportedFileType.BrukerTimsTof;
                    throw new MzLibException("Bruker file type not recognized");

                case ".psmtsv":
                case ".tsv" when filePath.Contains("Intralinks"):
                    return SupportedFileType.psmtsv;

                case ".osmtsv": 
                    return SupportedFileType.osmtsv;

                case ".feature":
                    if (filePath.EndsWith(SupportedFileType.Ms1Feature.GetFileExtension(), StringComparison.InvariantCultureIgnoreCase))
                        return SupportedFileType.Ms1Feature;
                    if (filePath.EndsWith(SupportedFileType.Ms2Feature.GetFileExtension(), StringComparison.InvariantCultureIgnoreCase))
                        return SupportedFileType.Ms2Feature;
                    throw new MzLibException("Feature file type not supported");

                case ".csv":
                    if (filePath.EndsWith(SupportedFileType.TopFDMzrt.GetFileExtension(), StringComparison.InvariantCultureIgnoreCase))
                        return SupportedFileType.TopFDMzrt;
                    // Spectronaut 10 exported reports as comma-separated .csv, and R re-saves quote every string. The
                    // header is read only when the file is there, so a missing path still says "not supported".
                    if (File.Exists(filePath) && SpectronautReportType(SpectronautReports.ReadHeader(filePath, out _)) is { } csvSpectronaut)
                        return csvSpectronaut;
                    throw new MzLibException("Csv file type not supported");

                case ".xls":
                    // Spectronaut names its tab-separated text exports .xls (they are not Excel workbooks), and
                    // deposits from 2022 to 2024 still use the name.
                    if (File.Exists(filePath) && SpectronautReportType(SpectronautReports.ReadHeader(filePath, out _)) is { } xlsSpectronaut)
                        return xlsSpectronaut;
                    throw new MzLibException("Xls file type not supported");

                case ".tsv":
                {
                    // these tsv cases have a specialized ending before the .tsv
                    // MetaMorpheus/FlashLFQ quantification tables first: MsFragger's "protein.tsv" and
                    // "peptide.tsv" are matched case-insensitively below, so a longer suffix must win here.
                    if (filePath.EndsWith(SupportedFileType.MetaMorpheusQuantifiedProteinGroups.GetFileExtension(), StringComparison.InvariantCultureIgnoreCase))
                        return SupportedFileType.MetaMorpheusQuantifiedProteinGroups;
                    // The same table under MetaMorpheus's other names: AllProteinGroups.tsv when label-free
                    // quantification is off, and <file>_ProteinGroups.tsv for each file's individual results.
                    if (filePath.EndsWith(MetaMorpheusProteinGroupsSuffix, StringComparison.InvariantCultureIgnoreCase))
                        return SupportedFileType.MetaMorpheusQuantifiedProteinGroups;
                    if (filePath.EndsWith(MetaMorpheusTranscriptGroupsSuffix, StringComparison.InvariantCultureIgnoreCase))
                        return SupportedFileType.MetaMorpheusQuantifiedTranscriptGroups;
                    if (filePath.EndsWith(SupportedFileType.FlashLFQQuantifiedPeptide.GetFileExtension(), StringComparison.InvariantCultureIgnoreCase))
                        return SupportedFileType.FlashLFQQuantifiedPeptide;
                    if (filePath.EndsWith(SupportedFileType.FlashLFQQuantifiedOligo.GetFileExtension(), StringComparison.InvariantCultureIgnoreCase))
                        return SupportedFileType.FlashLFQQuantifiedOligo;
                    if (filePath.EndsWith(SupportedFileType.Ms1Tsv_FlashDeconv.GetFileExtension(), StringComparison.InvariantCultureIgnoreCase))
                        return SupportedFileType.Ms1Tsv_FlashDeconv;
                    if (filePath.EndsWith(SupportedFileType.ToppicPrsm.GetFileExtension(), StringComparison.InvariantCultureIgnoreCase))
                        return SupportedFileType.ToppicPrsm;
                    if (filePath.EndsWith(SupportedFileType.ToppicProteoform.GetFileExtension(), StringComparison.InvariantCultureIgnoreCase))
                        return SupportedFileType.ToppicProteoform;
                    if (filePath.EndsWith(SupportedFileType.ToppicPrsmSingle.GetFileExtension(), StringComparison.InvariantCultureIgnoreCase))
                        return SupportedFileType.ToppicPrsmSingle;
                    if (filePath.EndsWith(SupportedFileType.ToppicProteoformSingle.GetFileExtension(), StringComparison.InvariantCultureIgnoreCase))
                        return SupportedFileType.ToppicProteoformSingle;
                    if (filePath.EndsWith(SupportedFileType.MsFraggerPsm.GetFileExtension(), StringComparison.InvariantCultureIgnoreCase))
                        return SupportedFileType.MsFraggerPsm;
                    if (filePath.EndsWith(SupportedFileType.MsFraggerPeptide.GetFileExtension(), StringComparison.InvariantCultureIgnoreCase))
                        return SupportedFileType.MsFraggerPeptide;
                    if (filePath.EndsWith(SupportedFileType.MsFraggerProtein.GetFileExtension(), StringComparison.InvariantCultureIgnoreCase))
                        return SupportedFileType.MsFraggerProtein;
                    if (filePath.EndsWith(SupportedFileType.FlashLFQQuantifiedPeak.GetFileExtension(), StringComparison.InvariantCultureIgnoreCase))
                        return SupportedFileType.FlashLFQQuantifiedPeak;
                    if (filePath.EndsWith(SupportedFileType.MsPathFinderTTargets.GetFileExtension(), StringComparison.InvariantCultureIgnoreCase))
                        return SupportedFileType.MsPathFinderTTargets;
                    if (filePath.EndsWith(SupportedFileType.MsPathFinderTDecoys.GetFileExtension(), StringComparison.InvariantCultureIgnoreCase))
                        return SupportedFileType.MsPathFinderTDecoys;
                    if (filePath.EndsWith(SupportedFileType.MsPathFinderTAllResults.GetFileExtension(), StringComparison.InvariantCultureIgnoreCase))
                        return SupportedFileType.MsPathFinderTAllResults;
                    if(filePath.EndsWith(SupportedFileType.ExperimentAnnotation.GetFileExtension(), StringComparison.InvariantCultureIgnoreCase))
                        return SupportedFileType.ExperimentAnnotation;
                    if(filePath.EndsWith(SupportedFileType.Tsv_Dinosaur.GetFileExtension(), StringComparison.InvariantCultureIgnoreCase))
                        return SupportedFileType.Tsv_Dinosaur;
                    if(filePath.EndsWith(SupportedFileType.Sdrf.GetFileExtension(), StringComparison.InvariantCultureIgnoreCase))
                        return SupportedFileType.Sdrf;
                    if (filePath.EndsWith(SupportedFileType.DiaPrecursorTsv.GetFileExtension(), StringComparison.InvariantCultureIgnoreCase))
                        return SupportedFileType.DiaPrecursorTsv;
                    if (filePath.EndsWith(SupportedFileType.DiaPeptideTsv.GetFileExtension(), StringComparison.InvariantCultureIgnoreCase))
                        return SupportedFileType.DiaPeptideTsv;
                    if (filePath.EndsWith(SupportedFileType.DenovoMappingResult.GetFileExtension(), StringComparison.InvariantCultureIgnoreCase))
                        return SupportedFileType.DenovoMappingResult;
                    if (filePath.EndsWith(SupportedFileType.SiteOccupancyTsv.GetFileExtension(), StringComparison.InvariantCultureIgnoreCase))
                        return SupportedFileType.SiteOccupancyTsv;
                    if (filePath.EndsWith(SupportedFileType.SpectronautConditionSetup.GetFileExtension(), StringComparison.InvariantCultureIgnoreCase))
                        return SupportedFileType.SpectronautConditionSetup;
                    if (filePath.EndsWith(SupportedFileType.SpectronautTricReport.GetFileExtension(), StringComparison.InvariantCultureIgnoreCase))
                        return SupportedFileType.SpectronautTricReport;
                    if (filePath.EndsWith(SupportedFileType.SpectronautPtmSiteReport.GetFileExtension(), StringComparison.InvariantCultureIgnoreCase))
                        return SupportedFileType.SpectronautPtmSiteReport;

                        // these tsv cases are just .tsv and need an extra step to determine the type
                        // currently need to distinguish between FlashDeconvTsv and MsFraggerPsm
                        using var sw = new StreamReader(filePath);
                    var firstLine = sw.ReadLine() ?? "";
                    if (firstLine == "") throw new MzLibException("Tsv file is empty");

                    if (firstLine.Contains("FeatureIndex"))
                        return SupportedFileType.Tsv_FlashDeconv;

                    // Pytheas writes a match-output file that carries no standard name or extension, so
                    // it is recognized by its header here, like the DIA-NN report. The first line is
                    // always "#theoretical_digest <path>" regardless of how the file was renamed.
                    if (firstLine.StartsWith("#theoretical_digest", StringComparison.InvariantCultureIgnoreCase))
                        return SupportedFileType.PytheasResult;

                    // DIA-NN's main report is conventionally named report.tsv, but the name is set by
                    // whoever ran the search and is routinely changed, so match on the header instead.
                    // File.Name is what separates the long-format report from the matrix reports
                    // (report.pr_matrix.tsv) that DIA-NN writes beside it, which also carry
                    // Precursor.Id and Stripped.Sequence but have one column per run instead.
                    var tsvHeaders = firstLine.Split('\t');
                    if (tsvHeaders.Contains("Precursor.Id")
                        && tsvHeaders.Contains("Stripped.Sequence")
                        && tsvHeaders.Contains("File.Name"))
                        return SupportedFileType.DiaNnReport;

                    // A de novo mapping summary under a name other than *MappingSummary.tsv.
                    if (DeNovoMappingResultFile.HasMappingSummaryColumns(tsvHeaders))
                        return SupportedFileType.DenovoMappingResult;
                    // Spectronaut writes several report grains under the one name "<date>_<time>_<analysis>_Report.tsv",
                    // and its schemas are configurable, so the grain is read from the header.
                    if (SpectronautReportType(SpectronautReports.SplitHeader(firstLine, out _)) is { } tsvSpectronaut)
                        return tsvSpectronaut;

                    throw new MzLibException("Tsv file type not supported");
                }

                case ".txt":
                    // Probe for the Pytheas header only when the file is readable; a missing or unreadable path
                    if (File.Exists(filePath))
                    {
                        using var reader = new StreamReader(
                            new FileStream(filePath, FileMode.Open, FileAccess.Read, FileShare.ReadWrite));
                        for (int i = 0; i < 5 && !reader.EndOfStream; i++)
                        {
                            var line = reader.ReadLine();
                            if (line != null && line.StartsWith("#theoretical_digest", StringComparison.InvariantCultureIgnoreCase))
                                return SupportedFileType.PytheasResult;
                        }

                        // MaxQuant's tables, by header: authors rename them in deposits (proteinGroups_Urea.txt)
                        switch (MaxQuantTables.Sniff(MaxQuantTables.ReadHeader(filePath)))
                        {
                            case MaxQuantTable.Msms: return SupportedFileType.MaxQuantMsms;
                            case MaxQuantTable.Evidence: return SupportedFileType.MaxQuantEvidence;
                        }
                    }
                    if (filePath.EndsWith(SupportedFileType.CruxResult.GetFileExtension(), StringComparison.InvariantCultureIgnoreCase))
                        return SupportedFileType.CruxResult;
                    throw new MzLibException("Txt file type not supported");

                case ".msalign":
                    if (filePath.EndsWith(SupportedFileType.Ms1Align.GetFileExtension(), StringComparison.InvariantCultureIgnoreCase))
                        return SupportedFileType.Ms1Align;
                    if (filePath.EndsWith(SupportedFileType.Ms2Align.GetFileExtension(), StringComparison.InvariantCultureIgnoreCase))
                        return SupportedFileType.Ms2Align;
                    throw new MzLibException("MsAlign file type not supported, must end with _msX.msalign where X is 1 or 2");

                case ".mzid":
                    return SupportedFileType.MzIdentML;

                case ".gz":
                    // Path.GetExtension only sees the last extension, so compressed files are told apart by
                    // what precedes it. PRIDE serves most mzIdentML compressed.
                    if (filePath.EndsWith(SupportedFileType.MzIdentMLGz.GetFileExtension(), StringComparison.InvariantCultureIgnoreCase))
                        return SupportedFileType.MzIdentMLGz;
                    // PRIDE serves mzTab compressed too. Its version is read through the gzip, as for a plain .mztab.
                    if (filePath.EndsWith(SupportedFileType.MzTabGz.GetFileExtension(), StringComparison.InvariantCultureIgnoreCase))
                    {
                        // CasanovoMzTabFile reads only uncompressed files, and MzTabFile would misread its sequences
                        if (MzTabFile.IsCasanovo(filePath))
                            throw new MzLibException($"MzTab file type not supported: '{filePath}' is a compressed Casanovo file. Decompress it first: its reader takes only uncompressed files.");
                        return MzTabFile.DetectFileType(filePath);
                    }
                    throw new MzLibException("Gz file type not supported");

                case ".parquet":
                    // DIA-NN 2.x writes its main report only as parquet and lets the user name it anything, so,
                    // like the TSV report, it is recognized by its columns rather than its name.
                    if (DiaNnParquetReportFile.HasDiaNnReportColumns(filePath))
                        return SupportedFileType.DiaNnReportParquet;
                    // Spectronaut 20 exports its long reports as parquet too, under the text grains' types
                    if (SpectronautParquet.TryReadHeader(filePath) is { } parquetHeader
                        && SpectronautReportType(parquetHeader) is { } parquetSpectronaut)
                        return parquetSpectronaut;
                    throw new MzLibException("Parquet file type not supported");

                case ".mztab":
                    if (MzTabFile.IsCasanovo(filePath))
                        return SupportedFileType.CasanovoMzTab;
                    // Any other mzTab 1.0 file, from its mzTab-version; mzTab-M and pre-1.0 files throw
                    return MzTabFile.DetectFileType(filePath);

                default:
                    throw new MzLibException("File type not supported");
            }
        }

        /// <summary>
        /// Returns the typeOf the related class by parsing the SupportedFileType enum
        /// If the SupportedFileType is not an IResultFile, an MzLibException is thrown
        /// </summary>
        /// <param name="type"></param>
        /// <returns>Type of File Reader class</returns>
        /// <exception cref="MzLibException">Throws exception if SupportedFileType is unrecognized or is not an IResultFile</exception>
        public static Type GetResultFileType(this SupportedFileType type)
        {
            return type switch
            {
                SupportedFileType.Ms1Feature => typeof(Ms1FeatureFile),
                SupportedFileType.Ms2Feature => typeof(Ms2FeatureFile),
                SupportedFileType.TopFDMzrt => typeof(TopFDMzrtFile),
                SupportedFileType.Ms1Tsv_FlashDeconv => typeof(FlashDeconvMs1TsvFile),
                SupportedFileType.Tsv_FlashDeconv => typeof(FlashDeconvTsvFile),
                SupportedFileType.Tsv_Dinosaur => typeof(DinosaurTsvFile),
                SupportedFileType.psmtsv => typeof(PsmFromTsvFile),
                SupportedFileType.osmtsv => typeof(OsmFromTsvFile),
                SupportedFileType.ToppicPrsm => typeof(ToppicSearchResultFile),
                SupportedFileType.ToppicPrsmSingle => typeof(ToppicSearchResultFile),
                SupportedFileType.ToppicProteoform => typeof(ToppicSearchResultFile),
                SupportedFileType.ToppicProteoformSingle => typeof(ToppicSearchResultFile),
                SupportedFileType.MsFraggerPsm => typeof(MsFraggerPsmFile),
                SupportedFileType.MsFraggerPeptide => typeof(MsFraggerPeptideFile),
                SupportedFileType.MsFraggerProtein => typeof(MsFraggerProteinFile),
                SupportedFileType.FlashLFQQuantifiedPeak => typeof(QuantifiedPeakFile),
                SupportedFileType.MsPathFinderTTargets => typeof(MsPathFinderTResultFile),
                SupportedFileType.MsPathFinderTDecoys => typeof(MsPathFinderTResultFile),
                SupportedFileType.MsPathFinderTAllResults => typeof(MsPathFinderTResultFile),
                SupportedFileType.CruxResult => typeof(CruxResultFile),
                SupportedFileType.ExperimentAnnotation => typeof(ExperimentAnnotationFile),
                SupportedFileType.ThermoRaw => typeof(MsDataFileToResultFileAdapter),
                SupportedFileType.MzML => typeof(MsDataFileToResultFileAdapter),
                SupportedFileType.Mgf => typeof(MsDataFileToResultFileAdapter),
                SupportedFileType.BrukerD => typeof(MsDataFileToResultFileAdapter),
                SupportedFileType.BrukerTimsTof => typeof(MsDataFileToResultFileAdapter),
                SupportedFileType.Ms1Align => typeof(MsDataFileToResultFileAdapter),
                SupportedFileType.Ms2Align => typeof(MsDataFileToResultFileAdapter),
                SupportedFileType.CasanovoMzTab => typeof(CasanovoMzTabFile),
                SupportedFileType.DiaNnReport => typeof(DiaNnReportFile),
                SupportedFileType.Sdrf => typeof(SdrfDocument),
                SupportedFileType.PytheasResult => typeof(PytheasResultFile),
                SupportedFileType.MzIdentML => typeof(MzIdentMLResultFile),
                SupportedFileType.MzIdentMLGz => typeof(MzIdentMLResultFile),
                SupportedFileType.MetaMorpheusQuantifiedProteinGroups => typeof(ProteinGroupFromTsvFile),
                SupportedFileType.FlashLFQQuantifiedPeptide => typeof(QuantifiedPeptideFile),
                SupportedFileType.MetaMorpheusQuantifiedTranscriptGroups => typeof(TranscriptGroupFromTsvFile),
                SupportedFileType.FlashLFQQuantifiedOligo => typeof(QuantifiedOligoFile),
                SupportedFileType.DiaNnReportParquet => typeof(DiaNnParquetReportFile),
                SupportedFileType.DiaPrecursorTsv => typeof(DiaPrecursorFile),
                SupportedFileType.DiaPeptideTsv => typeof(DiaPeptideFile),
                SupportedFileType.DenovoMappingResult => typeof(DeNovoMappingResultFile),
                SupportedFileType.SiteOccupancyTsv => typeof(SiteOccupancyFile),
                SupportedFileType.MzTab => typeof(MzTabFile),
                SupportedFileType.MzTabGz => typeof(MzTabFile),
                SupportedFileType.MaxQuantMsms => typeof(MaxQuantMsmsFile),
                SupportedFileType.MaxQuantEvidence => typeof(MaxQuantEvidenceFile),
                SupportedFileType.SpectronautProteinGroupReport => typeof(SpectronautProteinGroupReportFile),
                SupportedFileType.SpectronautPrecursorReport => typeof(SpectronautPrecursorReportFile),
                SupportedFileType.SpectronautTricReport => typeof(SpectronautTricReportFile),
                SupportedFileType.SpectronautPivotReport => typeof(SpectronautPivotReportFile),
                SupportedFileType.SpectronautPtmSiteReport => typeof(SpectronautPtmSiteReportFile),
                SupportedFileType.SpectronautConditionSetup => typeof(SpectronautConditionSetupFile),
                _ => throw new MzLibException("File type not supported")
            };
        }

        public static Type GetResultFileType(this string filePath) => filePath.ParseFileType().GetResultFileType();
    }
}
