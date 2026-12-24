using CsvHelper.Configuration.Attributes;

namespace Readers
{
    /// <summary>
    /// One row of MaxQuant's evidence.txt: a peptide feature in one raw file at one charge, with its quantity. Rows
    /// identified from MS/MS list them in MS/MS IDs; MaxQuant's own match-between-runs rows (MULTI-MATCH,
    /// MULTI-MATCH-MSMS, TIMS-MULTI-MATCH, SILAC-MATCH) list none.
    /// </summary>
    /// <remarks>
    /// Columns are matched case-insensitively (see <see cref="MaxQuantTables"/>). The core is Raw file, Sequence, Modified
    /// sequence, Charge, Retention time and Mass. <see cref="FullSequence"/> is the modified sequence as MaxQuant writes
    /// it: FlashLFQ uses it only as a key, as it does DIA-NN's.
    /// </remarks>
    public class MaxQuantEvidence : IQuantifiableRecord
    {
        [Name("id")] [Optional] [TypeConverter(typeof(MaxQuantIntConverter))]
        public int? Id { get; set; }

        [Name("Sequence")] public string BaseSequence { get; set; } = "";

        [Name("Length")] [Optional] [TypeConverter(typeof(MaxQuantIntConverter))]
        public int? Length { get; set; }

        /// <summary>The variable modifications by name, comma-separated; <c>Unmodified</c> for none.</summary>
        [Name("Modifications")] [Optional] public string? Modifications { get; set; }

        /// <summary>The peptidoform in MaxQuant's notation, as written.</summary>
        [Name("Modified sequence")] public string ModifiedSequence { get; set; } = "";

        [Name("Missed cleavages")] [Optional] [TypeConverter(typeof(MaxQuantIntConverter))]
        public int? MissedCleavages { get; set; }

        /// <summary>The proteins, <c>;</c>-separated. Empty on a decoy row from MaxQuant 1.5.3.30 on.</summary>
        [Name("Proteins")] [Optional] public string? Proteins { get; set; }

        /// <summary>The leading proteins, <c>;</c>-separated. A decoy keeps its REV__ accessions here.</summary>
        [Name("Leading proteins")] [Optional] public string? LeadingProteins { get; set; }

        [Name("Leading razor protein")] [Optional] public string? LeadingRazorProtein { get; set; }

        /// <summary>Gene names, <c>;</c>-separated. Not parallel to <see cref="Proteins"/>.</summary>
        [Name("Gene names")] [Optional] public string? GeneNames { get; set; }

        [Name("Protein names")] [Optional] public string? ProteinNames { get; set; }

        /// <summary>
        /// How the feature was identified. From MS/MS: MULTI-MSMS, MSMS, MULTI-SECPEP, ISO-MSMS. By match between runs:
        /// MULTI-MATCH, MULTI-MATCH-MSMS, and SILAC-MATCH in early versions. A timsTOF run's types start with TIMS-.
        /// </summary>
        [Name("Type")] [Optional] public string? Type { get; set; }

        /// <summary>The raw file's name, without its extension.</summary>
        [Name("Raw file")] public string RawFile { get; set; } = "";

        /// <summary>The experiment, when the run set any; MaxQuant leaves the column out when none was set.</summary>
        [Name("Experiment")] [Optional] public string? Experiment { get; set; }

        /// <summary>The fraction as MaxQuant writes it, when the run set fractions.</summary>
        [Name("Fraction")] [Optional] [TypeConverter(typeof(MaxQuantIntConverter))]
        public int? Fraction { get; set; }

        [Name("Charge")] [TypeConverter(typeof(MaxQuantIntConverter))]
        public int? Charge { get; set; }

        /// <summary>The m/z of <see cref="Mass"/> at this charge, so without the label in a labeled search.</summary>
        [Name("m/z")] [Optional] [TypeConverter(typeof(MaxQuantDoubleConverter))]
        public double? MassToCharge { get; set; }

        /// <summary>
        /// The peptide's monoisotopic mass, its variable modifications included. In a labeled search (TMT, iTRAQ, SILAC,
        /// mTRAQ) MaxQuant leaves the label out, so this is not the mass of the ion that was measured.
        /// </summary>
        [Name("Mass")] [TypeConverter(typeof(MaxQuantDoubleConverter))]
        public double? Mass { get; set; }

        [Name("Mass error [ppm]")] [Optional] [TypeConverter(typeof(MaxQuantDoubleConverter))]
        public double? MassErrorPpm { get; set; }

        /// <summary>Minutes, uncalibrated.</summary>
        [Name("Retention time")] [TypeConverter(typeof(MaxQuantDoubleConverter))]
        public double? RetentionTimeMinutes { get; set; }

        /// <summary>Minutes, aligned across runs.</summary>
        [Name("Calibrated retention time")] [Optional] [TypeConverter(typeof(MaxQuantDoubleConverter))]
        public double? CalibratedRetentionTime { get; set; }

        [Name("Retention length")] [Optional] [TypeConverter(typeof(MaxQuantDoubleConverter))]
        public double? RetentionLength { get; set; }

        /// <summary>The posterior error probability: how likely this one identification is to be wrong.</summary>
        [Name("PEP")] [Optional] [TypeConverter(typeof(MaxQuantDoubleConverter))]
        public double? Pep { get; set; }

        /// <summary>The Andromeda score of the best MS/MS.</summary>
        [Name("Score")] [Optional] [TypeConverter(typeof(MaxQuantDoubleConverter))]
        public double? Score { get; set; }

        [Name("Delta score")] [Optional] [TypeConverter(typeof(MaxQuantDoubleConverter))]
        public double? DeltaScore { get; set; }

        /// <summary>The feature's intensity; null when MaxQuant wrote none.</summary>
        [Name("Intensity")] [Optional] [TypeConverter(typeof(MaxQuantDoubleConverter))]
        public double? Intensity { get; set; }

        /// <summary>
        /// The q-value the table's PEPs imply, since evidence.txt reports none: the mean PEP of the targets whose PEP is no
        /// higher than this row's, which is the FDR expected among them. Null for a match-between-runs row or one with no
        /// PEP. <see cref="MaxQuantEvidenceFile.LoadResults"/> sets it, as it takes the whole table; it is null on the
        /// rows <see cref="MaxQuantEvidenceFile.EnumerateRecords"/> streams.
        /// </summary>
        [Ignore] public double? PepQValue { get; set; }

        /// <summary>The msms.txt ids of the row's spectra, <c>;</c>-separated; none for match between runs.</summary>
        [Name("MS/MS IDs")] [Optional] [TypeConverter(typeof(MaxQuantIdListConverter))]
        public string? MsmsIds { get; set; }

        /// <summary>The msms.txt id of the best spectrum, one of <see cref="MsmsIds"/>.</summary>
        [Name("Best MS/MS")] [Optional] [TypeConverter(typeof(MaxQuantIntConverter))]
        public int? BestMsms { get; set; }

        [Name("MS/MS count")] [Optional] [TypeConverter(typeof(MaxQuantIntConverter))]
        public int? MsmsCount { get; set; }

        [Name("MS/MS scan number")] [Optional] [TypeConverter(typeof(MaxQuantIntConverter))]
        public int? MsmsScanNumber { get; set; }

        [Name("Match time difference")] [Optional] [TypeConverter(typeof(MaxQuantDoubleConverter))]
        public double? MatchTimeDifference { get; set; }

        [Name("Match m/z difference")] [Optional] [TypeConverter(typeof(MaxQuantDoubleConverter))]
        public double? MatchMassToChargeDifference { get; set; }

        /// <summary>The q-value of a match-between-runs transfer.</summary>
        [Name("Match q-value")] [Optional] [TypeConverter(typeof(MaxQuantDoubleConverter))]
        public double? MatchQValue { get; set; }

        [Name("Match score")] [Optional] [TypeConverter(typeof(MaxQuantDoubleConverter))]
        public double? MatchScore { get; set; }

        /// <summary>The Reverse flag (<c>+</c>): a decoy. Read from the flag: decoys lack REV__ in Proteins from 1.5.3.30.</summary>
        [Name("Reverse")] [Optional] [TypeConverter(typeof(MaxQuantFlagConverter))]
        public bool IsDecoy { get; set; }

        /// <summary>
        /// The contaminant flag (<c>+</c>), <c>Contaminant</c> before MaxQuant 1.5.1.2. It can be set with no CON__ in the row.
        /// </summary>
        [Name("Potential contaminant", "Contaminant")] [Optional] [TypeConverter(typeof(MaxQuantFlagConverter))]
        public bool IsContaminant { get; set; }

        [Name("Peptide ID")] [Optional] [TypeConverter(typeof(MaxQuantIntConverter))]
        public int? PeptideId { get; set; }

        [Name("Mod. peptide ID")] [Optional] [TypeConverter(typeof(MaxQuantIntConverter))]
        public int? ModifiedPeptideId { get; set; }

        /// <summary>The proteinGroups.txt ids, <c>;</c>-separated.</summary>
        [Name("Protein group IDs")] [Optional] public string? ProteinGroupIds { get; set; }

        /// <summary>
        /// True for MaxQuant's own match-between-runs rows, which no spectrum identified: every <see cref="Type"/> that
        /// names a MATCH. MULTI-MATCH-MSMS is one of them: despite its name it has no MS/MS IDs, score or PEP.
        /// </summary>
        [Ignore] public bool IsMatchBetweenRuns => Type?.Contains("MATCH", StringComparison.OrdinalIgnoreCase) == true;

        /// <summary>True for a row that MS/MS spectra identified: it lists them, and is not a match between runs.</summary>
        [Ignore] internal bool IsIdentifiedByMsms => !IsMatchBetweenRuns && !string.IsNullOrWhiteSpace(MsmsIds);

        /// <summary>
        /// The msms.txt ids of <see cref="MsmsIds"/>; empty for match between runs. Split on each access. Reading the file
        /// checks that the ids are numbers.
        /// </summary>
        [Ignore] public IReadOnlyList<int> MsmsIdList => MaxQuantTables.SplitList(MsmsIds)
            .Select(id => int.Parse(id, System.Globalization.CultureInfo.InvariantCulture)).ToArray();

        #region IQuantifiableRecord

        /// <summary>The raw file's name, which FileNameToFilePath pairs with a spectra file.</summary>
        [Ignore] public string FileName => RawFile;

        /// <summary>
        /// One tuple per protein, from Proteins (Leading proteins for a decoy, whose Proteins is empty). The gene is given
        /// only for a one-protein, one-gene row: MaxQuant's gene list is not parallel to its proteins.
        /// </summary>
        [Ignore]
        public List<(string proteinAccessions, string geneName, string organism)> ProteinGroupInfos
        {
            get
            {
                var accessions = MaxQuantTables.SplitList(Proteins);
                if (accessions.Count == 0)
                    accessions = MaxQuantTables.SplitList(LeadingProteins);
                if (accessions.Count == 0)
                    return [("", "", "")];
                var genes = MaxQuantTables.SplitList(GeneNames);
                string gene = accessions.Count == 1 && genes.Count == 1 ? genes[0] : "";
                return accessions.Select(accession => (accession, gene, "")).ToList();
            }
        }

        /// <summary>The modified sequence as written, a key for FlashLFQ.</summary>
        [Ignore] public string FullSequence => ModifiedSequence;

        [Ignore] public double RetentionTime => RetentionTimeMinutes ?? double.NaN;

        [Ignore] public int ChargeState => Charge ?? 0;

        [Ignore] public double MonoisotopicMass => Mass ?? double.NaN;

        #endregion
    }
}
