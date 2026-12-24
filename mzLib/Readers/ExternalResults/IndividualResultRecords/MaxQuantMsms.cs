using CsvHelper.Configuration.Attributes;

namespace Readers
{
    /// <summary>
    /// One row of MaxQuant's msms.txt: a peptide identified from one MS/MS spectrum, decoys included. A spectrum can have
    /// two rows, a MULTI-MSMS one and a MULTI-SECPEP one for a second peptide in the same spectrum.
    /// </summary>
    /// <remarks>
    /// <para>
    /// Columns are matched case-insensitively, so every MaxQuant version's spelling reads (see <see cref="MaxQuantTables"/>).
    /// The core is Raw file, Scan number, Sequence, Modified sequence, Charge, Score and Evidence ID; the rest is optional.
    /// The fragment lists (Matches, Intensities, Masses and their deviations) are not read: msms.txt reaches several GB,
    /// and they are most of it.
    /// </para>
    /// <para>
    /// <see cref="ModifiedSequence"/> is MaxQuant's notation as written: <c>_(Acetyl (Protein N-term))M(Oxidation (M))K_</c>
    /// from 1.6.14, two-letter tokens (<c>_(ac)M(ox)K_</c>) before. Fixed modifications are never written in it.
    /// </para>
    /// </remarks>
    public class MaxQuantMsms
    {
        /// <summary>The row's id, which evidence.txt's MS/MS IDs and Best MS/MS name.</summary>
        [Name("id")] [Optional] [TypeConverter(typeof(MaxQuantIntConverter))]
        public int? Id { get; set; }

        /// <summary>The raw file's name, without its extension.</summary>
        [Name("Raw file")] public string RawFile { get; set; } = "";

        /// <summary>The spectrum's scan number in the raw file: the instrument's number, not a position in a converted file.</summary>
        [Name("Scan number")] [TypeConverter(typeof(MaxQuantIntConverter))]
        public int? ScanNumber { get; set; }

        /// <summary>A consecutive index over the raw file's MS/MS scans (from MaxQuant 1.3), not the scan number.</summary>
        [Name("Scan index")] [Optional] [TypeConverter(typeof(MaxQuantIntConverter))]
        public int? ScanIndex { get; set; }

        [Name("Sequence")] public string BaseSequence { get; set; } = "";

        [Name("Length")] [Optional] [TypeConverter(typeof(MaxQuantIntConverter))]
        public int? Length { get; set; }

        [Name("Missed cleavages")] [Optional] [TypeConverter(typeof(MaxQuantIntConverter))]
        public int? MissedCleavages { get; set; }

        /// <summary>The variable modifications by name, comma-separated, with a count for repeats (<c>2 Oxidation (M)</c>);
        /// <c>Unmodified</c> for none.</summary>
        [Name("Modifications")] [Optional] public string? Modifications { get; set; }

        /// <summary>The peptidoform in MaxQuant's notation, as written.</summary>
        [Name("Modified sequence")] public string ModifiedSequence { get; set; } = "";

        /// <summary>The proteins, <c>;</c>-separated. Empty on a decoy row from MaxQuant 1.5.3.30 on.</summary>
        [Name("Proteins")] [Optional] public string? Proteins { get; set; }

        [Name("Gene names")] [Optional] public string? GeneNames { get; set; }

        [Name("Protein names")] [Optional] public string? ProteinNames { get; set; }

        /// <summary>MULTI-MSMS, MSMS, ISO-MSMS (1.3) or MULTI-SECPEP (a second peptide in the spectrum, from 1.4).</summary>
        [Name("Type")] [Optional] public string? Type { get; set; }

        /// <summary>CID, HCD, ...</summary>
        [Name("Fragmentation")] [Optional] public string? Fragmentation { get; set; }

        /// <summary>ITMS, FTMS, ...</summary>
        [Name("Mass analyzer")] [Optional] public string? MassAnalyzer { get; set; }

        [Name("Charge")] [TypeConverter(typeof(MaxQuantIntConverter))]
        public int? Charge { get; set; }

        [Name("m/z")] [Optional] [TypeConverter(typeof(MaxQuantDoubleConverter))]
        public double? MassToCharge { get; set; }

        /// <summary>The peptide's monoisotopic mass; without the label in a labeled search, as is <see cref="MassToCharge"/>.</summary>
        [Name("Mass")] [Optional] [TypeConverter(typeof(MaxQuantDoubleConverter))]
        public double? Mass { get; set; }

        [Name("Mass error [ppm]")] [Optional] [TypeConverter(typeof(MaxQuantDoubleConverter))]
        public double? MassErrorPpm { get; set; }

        [Name("Mass error [Da]")] [Optional] [TypeConverter(typeof(MaxQuantDoubleConverter))]
        public double? MassErrorDa { get; set; }

        /// <summary>Minutes, uncalibrated.</summary>
        [Name("Retention time")] [Optional] [TypeConverter(typeof(MaxQuantDoubleConverter))]
        public double? RetentionTime { get; set; }

        /// <summary>The posterior error probability.</summary>
        [Name("PEP")] [Optional] [TypeConverter(typeof(MaxQuantDoubleConverter))]
        public double? Pep { get; set; }

        /// <summary>The Andromeda score.</summary>
        [Name("Score")] [TypeConverter(typeof(MaxQuantDoubleConverter))]
        public double? Score { get; set; }

        [Name("Delta score")] [Optional] [TypeConverter(typeof(MaxQuantDoubleConverter))]
        public double? DeltaScore { get; set; }

        [Name("Score diff")] [Optional] [TypeConverter(typeof(MaxQuantDoubleConverter))]
        public double? ScoreDifference { get; set; }

        [Name("Localization prob")] [Optional] [TypeConverter(typeof(MaxQuantDoubleConverter))]
        public double? LocalizationProbability { get; set; }

        /// <summary>The MS1 scan the precursor was picked from; spelled <c>Precursor Full ScanNumber</c> before 1.6.6.</summary>
        [Name("Precursor full scan number", "Precursor Full ScanNumber")] [Optional] [TypeConverter(typeof(MaxQuantIntConverter))]
        public int? PrecursorFullScanNumber { get; set; }

        [Name("Precursor intensity")] [Optional] [TypeConverter(typeof(MaxQuantDoubleConverter))]
        public double? PrecursorIntensity { get; set; }

        /// <summary>The precursor intensity fraction.</summary>
        [Name("PIF")] [Optional] [TypeConverter(typeof(MaxQuantDoubleConverter))]
        public double? PrecursorIntensityFraction { get; set; }

        [Name("Number of matches")] [Optional] [TypeConverter(typeof(MaxQuantIntConverter))]
        public int? NumberOfMatches { get; set; }

        /// <summary>The Reverse flag (<c>+</c>): a decoy. Read from the flag, not from REV__, which decoy rows lack from 1.5.3.30.</summary>
        [Name("Reverse")] [Optional] [TypeConverter(typeof(MaxQuantFlagConverter))]
        public bool IsDecoy { get; set; }

        /// <summary>The contaminant flag (<c>+</c>). msms.txt has the column only from MaxQuant 2.6.5.0; false before.</summary>
        [Name("Contaminant", "Potential contaminant")] [Optional] [TypeConverter(typeof(MaxQuantFlagConverter))]
        public bool IsContaminant { get; set; }

        /// <summary>The evidence.txt row (its id) this identification belongs to.</summary>
        [Name("Evidence ID")] [TypeConverter(typeof(MaxQuantIntConverter))]
        public int? EvidenceId { get; set; }

        [Name("Peptide ID")] [Optional] [TypeConverter(typeof(MaxQuantIntConverter))]
        public int? PeptideId { get; set; }

        [Name("Mod. peptide ID")] [Optional] [TypeConverter(typeof(MaxQuantIntConverter))]
        public int? ModifiedPeptideId { get; set; }

        /// <summary>The proteinGroups.txt ids, <c>;</c>-separated.</summary>
        [Name("Protein group IDs")] [Optional] public string? ProteinGroupIds { get; set; }

        /// <summary>The proteins, in order; empty for a decoy row that lists none.</summary>
        [Ignore] public IReadOnlyList<string> Accessions => MaxQuantTables.SplitList(Proteins);
    }
}
