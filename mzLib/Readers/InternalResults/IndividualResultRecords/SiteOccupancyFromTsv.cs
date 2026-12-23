using System.Globalization;
using System.Text;
using CsvHelper.Configuration;
using CsvHelper.Configuration.Attributes;

namespace Readers
{
    /// <summary>
    /// What a site-occupancy row's value is, written by the name each member carries. DDA rows use the first four
    /// (<c>DEF-OCC-COUNTONLY</c>'s state table, with <c>covered_zero</c> read as a bound), DIA rows
    /// <see cref="Quantified"/> and the last three (<c>DEF-OCC-DIA</c>). Only <see cref="Quantified"/> has an occupancy.
    /// </summary>
    public enum SiteOccupancyState
    {
        /// <summary>The modified form was quantified: a measurement in (0, 1].</summary>
        [Name("quantified")] Quantified,

        /// <summary>DDA: the modified form was identified but never quantified, while covering forms were. Censored.</summary>
        [Name("floor")] Floor,

        /// <summary>DDA: the modified form was identified, and nothing covering the site was quantified.</summary>
        [Name("count_only")] CountOnly,

        /// <summary>DDA: covered, never seen modified. A bound, not a measured zero.</summary>
        [Name("covered_zero")] CoveredZero,

        /// <summary>DIA: every modified form is below its floor, and a covering form has a quantity.</summary>
        [Name("below_floor")] BelowFloor,

        /// <summary>DIA: a modified form has a row, none has a quantity, and the site is not below_floor.</summary>
        [Name("identified_only")] IdentifiedOnly,

        /// <summary>DIA: no modified form has a row, and a covering form has one. A bound, never 0.</summary>
        [Name("not_detected")] NotDetected,
    }

    /// <summary>What a site-occupancy value is per (<c>DEF-OCC-GROUPING</c>).</summary>
    public enum SiteOccupancyGrouping
    {
        /// <summary>One run: the row's <see cref="SiteOccupancyFromTsv.Run"/>.</summary>
        [Name("run")] Run,

        /// <summary>A sample group pooling several runs (fractions or technical replicates).</summary>
        [Name("sample_group")] SampleGroup,
    }

    /// <summary>What a site-occupancy row's evidence counts.</summary>
    public enum SiteOccupancyEvidenceUnit
    {
        /// <summary>DDA: PSMs (<c>DEF-OCC-COUNT</c>).</summary>
        [Name("psm")] Psm,

        /// <summary>DIA: peptidoforms with a row in the run (<c>DEF-OCC-DIA</c>).</summary>
        [Name("peptidoform")] Peptidoform,
    }

    /// <summary>
    /// One row of the site-occupancy table: one modification at one position of one protein of a protein group, in one
    /// sample. DDA and DIA share the format (QuantProject's OCCTABLE, <c>DEF-OCC-DIA</c>); columns one of them does not
    /// fill are blank on its rows. A blank is "no value" and is never written as 0. Numbers are written to round trip.
    /// Columns are read by name; the writer writes them in the order declared here. <see cref="SiteOccupancyFile"/>
    /// refuses a row whose state does not fit its numbers, on writing and on reading.
    /// </summary>
    public record SiteOccupancyFromTsv
    {
        [Ignore]
        public static CsvConfiguration CsvConfiguration => new(CultureInfo.InvariantCulture)
        {
            Encoding = Encoding.UTF8,
            HasHeaderRecord = true,
            Delimiter = "\t",
        };

        /// <summary>The protein group, named as the search's protein-group table names it; empty on the rows of a DIA search
        /// that inferred none. Such a site has a row on every protein it may be on, so those rows are not a count of sites
        /// (<c>DEF-OCC-DIA</c>).</summary>
        [Name(SiteOccupancyTsvHeader.ProteinGroup)]
        public string ProteinGroup { get; set; } = "";

        /// <summary>The protein the site is on, a member of <see cref="ProteinGroup"/> where there is one.</summary>
        [Name(SiteOccupancyTsvHeader.ProteinAccession)]
        public string ProteinAccession { get; set; } = "";

        /// <summary>The position exactly as the occupancy cell's <c>pos{p}</c> (<c>DEF-OCC-KEY</c>): 0 is the protein
        /// N-terminus, 1 to the length are residues, length + 1 is the C-terminus.</summary>
        [Name(SiteOccupancyTsvHeader.Position)]
        public int Position { get; set; }

        /// <summary>The residue at <see cref="Position"/>; null at a terminus.</summary>
        [Name(SiteOccupancyTsvHeader.Residue)]
        public char? Residue { get; set; }

        /// <summary>The modification's <c>IdWithMotif</c>, as the occupancy cell names it.</summary>
        [Name(SiteOccupancyTsvHeader.Modification)]
        public string Modification { get; set; } = "";

        /// <summary>The sample group's label, verbatim as the protein-group table's column names carry it.</summary>
        [Name(SiteOccupancyTsvHeader.Sample)]
        public string Sample { get; set; } = "";

        /// <summary>The spectra file's name without its extension (<c>-calib</c> when calibrated); empty when
        /// <see cref="Grouping"/> is <see cref="SiteOccupancyGrouping.SampleGroup"/>.</summary>
        [Name(SiteOccupancyTsvHeader.Run)]
        public string Run { get; set; } = "";

        [Name(SiteOccupancyTsvHeader.Grouping)]
        public SiteOccupancyGrouping Grouping { get; set; }

        [Name(SiteOccupancyTsvHeader.State)]
        public SiteOccupancyState State { get; set; }

        /// <summary>The occupancy, in (0, 1], on <see cref="SiteOccupancyState.Quantified"/> rows; null on every other.</summary>
        [Name(SiteOccupancyTsvHeader.Occupancy)]
        [Format("R")]
        public double? Occupancy { get; set; }

        /// <summary>The summed quantity of the modified forms; null when none has one. Never 0.</summary>
        [Name(SiteOccupancyTsvHeader.ModifiedQuantity)]
        [Format("R")]
        public double? ModifiedQuantity { get; set; }

        /// <summary>The summed quantity of the forms covering the site, modified or not; null when none has one.</summary>
        [Name(SiteOccupancyTsvHeader.CoveringQuantity)]
        [Format("R")]
        public double? CoveringQuantity { get; set; }

        /// <summary>On <see cref="SiteOccupancyState.Quantified"/> rows: true when no covering form without the
        /// modification has a quantity, so the occupancy is 1. Null on every other row.</summary>
        [Name(SiteOccupancyTsvHeader.Ceiling)]
        [BooleanTrueValues("true")]
        [BooleanFalseValues("false")]
        public bool? Ceiling { get; set; }

        /// <summary>The evidence carrying the modification at the site, in <see cref="EvidenceUnit"/>.</summary>
        [Name(SiteOccupancyTsvHeader.ModifiedEvidence)]
        public int ModifiedEvidence { get; set; }

        /// <summary>The evidence covering the site, modified or not, in <see cref="EvidenceUnit"/>.</summary>
        [Name(SiteOccupancyTsvHeader.CoveringEvidence)]
        public int CoveringEvidence { get; set; }

        [Name(SiteOccupancyTsvHeader.EvidenceUnit)]
        public SiteOccupancyEvidenceUnit EvidenceUnit { get; set; }

        /// <summary>DIA <see cref="SiteOccupancyState.BelowFloor"/> rows: the modified forms' summed floor; null when
        /// unknown, and on every other row.</summary>
        [Name(SiteOccupancyTsvHeader.ModifiedFloor)]
        [Format("R")]
        public double? ModifiedFloor { get; set; }

        /// <summary>DIA <see cref="SiteOccupancyState.BelowFloor"/> rows: the occupancy's upper limit,
        /// floor / (floor + covering quantity); null when the floor is unknown, and on every other row.</summary>
        [Name(SiteOccupancyTsvHeader.OccupancyBound)]
        [Format("R")]
        public double? OccupancyBound { get; set; }

        /// <summary>DIA rows: true when, in the run, the same peptide with the same modifications was reported with
        /// this one at another position. Null on DDA rows.</summary>
        [Name(SiteOccupancyTsvHeader.IsomerReported)]
        [BooleanTrueValues("true")]
        [BooleanFalseValues("false")]
        public bool? IsomerReported { get; set; }
    }
}
