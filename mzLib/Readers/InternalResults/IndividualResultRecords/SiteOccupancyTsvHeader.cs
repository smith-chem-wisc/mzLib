namespace Readers
{
    /// <summary>
    /// The column names of the site-occupancy table (<see cref="SiteOccupancyFromTsv"/>). DDA and DIA share them:
    /// MetaMorpheus writes a DDA search's sites as <c>AllSiteOccupancy.tsv</c> and a DIA search's as
    /// <c>AllDiaSiteOccupancy.tsv</c>, one format in two files, so the two are never pooled.
    /// </summary>
    public static class SiteOccupancyTsvHeader
    {
        /// <summary>The protein group, named as the search's protein-group table names it; blank on the rows of a DIA search
        /// that inferred none.</summary>
        public const string ProteinGroup = "Protein Group";

        /// <summary>The protein the site is on: a member of the group, where there is one.</summary>
        public const string ProteinAccession = "Protein Accession";

        /// <summary>The site's position as an occupancy cell writes it (<c>pos{p}</c>): 0 is the protein N-terminus,
        /// 1 to the length are residues, and length + 1 is the C-terminus.</summary>
        public const string Position = "Position";

        /// <summary>The residue at the position; blank at a terminus.</summary>
        public const string Residue = "Residue";

        /// <summary>The modification's <c>IdWithMotif</c>, as an occupancy cell names it.</summary>
        public const string Modification = "Modification";

        /// <summary>The sample group's label, as the protein-group table's column names carry it.</summary>
        public const string Sample = "Sample";

        /// <summary>The spectra file's name without its extension; blank when the sample group pools several runs.</summary>
        public const string Run = "Run";

        /// <summary>What the value is per: one run (<c>run</c>) or a sample group of several (<c>sample_group</c>).</summary>
        public const string Grouping = "Grouping";

        /// <summary>What the value is (<see cref="SiteOccupancyState"/>).</summary>
        public const string State = "State";

        /// <summary>The occupancy, a fraction in (0, 1], on quantified rows only.</summary>
        public const string Occupancy = "Occupancy";

        /// <summary>The summed quantity of the forms carrying the modification at the site.</summary>
        public const string ModifiedQuantity = "Modified Quantity";

        /// <summary>The summed quantity of the forms covering the site, modified or not.</summary>
        public const string CoveringQuantity = "Covering Quantity";

        /// <summary>On quantified rows: no form covering the site without the modification has a quantity, so the
        /// occupancy is 1 and the unmodified form may be present below detection.</summary>
        public const string Ceiling = "Ceiling";

        /// <summary>How many of the covering evidence carry the modification at the site.</summary>
        public const string ModifiedEvidence = "Modified Evidence";

        /// <summary>How much evidence covers the site, modified or not.</summary>
        public const string CoveringEvidence = "Covering Evidence";

        /// <summary>What the evidence counts: <c>psm</c> (DDA) or <c>peptidoform</c> (DIA).</summary>
        public const string EvidenceUnit = "Evidence Unit";

        /// <summary>DIA, on below_floor rows: the modified forms' summed floor; blank when unknown.</summary>
        public const string ModifiedFloor = "Modified Floor";

        /// <summary>DIA, on below_floor rows: the occupancy's upper limit; blank when the floor is unknown.</summary>
        public const string OccupancyBound = "Occupancy Bound";

        /// <summary>DIA: the same peptide was also reported in the run with this modification at another position.</summary>
        public const string IsomerReported = "Isomer Reported";
    }
}
