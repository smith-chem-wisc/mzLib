using System;

namespace UsefulProteomicsDatabases.Ensembl
{
    /// <summary>The one relationship a residue was carried along.</summary>
    public enum ResidueEdgeKind
    {
        /// <summary>Between the proteins of two genes, along one row of the orthology snapshot.</summary>
        Homolog,

        /// <summary>From an isoform that is its own database entry (P02751-8) to its canonical entry (P02751).</summary>
        Isoform,

        /// <summary>From a sequence-variant proteoform (P12345_S70N) to the entry it was made from.</summary>
        Variant
    }

    /// <summary>
    /// Where a residue's chain of coordinate changes ended. Every row gets exactly one, so "no ortholog",
    /// "an ortholog, but a gap" and "the alignment was never reached" never share an empty result.
    /// </summary>
    public enum ResidueCorrespondenceOutcome
    {
        /// <summary>A residue corresponds, and it is the same amino acid.</summary>
        Identical,

        /// <summary>A residue corresponds, and it is a different amino acid. Whether that conserves a site is the caller's question.</summary>
        Substituted,

        /// <summary>The residue the caller supplied is not the one at that position. The coordinates are wrong, so nothing is mapped.</summary>
        ResidueMismatch,

        /// <summary>The position is outside the source sequence.</summary>
        PositionOutOfRange,

        /// <summary>The source protein has no gene (<see cref="CorrespondenceProtein.GeneIds"/>). ResolutionOutcome says why.</summary>
        GeneNotResolved,

        /// <summary>The snapshot holds no relationship of the requested types to the target species. PairStatus says how far Compara got.</summary>
        NoHomolog,

        /// <summary>The source residue is where the entry and its gene's Ensembl protein differ.</summary>
        NotOnEnsemblProtein,

        /// <summary>The two genes' proteins are in different Compara alignments (different gene trees), so no column joins them.</summary>
        NoSharedAlignment,

        /// <summary>The target protein has a gap in the source residue's alignment column.</summary>
        GapInTarget,

        /// <summary>The target residue is where the target entry and its gene's Ensembl protein differ.</summary>
        NotOnTargetEntry,

        /// <summary>
        /// No entry of the target species' search databases resolves to the target gene. The protein may still be there: an
        /// entry that neither its database nor Ensembl links to a gene cannot be a target. On an isoform edge: no
        /// database holds the canonical entry.
        /// </summary>
        TargetGeneNotInDatabase,

        /// <summary>The residue is in a region of the isoform its canonical entry does not have.</summary>
        IsoformSpecific,

        /// <summary>The residue is inside the span an insertion or deletion changed.</summary>
        VariantChangedSpan
    }

    /// <summary>
    /// One residue carried along one relationship: one row per source residue, relationship and target entry.
    /// Nothing is picked: a gene with two orthologs gives a row for each, and so does a gene with two entries.
    /// A refusal keeps every value known up to the step that failed and leaves the rest null.
    ///
    /// The source is keyed by the protein, (Accession, SequenceSha256, Position), not by a database file, so a
    /// sequence that several search databases hold has one set of rows.
    /// </summary>
    /// <param name="Species">The source protein's species, as the orthology snapshot names it.</param>
    /// <param name="Position">1-based on the source entry's own sequence. Nothing is moved to the canonical entry.</param>
    /// <param name="Residue">The residue read from the source sequence; null only for <see cref="ResidueCorrespondenceOutcome.PositionOutOfRange"/>.</param>
    /// <param name="Window">The residue with the seven on each side, '_' beyond either end (<see cref="ResidueCorrespondenceMapper.Window"/>); null with Residue.</param>
    /// <param name="TargetPosition">Null exactly when the outcome is neither Identical nor Substituted.</param>
    /// <param name="ResolutionOutcome">For GeneNotResolved, the gene resolution's own outcome; otherwise null.</param>
    /// <param name="PairStatus">For NoHomolog between two species, the source gene's status in the target species; otherwise null.</param>
    /// <param name="HomologyId">Homolog rows: the snapshot's relationship, verbatim.</param>
    /// <param name="EnsemblPosition">Homolog rows: the source residue on its gene's Ensembl protein.</param>
    /// <param name="TargetEnsemblPosition">Homolog rows: the corresponding residue on the target gene's Ensembl protein.</param>
    public sealed record ResidueCorrespondence(
        string Species, string Accession, string SequenceSha256, int Position, char? Residue, string Window,
        ResidueEdgeKind EdgeKind,
        string TargetSpecies, string TargetAccession, string TargetSequenceSha256, int? TargetPosition, char? TargetResidue,
        ResidueCorrespondenceOutcome Outcome,
        GeneResolutionOutcome? ResolutionOutcome, OrthologyStatus? PairStatus,
        string GeneId, string TargetGeneId, string HomologyId, string RelationshipType,
        string EnsemblProtein, int? EnsemblPosition, string TargetEnsemblProtein, int? TargetEnsemblPosition)
    {
        /// <summary>The edge as written in a table, e.g. "homolog".</summary>
        public static string EdgeKindName(ResidueEdgeKind kind) => kind switch
        {
            ResidueEdgeKind.Homolog => "homolog",
            ResidueEdgeKind.Isoform => "isoform",
            ResidueEdgeKind.Variant => "variant",
            _ => throw new ArgumentOutOfRangeException(nameof(kind), kind, null)
        };

        /// <summary>The outcome as written in a table, e.g. "not_on_ensembl_protein".</summary>
        public static string OutcomeName(ResidueCorrespondenceOutcome outcome) => outcome switch
        {
            ResidueCorrespondenceOutcome.Identical => "identical",
            ResidueCorrespondenceOutcome.Substituted => "substituted",
            ResidueCorrespondenceOutcome.ResidueMismatch => "residue_mismatch",
            ResidueCorrespondenceOutcome.PositionOutOfRange => "position_out_of_range",
            ResidueCorrespondenceOutcome.GeneNotResolved => "gene_not_resolved",
            ResidueCorrespondenceOutcome.NoHomolog => "no_homolog",
            ResidueCorrespondenceOutcome.NotOnEnsemblProtein => "not_on_ensembl_protein",
            ResidueCorrespondenceOutcome.NoSharedAlignment => "no_shared_alignment",
            ResidueCorrespondenceOutcome.GapInTarget => "gap_in_target",
            ResidueCorrespondenceOutcome.NotOnTargetEntry => "not_on_target_entry",
            ResidueCorrespondenceOutcome.TargetGeneNotInDatabase => "target_gene_not_in_database",
            ResidueCorrespondenceOutcome.IsoformSpecific => "isoform_specific",
            ResidueCorrespondenceOutcome.VariantChangedSpan => "variant_changed_span",
            _ => throw new ArgumentOutOfRangeException(nameof(outcome), outcome, null)
        };
    }
}
