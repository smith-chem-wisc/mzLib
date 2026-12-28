using System;
using System.Collections.Generic;
using System.IO;
using System.Linq;
using MzLibUtil;
using Omics.BioPolymerGroup;
using Proteomics;

namespace UsefulProteomicsDatabases.Ensembl
{
    /// <summary>
    /// How an accession met the gene set. Every accession gets exactly one, so "we did not look",
    /// "the source has nothing" and "the source knows it only on an ALT haplotype" never share a null.
    /// </summary>
    public enum GeneResolutionOutcome
    {
        /// <summary>Exactly one gene on the assembly the gene set covers.</summary>
        Resolved,

        /// <summary>More than one gene on that assembly. One row per gene; never a pick.</summary>
        MultiGene,

        /// <summary>
        /// The source links the accession only to genes outside the gene set -- with the primary-assembly
        /// GTF, ALT haplotypes, patches and scaffolds. The source has an answer, just not one on the
        /// assembly every other row is counted against.
        /// </summary>
        OffPrimaryOnly,

        /// <summary>A well-formed accession the source links to no gene.</summary>
        NotInSource,

        /// <summary>
        /// Not a UniProt or RefSeq accession, and the source links it to nothing -- a decoy or
        /// entrapment prefix, or a mangled id. Kept apart from NotInSource so a data problem is not read
        /// as a biology result.
        /// </summary>
        UnrecognizedAccession,

        /// <summary>
        /// Flagged a contaminant. Never mapped, even when it would resolve, and never silently dropped.
        /// </summary>
        ContaminantNotMapped
    }

    /// <summary>
    /// How Ensembl's own cross-reference relates to one (accession, gene) row. It separates the two things
    /// EnsemblXrefAgrees == false can mean: Ensembl links the accession to other genes, or Ensembl has never
    /// heard of the accession (often a UniProt accession newer than the Ensembl release). Like EnsemblXrefAgrees,
    /// a row has none (null) when it has no gene, and no row has one when no cross-reference was given.
    /// </summary>
    public enum EnsemblXrefAgreement
    {
        /// <summary>
        /// The cross-reference links this accession to this gene: exactly the rows where EnsemblXrefAgrees is true.
        /// </summary>
        Agrees,

        /// <summary>
        /// The cross-reference has no row for the accession, nor for its entry. Ensembl has not heard of it, so it
        /// neither confirms nor contradicts the search database's link.
        /// </summary>
        Silent,

        /// <summary>
        /// The cross-reference knows the accession but links it to other genes, not this one. Those genes may be in
        /// the gene set (then each has a row of its own, Source <see cref="EnsemblGeneResolver.EnsemblXrefSource"/>)
        /// or outside it (then no row shows them).
        /// </summary>
        Disagrees
    }

    /// <summary>
    /// One row of a resolution: one (accession, gene) pair, or one outcome row for an accession with
    /// no gene. Restrictions are columns, never modes -- a consumer filters on Outcome and can see what
    /// it dropped.
    ///
    /// Source says which source linked the gene. Outcome and GeneCount always describe the search
    /// database's own links, so filtering to <see cref="EnsemblGeneResolver.SearchDatabaseSource"/> gives
    /// the search database's view unchanged; filtering to EnsemblXrefAgrees == true gives Ensembl's.
    /// EnsemblXrefAgreement splits the rows where it is false into Silent and Disagrees, so "Ensembl agrees, or
    /// has not heard of the accession" is a filter too.
    ///
    /// A row with Source <see cref="EnsemblGeneResolver.NcbiGeneSource"/> was linked in two steps, by the NCBI Gene id
    /// in NcbiGeneId. Filtering that source out gives the direct links alone.
    /// </summary>
    public sealed record GeneResolution(
        string Accession,
        string EntryAccession,
        int? Isoform,
        AccessionNamespace Namespace,
        GeneResolutionOutcome Outcome,
        int GeneCount,
        string GeneId,
        string VersionedGeneId,
        string GeneSymbol,
        string GeneBiotype,
        int OffPrimaryGenes,
        string UniProtGeneName,
        string Source,
        string SearchDatabaseSha256,
        string GeneSetRelease,
        string GeneSetSha256,
        bool? EnsemblXrefAgrees,
        string EnsemblXrefInfoType,
        string EnsemblXrefSha256,
        EnsemblXrefAgreement? EnsemblXrefAgreement,
        string NcbiGeneId,
        string NcbiGeneXrefSha256);

    /// <summary>
    /// Resolves proteins to stable Ensembl gene ids, counted against one release's gene set.
    ///
    /// The gene links are read from the search database itself (Protein.EnsemblGeneReferences), so a
    /// resolution is keyed on (accession, search database sha256) and never on a display symbol. A
    /// protein-group TSV's Gene column is the first gene name per protein, '|'-joined; it can be empty
    /// for a protein, it cannot express several genes, and it differs by database format. This is the
    /// replacement for reading it.
    /// </summary>
    public sealed class EnsemblGeneResolver
    {
        /// <summary>The Source value for rows resolved from the search database's own dbReferences.</summary>
        public const string SearchDatabaseSource = "search_database_dbreference";

        /// <summary>
        /// The Source value for a gene Ensembl's cross-reference links to the accession and the search
        /// database does not. These rows carry the search database's Outcome, so they never change it.
        /// </summary>
        public const string EnsemblXrefSource = "ensembl_xref";

        /// <summary>
        /// The Source value for a gene reached through an NCBI Gene id: the search database links the entry to the id,
        /// and Ensembl links the id to the gene. Only an entry that neither direct source links to a gene of the set has
        /// such rows, and they carry the search database's Outcome, so they never change it.
        /// </summary>
        public const string NcbiGeneSource = "ncbi_gene";

        /// <param name="geneSet">The release gene set every resolution is counted against.</param>
        /// <param name="xrefs">Optional: Ensembl's own cross-references. They say per gene row whether Ensembl
        /// agrees with the search database's link, and add a row (Source <see cref="EnsemblXrefSource"/>) for
        /// every gene in the set Ensembl links and the search database does not, so that neither source's
        /// answer is dropped. Without it, agreement is unknown (null), not false, and no such rows exist.</param>
        /// <param name="ncbiGenes">Optional: Ensembl's NCBI Gene cross-references (the release's .entrez.tsv.gz). An entry
        /// that neither the search database nor <paramref name="xrefs"/> links to a gene in the set gets a row (Source
        /// <see cref="NcbiGeneSource"/>) for every gene its NCBI Gene ids reach. Every other entry's rows are the same
        /// with or without it.</param>
        public EnsemblGeneResolver(EnsemblGeneSet geneSet, EnsemblXrefTable xrefs = null, EnsemblXrefTable ncbiGenes = null)
        {
            GeneSet = geneSet ?? throw new ArgumentNullException(nameof(geneSet));
            Xrefs = xrefs;
            NcbiGenes = ncbiGenes;
        }

        /// <summary>The gene set every resolution is counted against.</summary>
        public EnsemblGeneSet GeneSet { get; }

        /// <summary>Ensembl's cross-references used for the agreement column, or null.</summary>
        public EnsemblXrefTable Xrefs { get; }

        /// <summary>Ensembl's NCBI Gene cross-references used for entries with no direct link, or null.</summary>
        public EnsemblXrefTable NcbiGenes { get; }

        /// <summary>
        /// Every row for one protein. Never empty: a protein always gets at least one outcome.
        /// </summary>
        /// <param name="protein">A protein as loaded from the search database.</param>
        /// <param name="searchDatabaseSha256">The sha256 of the decompressed database the search read.</param>
        public IReadOnlyList<GeneResolution> Resolve(Protein protein, string searchDatabaseSha256)
        {
            ArgumentNullException.ThrowIfNull(protein);

            // A sequence-variant proteoform ("P12345_S70N", as LoadProteinXML names applied variants) is
            // not an accession grammar, but it is a known entry: the entry, its grammar and its gene
            // links come from the consensus, while the verbatim accession is kept as the search reported it.
            var entry = protein.ConsensusVariant as Protein ?? protein;
            var accession = entry.Accession.ParseProteinAccession() with { Verbatim = protein.Accession };
            string uniProtGeneName = PrimaryGeneName(protein) ?? PrimaryGeneName(entry);

            GeneResolution Row(GeneResolutionOutcome outcome, int geneCount = 0, string geneId = null,
                string versionedGeneId = null, int offPrimary = 0, string source = SearchDatabaseSource, string ncbiGeneId = null)
            {
                EnsemblGene gene = null;
                if (geneId != null) GeneSet.TryGetGene(geneId, out gene);
                bool? agrees = null;
                EnsemblXrefAgreement? agreement = null;
                string xrefInfo = null;
                if (geneId != null && Xrefs != null)
                {
                    agrees = XrefLink(accession, geneId, out xrefInfo);
                    agreement = agrees.Value ? EnsemblXrefAgreement.Agrees
                        : XrefKnows(accession) ? EnsemblXrefAgreement.Disagrees
                        : EnsemblXrefAgreement.Silent;
                }

                return new GeneResolution(accession.Verbatim, accession.EntryAccession, accession.Isoform,
                    accession.Namespace, outcome, geneCount, geneId, versionedGeneId, gene?.Symbol, gene?.Biotype,
                    offPrimary, uniProtGeneName, source, searchDatabaseSha256, GeneSet.Release,
                    GeneSet.SourceSha256, agrees, xrefInfo, Xrefs?.SourceSha256, agreement,
                    ncbiGeneId, NcbiGenes?.SourceSha256);
            }

            if (protein.IsContaminant)
            {
                return new[] { Row(GeneResolutionOutcome.ContaminantNotMapped) };
            }

            // First versioned id seen per stable gene: one gene's transcripts share a gene version.
            var versionedByGene = new Dictionary<string, string>(StringComparer.Ordinal);
            var links = protein.EnsemblGeneReferences;
            if (links.Count == 0 && !ReferenceEquals(entry, protein))
            {
                links = entry.EnsemblGeneReferences;
            }

            foreach (var link in links)
            {
                versionedByGene.TryAdd(link.GeneId, link.VersionedGeneId);
            }

            var onAssembly = versionedByGene.Keys.Where(GeneSet.Contains).OrderBy(g => g, StringComparer.Ordinal).ToList();
            int offAssembly = versionedByGene.Count - onAssembly.Count;

            var rows = new List<GeneResolution>();
            GeneResolutionOutcome outcome;
            if (versionedByGene.Count == 0)
            {
                outcome = accession.Namespace == AccessionNamespace.Unrecognized
                    ? GeneResolutionOutcome.UnrecognizedAccession
                    : GeneResolutionOutcome.NotInSource;
                rows.Add(Row(outcome));
            }
            else if (onAssembly.Count == 0)
            {
                outcome = GeneResolutionOutcome.OffPrimaryOnly;
                rows.Add(Row(outcome, offPrimary: offAssembly));
            }
            else
            {
                outcome = onAssembly.Count == 1 ? GeneResolutionOutcome.Resolved : GeneResolutionOutcome.MultiGene;
                rows.AddRange(onAssembly.Select(g => Row(outcome, onAssembly.Count, g, versionedByGene[g], offAssembly)));
            }

            // Genes only Ensembl links, restricted to the same gene set so its ALT links stay out too. They
            // carry the search database's outcome and gene count: they add an answer, never change one.
            foreach (var geneId in XrefGenes(accession).Where(g => GeneSet.Contains(g) && !versionedByGene.ContainsKey(g)))
            {
                rows.Add(Row(outcome, onAssembly.Count, geneId, VersionInSet(geneId), offAssembly, EnsemblXrefSource));
            }

            // Last, and only for an entry that still has no gene: through its NCBI Gene ids. A direct link is never
            // second-guessed, and several genes are several rows here too.
            if (NcbiGenes != null && rows.All(r => r.GeneId == null))
            {
                var ncbiIds = protein.NcbiGeneIds.Count > 0 ? protein.NcbiGeneIds : entry.NcbiGeneIds;
                foreach (var link in ncbiIds
                    .SelectMany(id => NcbiGenes.GenesFor(id).Select(g => (g.GeneId, NcbiGeneId: id)))
                    .Where(l => GeneSet.Contains(l.GeneId))
                    .DistinctBy(l => l.GeneId)
                    .OrderBy(l => l.GeneId, StringComparer.Ordinal))
                {
                    rows.Add(Row(outcome, onAssembly.Count, link.GeneId, VersionInSet(link.GeneId), offAssembly, NcbiGeneSource, link.NcbiGeneId));
                }
            }

            return rows;
        }

        /// <summary>The versioned id of a gene of the set that no search-database link spelled out, or null when the set has no version.</summary>
        private string VersionInSet(string geneId) =>
            GeneSet.TryGetGene(geneId, out var gene) && gene.Version is int v ? $"{geneId}.{v}" : null;

        /// <summary>Resolves every protein, in order.</summary>
        public IEnumerable<GeneResolution> ResolveAll(IEnumerable<Protein> proteins, string searchDatabaseSha256)
        {
            ArgumentNullException.ThrowIfNull(proteins);
            foreach (var protein in proteins)
            {
                foreach (var row in Resolve(protein, searchDatabaseSha256))
                {
                    yield return row;
                }
            }
        }

        /// <summary>
        /// Whether Ensembl's xref links this accession to this gene: the verbatim accession's own row first
        /// (isoform accessions have rows of their own), then its entry's.
        /// </summary>
        private bool XrefLink(ProteinAccession accession, string geneId, out string infoType)
        {
            if (Xrefs.ContainsAccession(accession.Verbatim))
            {
                return Xrefs.TryGetLink(accession.Verbatim, geneId, out infoType);
            }

            return Xrefs.TryGetLink(accession.EntryAccession, geneId, out infoType);
        }

        /// <summary>
        /// The genes Ensembl's xref links to the accession: the verbatim accession's own rows when it has
        /// any, else its entry's -- the same precedence as <see cref="XrefLink"/>.
        /// </summary>
        private IEnumerable<string> XrefGenes(ProteinAccession accession)
        {
            if (Xrefs == null)
            {
                return Enumerable.Empty<string>();
            }

            string key = Xrefs.ContainsAccession(accession.Verbatim) ? accession.Verbatim : accession.EntryAccession;
            return Xrefs.GenesFor(key).Select(g => g.GeneId);
        }

        /// <summary>
        /// Whether Ensembl's xref has any row for the accession or for its entry, the two keys
        /// <see cref="XrefLink"/> looks in. False means Ensembl has not heard of the accession at all.
        /// </summary>
        private bool XrefKnows(ProteinAccession accession) =>
            Xrefs.ContainsAccession(accession.Verbatim) || Xrefs.ContainsAccession(accession.EntryAccession);

        /// <summary>
        /// The entry's primary gene name, as the search database wrote it. A label only -- read once from
        /// bytes pinned by the database hash, so it cannot come out ragged across datasets.
        /// </summary>
        private static string PrimaryGeneName(Protein protein) =>
            protein.GeneNames?.FirstOrDefault(n => n.Item1 == "primary")?.Item2;
    }

    /// <summary>
    /// Writes resolutions as a long-format table: one row per (accession, gene), never a '|'-joined
    /// cell. Column names are snake_case because this is a data-interchange table whose names are a
    /// contract with its consumers. Nulls are empty cells; every row still carries an outcome saying why.
    /// </summary>
    public static class GeneResolutionTsv
    {
        public static readonly IReadOnlyList<TsvColumn<GeneResolution>> Schema = new List<TsvColumn<GeneResolution>>
        {
            new("accession", r => r.Accession),
            new("entry_accession", r => r.EntryAccession),
            new("isoform", r => r.Isoform?.ToString()),
            new("namespace", r => r.Namespace.ToString().ToLowerInvariant()),
            new("outcome", r => OutcomeName(r.Outcome)),
            new("n_genes", r => r.GeneCount.ToString()),
            new("gene_id", r => r.GeneId),
            new("versioned_gene_id", r => r.VersionedGeneId),
            new("gene_symbol", r => r.GeneSymbol),
            new("gene_biotype", r => r.GeneBiotype),
            new("off_primary_genes", r => r.OffPrimaryGenes.ToString()),
            new("uniprot_gene_name", r => r.UniProtGeneName),
            new("source", r => r.Source),
            new("search_database_sha256", r => r.SearchDatabaseSha256),
            new("gene_set_release", r => r.GeneSetRelease),
            new("gene_set_sha256", r => r.GeneSetSha256),
            new("ensembl_xref_agrees", r => r.EnsemblXrefAgrees switch { true => "true", false => "false", null => null }),
            new("ensembl_xref_info_type", r => r.EnsemblXrefInfoType),
            new("ensembl_xref_sha256", r => r.EnsemblXrefSha256),
            new("ensembl_xref_agreement", r => AgreementName(r.EnsemblXrefAgreement)),
            new("ncbi_gene_id", r => r.NcbiGeneId),
            new("ncbi_gene_xref_sha256", r => r.NcbiGeneXrefSha256),
        };

        /// <summary>
        /// Writes the header and one line per row. Lines end in "\n" whatever <paramref name="output"/>'s
        /// NewLine is, so the table's bytes do not depend on the machine that wrote it.
        /// </summary>
        /// <exception cref="ArgumentException">A value contains a tab or line break, which would shift the
        /// row; nothing is escaped, so it is refused rather than written.</exception>
        public static void Write(TextWriter output, IEnumerable<GeneResolution> rows)
        {
            ArgumentNullException.ThrowIfNull(output);
            ArgumentNullException.ThrowIfNull(rows);

            output.Write(TsvWriter.HeaderLine(Schema));
            output.Write('\n');
            foreach (var row in rows)
            {
                foreach (var column in Schema)
                {
                    EnsemblGeneSetWriter.RejectSeparators(column.GetValue(row), column.Header, row.Accession);
                }
                output.Write(TsvWriter.RowLine(Schema, row));
                output.Write('\n');
            }
        }

        /// <summary>The outcome as written in the table, e.g. "off_primary_only".</summary>
        public static string OutcomeName(GeneResolutionOutcome outcome) => outcome switch
        {
            GeneResolutionOutcome.Resolved => "resolved",
            GeneResolutionOutcome.MultiGene => "multi_gene",
            GeneResolutionOutcome.OffPrimaryOnly => "off_primary_only",
            GeneResolutionOutcome.NotInSource => "not_in_source",
            GeneResolutionOutcome.UnrecognizedAccession => "unrecognized_accession",
            GeneResolutionOutcome.ContaminantNotMapped => "contaminant_not_mapped",
            _ => throw new ArgumentOutOfRangeException(nameof(outcome), outcome, null)
        };

        /// <summary>The agreement as written in the table, e.g. "silent"; null (an empty cell) when a row has none.</summary>
        public static string AgreementName(EnsemblXrefAgreement? agreement) => agreement switch
        {
            null => null,
            EnsemblXrefAgreement.Agrees => "agrees",
            EnsemblXrefAgreement.Silent => "silent",
            EnsemblXrefAgreement.Disagrees => "disagrees",
            _ => throw new ArgumentOutOfRangeException(nameof(agreement), agreement, null)
        };
    }
}
