using System;
using System.Collections.Generic;
using System.Linq;
using System.Security.Cryptography;
using System.Text;
using Proteomics;

namespace UsefulProteomicsDatabases.Ensembl
{
    /// <summary>
    /// One protein sequence under one accession, however many search databases hold it. Two releases of an entry
    /// whose sequence changed are two of these.
    /// </summary>
    public sealed class CorrespondenceProtein
    {
        internal CorrespondenceProtein(string species, string sequenceSha256, Protein protein,
            IReadOnlyList<string> geneIds, GeneResolutionOutcome? resolutionOutcome, IReadOnlyList<string> searchDatabases)
        {
            Species = species;
            Accession = protein.Accession;
            Sequence = protein.BaseSequence;
            SequenceSha256 = sequenceSha256;
            GeneIds = geneIds;
            ResolutionOutcome = resolutionOutcome;
            SearchDatabaseSha256s = searchDatabases;
            VariantProtein = protein.AppliedSequenceVariations.Count > 0 ? protein : null;
        }

        public string Species { get; }

        /// <summary>The accession as the search database reports it, isoform or variant suffix included.</summary>
        public string Accession { get; }

        /// <summary>The sequence as the search database holds it, with any variant applied.</summary>
        public string Sequence { get; }

        /// <summary>Lower-case hex sha256 of <see cref="Sequence"/>.</summary>
        public string SequenceSha256 { get; }

        /// <summary>
        /// The protein's genes, in ordinal order: those whose link Ensembl's cross-reference agrees with, or whose
        /// accession it has not heard of (<see cref="EnsemblXrefAgreement.Agrees"/> or <see cref="EnsemblXrefAgreement.Silent"/>).
        /// More than one for a multi-gene entry.
        /// When the databases link different genes, every one is here.
        /// </summary>
        public IReadOnlyList<string> GeneIds { get; }

        /// <summary>
        /// Why <see cref="GeneIds"/> is empty; null when it is not. Resolved or MultiGene here means the database
        /// links a gene, Ensembl links the accession elsewhere, and none of Ensembl's genes is in the gene set.
        /// </summary>
        public GeneResolutionOutcome? ResolutionOutcome { get; }

        /// <summary>The databases that hold this accession with this sequence, in the order they were given.</summary>
        public IReadOnlyList<string> SearchDatabaseSha256s { get; }

        /// <summary>Whether this is a sequence-variant proteoform rather than a database entry.</summary>
        public bool IsVariant => VariantProtein != null;

        internal Protein VariantProtein { get; }
    }

    /// <summary>
    /// The proteins of one species that residues are mapped from and to: the union of any number of search
    /// databases, each distinct (accession, sequence) held once.
    /// </summary>
    public sealed class CorrespondenceProteome
    {
        private readonly Dictionary<string, List<CorrespondenceProtein>> _byAccession = new(StringComparer.Ordinal);
        private readonly Dictionary<string, List<CorrespondenceProtein>> _entriesByGene = new(StringComparer.Ordinal);

        private CorrespondenceProteome(string species, EnsemblGeneSet geneSet, IReadOnlyList<CorrespondenceProtein> proteins)
        {
            Species = species;
            GeneSet = geneSet;
            Proteins = proteins;
            foreach (var protein in proteins)
            {
                Add(_byAccession, protein.Accession, protein);
                if (!protein.IsVariant)
                {
                    foreach (string gene in protein.GeneIds)
                    {
                        Add(_entriesByGene, gene, protein);
                    }
                }
            }
        }

        /// <summary>The species, an Ensembl production name (e.g. "homo_sapiens").</summary>
        public string Species { get; }

        /// <summary>The gene set the proteins' genes were counted against.</summary>
        public EnsemblGeneSet GeneSet { get; }

        /// <summary>Every protein, in ordinal order of accession and then of sequence sha256.</summary>
        public IReadOnlyList<CorrespondenceProtein> Proteins { get; }

        /// <summary>Every sequence held under an accession: usually one, empty when no database has it.</summary>
        public IReadOnlyList<CorrespondenceProtein> WithAccession(string accession) =>
            accession != null && _byAccession.TryGetValue(accession, out var found) ? found : Array.Empty<CorrespondenceProtein>();

        /// <summary>
        /// The database entries of a gene, isoforms that are entries of their own included. Variant proteoforms are
        /// not entries, so they are never a target.
        /// </summary>
        public IReadOnlyList<CorrespondenceProtein> EntriesOfGene(string geneId) =>
            geneId != null && _entriesByGene.TryGetValue(geneId, out var found) ? found : Array.Empty<CorrespondenceProtein>();

        /// <summary>Reads the proteins of one or more search databases of one species and resolves each to its genes.</summary>
        /// <param name="species">The species, as the orthology snapshot names it.</param>
        /// <param name="resolver">The species' gene resolver. It needs Ensembl's cross-references: without them no
        /// row says whether Ensembl agrees, and no protein would have a gene.</param>
        /// <param name="databases">Each search database's sha256 (of the decompressed file) and its proteins.</param>
        /// <exception cref="ArgumentException">The resolver has no cross-references, a database is repeated, or a
        /// protein is a decoy.</exception>
        public static CorrespondenceProteome Build(string species, EnsemblGeneResolver resolver,
            IEnumerable<(string Sha256, IEnumerable<Protein> Proteins)> databases)
        {
            ArgumentException.ThrowIfNullOrEmpty(species);
            ArgumentNullException.ThrowIfNull(resolver);
            ArgumentNullException.ThrowIfNull(databases);
            if (resolver.Xrefs == null)
            {
                throw new ArgumentException("The resolver has no Ensembl cross-references, so no protein would have a gene.", nameof(resolver));
            }

            var merged = new Dictionary<(string Accession, string Sequence), Merged>();
            var seen = new HashSet<string>(StringComparer.Ordinal);
            foreach (var (sha256, proteins) in databases)
            {
                ArgumentException.ThrowIfNullOrEmpty(sha256, nameof(databases));
                if (!seen.Add(sha256))
                {
                    throw new ArgumentException($"The search database {sha256} was given twice.", nameof(databases));
                }
                foreach (var protein in proteins)
                {
                    if (protein.IsDecoy)
                    {
                        throw new ArgumentException($"{protein.Accession} is a decoy. Load the database without decoys.", nameof(databases));
                    }
                    var key = (protein.Accession, protein.BaseSequence);
                    if (!merged.TryGetValue(key, out var entry))
                    {
                        merged[key] = entry = new Merged(protein);
                    }
                    entry.Add(sha256, resolver.Resolve(protein, sha256));
                }
            }

            return new CorrespondenceProteome(species, resolver.GeneSet, merged.Values
                .Select(m => m.ToProtein(species))
                .OrderBy(p => p.Accession, StringComparer.Ordinal).ThenBy(p => p.SequenceSha256, StringComparer.Ordinal)
                .ToList());
        }

        /// <summary>Lower-case hex sha256 of a sequence's one-letter codes, as the database holds them.</summary>
        internal static string Sha256(string sequence) =>
            Convert.ToHexString(SHA256.HashData(Encoding.UTF8.GetBytes(sequence))).ToLowerInvariant();

        private static void Add(Dictionary<string, List<CorrespondenceProtein>> index, string key, CorrespondenceProtein protein)
        {
            if (!index.TryGetValue(key, out var list))
            {
                index[key] = list = new List<CorrespondenceProtein>();
            }
            list.Add(protein);
        }

        private sealed class Merged
        {
            private readonly Protein _protein;
            private readonly SortedSet<string> _genes = new(StringComparer.Ordinal);
            private readonly List<string> _databases = new();
            private GeneResolutionOutcome? _outcome;

            internal Merged(Protein protein) => _protein = protein;

            internal void Add(string database, IReadOnlyList<GeneResolution> rows)
            {
                if (_databases.Count == 0 || _databases[^1] != database)
                {
                    _databases.Add(database);
                }
                _genes.UnionWith(rows.Where(r => r.EnsemblXrefAgreement is EnsemblXrefAgreement.Agrees or EnsemblXrefAgreement.Silent)
                    .Select(r => r.GeneId));
                _outcome ??= rows[0].Outcome;
            }

            internal CorrespondenceProtein ToProtein(string species) => new(species,
                Sha256(_protein.BaseSequence), _protein, _genes.ToList(), _genes.Count == 0 ? _outcome : null, _databases);
        }
    }
}
