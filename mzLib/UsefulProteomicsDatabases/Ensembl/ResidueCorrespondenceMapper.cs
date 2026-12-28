using System;
using System.Collections.Concurrent;
using System.Collections.Generic;
using System.IO;
using System.Linq;
using MzLibUtil;
using Omics.BioPolymer;
using Omics.SequenceAlignment;
using Proteomics;

namespace UsefulProteomicsDatabases.Ensembl
{
    /// <summary>
    /// Finds which residue of another protein corresponds to a residue of a searched protein, through one stated
    /// relationship and one stated alignment, or says where the chain stopped.
    ///
    /// A homolog row is three coordinate changes along ONE relationship of the orthology snapshot:
    ///   1. the source entry to its gene's Ensembl protein (pairwise alignment);
    ///   2. that protein to the other gene's Ensembl protein (the column of Compara's gene-tree alignment);
    ///   3. the other gene's Ensembl protein to each of that gene's database entries (pairwise alignment).
    /// Only step 2 crosses a homology, so nothing is chained: a mouse residue reaches a rat residue through the
    /// mouse-rat relationship, never through human.
    ///
    /// Steps 1 and 3 and the isoform edge stay within one gene. Its two sequences are copies of one protein
    /// except where they were spliced or sequenced differently, so a residue is carried over only when it is the
    /// same amino acid in both and sits in an ungapped run of at least <see cref="MinimumRun"/> such residues.
    /// A global alignment also pairs the residues of two unrelated exons, and some of those match by chance.
    ///
    /// Instances are safe to use from several threads at once.
    /// </summary>
    public sealed class ResidueCorrespondenceMapper
    {
        /// <summary>The residues on each side of the site in a <see cref="Window"/>.</summary>
        public const int WindowFlank = 7;

        /// <summary>
        /// The shortest run of identical residues trusted within a gene, unless the caller says otherwise. Measured on
        /// 8,020 UniProt entries that differ from their Ensembl 116 protein (human, mouse, rat): identical residues in
        /// runs of 1 to 4 fall off by more than half at each step, as chance matches do, and from 5 on they do not. Runs
        /// shorter than 5 hold 0.03 to 0.11% of a species' residues.
        /// </summary>
        public const int DefaultMinimumRun = 5;

        /// <summary>The three ortholog types: the relationships followed unless the caller says otherwise.</summary>
        public static readonly IReadOnlyList<string> OrthologTypes =
            new[] { "ortholog_one2one", "ortholog_one2many", "ortholog_many2many" };

        private static readonly IReadOnlyList<ComparaHomology> NoEdges = Array.Empty<ComparaHomology>();

        private readonly OrthologySnapshot _snapshot;
        private readonly ComparaGeneTreeAlignment _alignment;
        private readonly PairwiseAligner _aligner;
        private readonly Dictionary<string, CorrespondenceProteome> _proteomes = new(StringComparer.Ordinal);
        private readonly Dictionary<string, IReadOnlyList<string>> _targetsOf = new(StringComparer.Ordinal);

        /// <summary>(gene, target species) -> the relationships to follow, each oriented so side A is the gene.</summary>
        private readonly Dictionary<(string Gene, string Target), List<ComparaHomology>> _edges = new();

        private readonly ConcurrentDictionary<(CorrespondenceProtein Entry, string EnsemblProtein), WithinGeneMap> _onEnsembl = new();
        private readonly ConcurrentDictionary<(CorrespondenceProtein Isoform, CorrespondenceProtein Canonical), WithinGeneMap> _onCanonical = new();

        /// <param name="snapshot">The orthology snapshot whose relationships are followed.</param>
        /// <param name="alignment">Compara's gene-tree alignment, restricted to the snapshot's own gene trees.</param>
        /// <param name="proteomes">One per species. Residues are mapped from and to these species only.</param>
        /// <param name="relationshipTypes">Compara's homology types to follow; <see cref="OrthologTypes"/> when null. An
        /// ortholog type maps to every other species, a paralog type within the source's own. "other_paralog" joins
        /// genes in different trees, so it can only ever give NoSharedAlignment.</param>
        /// <param name="aligner">The within-gene aligner. When null, the default one, with room for the longest proteins (titin).</param>
        /// <param name="minimumRun">The shortest run of identical residues a within-gene step trusts.</param>
        /// <exception cref="ArgumentException">The inputs do not fit together: a proteome's species is not in the
        /// snapshot, is given twice, or was resolved against another gene set; the alignment was restricted to other
        /// gene trees; or a relationship type is not one of Compara's.</exception>
        public ResidueCorrespondenceMapper(OrthologySnapshot snapshot, ComparaGeneTreeAlignment alignment,
            IEnumerable<CorrespondenceProteome> proteomes, IEnumerable<string> relationshipTypes = null,
            PairwiseAligner aligner = null, int minimumRun = DefaultMinimumRun)
        {
            _snapshot = snapshot ?? throw new ArgumentNullException(nameof(snapshot));
            _alignment = alignment ?? throw new ArgumentNullException(nameof(alignment));
            ArgumentNullException.ThrowIfNull(proteomes);
            ArgumentOutOfRangeException.ThrowIfNegativeOrZero(minimumRun);
            _aligner = aligner ?? new PairwiseAligner(maxCells: Array.MaxLength);
            MinimumRun = minimumRun;
            RelationshipTypes = (relationshipTypes ?? OrthologTypes).Distinct(StringComparer.Ordinal)
                .OrderBy(t => t, StringComparer.Ordinal).ToList();

            foreach (string type in RelationshipTypes)
            {
                if (type == null || !ComparaHomologyDump.KnownHomologyTypes.Contains(type))
                {
                    throw new ArgumentException($"'{type}' is not one of Compara's homology types.", nameof(relationshipTypes));
                }
            }
            if (alignment.RestrictedToGeneTreeContent != snapshot.GeneTrees.SourceSha256)
            {
                throw new ArgumentException(
                    $"{alignment.SourceFileName} was read for other gene trees than the snapshot's ({snapshot.GeneTrees.SourceFileName}).",
                    nameof(alignment));
            }
            foreach (var proteome in proteomes)
            {
                if (proteome == null || !snapshot.GeneSets.TryGetValue(proteome.Species, out var geneSet))
                {
                    throw new ArgumentException($"'{proteome?.Species}' is not one of the snapshot's species.", nameof(proteomes));
                }
                if (proteome.GeneSet.SourceSha256 != geneSet.SourceSha256)
                {
                    throw new ArgumentException($"The {proteome.Species} proteome was resolved against {proteome.GeneSet.SourceFileName}, " +
                        $"not the snapshot's {geneSet.SourceFileName}.", nameof(proteomes));
                }
                if (!_proteomes.TryAdd(proteome.Species, proteome))
                {
                    throw new ArgumentException($"Two proteomes of {proteome.Species} were given.", nameof(proteomes));
                }
            }

            var wanted = RelationshipTypes.ToHashSet(StringComparer.Ordinal);
            bool between = wanted.Any(t => ComparaHomologyDump.ClassOf(t) == HomologyClass.Ortholog);
            bool within = wanted.Any(t => ComparaHomologyDump.ClassOf(t) != HomologyClass.Ortholog);
            foreach (string species in _proteomes.Keys)
            {
                _targetsOf[species] = _proteomes.Keys.Where(t => t == species ? within : between)
                    .OrderBy(t => t, StringComparer.Ordinal).ToList();
            }
            foreach (var (a, b) in snapshot.Pairs.Where(p => _proteomes.ContainsKey(p.A) && _proteomes.ContainsKey(p.B)))
            {
                foreach (var row in snapshot.Pair(a, b).Where(r => wanted.Contains(r.HomologyType)))
                {
                    AddEdge(row);
                    AddEdge(row.Swapped());
                }
            }
        }

        /// <summary>Compara's homology types that are followed, in ordinal order.</summary>
        public IReadOnlyList<string> RelationshipTypes { get; }

        /// <summary>The shortest run of identical residues a within-gene step trusts.</summary>
        public int MinimumRun { get; }

        /// <summary>
        /// The within-gene method and its parameters, e.g.
        /// <c>global-affine;BLOSUM62;open=11;extend=1;end-gaps=free;identical-run=5</c>, so a stored row can say how it was made.
        /// </summary>
        public string WithinGeneMethod => $"{_aligner.Id};identical-run={MinimumRun}";

        /// <summary>The residue at a position with <see cref="WindowFlank"/> residues on each side, '_' standing for each position
        /// before the first or after the last: always 15 characters.</summary>
        /// <exception cref="ArgumentOutOfRangeException">The position is outside the sequence.</exception>
        public static string Window(string sequence, int oneBasedPosition)
        {
            ArgumentNullException.ThrowIfNull(sequence);
            if (oneBasedPosition < 1 || oneBasedPosition > sequence.Length)
            {
                throw new ArgumentOutOfRangeException(nameof(oneBasedPosition), oneBasedPosition, $"Expected 1 to {sequence.Length}.");
            }
            return string.Create(2 * WindowFlank + 1, (sequence, oneBasedPosition), static (window, site) =>
            {
                for (int i = 0; i < window.Length; i++)
                {
                    int index = site.oneBasedPosition - 1 - WindowFlank + i;
                    window[i] = index >= 0 && index < site.sequence.Length ? site.sequence[index] : '_';
                }
            });
        }

        /// <summary>
        /// Every row for one residue: at least one for each target species, one for each canonical sequence when the
        /// source is an isoform entry, and one when it is a variant proteoform.
        /// </summary>
        /// <param name="source">A protein of one of the mapper's proteomes.</param>
        /// <param name="oneBasedPosition">The position on the source's own sequence. Outside it is an outcome, not an exception.</param>
        /// <param name="expectedResidue">The residue the caller believes is there. When given and wrong, nothing is mapped.</param>
        public IReadOnlyList<ResidueCorrespondence> Map(CorrespondenceProtein source, int oneBasedPosition, char? expectedResidue = null)
        {
            ArgumentNullException.ThrowIfNull(source);
            if (!_proteomes.TryGetValue(source.Species, out var proteome))
            {
                throw new ArgumentException($"{source.Accession} is of {source.Species}, which has no proteome here.", nameof(source));
            }

            bool inRange = oneBasedPosition >= 1 && oneBasedPosition <= source.Sequence.Length;
            char? residue = inRange ? source.Sequence[oneBasedPosition - 1] : null;
            var start = new ResidueCorrespondence(source.Species, source.Accession, source.SequenceSha256, oneBasedPosition, residue,
                inRange ? Window(source.Sequence, oneBasedPosition) : null,
                ResidueEdgeKind.Homolog, null, null, null, null, null, ResidueCorrespondenceOutcome.PositionOutOfRange,
                null, null, null, null, null, null, null, null, null, null);
            ResidueCorrespondenceOutcome? refusal =
                !inRange ? ResidueCorrespondenceOutcome.PositionOutOfRange
                : expectedResidue is char expected && char.ToUpperInvariant(expected) != char.ToUpperInvariant(residue.Value)
                    ? ResidueCorrespondenceOutcome.ResidueMismatch
                    : null;

            var rows = new List<ResidueCorrespondence>();
            foreach (string target in _targetsOf[source.Species])
            {
                var toTarget = start with { TargetSpecies = target };
                if (refusal.HasValue)
                {
                    rows.Add(toTarget with { Outcome = refusal.Value });
                }
                else
                {
                    AddHomologs(rows, toTarget, source, _proteomes[target]);
                }
            }

            if (source.IsVariant)
            {
                rows.Add(OnEntry(start with { EdgeKind = ResidueEdgeKind.Variant, TargetSpecies = source.Species }, source, refusal));
            }
            else if (source.Accession.ParseProteinAccession() is { Isoform: not null } accession)
            {
                AddCanonical(rows, start with { EdgeKind = ResidueEdgeKind.Isoform, TargetSpecies = source.Species }, source,
                    accession.EntryAccession, proteome, refusal);
            }
            return rows;
        }

        private void AddHomologs(List<ResidueCorrespondence> rows, ResidueCorrespondence start, CorrespondenceProtein source,
            CorrespondenceProteome target)
        {
            if (source.GeneIds.Count == 0)
            {
                rows.Add(start with { Outcome = ResidueCorrespondenceOutcome.GeneNotResolved, ResolutionOutcome = source.ResolutionOutcome });
                return;
            }

            foreach (string gene in source.GeneIds)
            {
                var ofGene = start with { GeneId = gene };
                IReadOnlyList<ComparaHomology> edges = _edges.TryGetValue((gene, target.Species), out var found) ? found : NoEdges;
                if (edges.Count == 0)
                {
                    rows.Add(ofGene with
                    {
                        Outcome = ResidueCorrespondenceOutcome.NoHomolog,
                        PairStatus = target.Species == source.Species ? null : _snapshot.StatusOf(gene, target.Species)
                    });
                }
                foreach (var edge in edges)
                {
                    AddAlong(rows, ofGene, source, edge, target);
                }
            }
        }

        /// <summary>The three steps along one relationship, side A being the source's gene.</summary>
        private void AddAlong(List<ResidueCorrespondence> rows, ResidueCorrespondence start, CorrespondenceProtein source,
            ComparaHomology edge, CorrespondenceProteome target)
        {
            var row = start with
            {
                TargetGeneId = edge.GeneB, HomologyId = edge.HomologyId, RelationshipType = edge.HomologyType,
                EnsemblProtein = edge.ProteinA, TargetEnsemblProtein = edge.ProteinB
            };

            if (!OnEnsembl(source, edge.ProteinA).TryForward(start.Position, out int onSource))
            {
                rows.Add(row with { Outcome = ResidueCorrespondenceOutcome.NotOnEnsemblProtein });
                return;
            }
            row = row with { EnsemblPosition = onSource };

            var column = _alignment.MapResidue(edge.ProteinA, onSource, edge.ProteinB);
            switch (column.Outcome)
            {
                case ComparaColumnOutcome.Aligned:
                    break;
                case ComparaColumnOutcome.GapInTarget:
                    rows.Add(row with { Outcome = ResidueCorrespondenceOutcome.GapInTarget });
                    return;
                case ComparaColumnOutcome.DifferentAlignments:
                    rows.Add(row with { Outcome = ResidueCorrespondenceOutcome.NoSharedAlignment });
                    return;
                default:
                    throw NotAligned(edge.ProteinB, edge);
            }
            int onTarget = column.TargetPosition.Value;
            row = row with { TargetEnsemblPosition = onTarget };

            var entries = target.EntriesOfGene(edge.GeneB);
            if (entries.Count == 0)
            {
                rows.Add(row with { Outcome = ResidueCorrespondenceOutcome.TargetGeneNotInDatabase });
            }
            foreach (var entry in entries)
            {
                var toEntry = row with { TargetAccession = entry.Accession, TargetSequenceSha256 = entry.SequenceSha256 };
                rows.Add(OnEnsembl(entry, edge.ProteinB).TryBackward(onTarget, out int position)
                    ? Landed(toEntry, position, entry.Sequence[position - 1])
                    : toEntry with { Outcome = ResidueCorrespondenceOutcome.NotOnTargetEntry });
            }
        }

        /// <summary>From an isoform entry to its canonical entry, once for each sequence the databases hold for it.</summary>
        private void AddCanonical(List<ResidueCorrespondence> rows, ResidueCorrespondence start, CorrespondenceProtein source,
            string canonicalAccession, CorrespondenceProteome proteome, ResidueCorrespondenceOutcome? refusal)
        {
            var sequences = proteome.WithAccession(canonicalAccession);
            if (sequences.Count == 0)
            {
                rows.Add(start with { TargetAccession = canonicalAccession, Outcome = refusal ?? ResidueCorrespondenceOutcome.TargetGeneNotInDatabase });
            }
            foreach (var canonical in sequences)
            {
                var row = start with { TargetAccession = canonical.Accession, TargetSequenceSha256 = canonical.SequenceSha256 };
                rows.Add(refusal.HasValue ? row with { Outcome = refusal.Value }
                    : _onCanonical.GetOrAdd((source, canonical), pair => WithinGeneMap.Of(_aligner, pair.Isoform.Sequence, pair.Canonical.Sequence, MinimumRun))
                        .TryForward(start.Position, out int position)
                        ? Landed(row, position, canonical.Sequence[position - 1])
                        : row with { Outcome = ResidueCorrespondenceOutcome.IsoformSpecific });
            }
        }

        /// <summary>
        /// From a variant proteoform to its entry. mzLib applied the variants, so the positions are known and nothing is
        /// aligned. A substitution keeps its place; a residue an insertion or deletion wrote has none on the entry.
        /// </summary>
        private static ResidueCorrespondence OnEntry(ResidueCorrespondence start, CorrespondenceProtein source, ResidueCorrespondenceOutcome? refusal)
        {
            var variant = source.VariantProtein;
            var entry = (Protein)variant.ConsensusVariant;
            var row = start with { TargetAccession = entry.Accession, TargetSequenceSha256 = CorrespondenceProteome.Sha256(entry.BaseSequence) };
            if (refusal.HasValue)
            {
                return row with { Outcome = refusal.Value };
            }

            bool changed = variant.AppliedSequenceVariations.Any(v => v.OriginalSequence.Length != v.VariantSequence.Length
                && VariantApplication.IsSequenceVariantModification(v, start.Position));
            int position = VariantApplication.RestoreModificationIndex(variant, start.Position);
            return changed || position < 1 || position > entry.BaseSequence.Length
                ? row with { Outcome = ResidueCorrespondenceOutcome.VariantChangedSpan }
                : Landed(row, position, entry.BaseSequence[position - 1]);
        }

        private static ResidueCorrespondence Landed(ResidueCorrespondence row, int position, char residue) => row with
        {
            TargetPosition = position, TargetResidue = residue,
            Outcome = char.ToUpperInvariant(residue) == char.ToUpperInvariant(row.Residue.Value)
                ? ResidueCorrespondenceOutcome.Identical
                : ResidueCorrespondenceOutcome.Substituted
        };

        private WithinGeneMap OnEnsembl(CorrespondenceProtein entry, string ensemblProtein) =>
            _onEnsembl.GetOrAdd((entry, ensemblProtein), pair => _alignment.TryGetProtein(pair.EnsemblProtein, out var aligned)
                ? WithinGeneMap.Of(_aligner, pair.Entry.Sequence, aligned.Sequence, MinimumRun)
                : throw NotAligned(pair.EnsemblProtein, null));

        private InvalidDataException NotAligned(string protein, ComparaHomology edge) => new(
            $"{protein}{(edge == null ? "" : $" (homology {edge.HomologyId})")} is in the snapshot but not in {_alignment.SourceFileName}.");

        private void AddEdge(ComparaHomology row)
        {
            var key = (row.GeneA, row.SpeciesB);
            if (!_edges.TryGetValue(key, out var list))
            {
                _edges[key] = list = new List<ComparaHomology>();
            }
            list.Add(row);
        }

        /// <summary>Which residues of two sequences of one gene are the same residue. Positions are 1-based.</summary>
        private sealed class WithinGeneMap
        {
            private static readonly WithinGeneMap Same = new(null, null);
            private readonly int[] _forward;
            private readonly int[] _backward;

            private WithinGeneMap(int[] forward, int[] backward) => (_forward, _backward) = (forward, backward);

            internal static WithinGeneMap Of(PairwiseAligner aligner, string first, string second, int minimumRun)
            {
                if (first == second)
                {
                    return Same;
                }
                var alignment = aligner.Align(first, second);
                int[] forward = new int[first.Length + 1], backward = new int[second.Length + 1];
                for (int i = 1, run; i <= first.Length; i += Math.Max(run, 1))
                {
                    int start = 0;
                    for (run = 0; i + run <= first.Length && alignment.TryMapSourceToTarget(i + run, out int j)
                        && (run == 0 || j == start + run) && first[i + run - 1] == second[j - 1]; run++)
                    {
                        start = run == 0 ? j : start;
                    }
                    for (int k = 0; run >= minimumRun && k < run; k++)
                    {
                        forward[i + k] = start + k;
                        backward[start + k] = i + k;
                    }
                }
                return new WithinGeneMap(forward, backward);
            }

            internal bool TryForward(int position, out int mapped) => Try(_forward, position, out mapped);

            internal bool TryBackward(int position, out int mapped) => Try(_backward, position, out mapped);

            private static bool Try(int[] map, int position, out int mapped)
            {
                mapped = map == null ? position : map[position];
                return mapped != 0;
            }
        }
    }
}
