using System;
using System.Collections.Generic;
using System.Diagnostics.CodeAnalysis;
using System.IO;
using System.IO.Compression;
using System.Linq;
using NUnit.Framework;
using Omics.BioPolymer;
using Proteomics;
using UsefulProteomicsDatabases;
using UsefulProteomicsDatabases.Ensembl;
using static UsefulProteomicsDatabases.Ensembl.ResidueCorrespondenceOutcome;

namespace Test.FileReadingTests
{
    /// <summary>
    /// Which residue of another protein corresponds to a residue of a searched protein.
    ///
    /// The world has three species and is small enough to check by eye. Human H1 and mouse M1 are orthologs whose
    /// proteins share a tree; mouse lacks two of human's residues and has T where human has S:
    ///
    ///   H1P        MKTAYIAKQRSLEDFWGHNP      H1's entry P11111 adds GGG in front, so S is 11 here and 14 there
    ///   M1P        MKT--IAKQRTLEDFWGHNP      M1's entry Q11111 is M1P; its entry Q11112 stops after ...TL
    ///
    /// H1 has a second ortholog, M3, that no database holds. H1 and rat R1 share the tree and no ortholog was
    /// called, though M1 and R1 are orthologs: a mapper that chained through mouse would invent that row. H2 and
    /// M2 are orthologs in two different trees, so no alignment column joins them. H3 is in no tree.
    /// </summary>
    [TestFixture]
    [ExcludeFromCodeCoverage]
    public class TestResidueCorrespondence
    {
        private const string Human = "homo_sapiens", Mouse = "mus_musculus", Rat = "rattus_norvegicus";
        private const string H1 = "ENSG00000000001", H2 = "ENSG00000000002", H3 = "ENSG00000000003", H4 = "ENSG00000000004";
        private const string M1 = "ENSMUSG00000000001", M2 = "ENSMUSG00000000002", M3 = "ENSMUSG00000000003";
        private const string R1 = "ENSRNOG00000000001";
        private const string H1P = "MKTAYIAKQRSLEDFWGHNP", M1P = "MKTIAKQRTLEDFWGHNP", H4P = "MKTAYIAKQRYLEDFWGHNP", H2P = "PEPTIDESEQWENCE";

        private static readonly string[] All = { Human, Mouse, Rat };

        private string _dir;
        private Dictionary<string, EnsemblGeneSet> _sets;
        private ComparaGeneTreeContent _trees;
        private ComparaGeneTreeAlignment _alignment;
        private OrthologySnapshot _snapshot;

        [SetUp]
        public void SetUp()
        {
            _dir = Path.Combine(TestContext.CurrentContext.WorkDirectory, "ResidueCorrespondence_" + Guid.NewGuid().ToString("N"));
            Directory.CreateDirectory(_dir);
            _sets = new Dictionary<string, EnsemblGeneSet>
            {
                [Human] = GeneSet("Homo_sapiens.GRCh38.116.gtf", H1, H2, H3, H4),
                [Mouse] = GeneSet("Mus_musculus.GRCm39.116.gtf", M1, M2, M3),
                [Rat] = GeneSet("Rattus_norvegicus.GRCr8.116.gtf", R1),
            };
            _trees = Trees("vertebrates.GeneTree_content.default.e116.txt.gz");
            _alignment = ComparaGeneTreeAlignment.Load(WriteGz("Compara.116.protein_default.aa.fasta.gz",
                $">{H1}P\n{H1P}\n>{M1}P\nMKT--IAKQRTLEDFWGHNP\n>{M3}P\n{H1P}\n>{R1}P\n{H1P}\n>{H4}P\n{H4P}\n//\n" +
                $">{H2}P\n{H2P}\n//\n>{M2}P\n{H2P}\n//\n"), _trees);
            _snapshot = OrthologySnapshot.Build("116", _sets, _trees, new[]
            {
                Dump("human", Homology("10", "within_species_paralog", Human, H1, Human, H4)),
                Dump("mouse", Homology("11", "ortholog_one2many", Mouse, M1, Human, H1),
                    Homology("12", "ortholog_one2many", Mouse, M3, Human, H1),
                    Homology("13", "ortholog_one2one", Mouse, M2, Human, H2)),
                Dump("rat", Homology("14", "ortholog_one2one", Rat, R1, Mouse, M1)),
            });
        }

        [TearDown]
        public void TearDown()
        {
            if (Directory.Exists(_dir)) Directory.Delete(_dir, true);
        }

        private string WriteGz(string name, string text)
        {
            string path = Path.Combine(_dir, name);
            using var file = File.Create(path);
            using var gz = new GZipStream(file, CompressionLevel.Optimal);
            using var writer = new StreamWriter(gz);
            writer.Write(text);
            return path;
        }

        private EnsemblGeneSet GeneSet(string name, params string[] genes)
        {
            string path = Path.Combine(_dir, name);
            File.WriteAllText(path, string.Concat(genes.Select(g =>
                $"1\thavana\tgene\t1\t9\t.\t+\t.\tgene_id \"{g}\"; gene_version \"1\"; gene_biotype \"protein_coding\";\n")));
            return EnsemblGeneSet.LoadGtf(path);
        }

        private ComparaGeneTreeContent Trees(string name, string extra = "") => ComparaGeneTreeContent.Load(WriteGz(name,
            string.Concat(new[] { H1, M1, M3, R1, H4 }.Select(g => $"ENSGT1\t{g}P\t{g}\tY\n")) +
            $"ENSGT2\t{H2}P\t{H2}\tY\nENSGT3\t{M2}P\t{M2}\tY\n" + extra));

        private static string Homology(string id, string type, string species, string gene, string otherSpecies, string other) =>
            $"{gene}\t{gene}P\t{species}\t90\t{type}\t{other}\t{other}P\t{otherSpecies}\t90\tNULL\tNULL\t100\tNULL\t1\t{id}\n";

        private ComparaHomologyDump Dump(string name, params string[] rows) => ComparaHomologyDump.Load(
            WriteGz(name + ".homologies.tsv.gz", string.Join("\t", ComparaHomologyDump.Columns) + "\n" + string.Concat(rows)), All);

        private EnsemblGeneResolver Resolver(string species, bool withXrefs = true, EnsemblGeneSet geneSet = null) =>
            new(geneSet ?? _sets[species], withXrefs
                ? EnsemblXrefTable.Load(WriteGz(species + ".uniprot.tsv.gz",
                    "gene_stable_id\ttranscript_stable_id\tprotein_stable_id\txref\tdb_name\tinfo_type\tsource_identity\txref_identity\tlinkage_type\n" +
                    $"{H1}\tENST1\tENSP0\tP11111\tUniprot/SWISSPROT\tDIRECT\t-\t-\t-\n"))
                : null);

        private static Protein Entry(string accession, string sequence, string gene, params SequenceVariation[] variants) =>
            new(sequence, accession, sequenceVariations: variants.ToList(), databaseReferences: gene == null
                ? new List<DatabaseReference>()
                : new List<DatabaseReference> { new("Ensembl", "ENST00000000001.1", new List<Tuple<string, string>> { new("gene ID", gene + ".1") }) });

        private static readonly Protein Canonical = Entry("P11111", "GGG" + H1P, H1);
        private static readonly Protein Isoform = Entry("P11111-2", "GGGMKTAYIAKQRKCVDYCRMCY", H1);

        private static (string, IEnumerable<Protein>) Database(string sha256, params Protein[] proteins) => (sha256, proteins);

        private CorrespondenceProteome HumanProteome(params (string, IEnumerable<Protein>)[] databases) =>
            CorrespondenceProteome.Build(Human, Resolver(Human), databases.Length > 0 ? databases : new[]
            {
                Database("human", Canonical, Entry("P22222", H2P, H2), Entry("P33333", "MWMWMWMWMW", H3), Entry("P44444", H4P, H4), Entry("P55555", "ACDEFGHIKL", null)),
                Database("isoforms", Isoform),
            });

        private CorrespondenceProteome MouseProteome() => CorrespondenceProteome.Build(Mouse, Resolver(Mouse), new[]
        {
            Database("mouse", Entry("Q11111", M1P, M1), Entry("Q11112", "MKTIAKQRTL", M1), Entry("Q22222", H2P, M2))
        });

        private CorrespondenceProteome RatProteome() =>
            CorrespondenceProteome.Build(Rat, Resolver(Rat), new[] { Database("rat", Entry("P61111", H1P, R1)) });

        private ResidueCorrespondenceMapper Mapper(CorrespondenceProteome human = null, IEnumerable<string> types = null, int minimumRun = 5) =>
            new(_snapshot, _alignment, new[] { human ?? HumanProteome(), MouseProteome(), RatProteome() }, types, minimumRun: minimumRun);

        private static IReadOnlyList<ResidueCorrespondence> Map(ResidueCorrespondenceMapper mapper, CorrespondenceProteome proteome,
            string accession, int position, char? residue = null) => mapper.Map(proteome.WithAccession(accession).Single(), position, residue);

        private IReadOnlyList<ResidueCorrespondence> MapHuman(string accession, int position, char? residue = null, IEnumerable<string> types = null)
        {
            var human = HumanProteome();
            return Map(Mapper(human, types), human, accession, position, residue);
        }

        // ---- between genes ----

        [Test]
        public void Homolog_FollowsTheColumn_ToEveryEntryOfEveryOrtholog()
        {
            var rows = MapHuman("P11111", 14, 'S').Where(r => r.TargetSpecies == Mouse).ToList();

            Assert.That(rows.Select(r => (r.TargetGeneId, r.TargetAccession, r.TargetPosition, r.TargetResidue, r.Outcome)), Is.EqualTo(new[]
            {
                (M1, "Q11111", (int?)9, (char?)'T', Substituted),
                (M1, "Q11112", 9, 'T', Substituted),
                (M3, null, null, null, TargetGeneNotInDatabase),
            }));
            var first = rows[0];
            Assert.That((first.Species, first.Accession, first.Position, first.Residue, first.Window),
                Is.EqualTo((Human, "P11111", 14, (char?)'S', "AYIAKQRSLEDFWGH")));
            Assert.That((first.GeneId, first.HomologyId, first.RelationshipType), Is.EqualTo((H1, "11", "ortholog_one2many")));
            Assert.That((first.EnsemblProtein, first.EnsemblPosition, first.TargetEnsemblProtein, first.TargetEnsemblPosition),
                Is.EqualTo((H1 + "P", (int?)11, M1 + "P", (int?)9)));
            Assert.That(rows[2].TargetEnsemblPosition, Is.EqualTo(11), "a refusal keeps what was known before it");
        }

        [Test]
        public void Homolog_EachStepRefusesByName()
        {
            ResidueCorrespondence ToM1(int position, string accession = null) => MapHuman("P11111", position)
                .First(r => r.TargetGeneId == M1 && (accession == null || r.TargetAccession == accession));

            Assert.That(ToM1(1).Outcome, Is.EqualTo(NotOnEnsemblProtein), "the entry's GGG is not on H1's protein");
            Assert.That(ToM1(1).EnsemblPosition, Is.Null);
            Assert.That(ToM1(7).Outcome, Is.EqualTo(GapInTarget), "mouse has a gap under human A4");
            Assert.That(ToM1(7).EnsemblPosition, Is.EqualTo(4));
            Assert.That(ToM1(16, "Q11112").Outcome, Is.EqualTo(NotOnTargetEntry), "Q11112 stops before E");
            Assert.That((ToM1(16, "Q11111").Outcome, ToM1(16, "Q11111").TargetPosition), Is.EqualTo((Identical, (int?)11)));
        }

        [Test]
        public void Homolog_GenesInDifferentTrees_ShareNoAlignment()
        {
            var row = MapHuman("P22222", 3).Single(r => r.TargetSpecies == Mouse);
            Assert.That((row.Outcome, row.HomologyId, row.EnsemblPosition), Is.EqualTo((NoSharedAlignment, "13", (int?)3)));
            Assert.That((row.TargetAccession, row.TargetPosition), Is.EqualTo(((string)null, (int?)null)));
        }

        [Test]
        public void NoHomolog_CarriesHowFarComparaGot_AndIsNeverReachedThroughAThirdSpecies()
        {
            var toRat = MapHuman("P11111", 14).Single(r => r.TargetSpecies == Rat);
            Assert.That((toRat.Outcome, toRat.PairStatus, toRat.TargetPosition),
                Is.EqualTo((NoHomolog, (OrthologyStatus?)OrthologyStatus.NoEdgeInSharedTree, (int?)null)));
            Assert.That(MapHuman("P33333", 1).Select(r => (r.Outcome, r.PairStatus)),
                Is.All.EqualTo((NoHomolog, (OrthologyStatus?)OrthologyStatus.NotInAnyTree)));
        }

        [Test]
        public void GeneNotResolved_CarriesTheResolutionsOwnOutcome_OncePerTargetSpecies()
        {
            var rows = MapHuman("P55555", 1);
            Assert.That(rows.Select(r => r.TargetSpecies), Is.EqualTo(new[] { Mouse, Rat }));
            Assert.That(rows.Select(r => (r.Outcome, r.ResolutionOutcome)),
                Is.All.EqualTo((GeneNotResolved, (GeneResolutionOutcome?)GeneResolutionOutcome.NotInSource)));
        }

        [Test]
        public void Homolog_IsTheSameCorrespondenceFromEitherSide()
        {
            var human = HumanProteome();
            var mouse = MouseProteome();
            var mapper = new ResidueCorrespondenceMapper(_snapshot, _alignment, new[] { human, mouse });

            var back = Map(mapper, mouse, "Q11111", 9, 'T');
            Assert.That(back.Select(r => (r.TargetAccession, r.TargetPosition, r.TargetResidue, r.Outcome)), Is.EqualTo(new[]
            {
                ("P11111", (int?)14, (char?)'S', Substituted),
                ("P11111-2", null, null, NotOnTargetEntry),
            }), "an isoform that is its own entry is a target in its own right");
        }

        [Test]
        public void Paralogs_AreFollowedWithinTheSpecies_OnlyWhenAskedFor()
        {
            Assert.That(MapHuman("P11111", 14).Select(r => r.TargetSpecies), Has.None.EqualTo(Human));

            var rows = MapHuman("P11111", 14, types: new[] { "within_species_paralog" });
            var row = rows.Single();
            Assert.That((row.TargetSpecies, row.TargetAccession, row.TargetPosition, row.TargetResidue, row.Outcome),
                Is.EqualTo((Human, "P44444", (int?)11, (char?)'Y', Substituted)));
            var none = MapHuman("P22222", 1, types: new[] { "within_species_paralog" }).Single();
            Assert.That((none.Outcome, none.PairStatus), Is.EqualTo((NoHomolog, (OrthologyStatus?)null)));
        }

        // ---- the source residue ----

        [TestCase(0)]
        [TestCase(24)]
        public void PositionOutOfRange_IsAnOutcome_WithNoResidueAndNoWindow(int position)
        {
            var rows = MapHuman("P11111", position);
            Assert.That(rows.Select(r => (r.TargetSpecies, r.Outcome)), Is.EqualTo(new[] { (Mouse, PositionOutOfRange), (Rat, PositionOutOfRange) }));
            Assert.That(rows.All(r => r.Residue == null && r.Window == null && r.GeneId == null), Is.True);
        }

        [Test]
        public void ResidueMismatch_MapsNothing()
        {
            var rows = MapHuman("P11111", 14, 'Y');
            Assert.That(rows.Select(r => (r.Outcome, r.Residue, r.TargetPosition)), Is.All.EqualTo((ResidueMismatch, (char?)'S', (int?)null)));
            Assert.That(MapHuman("P11111", 14, 's')[0].Outcome, Is.EqualTo(Substituted), "case is not a mismatch");
        }

        [TestCase("ACDEFGHIKLMNPQRSTVWY", 10, "DEFGHIKLMNPQRST")]
        [TestCase("ACDEFGHIKLMNPQRSTVWY", 1, "_______ACDEFGHI")]
        [TestCase("ACDEFGHIKLMNPQRSTVWY", 20, "PQRSTVWY_______")]
        [TestCase("AC", 2, "______AC_______")]
        public void Window_IsAlwaysFifteenCharacters(string sequence, int position, string expected)
        {
            Assert.That(ResidueCorrespondenceMapper.Window(sequence, position), Is.EqualTo(expected));
        }

        [Test]
        public void Window_OutsideTheSequenceThrows()
        {
            Assert.Throws<ArgumentOutOfRangeException>(() => ResidueCorrespondenceMapper.Window("AC", 3));
            Assert.Throws<ArgumentOutOfRangeException>(() => ResidueCorrespondenceMapper.Window("AC", 0));
        }

        // ---- within a gene ----

        [Test]
        public void Isoform_MapsWhatItSharesWithItsCanonicalEntry_AndRefusesItsOwnExon()
        {
            ResidueCorrespondence ToCanonical(int position) => MapHuman("P11111-2", position).Single(r => r.EdgeKind == ResidueEdgeKind.Isoform);

            var shared = ToCanonical(8);
            Assert.That((shared.TargetAccession, shared.TargetPosition, shared.Outcome), Is.EqualTo(("P11111", (int?)8, Identical)));
            Assert.That(ToCanonical(14).Outcome, Is.EqualTo(IsoformSpecific));
            Assert.That(MapHuman("P11111", 8).Select(r => r.EdgeKind), Is.All.EqualTo(ResidueEdgeKind.Homolog), "a canonical entry has no isoform edge");
        }

        [Test]
        public void Isoform_AMatchByChanceInsideAnUnrelatedExon_IsNotACorrespondence()
        {
            // Both exons have D at 17 (SLEDFW..., KCVDYC...), and the aligner pairs the two.
            var human = HumanProteome();
            ResidueCorrespondenceOutcome At17(int minimumRun) => Map(Mapper(human, minimumRun: minimumRun), human, "P11111-2", 17)
                .Single(r => r.EdgeKind == ResidueEdgeKind.Isoform).Outcome;

            Assert.That(At17(5), Is.EqualTo(IsoformSpecific));
            Assert.That(At17(1), Is.EqualTo(Identical), "the pair exists; only the run says it is chance");
        }

        [Test]
        public void Isoform_WhoseCanonicalEntryNoDatabaseHolds_IsRefused()
        {
            var human = HumanProteome(Database("isoforms", Isoform));
            var row = Map(Mapper(human), human, "P11111-2", 8).Single(r => r.EdgeKind == ResidueEdgeKind.Isoform);
            Assert.That((row.TargetAccession, row.TargetPosition, row.Outcome), Is.EqualTo(("P11111", (int?)null, TargetGeneNotInDatabase)));
        }

        [Test]
        public void Variant_SubstitutionKeepsItsPlace_AndAnInsertionShiftsWhatFollows()
        {
            var human = HumanProteome(
                Database("substitution", Entry("P11111", "GGG" + H1P, H1, new SequenceVariation(14, "S", "N", "")).GetVariantBioPolymers().ToArray()),
                Database("insertion", Entry("P11111", "GGG" + H1P, H1, new SequenceVariation(5, "K", "KWW", "")).GetVariantBioPolymers().ToArray()));
            var mapper = Mapper(human);
            ResidueCorrespondence ToEntry(string accession, int position) =>
                Map(mapper, human, accession, position).Single(r => r.EdgeKind == ResidueEdgeKind.Variant);

            var substituted = ToEntry("P11111_S14N", 14);
            Assert.That((substituted.TargetAccession, substituted.TargetPosition, substituted.TargetResidue, substituted.Outcome),
                Is.EqualTo(("P11111", (int?)14, (char?)'S', Substituted)));
            Assert.That(substituted.TargetSequenceSha256, Is.EqualTo(human.WithAccession("P11111").Single().SequenceSha256));
            Assert.That(ToEntry("P11111_S14N", 15).Outcome, Is.EqualTo(Identical));

            Assert.That((ToEntry("P11111_K5KWW", 5).TargetPosition, ToEntry("P11111_K5KWW", 5).Outcome), Is.EqualTo(((int?)5, Identical)));
            Assert.That(ToEntry("P11111_K5KWW", 6).Outcome, Is.EqualTo(VariantChangedSpan));
            Assert.That((ToEntry("P11111_K5KWW", 8).TargetPosition, ToEntry("P11111_K5KWW", 8).Outcome), Is.EqualTo(((int?)6, Identical)));
            Assert.That(human.EntriesOfGene(H1).Select(p => p.Accession), Is.EqualTo(new[] { "P11111" }), "a variant proteoform is never a target");
        }

        // ---- the proteome ----

        [Test]
        public void Proteome_HoldsASequenceOnce_AndAChangedSequenceApart()
        {
            var human = HumanProteome(Database("a", Canonical), Database("b", Canonical), Database("c", Entry("P11111", H1P, H1)));
            var found = human.WithAccession("P11111");
            Assert.That(found.Count, Is.EqualTo(2));
            Assert.That(found.Single(p => p.Sequence.StartsWith("GGG")).SearchDatabaseSha256s, Is.EqualTo(new[] { "a", "b" }));
            Assert.That(found.Single(p => p.Sequence == H1P).SearchDatabaseSha256s, Is.EqualTo(new[] { "c" }));
            Assert.That(human.WithAccession("P00000"), Is.Empty);
            Assert.That(human.WithAccession(null), Is.Empty);
            Assert.That(human.EntriesOfGene(null), Is.Empty);

            var rows = Mapper(human).Map(found[0], 5);
            Assert.That(rows, Is.Not.Empty);
            var mouse = MouseProteome();
            var back = new ResidueCorrespondenceMapper(_snapshot, _alignment, new[] { human, mouse }).Map(mouse.WithAccession("Q11111").Single(), 9);
            Assert.That(back.Select(r => r.TargetPosition), Is.EquivalentTo(new int?[] { 11, 14 }), "both sequences are targets, each in its own coordinates");
        }

        [Test]
        public void Proteome_TakesEveryGeneAnyDatabaseLinks()
        {
            var human = HumanProteome(Database("a", Entry("P22222", H2P, H2)), Database("b", Entry("P22222", H2P, H3)));
            Assert.That(human.WithAccession("P22222").Single().GeneIds, Is.EqualTo(new[] { H2, H3 }));
            Assert.That(human.WithAccession("P22222").Single().ResolutionOutcome, Is.Null);
        }

        [Test]
        public void Proteome_RefusesWhatWouldMakeItWrong()
        {
            Assert.That(Assert.Throws<ArgumentException>(() => CorrespondenceProteome.Build(Human, Resolver(Human, withXrefs: false),
                new[] { Database("a", Canonical) })).Message, Does.Contain("no Ensembl cross-references"));
            Assert.That(Assert.Throws<ArgumentException>(() => HumanProteome(Database("a", Canonical), Database("a", Isoform))).Message,
                Does.Contain("given twice"));
            Assert.That(Assert.Throws<ArgumentException>(() => HumanProteome(Database("a", new Protein(H1P, "DECOY_P11111", isDecoy: true)))).Message,
                Does.Contain("is a decoy"));
        }

        // ---- what the mapper refuses, and what it says about itself ----

        [Test]
        public void Mapper_RefusesInputsThatDoNotFitTogether()
        {
            string Refusal(Func<ResidueCorrespondenceMapper> build) => Assert.Throws<ArgumentException>(() => build()).Message;
            var human = HumanProteome();

            Assert.That(Refusal(() => new(_snapshot, _alignment, new[] { human, HumanProteome() })), Does.Contain("Two proteomes of homo_sapiens"));
            Assert.That(Refusal(() => new(_snapshot, _alignment, new[] { human }, new[] { "ortholog" })), Does.Contain("'ortholog' is not one of Compara's"));
            var fish = CorrespondenceProteome.Build("danio_rerio", Resolver(Human), new[] { Database("a", Canonical) });
            Assert.That(Refusal(() => new(_snapshot, _alignment, new[] { fish })), Does.Contain("'danio_rerio' is not one of the snapshot's species"));
            var otherSet = CorrespondenceProteome.Build(Human, Resolver(Human, geneSet: GeneSet("Homo_sapiens.GRCh38.115.gtf", H1)), new[] { Database("a", Canonical) });
            Assert.That(Refusal(() => new(_snapshot, _alignment, new[] { otherSet })), Does.Contain("resolved against Homo_sapiens.GRCh38.115.gtf"));
            var otherTrees = ComparaGeneTreeAlignment.Load(WriteGz("Compara.116.protein_default.aa.fasta.gz", $">{H1}P\n{H1P}\n"),
                Trees("other.txt.gz", $"ENSGT4\t{H3}P\t{H3}\tY\n"));
            Assert.That(Refusal(() => new(_snapshot, otherTrees, new[] { human })), Does.Contain("other gene trees"));
            Assert.That(Assert.Throws<ArgumentException>(() => new ResidueCorrespondenceMapper(_snapshot, _alignment, new[] { MouseProteome() })
                .Map(human.Proteins[0], 1)).Message, Does.Contain("has no proteome here"));
        }

        [Test]
        public void Mapper_ASnapshotProteinMissingFromTheAlignment_IsAnErrorNotARefusal()
        {
            var partial = ComparaGeneTreeAlignment.Load(WriteGz("Compara.116.protein_default.aa.fasta.gz", $">{H1}P\n{H1P}\n//\n"), _trees);
            var human = HumanProteome();
            var mapper = new ResidueCorrespondenceMapper(_snapshot, partial, new[] { human, MouseProteome() });
            Assert.That(Assert.Throws<InvalidDataException>(() => Map(mapper, human, "P11111", 14)).Message, Does.Contain(M1 + "P (homology 11)"));
            Assert.That(Assert.Throws<InvalidDataException>(() => Map(mapper, human, "P22222", 1)).Message, Does.Contain(H2 + "P"));
        }

        [Test]
        public void Mapper_NamesItsMethod()
        {
            var mapper = Mapper(types: new[] { "ortholog_one2one", "ortholog_one2one" });
            Assert.That(mapper.WithinGeneMethod, Is.EqualTo("global-affine;BLOSUM62;open=11;extend=1;end-gaps=free;identical-run=5"));
            Assert.That(mapper.RelationshipTypes, Is.EqualTo(new[] { "ortholog_one2one" }));
        }

        [Test]
        public void Names_AreTheOnesTablesAreWrittenWith()
        {
            Assert.That(Enum.GetValues<ResidueCorrespondenceOutcome>().Select(ResidueCorrespondence.OutcomeName), Is.EqualTo(new[]
            {
                "identical", "substituted", "residue_mismatch", "position_out_of_range", "gene_not_resolved", "no_homolog",
                "not_on_ensembl_protein", "no_shared_alignment", "gap_in_target", "not_on_target_entry",
                "target_gene_not_in_database", "isoform_specific", "variant_changed_span"
            }));
            Assert.That(Enum.GetValues<ResidueEdgeKind>().Select(ResidueCorrespondence.EdgeKindName), Is.EqualTo(new[] { "homolog", "isoform", "variant" }));
            Assert.Throws<ArgumentOutOfRangeException>(() => ResidueCorrespondence.OutcomeName((ResidueCorrespondenceOutcome)99));
            Assert.Throws<ArgumentOutOfRangeException>(() => ResidueCorrespondence.EdgeKindName((ResidueEdgeKind)99));
        }
    }
}
