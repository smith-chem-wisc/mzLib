using System;
using System.Collections.Generic;
using System.Diagnostics.CodeAnalysis;
using System.IO;
using System.IO.Compression;
using System.Linq;
using System.Security.Cryptography;
using NUnit.Framework;
using Omics.BioPolymer;
using Proteomics;
using UsefulProteomicsDatabases.Ensembl;

namespace Test.FileReadingTests
{
    /// <summary>
    /// Ensembl's own accession -> gene cross-reference dump, used as a second opinion beside the links a
    /// UniProt XML carries. The two disagree for a reason, not by accident: UniProt links an accession to
    /// every Ensembl transcript that encodes it, including readthrough genes (MSH5 and MSH5-SAPCD1) and
    /// identical paralogs, while Ensembl's xref assigns it where Ensembl's own mapping puts it. Measured
    /// on a reviewed human proteome: 350 multi-gene accessions by the XML, 69 by the xref. Neither is
    /// dropped; every gene row says whether the xref agrees.
    /// </summary>
    [TestFixture]
    [ExcludeFromCodeCoverage]
    public class TestEnsemblXrefTable
    {
        private const string Header =
            "gene_stable_id\ttranscript_stable_id\tprotein_stable_id\txref\tdb_name\tinfo_type\tsource_identity\txref_identity\tlinkage_type\n";

        private static string Row(string gene, string transcript, string xref, string db, string info) =>
            $"{gene}\t{transcript}\tENSP0\t{xref}\t{db}\t{info}\t-\t-\t-\n";

        private string _dir;
        private EnsemblGeneSet _genes;

        [SetUp]
        public void SetUp()
        {
            _dir = Path.Combine(TestContext.CurrentContext.WorkDirectory, "EnsemblXref_" + Guid.NewGuid().ToString("N"));
            Directory.CreateDirectory(_dir);
            string gtf = Path.Combine(_dir, "Homo_sapiens.GRCh38.116.gtf");
            File.WriteAllText(gtf, string.Concat(new[] { "ENSG00000000001", "ENSG00000000002", "ENSG00000000003" }.Select(g =>
                $"1\thavana\tgene\t1\t9\t.\t+\t.\tgene_id \"{g}\"; gene_version \"1\"; gene_biotype \"protein_coding\";\n")));
            _genes = EnsemblGeneSet.LoadGtf(gtf);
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

        private EnsemblXrefTable StandardTable() => EnsemblXrefTable.Load(WriteGz("Homo_sapiens.GRCh38.116.uniprot.tsv.gz",
            Header +
            Row("ENSG00000000001", "ENST1", "P11111", "Uniprot/SWISSPROT", "SEQUENCE_MATCH") +
            Row("ENSG00000000001", "ENST2", "P11111", "Uniprot/SWISSPROT", "DIRECT") +
            Row("ENSG00000000001", "ENST1", "P11111-2", "Uniprot_isoform", "DIRECT") +
            Row("ENSG00000000003", "ENST3", "P33333", "Uniprot/SPTREMBL", "SEQUENCE_MATCH")));

        private static DatabaseReference Transcript(string transcriptId, string versionedGeneId) =>
            new("Ensembl", transcriptId, new List<Tuple<string, string>> { new("gene ID", versionedGeneId) });

        private static Protein Entry(string accession, params DatabaseReference[] references) =>
            new("PEPTIDEK", accession, databaseReferences: references.ToList());

        // ---- the table ----

        [Test]
        public void Load_StrongestLinkPerPair_AndProvenance()
        {
            var table = StandardTable();

            Assert.That(table.TryGetLink("P11111", "ENSG00000000001", out string info), Is.True);
            Assert.That(info, Is.EqualTo("DIRECT"), "DIRECT is an assertion and outranks an inference for the same pair");
            Assert.That(table.TryGetLink("P33333", "ENSG00000000003", out info) && info == "SEQUENCE_MATCH", Is.True);
            Assert.That(table.TryGetLink("P11111", "ENSG00000000002", out _), Is.False);
            Assert.That(table.ContainsAccession("P11111-2"), Is.True, "isoform accessions are rows of their own");

            Assert.That(table.Release, Is.EqualTo("116"));
            Assert.That(table.SourceSha256, Is.EqualTo(Convert.ToHexString(SHA256.HashData(
                File.ReadAllBytes(Path.Combine(_dir, "Homo_sapiens.GRCh38.116.uniprot.tsv.gz")))).ToLowerInvariant()));
        }

        [Test]
        public void Load_RefusesAnUnexpectedLayout()
        {
            string path = WriteGz("x.uniprot.tsv.gz", "gene\txref\nENSG1\tP11111\n");

            var ex = Assert.Throws<InvalidDataException>(() => EnsemblXrefTable.Load(path));
            Assert.That(ex.Message, Does.Contain("columns"));
        }

        [Test]
        public void Load_MissingFileThrows()
        {
            Assert.Throws<FileNotFoundException>(() => EnsemblXrefTable.Load(Path.Combine(_dir, "absent.tsv.gz")));
        }

        // ---- the column it feeds ----

        [Test]
        public void GeneRows_SayWhetherTheXrefAgrees_AndNeitherSourceIsDropped()
        {
            var resolver = new EnsemblGeneResolver(_genes, StandardTable());
            var rows = resolver.Resolve(Entry("P11111",
                Transcript("ENST1.1", "ENSG00000000001.1"),
                Transcript("ENST9.1", "ENSG00000000002.1")), "sha");

            Assert.That(rows.Select(r => r.Outcome).Distinct(), Is.EqualTo(new[] { GeneResolutionOutcome.MultiGene }),
                "the XML's links are reported as they are");
            var byGene = rows.ToDictionary(r => r.GeneId);
            Assert.That(byGene["ENSG00000000001"].EnsemblXrefAgrees, Is.True);
            Assert.That(byGene["ENSG00000000001"].EnsemblXrefInfoType, Is.EqualTo("DIRECT"));
            Assert.That(byGene["ENSG00000000002"].EnsemblXrefAgrees, Is.False, "e.g. a readthrough gene the xref does not assign");
            Assert.That(byGene["ENSG00000000002"].EnsemblXrefInfoType, Is.Null);
            Assert.That(rows.Select(r => r.EnsemblXrefSha256).Distinct().Single(), Is.EqualTo(resolver.Xrefs.SourceSha256));
        }

        [Test]
        public void WithoutAnXrefTable_AgreementIsUnknown_NotFalse()
        {
            var r = new EnsemblGeneResolver(_genes).Resolve(Entry("P11111", Transcript("ENST1.1", "ENSG00000000001.1")), "sha").Single();

            Assert.That(r.EnsemblXrefAgrees, Is.Null);
            Assert.That(r.EnsemblXrefSha256, Is.Null);
        }

        [Test]
        public void RowsWithoutAGene_CarryNoAgreement()
        {
            var r = new EnsemblGeneResolver(_genes, StandardTable()).Resolve(Entry("P99999"), "sha").Single();

            Assert.That(r.Outcome, Is.EqualTo(GeneResolutionOutcome.NotInSource));
            Assert.That(r.EnsemblXrefAgrees, Is.Null, "there is no gene to agree about");
        }

        [Test]
        public void IsoformAccession_ExactXrefRowFirst_ThenItsEntry()
        {
            var resolver = new EnsemblGeneResolver(_genes, StandardTable());

            var exact = resolver.Resolve(Entry("P11111-2", Transcript("ENST1.1", "ENSG00000000001.1")), "sha").Single();
            Assert.That(exact.EnsemblXrefAgrees, Is.True);

            var viaEntry = resolver.Resolve(Entry("P11111-5", Transcript("ENST1.1", "ENSG00000000001.1")), "sha").Single();
            Assert.That(viaEntry.EnsemblXrefAgrees, Is.True, "P11111-5 has no xref row of its own; its entry does");
        }

        [Test]
        public void Tsv_CarriesTheAgreementColumns()
        {
            var resolver = new EnsemblGeneResolver(_genes, StandardTable());
            var output = new StringWriter();
            GeneResolutionTsv.Write(output, resolver.Resolve(Entry("P11111", Transcript("ENST1.1", "ENSG00000000001.1")), "sha"));

            var lines = output.ToString().Replace("\r", "").TrimEnd('\n').Split('\n');
            var cells = lines[0].Split('\t').Zip(lines[1].Split('\t')).ToDictionary(p => p.First, p => p.Second);
            Assert.That(cells["ensembl_xref_agrees"], Is.EqualTo("true"));
            Assert.That(cells["ensembl_xref_info_type"], Is.EqualTo("DIRECT"));
        }

        // ---- agreement: agrees, silent or disagrees, so "false" no longer means two things ----

        [Test]
        public void GeneRows_NameTheAgreement_SilentApartFromDisagrees()
        {
            var resolver = new EnsemblGeneResolver(_genes, StandardTable());
            var known = resolver.Resolve(Entry("P11111",
                Transcript("ENST1.1", "ENSG00000000001.1"),
                Transcript("ENST9.1", "ENSG00000000002.1")), "sha").ToDictionary(r => r.GeneId);
            var unknown = resolver.Resolve(Entry("P22222", Transcript("ENST1.1", "ENSG00000000001.1")), "sha").Single();

            Assert.That(known["ENSG00000000001"].EnsemblXrefAgreement, Is.EqualTo(EnsemblXrefAgreement.Agrees));
            Assert.That(known["ENSG00000000002"].EnsemblXrefAgreement, Is.EqualTo(EnsemblXrefAgreement.Disagrees),
                "the xref knows P11111 and links it to another gene");
            Assert.That(unknown.EnsemblXrefAgreement, Is.EqualTo(EnsemblXrefAgreement.Silent),
                "the xref has no row for P22222 at all");
            Assert.That(new[] { known["ENSG00000000002"].EnsemblXrefAgrees, unknown.EnsemblXrefAgrees }, Is.All.False,
                "the boolean column is unchanged: both are false, which is why the agreement exists");
        }

        [Test]
        public void XrefKnowsTheAccessionOnlyOffTheGeneSet_Disagrees()
        {
            var r = new EnsemblGeneResolver(_genes, XrefOnlyTable())
                .Resolve(Entry("P66666", Transcript("ENST1.1", "ENSG00000000001.1")), "sha").Single();

            Assert.That((r.EnsemblXrefAgrees, r.EnsemblXrefAgreement), Is.EqualTo(((bool?)false, (EnsemblXrefAgreement?)EnsemblXrefAgreement.Disagrees)),
                "Ensembl has heard of P66666; it names a gene outside the set, which is still not this one");
        }

        [Test]
        public void IsoformAccession_AgreementUsesTheSameKeysAsAgrees()
        {
            var resolver = new EnsemblGeneResolver(_genes, StandardTable());
            EnsemblXrefAgreement? For(string accession, string versionedGeneId) =>
                resolver.Resolve(Entry(accession, Transcript("ENST1.1", versionedGeneId)), "sha")
                    .Single(r => r.Source == EnsemblGeneResolver.SearchDatabaseSource).EnsemblXrefAgreement;

            Assert.That(For("P11111-2", "ENSG00000000002.1"), Is.EqualTo(EnsemblXrefAgreement.Disagrees), "its own xref row names gene 1");
            Assert.That(For("P11111-5", "ENSG00000000001.1"), Is.EqualTo(EnsemblXrefAgreement.Agrees), "no row of its own; its entry's agrees");
            Assert.That(For("P22222-2", "ENSG00000000001.1"), Is.EqualTo(EnsemblXrefAgreement.Silent), "neither it nor its entry is in the xref");
        }

        [Test]
        public void WithoutAnXrefOrAGene_ThereIsNoAgreement()
        {
            var noXref = new EnsemblGeneResolver(_genes).Resolve(Entry("P11111", Transcript("ENST1.1", "ENSG00000000001.1")), "sha").Single();
            var noGene = new EnsemblGeneResolver(_genes, StandardTable()).Resolve(Entry("P11111"), "sha")
                .Single(r => r.Source == EnsemblGeneResolver.SearchDatabaseSource);

            Assert.That(noXref.EnsemblXrefAgreement, Is.Null, "unknown, not silent: no cross-reference was read");
            Assert.That((noGene.Outcome, noGene.EnsemblXrefAgreement), Is.EqualTo((GeneResolutionOutcome.NotInSource, (EnsemblXrefAgreement?)null)),
                "there is no gene to agree about, even though the xref knows P11111");
        }

        [Test]
        public void Agreement_IsAgreesExactlyWhereTheBooleanIsTrue()
        {
            var proteins = XrefOnlyProteins().Concat(new[]
            {
                Entry("P44444", Transcript("ENST2.1", "ENSG00000000002.1")),
                Entry("P99999", Transcript("ENST1.1", "ENSG00000000001.1")),
            });
            var rows = new EnsemblGeneResolver(_genes, XrefOnlyTable()).ResolveAll(proteins, "sha").ToList();

            Assert.That(rows.Select(r => (r.EnsemblXrefAgrees, r.EnsemblXrefAgreement)), Has.All.Matches<(bool?, EnsemblXrefAgreement?)>(p =>
                p.Item1 == null ? p.Item2 == null
                : p.Item1 == true ? p.Item2 == EnsemblXrefAgreement.Agrees
                : p.Item2 is EnsemblXrefAgreement.Silent or EnsemblXrefAgreement.Disagrees));
            Assert.That(rows.Where(r => r.Source == EnsemblGeneResolver.EnsemblXrefSource).Select(r => r.EnsemblXrefAgreement),
                Is.All.EqualTo(EnsemblXrefAgreement.Agrees), "a gene only the xref links is one it agrees with");
            Assert.That(rows.Select(r => r.EnsemblXrefAgreement).Distinct(), Is.SupersetOf(new EnsemblXrefAgreement?[]
                { EnsemblXrefAgreement.Agrees, EnsemblXrefAgreement.Silent, EnsemblXrefAgreement.Disagrees, null }),
                "the fixture exercises every state");
        }

        [Test]
        public void Tsv_AppendsTheAgreementColumn()
        {
            var resolver = new EnsemblGeneResolver(_genes, StandardTable());
            var output = new StringWriter();
            GeneResolutionTsv.Write(output, new[] { "P11111", "P22222" }
                .SelectMany(a => resolver.Resolve(Entry(a, Transcript("ENST9.1", "ENSG00000000002.1")), "sha"))
                .Concat(resolver.Resolve(Entry("P99999"), "sha")));

            var lines = output.ToString().Replace("\r", "").TrimEnd('\n').Split('\n');
            Assert.That(lines[0].Split('\t'), Is.EqualTo(new[]
            {
                "accession", "entry_accession", "isoform", "namespace", "outcome", "n_genes", "gene_id", "versioned_gene_id",
                "gene_symbol", "gene_biotype", "off_primary_genes", "uniprot_gene_name", "source", "search_database_sha256",
                "gene_set_release", "gene_set_sha256", "ensembl_xref_agrees", "ensembl_xref_info_type", "ensembl_xref_sha256",
                "ensembl_xref_agreement", "ncbi_gene_id", "ncbi_gene_xref_sha256",
            }), "appended after the columns the table already had, each of which keeps its name and position");
            int agreement = lines[0].Split('\t').ToList().IndexOf("ensembl_xref_agreement");
            Assert.That(lines.Skip(1).Select(l => l.Split('\t')[agreement]), Is.EqualTo(new[] { "disagrees", "agrees", "silent", "" }),
                "P11111's XML gene, then the gene only the xref links, then P22222, then a row without a gene (an empty cell)");
        }

        [Test]
        public void AgreementNames_AreTheTableValues()
        {
            Assert.That(Enum.GetValues<EnsemblXrefAgreement>().Select(a => GeneResolutionTsv.AgreementName(a)),
                Is.EqualTo(new[] { "agrees", "silent", "disagrees" }));
            Assert.That(GeneResolutionTsv.AgreementName(null), Is.Null);
            Assert.Throws<ArgumentOutOfRangeException>(() => GeneResolutionTsv.AgreementName((EnsemblXrefAgreement)99));
        }

        // ---- genes only the xref links: rows of their own, never a changed outcome ----

        private EnsemblXrefTable XrefOnlyTable() => EnsemblXrefTable.Load(WriteGz("Rattus_norvegicus.GRCr8.116.uniprot.tsv.gz",
            Header +
            Row("ENSG00000000001", "ENST1", "P44444", "Uniprot/SWISSPROT", "DIRECT") +
            Row("ENSG00000000003", "ENST3", "P44444", "Uniprot/SWISSPROT", "SEQUENCE_MATCH") +
            Row("ENSG00000000003", "ENST3", "P55555", "Uniprot/SWISSPROT", "DIRECT") +
            Row("ENSG00000000099", "ENST99", "P66666", "Uniprot/SWISSPROT", "DIRECT") +
            Row("ENSG00000000002", "ENST2", "P77777", "Uniprot/SWISSPROT", "DIRECT")));

        private static Protein[] XrefOnlyProteins() => new[]
        {
            Entry("P44444", Transcript("ENST1.1", "ENSG00000000001.1")),          // XML one gene, xref adds a second
            Entry("P55555", Transcript("ENST55.1", "ENSG00000055001.1")),         // XML only off the set, xref rescues
            Entry("P66666"),                                                     // xref gene is off the set too
            Entry("P88888"),                                                     // neither source knows it
            new Protein("PEPTIDEK", "P77777", isContaminant: true),              // xref would resolve it
        };

        [Test]
        public void XrefOnlyGene_IsItsOwnRow_AndKeepsTheSearchDatabasesOutcome()
        {
            var rows = new EnsemblGeneResolver(_genes, XrefOnlyTable()).Resolve(XrefOnlyProteins()[0], "sha");

            Assert.That(rows.Select(r => (r.GeneId, r.Source)), Is.EqualTo(new[]
            {
                ("ENSG00000000001", EnsemblGeneResolver.SearchDatabaseSource),
                ("ENSG00000000003", EnsemblGeneResolver.EnsemblXrefSource),
            }));
            Assert.That(rows.Select(r => (r.Outcome, r.GeneCount)).Distinct(), Is.EqualTo(new[] { (GeneResolutionOutcome.Resolved, 1) }),
                "the outcome reports the search database's links; the xref adds an answer, it does not change one");
            var added = rows[1];
            Assert.That((added.EnsemblXrefAgrees, added.EnsemblXrefInfoType, added.VersionedGeneId),
                Is.EqualTo(((bool?)true, "SEQUENCE_MATCH", "ENSG00000000003.1")), "the version is the gene set's");
        }

        [Test]
        public void OffPrimaryOnlyEntry_KeepsItsOutcomeRow_AndGainsTheXrefGene()
        {
            var rows = new EnsemblGeneResolver(_genes, XrefOnlyTable()).Resolve(XrefOnlyProteins()[1], "sha");

            Assert.That(rows.Select(r => (r.Outcome, r.GeneId, r.Source, r.OffPrimaryGenes)), Is.EqualTo(new[]
            {
                (GeneResolutionOutcome.OffPrimaryOnly, (string)null, EnsemblGeneResolver.SearchDatabaseSource, 1),
                (GeneResolutionOutcome.OffPrimaryOnly, "ENSG00000000003", EnsemblGeneResolver.EnsemblXrefSource, 1),
            }));
        }

        [Test]
        public void XrefGeneOutsideTheGeneSet_IsNotAdded()
        {
            var r = new EnsemblGeneResolver(_genes, XrefOnlyTable()).Resolve(XrefOnlyProteins()[2], "sha").Single();

            Assert.That((r.Outcome, r.GeneId), Is.EqualTo((GeneResolutionOutcome.NotInSource, (string)null)),
                "the xref's off-set links are held to the same gene set as the XML's");
        }

        [Test]
        public void Contaminant_GainsNoXrefGene()
        {
            var r = new EnsemblGeneResolver(_genes, XrefOnlyTable()).Resolve(XrefOnlyProteins()[4], "sha").Single();

            Assert.That(r.Outcome, Is.EqualTo(GeneResolutionOutcome.ContaminantNotMapped));
        }

        [Test]
        public void FilteringToTheSearchDatabaseSource_GivesTheSearchDatabasesViewUnchanged()
        {
            var proteins = XrefOnlyProteins();
            var withXref = new EnsemblGeneResolver(_genes, XrefOnlyTable()).ResolveAll(proteins, "sha")
                .Where(r => r.Source == EnsemblGeneResolver.SearchDatabaseSource);
            var without = new EnsemblGeneResolver(_genes).ResolveAll(proteins, "sha");

            Assert.That(withXref.Select(r => (r.Accession, r.Outcome, r.GeneCount, r.GeneId, r.VersionedGeneId, r.OffPrimaryGenes)),
                Is.EqualTo(without.Select(r => (r.Accession, r.Outcome, r.GeneCount, r.GeneId, r.VersionedGeneId, r.OffPrimaryGenes))));
        }

        // ---- through NCBI Gene: only for an entry neither direct source links ----

        private EnsemblXrefTable NcbiGeneTable() => EnsemblXrefTable.Load(WriteGz("Rattus_norvegicus.GRCr8.116.entrez.tsv.gz",
            Header +
            Row("ENSG00000000002", "ENST2", "84027", "EntrezGene", "DEPENDENT") +
            Row("ENSG00000000003", "ENST3", "500", "EntrezGene", "DEPENDENT") +
            Row("ENSG00000000001", "ENST1", "500", "EntrezGene", "DEPENDENT") +
            Row("ENSG00000000099", "ENST99", "500", "EntrezGene", "DEPENDENT") +
            Row("ENSG00000000099", "ENST99", "600", "EntrezGene", "DEPENDENT")));

        private static DatabaseReference NcbiGene(string id) => new("GeneID", id, new List<Tuple<string, string>>());

        private EnsemblGeneResolver WithNcbiGenes() => new(_genes, XrefOnlyTable(), NcbiGeneTable());

        [Test]
        public void UnlinkedEntry_IsReachedThroughItsNcbiGene_AndKeepsItsOutcome()
        {
            var resolver = WithNcbiGenes();
            var rows = resolver.Resolve(Entry("P88888", NcbiGene("84027")), "sha");

            Assert.That(rows.Select(r => (r.Outcome, r.GeneCount, r.GeneId, r.Source, r.NcbiGeneId)), Is.EqualTo(new[]
            {
                (GeneResolutionOutcome.NotInSource, 0, (string)null, EnsemblGeneResolver.SearchDatabaseSource, (string)null),
                (GeneResolutionOutcome.NotInSource, 0, "ENSG00000000002", EnsemblGeneResolver.NcbiGeneSource, "84027"),
            }), "the search database still links no gene; the added row says how one was found");
            Assert.That((rows[1].VersionedGeneId, rows[1].EnsemblXrefAgrees, rows[1].EnsemblXrefAgreement),
                Is.EqualTo(("ENSG00000000002.1", (bool?)false, (EnsemblXrefAgreement?)EnsemblXrefAgreement.Silent)),
                "Ensembl's accession cross-reference has never heard of P88888");
            Assert.That(rows.Select(r => r.NcbiGeneXrefSha256), Is.All.EqualTo(resolver.NcbiGenes.SourceSha256));
        }

        [Test]
        public void ADirectLink_IsNeverSecondGuessedByNcbiGene()
        {
            var linkedByDatabase = Entry("P99999", Transcript("ENST1.1", "ENSG00000000001.1"), NcbiGene("84027"));
            var linkedByXref = Entry("P55555", Transcript("ENST55.1", "ENSG00000055001.1"), NcbiGene("84027"));

            foreach (var protein in new[] { linkedByDatabase, linkedByXref })
            {
                var rows = WithNcbiGenes().Resolve(protein, "sha");
                Assert.That(rows.Select(r => r.Source), Has.None.EqualTo(EnsemblGeneResolver.NcbiGeneSource), protein.Accession);
                Assert.That(rows.Select(r => r.GeneId), Has.None.EqualTo("ENSG00000000002"), protein.Accession);
            }
        }

        [Test]
        public void NcbiGenes_GiveEveryGeneInTheSet_OnceEach()
        {
            var several = WithNcbiGenes().Resolve(Entry("P88888", NcbiGene("500"), NcbiGene("84027"), NcbiGene("500")), "sha");
            Assert.That(several.Where(r => r.GeneId != null).Select(r => (r.GeneId, r.NcbiGeneId)), Is.EqualTo(new[]
            {
                ("ENSG00000000001", "500"), ("ENSG00000000002", "84027"), ("ENSG00000000003", "500"),
            }), "never a pick; the gene outside the set is left out");

            var none = WithNcbiGenes().Resolve(Entry("P88888", NcbiGene("600"), NcbiGene("700")), "sha").Single();
            Assert.That((none.Outcome, none.GeneId, none.NcbiGeneId), Is.EqualTo((GeneResolutionOutcome.NotInSource, (string)null, (string)null)),
                "600 reaches only a gene outside the set, and Ensembl does not know 700");
        }

        [Test]
        public void NcbiGeneRow_DisagreesWhereEnsemblLinksTheAccessionElsewhere()
        {
            var row = WithNcbiGenes().Resolve(Entry("P66666", NcbiGene("84027")), "sha").Single(r => r.GeneId != null);

            Assert.That((row.Source, row.EnsemblXrefAgreement), Is.EqualTo((EnsemblGeneResolver.NcbiGeneSource, (EnsemblXrefAgreement?)EnsemblXrefAgreement.Disagrees)),
                "the cross-reference links P66666 to a gene outside the set, and that stays visible");
        }

        [Test]
        public void NcbiGenes_AContaminantGainsNone_AndAVariantUsesItsEntrys()
        {
            var contaminant = new Protein("PEPTIDEK", "P88888", isContaminant: true, databaseReferences: new List<DatabaseReference> { NcbiGene("84027") });
            Assert.That(WithNcbiGenes().Resolve(contaminant, "sha").Single().GeneId, Is.Null);

            var entry = new Protein("PEPTIDEK", "P88888", databaseReferences: new List<DatabaseReference> { NcbiGene("84027") },
                sequenceVariations: new List<SequenceVariation> { new(1, "P", "A", "") });
            var variant = entry.GetVariantBioPolymers().Single(p => p.AppliedSequenceVariations.Count > 0);
            Assert.That(WithNcbiGenes().Resolve(variant, "sha").Where(r => r.GeneId != null).Select(r => (r.Accession, r.GeneId)),
                Is.EqualTo(new[] { ("P88888_P1A", "ENSG00000000002") }));
        }

        [Test]
        public void WithoutTheNcbiGeneTable_EveryRowIsWhatItWas_AndWithItOnlyRowsAreAdded()
        {
            var proteins = XrefOnlyProteins().Append(Entry("P00001", NcbiGene("84027"))).ToList();
            var without = new EnsemblGeneResolver(_genes, XrefOnlyTable()).ResolveAll(proteins, "sha").ToList();
            var with = WithNcbiGenes().ResolveAll(proteins, "sha").ToList();

            Assert.That(without.Select(r => (r.NcbiGeneId, r.NcbiGeneXrefSha256)), Is.All.EqualTo(((string)null, (string)null)));
            Assert.That(with.Where(r => r.Source != EnsemblGeneResolver.NcbiGeneSource).Select(r => r with { NcbiGeneXrefSha256 = null }), Is.EqualTo(without));
            Assert.That(with.Count, Is.EqualTo(without.Count + 1));
        }

        [Test]
        public void ProteinNcbiGeneIds_AreDistinctAndInOrdinalOrder()
        {
            Assert.That(Entry("P1", NcbiGene("9"), NcbiGene("10"), NcbiGene("9"), new DatabaseReference("geneid", "3", null)).NcbiGeneIds,
                Is.EqualTo(new[] { "10", "9" }));
            Assert.That(Entry("P1").NcbiGeneIds, Is.Not.Null.And.Empty);
        }

        [Test]
        public void FilteringToAgreement_GivesEveryXrefGeneInTheSet()
        {
            var table = XrefOnlyTable();
            var proteins = XrefOnlyProteins().Where(p => !p.IsContaminant).ToList();
            var rows = new EnsemblGeneResolver(_genes, table).ResolveAll(proteins, "sha").ToList();

            foreach (var p in proteins)
            {
                var agreeing = rows.Where(r => r.Accession == p.Accession && r.EnsemblXrefAgrees == true).Select(r => r.GeneId);
                var xrefInSet = table.GenesFor(p.Accession).Select(g => g.GeneId).Where(_genes.Contains);
                Assert.That(agreeing, Is.EquivalentTo(xrefInSet), p.Accession);
            }
        }
    }
}
