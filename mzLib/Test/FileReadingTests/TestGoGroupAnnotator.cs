using System;
using System.Collections.Generic;
using System.Diagnostics.CodeAnalysis;
using System.IO;
using System.Linq;
using NUnit.Framework;
using Proteomics;
using UsefulProteomicsDatabases.GeneOntology;

namespace Test.FileReadingTests
{
    /// <summary>
    /// GoGroupAnnotator turns protein groups into one row per (group, GO term) without collapsing the
    /// group: every member's terms are kept, and each row says which members carry the term
    /// (accession_used) and how many (n_with of n_members). A group with no term still gets a row, and
    /// annotation_status says why.
    ///
    /// Ontology: the go-trimmed.obo fixture. GO:0005743 mitochondrial inner membrane lies below GO:0005739
    /// mitochondrion (via part_of) and below GO:0043226 organelle; GO:0005634 nucleus lies below
    /// GO:0043226 too. GO:0004365 is GAPDH activity (MF).
    /// </summary>
    [TestFixture]
    [ExcludeFromCodeCoverage]
    public class TestGoGroupAnnotator
    {
        private static readonly string OntologyPath =
            Path.Combine(TestContext.CurrentContext.TestDirectory, "DataFiles", "Ontologies", "go-trimmed.obo");

        private const string InnerMembrane = "GO:0005743";
        private const string Mitochondrion = "GO:0005739";
        private const string Nucleus = "GO:0005634";
        private const string Organelle = "GO:0043226";
        private const string Gapdh = "GO:0004365";
        private const string DbSha = "0123abcd";

        private static GeneOntologyGraph _go;

        [OneTimeSetUp]
        public void LoadOntology() => _go = GeneOntologyGraph.Load(OntologyPath);

        private static DatabaseReference Go(string id, params string[] evidence) =>
            new("GO", id, new[] { Tuple.Create("term", "C:whatever UniProt wrote") }
                .Concat(evidence.Select(e => Tuple.Create("evidence", e))));

        private static Protein P(string accession, params DatabaseReference[] refs) =>
            new("PEPTIDEK", accession, databaseReferences: refs.ToList());

        private static GoAnnotationGroup Group(string members, bool contaminant = false, bool decoy = false, double q = 0.001) =>
            new(members, members.Split('|'), decoy, contaminant, q);

        private static GoGroupAnnotator Annotator(params Protein[] proteins) => new(_go, proteins, DbSha);

        private static GoAnnotationRow Row(IEnumerable<GoAnnotationRow> rows, string goId) => rows.Single(r => r.GoId == goId);

        [Test]
        public void Rows_OneRowPerTermCarriedByAnyMember()
        {
            // The worked example from go's thread 008: all three members are mitochondrial, one is nuclear.
            var annotator = Annotator(
                P("P1", Go(Mitochondrion, "ECO:0000314")),
                P("P2", Go(Mitochondrion, "ECO:0000314")),
                P("P3", Go(Mitochondrion, "ECO:0000314"), Go(Nucleus, "ECO:0000501")));

            var rows = annotator.Annotate(Group("P1|P2|P3"));

            Assert.That(Row(rows, Mitochondrion).NWith, Is.EqualTo(3));
            Assert.That(Row(rows, Nucleus).NWith, Is.EqualTo(1));
            Assert.That(rows.All(r => r.NMembers == 3), Is.True);
            Assert.That(rows.Select(r => r.GoId).Distinct().Count(), Is.EqualTo(rows.Count), "one row per term");
        }

        [Test]
        public void Rows_ReconstructViews_UnionAndConsensus_NoLeadingView()
        {
            var rows = Annotator(
                    P("P1", Go(Mitochondrion)),
                    P("P2", Go(Mitochondrion), Go(Nucleus)))
                .Annotate(Group("P1|P2"));

            // Union = every row. Consensus = n_with == n_members. There is no "leading" view to reconstruct:
            // MetaMorpheus orders members alphabetically and never picks one (go D25).
            var consensus = rows.Where(r => r.NWith == r.NMembers).Select(r => r.GoId).ToList();
            Assert.That(consensus, Does.Contain(Mitochondrion).And.Not.Contain(Nucleus));
            Assert.That(rows.Select(r => r.GoId), Does.Contain(Nucleus));
        }

        [Test]
        public void AccessionUsed_IsSetValued_ExactlyTheCarryingMembers()
        {
            var rows = Annotator(
                    P("P1", Go(InnerMembrane)),
                    P("P2", Go(Nucleus)),
                    P("P3"))
                .Annotate(Group("P1|P2|P3"));

            Assert.That(Row(rows, Mitochondrion).AccessionUsed, Is.EqualTo(new[] { "P1" }));
            Assert.That(Row(rows, Organelle).AccessionUsed, Is.EqualTo(new[] { "P1", "P2" }));
            foreach (var row in rows)
            {
                Assert.That(row.NWith, Is.EqualTo(row.AccessionUsed.Count), "n_with is |accession_used|, always");
            }
        }

        [Test]
        public void Propagation_AncestorRowsCarryUnionOfDescendantEvidence()
        {
            // Thread 008's example: direct inner membrane {314} and direct nucleus {501} produce a propagated
            // organelle row carrying both codes.
            var rows = Annotator(
                    P("P1", Go(InnerMembrane, "ECO:0000314")),
                    P("P2", Go(Nucleus, "ECO:0000501")))
                .Annotate(Group("P1|P2"));

            var organelle = Row(rows, Organelle);
            Assert.That(organelle.Propagated, Is.True);
            Assert.That(organelle.Evidence, Is.EqualTo(new[] { "ECO:0000314", "ECO:0000501" }));

            // So a downstream "drop rows backed only by ECO:0000501" filter still bites after propagation:
            // mitochondrion came only from the 314-backed inner membrane, nucleus only from 501.
            Assert.That(Row(rows, Mitochondrion).Evidence, Is.EqualTo(new[] { "ECO:0000314" }));
            Assert.That(Row(rows, Nucleus).Evidence, Is.EqualTo(new[] { "ECO:0000501" }));
            Assert.That(Row(rows, Nucleus).Propagated, Is.False);
        }

        [Test]
        public void Propagated_IsFalse_WhenAnyCarryingMemberHasTheTermDirectly()
        {
            var rows = Annotator(
                    P("P1", Go(Mitochondrion, "ECO:0000269")),
                    P("P2", Go(InnerMembrane, "ECO:0000314")))
                .Annotate(Group("P1|P2"));

            var mito = Row(rows, Mitochondrion);
            Assert.That(mito.Propagated, Is.False, "P1 carries it directly");
            Assert.That(mito.AccessionUsed, Is.EqualTo(new[] { "P1", "P2" }));
            Assert.That(mito.Evidence, Is.EqualTo(new[] { "ECO:0000269", "ECO:0000314" }));
            Assert.That(mito.Inherited, Is.False);
        }

        [Test]
        public void PerMember_DirectMembers_AreNamed_SoConsensusCanRequireDirect()
        {
            // propagated is a group-level summary (false once ANY member is direct), so "n_with == n_members
            // and propagated == false" kept a row where only P1 is annotated to mitochondrion itself.
            // accession_direct says which members are.
            var mito = Row(Annotator(
                    P("P1", Go(Mitochondrion, "ECO:0000269")),
                    P("P2", Go(InnerMembrane, "ECO:0000314")))
                .Annotate(Group("P1|P2")), Mitochondrion);

            Assert.That(mito.NWith, Is.EqualTo(mito.NMembers));
            Assert.That(mito.AccessionDirect, Is.EqualTo(new[] { "P1" }));
            Assert.That(mito.AccessionInherited, Is.Empty);
        }

        [Test]
        public void PerMember_Evidence_IsKeptPerMember_SoConsensusCanRequireExperimental()
        {
            // One member IDA, the other only IEA: the pooled evidence {IDA, IEA} passed an "experimental" filter
            // for the whole group. Per member, P2 fails it.
            const string Ida = "ECO:0000314";
            const string Iea = "ECO:0000501";
            var nucleus = Row(Annotator(P("P1", Go(Nucleus, Ida)), P("P2", Go(Nucleus, Iea)))
                .Annotate(Group("P1|P2")), Nucleus);

            Assert.That(nucleus.Evidence, Is.EqualTo(new[] { Ida, Iea }), "the pooled column is unchanged");
            Assert.That(nucleus.EvidenceByMember.Keys, Is.EquivalentTo(nucleus.AccessionUsed));
            Assert.That(nucleus.EvidenceByMember["P1"], Is.EqualTo(new[] { Ida }));
            Assert.That(nucleus.EvidenceByMember["P2"], Is.EqualTo(new[] { Iea }));
        }

        [Test]
        public void PerMember_Evidence_OfAPropagatedTerm_IsThatMembersOwnCodes()
        {
            // 314 is P2's inner-membrane code, not anyone's mitochondrion code: per member it stays P2's.
            var mito = Row(Annotator(
                    P("P1", Go(Mitochondrion, "ECO:0000269")),
                    P("P2", Go(InnerMembrane, "ECO:0000314")))
                .Annotate(Group("P1|P2")), Mitochondrion);

            Assert.That(mito.EvidenceByMember["P1"], Is.EqualTo(new[] { "ECO:0000269" }));
            Assert.That(mito.EvidenceByMember["P2"], Is.EqualTo(new[] { "ECO:0000314" }));
        }

        [Test]
        public void PerMember_InheritedMembers_AreNamed_SoConsensusCanExcludeThem()
        {
            // A canonical member and an isoform that inherited the term: the group-level inherited flag is
            // false (not EVERY member inherited), so it cannot say the isoform's support is inherited.
            var nucleus = Row(Annotator(P("P04406", Go(Nucleus)))
                .Annotate(Group("P04406|P04406-2")), Nucleus);

            Assert.That(nucleus.Inherited, Is.False);
            Assert.That(nucleus.AccessionInherited, Is.EqualTo(new[] { "P04406-2" }));
        }

        [Test]
        public void PerMember_TermlessRow_HasEmptyPerMemberFields()
        {
            var row = Annotator(P("P1")).Annotate(Group("P1")).Single();

            Assert.That(row.AccessionDirect, Is.Empty);
            Assert.That(row.AccessionInherited, Is.Empty);
            Assert.That(row.EvidenceByMember, Is.Empty);
        }

        [Test]
        public void Rows_NameAndAspectComeFromTheOntology_NotFromUniProtsText()
        {
            var row = Row(Annotator(P("P1", Go(Gapdh))).Annotate(Group("P1")), Gapdh);

            Assert.That(row.GoName, Is.EqualTo("glyceraldehyde-3-phosphate dehydrogenase (NAD+) (phosphorylating) activity"));
            Assert.That(row.Aspect, Is.EqualTo(GoAspect.MolecularFunction));
        }

        [Test]
        public void Rows_AltIdCitedByUniProt_LandsOnThePrimaryTerm()
        {
            // GO:0016021 was merged into GO:0016020. A member citing the old id and a member citing the new one
            // carry the same term.
            var rows = Annotator(P("P1", Go("GO:0016021", "ECO:0000255")), P("P2", Go("GO:0016020", "ECO:0000314")))
                .Annotate(Group("P1|P2"));

            Assert.That(rows.Any(r => r.GoId == "GO:0016021"), Is.False);
            Assert.That(Row(rows, "GO:0016020").AccessionUsed, Is.EqualTo(new[] { "P1", "P2" }));
        }

        [Test]
        public void Rows_ObsoleteTermCitedByUniProt_IsKept_WithoutPropagation()
        {
            var rows = Annotator(P("P1", Go("GO:0006082"))).Annotate(Group("P1"));

            Assert.That(rows.Select(r => r.GoId), Is.EqualTo(new[] { "GO:0006082" }));
            Assert.That(rows[0].Status, Is.EqualTo(GoAnnotationStatus.Annotated));
        }

        [Test]
        public void Annotator_TermAbsentFromTheRelease_Throws_NamingEveryMissingId()
        {
            // A UniProt XML newer than the pinned go.obo. Refuse rather than silently drop the term or treat it
            // as a root: the fix is a matching release, and the message has to say which ids.
            var ex = Assert.Throws<InvalidDataException>(() =>
                Annotator(P("P1", Go("GO:9999998")), P("P2", Go("GO:9999999"), Go(Nucleus))));

            Assert.That(ex.Message, Does.Contain("GO:9999998").And.Contain("GO:9999999").And.Contain("releases/2026-07-26"));
        }

        [Test]
        public void Annotator_SkipUnknownGoIds_DropsThemListsThem_AndKeepsTheRest()
        {
            var annotator = new GoGroupAnnotator(_go,
                new[] { P("P1", Go("GO:9999998")), P("P2", Go("GO:9999999"), Go(Nucleus)) }, DbSha, skipUnknownGoIds: true);

            Assert.That(annotator.UnresolvedGoIds, Is.EqualTo(new[] { "GO:9999998", "GO:9999999" }));
            Assert.That(annotator.Annotate(Group("P2")).Any(r => r.GoId == Nucleus), Is.True);
            Assert.That(annotator.Annotate(Group("P2")).Any(r => r.GoId == "GO:9999999"), Is.False);
            Assert.That(annotator.Annotate(Group("P1")).Single().Status, Is.EqualTo(GoAnnotationStatus.NoGoTerms),
                "only unknown terms: nothing left to annotate with");
        }

        [Test]
        public void Annotator_Strict_HasNoUnresolvedIds()
        {
            Assert.That(Annotator(P("P1", Go(Nucleus))).UnresolvedGoIds, Is.Empty);
        }

        [Test]
        public void EveryNonDecoyGroup_GetsAtLeastOneRow_NoGoTerms()
        {
            var rows = Annotator(P("P1")).Annotate(Group("P1"));

            Assert.That(rows, Has.Count.EqualTo(1));
            Assert.That(rows[0].Status, Is.EqualTo(GoAnnotationStatus.NoGoTerms));
            Assert.That(rows[0].GoId, Is.Null);
            Assert.That(rows[0].GoName, Is.Null);
            Assert.That(rows[0].Aspect, Is.Null);
            Assert.That(rows[0].Propagated, Is.Null, "no term, so neither true nor false");
            Assert.That(rows[0].Inherited, Is.Null);
            Assert.That(rows[0].AccessionUsed, Is.Empty);
            Assert.That(rows[0].Evidence, Is.Empty);
            Assert.That(rows[0].NWith, Is.EqualTo(0));
        }

        [Test]
        public void MemberAbsentFromTheAnnotationDatabase_ReadsNoEntry()
        {
            var rows = Annotator(P("P1")).Annotate(Group("Q9"));

            Assert.That(rows.Single().Status, Is.EqualTo(GoAnnotationStatus.NoEntry));
        }

        [Test]
        public void AnnotationStatus_Precedence_NoEntryBeatsNoGoTerms()
        {
            // One member found without terms, one not found at all: the more specific absence wins (go D19).
            var rows = Annotator(P("P1")).Annotate(Group("P1|Q9"));

            Assert.That(rows.Single().Status, Is.EqualTo(GoAnnotationStatus.NoEntry));
        }

        [Test]
        public void AnnotationStatus_Precedence_ContaminantBeatsNoEntry()
        {
            var rows = Annotator().Annotate(Group("Q9", contaminant: true));

            Assert.That(rows.Single().Status, Is.EqualTo(GoAnnotationStatus.Contaminant));
        }

        [Test]
        public void AnnotatedContaminant_ReadsAnnotated_NotContaminant()
        {
            // The invariant consumers build against: a non-empty go_id always means annotated. So an annotated
            // keratin group reads annotated, and "contaminant" does not catch every contaminant group (go D19).
            var rows = Annotator(P("P1", Go(Mitochondrion))).Annotate(Group("P1", contaminant: true));

            Assert.That(rows.All(r => r.GoId != null && r.Status == GoAnnotationStatus.Annotated), Is.True);
        }

        [Test]
        public void ContaminantGroups_AreIncluded()
        {
            Assert.That(Annotator(P("P1", Go(Nucleus))).Annotate(Group("P1", contaminant: true)), Is.Not.Empty);
        }

        [Test]
        public void DecoyGroup_IsRejectedAtTheBoundary()
        {
            // Decoys carry no GO (go D3). A decoy group would read no_entry and pass for a real absence.
            Assert.Throws<ArgumentException>(() => Annotator(P("P1")).Annotate(Group("DECOY_P1", decoy: true)));
        }

        [Test]
        public void DecoyProteinsInTheAnnotationSet_AreIgnored()
        {
            var decoy = new Protein("PEPTIDEK", "P1", isDecoy: true, databaseReferences: new List<DatabaseReference> { Go(Nucleus) });

            Assert.That(new GoGroupAnnotator(_go, new[] { decoy }, DbSha).Annotate(Group("P1")).Single().Status,
                Is.EqualTo(GoAnnotationStatus.NoEntry));
        }

        [Test]
        public void SameAccessionInTwoDatabases_TermsAreUnioned()
        {
            // A keratin is in the target database and in the contaminant database. Neither copy is "the" entry.
            var annotator = Annotator(P("P1", Go(Nucleus, "ECO:0000314")), P("P1", Go(Nucleus, "ECO:0000501"), Go(Gapdh)));
            var rows = annotator.Annotate(Group("P1"));

            Assert.That(Row(rows, Nucleus).Evidence, Is.EqualTo(new[] { "ECO:0000314", "ECO:0000501" }));
            Assert.That(rows.Select(r => r.GoId), Does.Contain(Gapdh));
        }

        [Test]
        public void EveryRow_CarriesTheGroupAndProvenance()
        {
            var rows = Annotator(P("P1", Go(InnerMembrane)), P("P2")).Annotate(Group("P1|P2", q: 0.0042));

            foreach (var row in rows)
            {
                Assert.That(row.ProteinGroup, Is.EqualTo("P1|P2"));
                Assert.That(row.QValue, Is.EqualTo(0.0042));
                Assert.That(row.GoRelease, Is.EqualTo("releases/2026-07-26"));
                Assert.That(row.GoOboSha256, Is.EqualTo(_go.SourceSha256));
                Assert.That(row.AnnotationDbSha256, Is.EqualTo(DbSha));
            }
        }

        [Test]
        public void Rows_AreOrderedByGoId()
        {
            var ids = Annotator(P("P1", Go(InnerMembrane), Go(Gapdh))).Annotate(Group("P1")).Select(r => r.GoId).ToList();

            Assert.That(ids, Is.EqualTo(ids.OrderBy(i => i, StringComparer.Ordinal).ToList()));
            Assert.That(ids, Has.Count.EqualTo(1 + 15 + 1 + 6), "inner membrane + its 15 ancestors + GAPDH + its 6");
        }

        [Test]
        public void AnnotateAll_KeepsInputOrder_AndEveryGroup()
        {
            var rows = Annotator(P("P1", Go(Nucleus))).AnnotateAll(new[] { Group("Q9"), Group("P1") }).ToList();

            Assert.That(rows.First().ProteinGroup, Is.EqualTo("Q9"));
            Assert.That(rows.Select(r => r.ProteinGroup).Distinct(), Is.EqualTo(new[] { "Q9", "P1" }));
        }

        [Test]
        public void Isoform_InheritsItsEntrysTerms_FlaggedInherited()
        {
            // A FASTA search with isoforms reports P04406-2; UniProt XML has only the entry P04406. The isoform
            // takes the entry's terms, marked inherited, because an isoform can differ precisely in where it is.
            var rows = Annotator(P("P04406", Go(Nucleus, "ECO:0000314"))).Annotate(Group("P04406-2"));

            var nucleus = Row(rows, Nucleus);
            Assert.That(nucleus.Inherited, Is.True);
            Assert.That(nucleus.AccessionUsed, Is.EqualTo(new[] { "P04406-2" }), "the member as the search named it");
            Assert.That(nucleus.Evidence, Is.EqualTo(new[] { "ECO:0000314" }));
            Assert.That(Row(rows, Organelle).Inherited, Is.True, "propagated rows inherit the flag");
        }

        [Test]
        public void Inherited_IsFalse_WhenAnyCarryingMemberHasItsOwnEntry()
        {
            var rows = Annotator(P("P04406", Go(Nucleus))).Annotate(Group("P04406|P04406-2"));

            var nucleus = Row(rows, Nucleus);
            Assert.That(nucleus.Inherited, Is.False);
            Assert.That(nucleus.AccessionUsed, Is.EqualTo(new[] { "P04406", "P04406-2" }));
        }

        [Test]
        public void Isoform_WhoseEntryIsAbsent_ReadsNoEntry()
        {
            Assert.That(Annotator(P("P04406", Go(Nucleus))).Annotate(Group("Q13148-3")).Single().Status,
                Is.EqualTo(GoAnnotationStatus.NoEntry));
        }

        [Test]
        public void Isoform_WhoseEntryHasNoTerms_ReadsNoGoTerms()
        {
            // The entry was found, so the absence is of terms, not of an entry.
            Assert.That(Annotator(P("P04406")).Annotate(Group("P04406-2")).Single().Status,
                Is.EqualTo(GoAnnotationStatus.NoGoTerms));
        }

        [Test]
        public void Isoform_WithItsOwnEntry_UsesItAndIsNotInherited()
        {
            var rows = Annotator(P("P04406", Go(Nucleus)), P("P04406-2", Go(Gapdh))).Annotate(Group("P04406-2"));

            Assert.That(rows.Any(r => r.GoId == Nucleus), Is.False, "its own entry wins; the parent's is not merged in");
            Assert.That(Row(rows, Gapdh).Inherited, Is.False);
        }

        [Test]
        public void Isoform_InTheDatabaseWithNoGoOfItsOwn_InheritsItsEntrysTerms()
        {
            // A database searched with isoforms as separate entries holds P04406-2 with no GO: UniProt puts GO
            // on the entry. Annotating with the searched database must not switch inheritance off (aging's
            // PXD007188 lamin isoform P02545-2 read no_go_terms that way).
            var rows = Annotator(P("P04406", Go(Nucleus, "ECO:0000314")), P("P04406-2")).Annotate(Group("P04406-2"));

            var nucleus = Row(rows, Nucleus);
            Assert.That(nucleus.Inherited, Is.True);
            Assert.That(nucleus.AccessionInherited, Is.EqualTo(new[] { "P04406-2" }));
            Assert.That(nucleus.Status, Is.EqualTo(GoAnnotationStatus.Annotated));
        }

        [Test]
        public void Isoform_InTheDatabaseWithNoGo_InAGroupWithItsEntry_IsACarryingMember()
        {
            var rows = Annotator(P("P04406", Go(Nucleus)), P("P04406-2")).Annotate(Group("P04406|P04406-2"));

            var nucleus = Row(rows, Nucleus);
            Assert.That(nucleus.AccessionUsed, Is.EqualTo(new[] { "P04406", "P04406-2" }));
            Assert.That(nucleus.AccessionDirect, Is.EqualTo(new[] { "P04406", "P04406-2" }), "direct means annotated to the term itself, not own-entry");
            Assert.That(nucleus.AccessionInherited, Is.EqualTo(new[] { "P04406-2" }));
            Assert.That(nucleus.Inherited, Is.False, "the entry carries it on its own");
        }

        [TestCase("P04406_A20T")]
        [TestCase("P04406_A20T_G31")]
        [TestCase("P04406-2_A20T")]
        public void SequenceVariant_InheritsItsEntrysTerms_FlaggedInherited(string variant)
        {
            // mzLib names an applied variant P04406_A20T. An annotation database loaded without variants applied
            // has only P04406, so without the fallback every variant member would read no_entry.
            var rows = Annotator(P("P04406", Go(Nucleus, "ECO:0000314"))).Annotate(Group(variant));

            var nucleus = Row(rows, Nucleus);
            Assert.That(nucleus.Inherited, Is.True);
            Assert.That(nucleus.AccessionUsed, Is.EqualTo(new[] { variant }), "the member as the search named it");
            Assert.That(nucleus.AccessionInherited, Is.EqualTo(new[] { variant }));
        }

        [Test]
        public void VariantOfAnIsoform_PrefersTheIsoformsOwnEntry()
        {
            var rows = Annotator(P("P04406", Go(Nucleus)), P("P04406-2", Go(Gapdh))).Annotate(Group("P04406-2_A20T"));

            Assert.That(rows.Any(r => r.GoId == Nucleus), Is.False);
            Assert.That(Row(rows, Gapdh).Inherited, Is.True);
        }

        [Test]
        public void VariantOfAnIsoformInTheDatabaseWithNoGo_TakesWhatTheIsoformTakes()
        {
            // The variant takes the accession it was applied to (P04406-2), and that isoform, in the database with
            // no GO of its own, takes its entry's terms (D37). Before the per-database split the variant stopped at
            // the isoform's empty set and read no_go_terms, while the isoform itself read annotated.
            var rows = Annotator(P("P04406", Go(Nucleus, "ECO:0000314")), P("P04406-2")).Annotate(Group("P04406-2_A20T"));

            var nucleus = Row(rows, Nucleus);
            Assert.That(nucleus.Inherited, Is.True);
            Assert.That(nucleus.AccessionUsed, Is.EqualTo(new[] { "P04406-2_A20T" }));
        }

        [Test]
        public void SequenceVariant_PresentInTheDatabase_UsesItsOwnEntry()
        {
            var rows = Annotator(P("P04406", Go(Nucleus)), P("P04406_A20T", Go(Gapdh))).Annotate(Group("P04406_A20T"));

            Assert.That(rows.Any(r => r.GoId == Nucleus), Is.False);
            Assert.That(Row(rows, Gapdh).Inherited, Is.False);
        }

        [TestCase("Random_P04406_f1")]
        [TestCase("Random_foreign_P04406")]
        [TestCase("P04406_notavariant")]
        [TestCase("NP_000001_A20T")]
        public void UnderscoreThatIsNotAVariantSuffix_NeverInherits(string member)
        {
            // Entrapment partners (Random_...) must never take a target's terms, and a RefSeq accession's own
            // underscore is not a variant suffix.
            var rows = Annotator(P("P04406", Go(Nucleus)), P("NP", Go(Nucleus))).Annotate(Group(member));

            Assert.That(rows.Single().Status, Is.EqualTo(GoAnnotationStatus.NoEntry));
        }

        [Test]
        public void AccessionOutsideUniProtsGrammar_NeverInherits()
        {
            // ProteinAccession parses and never repairs: a hyphenated name that is not a UniProt isoform
            // is not stripped to something that happens to exist.
            var rows = Annotator(P("contam", Go(Nucleus))).Annotate(Group("contam-2"));

            Assert.That(rows.Single().Status, Is.EqualTo(GoAnnotationStatus.NoEntry));
        }

        [Test]
        public void NullArguments_ThrowArgumentNull_NotNullReference()
        {
            Assert.Throws<ArgumentNullException>(() => new GoGroupAnnotator(null, Array.Empty<Protein>(), DbSha));
            Assert.Throws<ArgumentNullException>(() => new GoGroupAnnotator(_go, null, DbSha));
            Assert.Throws<ArgumentNullException>(() => Annotator().Annotate(null));
        }

        [Test]
        public void Group_WithNoMembers_Throws()
        {
            Assert.Throws<ArgumentException>(() => Annotator().Annotate(new GoAnnotationGroup("", Array.Empty<string>(), false, false, 0)));
        }

        // Entrapment (go D32) is its own class: never dropped like a decoy, never passed off as a target.
        // MetaMorpheus labels an entrapment group T, so the members' accessions are the signal.

        [Test]
        public void Entrapment_OrdinaryGroup_NamesNoEntrapmentMember()
        {
            var rows = Annotator(P("P1", Go(Nucleus))).Annotate(Group("P1|P2"));

            Assert.That(rows.All(r => r.EntrapmentMembers.Count == 0));
        }

        [Test]
        public void Entrapment_AllEntrapmentGroup_IsAnnotatedAndEveryRowNamesItsMembers()
        {
            // A foreign-proteome entrapment protein's GO is true of its sequence (entrapment GO-E6): kept, labelled.
            var rows = Annotator(P("Random_foreign_Q1", Go(Nucleus))).Annotate(Group("Random_foreign_Q1|Random_P2_f0"));

            Assert.That(rows.Select(r => r.GoId), Does.Contain(Nucleus));
            Assert.That(rows.All(r => r.Status == GoAnnotationStatus.Annotated));
            foreach (var row in rows)
            {
                Assert.That(row.EntrapmentMembers, Is.EqualTo(new[] { "Random_P2_f0", "Random_foreign_Q1" }));
                Assert.That(row.EntrapmentMembers.Count, Is.EqualTo(row.NMembers), "an all-entrapment group");
            }
        }

        [Test]
        public void Entrapment_MixedGroup_NamesOnlyTheEntrapmentMember_EvenWhereItCarriesNoTerm()
        {
            // Entrapment's one mixed group: a target with its own permuted partner, labelled T by MetaMorpheus.
            var rows = Annotator(P("Q96L96", Go(Mitochondrion)), P("Random_Q96L96_f0"))
                .Annotate(Group("Q96L96|Random_Q96L96_f0"));

            var mito = Row(rows, Mitochondrion);
            Assert.That(mito.AccessionUsed, Is.EqualTo(new[] { "Q96L96" }));
            Assert.That(mito.EntrapmentMembers, Is.EqualTo(new[] { "Random_Q96L96_f0" }), "group-level, not a subset of accession_used");
        }

        [Test]
        public void Entrapment_TermlessGroup_StillLabelled_AndNeverBorrowsItsTargetsTerms()
        {
            // The partner is absent from the database. It must not inherit its target's GO through the
            // accession grammar: it reads no_entry, labelled.
            var row = Annotator(P("P12345", Go(Nucleus))).Annotate(Group("random_P12345_f0")).Single();

            Assert.That(row.Status, Is.EqualTo(GoAnnotationStatus.NoEntry));
            Assert.That(row.GoId, Is.Null);
            Assert.That(row.EntrapmentMembers, Is.EqualTo(new[] { "random_P12345_f0" }));
        }

        [Test]
        public void Entrapment_MarkedByTheAnnotationDatabase_WithoutTheIdentifier_IsNamed()
        {
            // A database loaded with isEntrapment = true marks proteins whose accession says nothing.
            var flagged = new Protein("PEPTIDEK", "X1", isEntrapment: true, databaseReferences: new List<DatabaseReference> { Go(Nucleus) });

            var rows = Annotator(flagged, P("P2")).Annotate(Group("X1|P2"));

            Assert.That(rows.All(r => r.EntrapmentMembers.SequenceEqual(new[] { "X1" })));
        }

        // go D39: a shuffled entrapment partner carries no GO, even when its database entry kept its target's
        // references (#1271 before c3400f00). A foreign-proteome entry keeps its own (above).

        [TestCase("Random_P04406_f1")]
        [TestCase("random_foreign_P04406")]
        [TestCase("Random_P04406")]
        public void Entrapment_NotForeign_TermsInTheDatabase_AreIgnored(string accession)
        {
            var row = Annotator(P(accession, Go(Nucleus))).Annotate(Group(accession)).Single();

            Assert.That(row.Status, Is.EqualTo(GoAnnotationStatus.NoGoTerms), "present in the database, so not no_entry");
            Assert.That(row.GoId, Is.Null);
            Assert.That(row.EntrapmentMembers, Is.EqualTo(new[] { accession }));
        }

        [Test]
        public void Entrapment_ShuffledPartnerWithItsTargetsTerms_NeverCountsTowardTheTerm()
        {
            var rows = Annotator(P("Q96L96", Go(Mitochondrion)), P("Random_Q96L96_f0", Go(Mitochondrion)))
                .Annotate(Group("Q96L96|Random_Q96L96_f0"));

            var mito = Row(rows, Mitochondrion);
            Assert.That(mito.AccessionUsed, Is.EqualTo(new[] { "Q96L96" }));
            Assert.That(mito.NWith, Is.EqualTo(1));
            Assert.That(mito.NMembers, Is.EqualTo(2));
        }

        [Test]
        public void Entrapment_MarkedByTheAnnotationDatabase_WithoutAForeignAccession_CarriesNoTerms()
        {
            // The accession says nothing about where the sequence came from, so it cannot be shown to own its GO.
            var flagged = new Protein("PEPTIDEK", "X1", isEntrapment: true, databaseReferences: new List<DatabaseReference> { Go(Nucleus) });

            var row = Annotator(flagged).Annotate(Group("X1")).Single();

            Assert.That(row.Status, Is.EqualTo(GoAnnotationStatus.NoGoTerms));
        }

        [TestCase("Random")]
        [TestCase("Trap")]
        [TestCase("Trap_foreign")]
        public void Entrapment_GeneratedDatabase_IsAnnotatedAndLabelledUnderItsIdentifier(string identifier)
        {
            string foreign = $"{identifier}_foreign_Q99999", shuffled = $"{identifier}_P10000_f0", absent = $"{identifier}_P10000_f1";
            var annotator = new GoGroupAnnotator(_go, TestGoPerDatabaseTables.GeneratedDatabase(identifier), DbSha,
                entrapmentIdentifier: identifier);

            var foreignRows = annotator.Annotate(Group(foreign));
            Assert.That(Row(foreignRows, Gapdh).AccessionDirect, Is.EqualTo(new[] { foreign }), "a foreign entry keeps its own GO");
            Assert.That(foreignRows.All(r => r.EntrapmentMembers.SequenceEqual(new[] { foreign })));

            var mixed = Row(annotator.Annotate(Group($"P10000|{shuffled}")), Nucleus);
            Assert.That(mixed.AccessionUsed, Is.EqualTo(new[] { "P10000" }), "a shuffled partner never counts toward its target's term");
            Assert.That(mixed.EntrapmentMembers, Is.EqualTo(new[] { shuffled }));

            var missing = annotator.Annotate(Group(absent)).Single();
            Assert.That(missing.Status, Is.EqualTo(GoAnnotationStatus.NoEntry));
            Assert.That(missing.EntrapmentMembers, Is.EqualTo(new[] { absent }), "labelled by its name: the database does not hold it");
        }

        [TestCase(null)]
        [TestCase("")]
        public void MissingEntrapmentIdentifier_IsRefused(string identifier)
        {
            Assert.Catch<ArgumentException>(() => new GoGroupAnnotator(_go, Array.Empty<Protein>(), DbSha, entrapmentIdentifier: identifier));
        }
    }
}
