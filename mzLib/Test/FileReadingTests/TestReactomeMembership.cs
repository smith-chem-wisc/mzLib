using System;
using System.Collections.Generic;
using System.Diagnostics.CodeAnalysis;
using System.IO;
using System.Linq;
using NUnit.Framework;
using Omics.Modifications;
using Proteomics;
using Proteomics.ProteolyticDigestion;
using UsefulProteomicsDatabases;
using UsefulProteomicsDatabases.EntrapmentGeneration;
using UsefulProteomicsDatabases.Pathways;

namespace Test.FileReadingTests
{
    /// <summary>
    /// Reactome membership per annotation database (kegg:DEF-REACTOME-MEMBERSHIP v2): the rows
    /// <see cref="ReactomeAccessionAnnotation"/> builds from a target set's proteins, rule by rule, over
    /// <see cref="Fixture"/>.
    /// </summary>
    [TestFixture]
    [ExcludeFromCodeCoverage]
    public class TestReactomeMembership
    {
        internal const string DbSha = "0123abcd";
        internal const string Human = "9606";
        internal const string Mouse = "10090";
        internal const string Rat = "10116";
        internal const string Chicken = "9031";
        internal const string Yeast = "559292";

        internal static DatabaseReference Taxon(string id) =>
            new("NCBI Taxonomy", id, new List<Tuple<string, string>>());

        internal static DatabaseReference Reactome(string id, string molecule = null) =>
            new("Reactome", id, new[] { Tuple.Create(ReactomePathway.PathwayNamePropertyType, "name of " + id) }, molecule);

        internal static DatabaseReference Kegg(string id) =>
            new("KEGG", id, new List<Tuple<string, string>>());

        internal static Protein P(string accession, string taxon, params DatabaseReference[] references) =>
            new("PEPTIDEK", accession, databaseReferences: references.Prepend(Taxon(taxon)).ToList());

        internal static Protein Displaying(string accession, string displayedIsoform, string taxon, params DatabaseReference[] references) =>
            new("PEPTIDEK", accession, databaseReferences: references.Prepend(Taxon(taxon)).ToList(),
                uniProtSequenceAttributes: new UniProtSequenceAttributes(8, 0, "", DateTime.MinValue, 1, null,
                    UniProtSequenceAttributes.FragmentType.unspecified, displayedIsoform));

        /// <summary>
        /// A target set that reaches every rule of the definition:
        /// <list type="bullet">
        /// <item>P11111: two whole-entry pathways and one KEGG id; P11111_A20T is an applied variant of it.</item>
        /// <item>P22222 displays isoform P22222-2: R-HSA-2001 is scoped to the displayed isoform, R-HSA-2002 to
        /// P22222-3, and R-HSA-2003 covers the whole entry.</item>
        /// <item>P22222-3: an isoform entry with no reference of its own, so it inherits R-HSA-2003 only (D37).</item>
        /// <item>P22222-4: an isoform entry with its own reference, which it keeps alone.</item>
        /// <item>P33333: human, with one foreign-prefix id (R-MMU-3002), dropped and counted.</item>
        /// <item>P55555: human with no reference: no_reference.</item>
        /// <item>P66666 twice, with different references, which are unioned.</item>
        /// <item>P77777: its only reference is scoped to isoform P77777-2, so a member of another of its isoforms takes
        /// no pathway although the entry reads annotated (D20).</item>
        /// <item>Human has 13 references, 12 of them HSA: a strict majority of at least 10, so its code is HSA.</item>
        /// <item>Q11111, Q22222: mouse, with no Reactome reference at all: species_not_covered.</item>
        /// <item>Q33331-Q33333: rat, 3 references (one R-HSA): below the minimum, kept unfiltered, unvalidated.</item>
        /// <item>Q44441-Q44444: chicken, 12 references split 6 GGA / 6 HSA: a tie, kept unfiltered, unvalidated.</item>
        /// <item>Random_foreign_Q99999: a foreign-proteome entrapment entry (yeast), annotated by its own reference.</item>
        /// <item>Random_P11111_f0: P11111's shuffled entrapment partner, whose generator copied P11111's references. It
        /// carries none of them (go's D39): shuffled_entrapment.</item>
        /// <item>Random_Q11111_f0: Q11111's shuffled partner, so one whose organism is not covered.</item>
        /// <item>A decoy with references, which is skipped.</item>
        /// </list>
        /// </summary>
        internal static Protein[] Fixture(bool withIsoformEntryP22222_3 = true)
        {
            var proteins = new List<Protein>
            {
                P("P11111", Human, Reactome("R-HSA-1001"), Reactome("R-HSA-1002"), Kegg("hsa:1111")),
                P("P11111_A20T", Human, Reactome("R-HSA-1001"), Reactome("R-HSA-1002"), Kegg("hsa:1111")),
                Displaying("P22222", "P22222-2", Human,
                    Reactome("R-HSA-2001", "P22222-2"), Reactome("R-HSA-2002", "P22222-3"), Reactome("R-HSA-2003"),
                    Kegg("hsa:2223"), Kegg("hsa:2222")),
                P("P22222-3", Human),
                P("P22222-4", Human, Reactome("R-HSA-2004")),
                P("P33333", Human, Reactome("R-HSA-3001"), Reactome("R-MMU-3002")),
                P("P55555", Human),
                P("P66666", Human, Reactome("R-HSA-6001"), Kegg("hsa:6666")),
                P("P66666", Human, Reactome("R-HSA-6002"), Kegg("hsa:6666")),
                P("P77777", Human, Reactome("R-HSA-7701", "P77777-2")),
                P("Q11111", Mouse, Kegg("mmu:1111")),
                P("Q22222", Mouse),
                P("Q33331", Rat, Reactome("R-RNO-4001")),
                P("Q33332", Rat, Reactome("R-RNO-4002")),
                P("Q33333", Rat, Reactome("R-HSA-4003")),
                P("Q44441", Chicken, Reactome("R-GGA-5001"), Reactome("R-GGA-5002"), Reactome("R-GGA-5003")),
                P("Q44442", Chicken, Reactome("R-GGA-5004"), Reactome("R-GGA-5005"), Reactome("R-GGA-5006")),
                P("Q44443", Chicken, Reactome("R-HSA-5007"), Reactome("R-HSA-5008"), Reactome("R-HSA-5009")),
                P("Q44444", Chicken, Reactome("R-HSA-5010"), Reactome("R-HSA-5011"), Reactome("R-HSA-5012")),
                P("Random_foreign_Q99999", Yeast, Reactome("R-SCE-7001")),
                P("Random_P11111_f0", Human, Reactome("R-HSA-1001"), Reactome("R-HSA-1002"), Kegg("hsa:1111")),
                P("Random_Q11111_f0", Mouse, Kegg("mmu:1111")),
                new Protein("PEPTIDEK", "DECOY_P11111", isDecoy: true,
                    databaseReferences: new List<DatabaseReference> { Taxon(Human), Reactome("R-HSA-1001"), Kegg("hsa:1111") }),
            };
            if (!withIsoformEntryP22222_3)
            {
                proteins.RemoveAll(p => p.Accession == "P22222-3");
            }
            return proteins.ToArray();
        }

        /// <summary>
        /// A database the entrapment generator wrote and the loader read back, both given
        /// <paramref name="entrapmentIdentifier"/>: P10000, a human target; its shuffled partner, with P10000's references
        /// copied onto it as older generators did; and yeast Q99999, taken as a foreign-proteome entry.
        /// </summary>
        internal static List<Protein> GeneratedDatabase(string entrapmentIdentifier)
        {
            var target = new Protein("SYKALADQMNLLLSKGGVDTTPFAWENDRQISTLGGYK", "P10000",
                databaseReferences: new List<DatabaseReference> { Taxon(Human), Reactome("R-HSA-1001"), Kegg("hsa:1000") });
            var yeast = new Protein("MVRVAINGFGRIGRLVMRIALSRPNVEVVALNDPFITNDYAAYMFK", "Q99999",
                databaseReferences: new List<DatabaseReference> { Taxon(Yeast), Reactome("R-SCE-7001"), Kegg("sce:YGR192C") });
            var shuffled = new Protein(EntrapmentProteinGenerator.Create(target, new DigestionParams("trypsin"),
                    new HashSet<string>(), entrapmentIdentifier: entrapmentIdentifier),
                databaseReferences: target.DatabaseReferences.ToList());
            var foreign = EntrapmentProteinGenerator.CreateForeign(yeast, entrapmentIdentifier);

            string path = Path.Combine(TestContext.CurrentContext.WorkDirectory, $"GeneratedEntrapment_{Guid.NewGuid():N}.xml");
            try
            {
                ProteinDbWriter.WriteXmlDatabase(null, new List<Protein> { target, shuffled, foreign }, path);
                return ProteinDbLoader.LoadProteinXML(path, true, DecoyType.None, new List<Modification>(), false,
                    new List<string>(), out _, entrapmentIdentifier: entrapmentIdentifier);
            }
            finally
            {
                File.Delete(path);
            }
        }

        private static ReactomeAccessionAnnotation Build() => new(Fixture(), DbSha);

        private static ReactomeMembershipRow[] RowsOf(string accession) =>
            Build().Rows().Where(r => r.Accession == accession).ToArray();

        private static string[] PathwaysOf(string accession) =>
            RowsOf(accession).Where(r => r.PathwayId != null).Select(r => r.PathwayId).ToArray();

        [Test]
        public void EveryEntry_HasAtLeastOneRow()
        {
            var annotation = Build();
            var expected = Fixture().Where(p => !p.IsDecoy).Select(p => p.Accession).Distinct().OrderBy(a => a, StringComparer.Ordinal);

            Assert.That(annotation.Accessions, Is.EqualTo(expected));
            Assert.That(annotation.Rows().Select(r => r.Accession).Distinct(), Is.EquivalentTo(expected));
        }

        [Test]
        public void AnnotatedStatus_IffTheRowCarriesAPathway()
        {
            var rows = Build().Rows();

            Assert.That(rows, Is.Not.Empty);
            foreach (var row in rows)
            {
                Assert.That(row.Status == ReactomeMembershipStatus.Annotated, Is.EqualTo(row.PathwayId != null), row.ToString());
            }
            var pathwayless = rows.Where(r => r.PathwayId == null).ToList();
            Assert.That(pathwayless.All(r => r.Molecule == null && r.SequenceAccession == null && r.Inherited == null));
        }

        [Test]
        public void WholeEntryRow_HasNullMoleculeAndSequenceAccession()
        {
            var row = RowsOf("P22222").Single(r => r.PathwayId == "R-HSA-2003");

            Assert.That(row, Is.EqualTo(new ReactomeMembershipRow("P22222", "NCBITaxon:9606", "R-HSA-2003", null, null, false,
                ReactomeMembershipStatus.Annotated)));
        }

        [Test]
        public void DisplayedIsoformRow_SequenceAccessionIsTheEntrysSequenceAccession()
        {
            var row = RowsOf("P22222").Single(r => r.PathwayId == "R-HSA-2001");

            Assert.That(row.Molecule, Is.EqualTo("P22222-2"));
            Assert.That(row.SequenceAccession, Is.EqualTo("P22222"));
            Assert.That(row.Inherited, Is.False);
        }

        [Test]
        public void OtherIsoformRow_SequenceAccessionIsTheMolecule()
        {
            var row = RowsOf("P22222").Single(r => r.PathwayId == "R-HSA-2002");

            Assert.That(row.Molecule, Is.EqualTo("P22222-3"));
            Assert.That(row.SequenceAccession, Is.EqualTo("P22222-3"));
        }

        [Test]
        public void Inheritance_IsoformWithoutReferences_TakesWholeEntryRowsFlaggedInherited()
        {
            Assert.That(RowsOf("P22222-3"), Is.EqualTo(new[]
            {
                new ReactomeMembershipRow("P22222-3", "NCBITaxon:9606", "R-HSA-2003", null, null, true, ReactomeMembershipStatus.Annotated)
            }));
        }

        [Test]
        public void Inheritance_NeverCopiesMoleculeRows()
        {
            var rows = Build().Rows();

            Assert.That(rows.Where(r => r.Inherited == true).All(r => r.Molecule == null && r.SequenceAccession == null));
            Assert.That(RowsOf("P22222-3").Select(r => r.PathwayId), Does.Not.Contain("R-HSA-2001").And.Not.Contain("R-HSA-2002"));
        }

        [Test]
        public void Inheritance_IsoformWithOwnReferences_KeepsOnlyItsOwn()
        {
            Assert.That(RowsOf("P22222-4"), Is.EqualTo(new[]
            {
                new ReactomeMembershipRow("P22222-4", "NCBITaxon:9606", "R-HSA-2004", null, null, false, ReactomeMembershipStatus.Annotated)
            }));
        }

        [Test]
        public void Inheritance_IsoformWhoseOnlyReferencesAreForeign_DoesNotInherit()
        {
            // D21 (1): "no Reactome reference of its own" is read before the species filter. P70000-2's one reference
            // is a foreign id the filter drops, so it inherits nothing from P70000 and reads no_reference.
            var proteins = Enumerable.Range(1, 10).Select(i => P($"Q{72000 + i}", Human, Reactome($"R-HSA-{i}"))).ToList();
            proteins.Add(P("P70000", Human, Reactome("R-HSA-100")));
            proteins.Add(P("P70000-2", Human, Reactome("R-MMU-5")));
            var annotation = new ReactomeAccessionAnnotation(proteins, DbSha);

            Assert.That(annotation.SpeciesCodes["NCBITaxon:9606"], Is.EqualTo("HSA"));
            Assert.That(annotation.DroppedForeignReferences, Is.EqualTo(1));
            Assert.That(annotation.AccessionsWithAllReferencesDropped, Is.EqualTo(new[] { "P70000-2" }));
            Assert.That(annotation.Rows().Where(r => r.Accession == "P70000-2"), Is.EqualTo(new[]
            {
                new ReactomeMembershipRow("P70000-2", "NCBITaxon:9606", null, null, null, null, ReactomeMembershipStatus.NoReference)
            }));
        }

        [Test]
        public void Inheritance_AppliedVariantIsNotAnIsoform_KeepsItsOwnRowsUninherited()
        {
            Assert.That(PathwaysOf("P11111_A20T"), Is.EqualTo(new[] { "R-HSA-1001", "R-HSA-1002" }));
            Assert.That(RowsOf("P11111_A20T").All(r => r.Inherited == false));
        }

        [Test]
        public void Organism_WrittenAsNcbiTaxonCurie()
        {
            Assert.That(RowsOf("P11111").Select(r => r.Organism).Distinct(), Is.EqualTo(new[] { "NCBITaxon:9606" }));
            Assert.That(RowsOf("Q11111").Single().Organism, Is.EqualTo("NCBITaxon:10090"));
            Assert.That(RowsOf("Random_foreign_Q99999").Single().Organism, Is.EqualTo("NCBITaxon:559292"));
        }

        [Test]
        public void Organism_Missing_WrittenEmptyAndTreatedAsOneOrganism()
        {
            var proteins = new[]
            {
                new Protein("PEPTIDEK", "CONTAM_1"),
                new Protein("PEPTIDEK", "CONTAM_2"),
                P("P11111", Human, Reactome("R-HSA-1")),
            };
            var annotation = new ReactomeAccessionAnnotation(proteins, DbSha);
            var rows = annotation.Rows();

            Assert.That(rows.Where(r => r.Accession.StartsWith("CONTAM_")), Is.EqualTo(new[]
            {
                new ReactomeMembershipRow("CONTAM_1", null, null, null, null, null, ReactomeMembershipStatus.SpeciesNotCovered),
                new ReactomeMembershipRow("CONTAM_2", null, null, null, null, null, ReactomeMembershipStatus.SpeciesNotCovered),
            }));
            Assert.That(annotation.UnvalidatedOrganisms.Keys, Is.EqualTo(new[] { "NCBITaxon:9606" }));
        }

        [Test]
        public void Organism_Missing_WithReferences_IsOneOrganismNamedUnknown()
        {
            var proteins = new[]
            {
                new Protein("PEPTIDEK", "X1", databaseReferences: new List<DatabaseReference> { Reactome("R-HSA-1") }),
                new Protein("PEPTIDEK", "X2", databaseReferences: new List<DatabaseReference> { Reactome("R-MMU-2") }),
                new Protein("PEPTIDEK", "X3"),
            };
            var annotation = new ReactomeAccessionAnnotation(proteins, DbSha);

            Assert.That(ReactomeAccessionAnnotation.UnknownOrganism, Is.EqualTo("unknown"));
            Assert.That(annotation.UnvalidatedOrganisms, Is.EqualTo(new Dictionary<string, int> { ["unknown"] = 2 }));
            Assert.That(annotation.Rows().Select(r => (r.Accession, r.Organism, r.PathwayId, r.Status)), Is.EqualTo(new[]
            {
                ("X1", (string)null, "R-HSA-1", ReactomeMembershipStatus.Annotated),
                ("X2", (string)null, "R-MMU-2", ReactomeMembershipStatus.Annotated),
                ("X3", (string)null, (string)null, ReactomeMembershipStatus.NoReference),
            }));
        }

        [Test]
        public void Species_CodeIsTheStrictMajorityPrefix()
        {
            var annotation = Build();

            Assert.That(annotation.SpeciesCodes, Is.EqualTo(new Dictionary<string, string> { ["NCBITaxon:9606"] = "HSA" }));
        }

        [Test]
        public void Species_ForeignPrefixIdsAreDroppedAndCounted()
        {
            var annotation = Build();

            Assert.That(PathwaysOf("P33333"), Is.EqualTo(new[] { "R-HSA-3001" }));
            Assert.That(annotation.DroppedForeignReferences, Is.EqualTo(1));
            Assert.That(annotation.DroppedForeignReferencesByOrganism, Is.EqualTo(new Dictionary<string, int> { ["NCBITaxon:9606"] = 1 }));
            Assert.That(annotation.AccessionsWithAllReferencesDropped, Is.Empty, "P33333 keeps R-HSA-3001");
        }

        [Test]
        public void Species_DroppedReferences_AreCountedPerOrganism()
        {
            // One database, two organisms. Human has 30 R-HSA and 20 R-MMU references: HSA holds 30 of 50, so it is the
            // code and the 20 are dropped. Mouse has 12 R-MMU: MMU, nothing dropped. The database's total is human's
            // alone, which a set built from several databases' tables cannot tell without the count per organism.
            var proteins = Enumerable.Range(1, 30).Select(i => P($"P{80000 + i}", Human, Reactome($"R-HSA-{i}")))
                .Concat(Enumerable.Range(1, 20).Select(i => P($"P{81000 + i}", Human, Reactome($"R-MMU-{i}"))))
                .Concat(Enumerable.Range(1, 12).Select(i => P($"Q{82000 + i}", Mouse, Reactome($"R-MMU-{i}"))))
                .ToList();
            var annotation = new ReactomeAccessionAnnotation(proteins, DbSha);

            Assert.That(annotation.SpeciesCodes,
                Is.EqualTo(new Dictionary<string, string> { ["NCBITaxon:10090"] = "MMU", ["NCBITaxon:9606"] = "HSA" }));
            Assert.That(annotation.DroppedForeignReferencesByOrganism,
                Is.EqualTo(new Dictionary<string, int> { ["NCBITaxon:10090"] = 0, ["NCBITaxon:9606"] = 20 }));
            Assert.That(annotation.DroppedForeignReferencesByOrganism.Keys, Is.EqualTo(new[] { "NCBITaxon:10090", "NCBITaxon:9606" }),
                "every organism with a code, in ordinal order");
            Assert.That(annotation.DroppedForeignReferences, Is.EqualTo(20));
            Assert.That(annotation.AccessionsWithAllReferencesDropped,
                Is.EqualTo(Enumerable.Range(1, 20).Select(i => $"P{81000 + i}")));
        }

        [Test]
        public void Species_DroppedPerOrganism_EntriesWithoutATaxonAreUnknown()
        {
            // Ten entries that name no taxon carry R-HSA, one carries R-MMU: the unknown organism's code is HSA.
            var proteins = Enumerable.Range(1, 10)
                .Select(i => new Protein("PEPTIDEK", $"X{i}", databaseReferences: new List<DatabaseReference> { Reactome($"R-HSA-{i}") }))
                .Append(new Protein("PEPTIDEK", "X99", databaseReferences: new List<DatabaseReference> { Reactome("R-MMU-1") }))
                .ToList();
            var annotation = new ReactomeAccessionAnnotation(proteins, DbSha);

            Assert.That(annotation.SpeciesCodes, Is.EqualTo(new Dictionary<string, string> { ["unknown"] = "HSA" }));
            Assert.That(annotation.DroppedForeignReferencesByOrganism, Is.EqualTo(new Dictionary<string, int> { ["unknown"] = 1 }));
            Assert.That(annotation.AccessionsWithAllReferencesDropped, Is.EqualTo(new[] { "X99" }));
        }

        [Test]
        public void Species_EntryThatKeptNoneOfItsReferences_IsListed_SoASetOfDatabasesCanTellItFromOneWithNone()
        {
            // File A: P10001 with no reference, P10001-2 whose one reference (R-MMU-9001) A's HSA code drops, P10001-3 with
            // no reference, and 12 R-HSA references elsewhere. File B: P10001 with two whole-entry pathways. Over both,
            // P10001-3 inherits them, and P10001-2 does not, since it has a reference of its own (D21 (1)). In A's rows
            // the two isoforms look the same, one pathway-less no_reference row each; only the list tells them apart.
            var fileA = Enumerable.Range(1, 12).Select(i => P($"Q{83000 + i}", Human, Reactome($"R-HSA-{i}"))).ToList();
            fileA.Add(P("P10001", Human));
            fileA.Add(P("P10001-2", Human, Reactome("R-MMU-9001")));
            fileA.Add(P("P10001-3", Human));
            var fileB = new List<Protein> { P("P10001", Human, Reactome("R-HSA-9001"), Reactome("R-HSA-9002")) };

            var a = new ReactomeAccessionAnnotation(fileA, DbSha);
            var set = new ReactomeAccessionAnnotation(fileA.Concat(fileB), DbSha);

            Assert.That(a.AccessionsWithAllReferencesDropped, Is.EqualTo(new[] { "P10001-2" }));
            foreach (var isoform in new[] { "P10001-2", "P10001-3" })
            {
                Assert.That(a.Rows().Where(r => r.Accession == isoform), Is.EqualTo(new[]
                {
                    new ReactomeMembershipRow(isoform, "NCBITaxon:9606", null, null, null, null, ReactomeMembershipStatus.NoReference)
                }), isoform);
            }
            Assert.That(set.Rows().Where(r => r.Accession == "P10001-2"), Is.EqualTo(new[]
            {
                new ReactomeMembershipRow("P10001-2", "NCBITaxon:9606", null, null, null, null, ReactomeMembershipStatus.NoReference)
            }));
            Assert.That(set.Rows().Where(r => r.Accession == "P10001-3").Select(r => (r.PathwayId, r.Inherited)),
                Is.EqualTo(new[] { ("R-HSA-9001", (bool?)true), ("R-HSA-9002", (bool?)true) }));
        }

        [Test]
        public void Species_BelowTenReferences_KeptUnfilteredAndListedUnvalidated()
        {
            var annotation = Build();

            Assert.That(annotation.UnvalidatedOrganisms["NCBITaxon:10116"], Is.EqualTo(3));
            Assert.That(annotation.UnvalidatedOrganisms["NCBITaxon:559292"], Is.EqualTo(1));
            Assert.That(PathwaysOf("Q33333"), Is.EqualTo(new[] { "R-HSA-4003" }), "a foreign-looking id is kept without a code");
            Assert.That(annotation.SpeciesCodes.ContainsKey("NCBITaxon:10116"), Is.False);
        }

        [Test]
        public void Species_NineReferences_IsBelowTheMinimum()
        {
            var proteins = Enumerable.Range(1, 9).Select(i => P($"Q{50000 + i}", Rat, Reactome($"R-RNO-{i}"))).ToList();
            var nine = new ReactomeAccessionAnnotation(proteins, DbSha);
            proteins.Add(P("Q50010", Rat, Reactome("R-RNO-10")));
            var ten = new ReactomeAccessionAnnotation(proteins, DbSha);

            Assert.That(nine.SpeciesCodes, Is.Empty);
            Assert.That(nine.UnvalidatedOrganisms["NCBITaxon:10116"], Is.EqualTo(9));
            Assert.That(ten.SpeciesCodes["NCBITaxon:10116"], Is.EqualTo("RNO"));
            Assert.That(ten.UnvalidatedOrganisms, Is.Empty);
        }

        [Test]
        public void Species_Tie_IsNotAMajority_KeptUnfilteredAndListedUnvalidated()
        {
            var annotation = Build();

            Assert.That(annotation.UnvalidatedOrganisms["NCBITaxon:9031"], Is.EqualTo(12));
            Assert.That(annotation.SpeciesCodes.ContainsKey("NCBITaxon:9031"), Is.False);
            Assert.That(PathwaysOf("Q44443"), Is.EqualTo(new[] { "R-HSA-5007", "R-HSA-5008", "R-HSA-5009" }));
        }

        [Test]
        public void Species_PluralityIsNotAMajority()
        {
            // 5 HSA, 4 GGA, 3 MMU: HSA leads but holds 5 of 12, not more than half.
            var proteins = new[]
            {
                P("Q60001", Chicken, Enumerable.Range(1, 5).Select(i => Reactome($"R-HSA-{i}")).ToArray()),
                P("Q60002", Chicken, Enumerable.Range(1, 4).Select(i => Reactome($"R-GGA-{i}")).ToArray()),
                P("Q60003", Chicken, Enumerable.Range(1, 3).Select(i => Reactome($"R-MMU-{i}")).ToArray()),
            };
            var annotation = new ReactomeAccessionAnnotation(proteins, DbSha);

            Assert.That(annotation.SpeciesCodes, Is.Empty);
            Assert.That(annotation.UnvalidatedOrganisms["NCBITaxon:9031"], Is.EqualTo(12));
            Assert.That(annotation.DroppedForeignReferences, Is.EqualTo(0));
        }

        [Test]
        public void Species_IdThatIsNotAStableId_CountsTowardTheTotal_AndIsDroppedUnderACode()
        {
            // 9 R-RNO and one id with no species prefix: 10 references, so the minimum is met only because the
            // unprefixed id counts; RNO holds 9 of 10, so it is the code and the unprefixed id is dropped.
            var proteins = Enumerable.Range(1, 9).Select(i => P($"Q{70000 + i}", Rat, Reactome($"R-RNO-{i}"))).ToList();
            proteins.Add(P("Q70010", Rat, Reactome("REACT_1234")));
            var annotation = new ReactomeAccessionAnnotation(proteins, DbSha);

            Assert.That(annotation.SpeciesCodes, Is.EqualTo(new Dictionary<string, string> { ["NCBITaxon:10116"] = "RNO" }));
            Assert.That(annotation.DroppedForeignReferences, Is.EqualTo(1));
            Assert.That(annotation.Rows().Where(r => r.Accession == "Q70010"), Is.EqualTo(new[]
            {
                new ReactomeMembershipRow("Q70010", "NCBITaxon:10116", null, null, null, null, ReactomeMembershipStatus.NoReference)
            }));
        }

        [Test]
        public void Species_IdsThatAreNotStableIds_InTheMajority_AreNeverACode()
        {
            // 6 of 10 references have no species prefix. They lead, but "" can never be a code, so the organism is
            // unvalidated and every reference is kept.
            var proteins = Enumerable.Range(1, 6).Select(i => P($"Q{71000 + i}", Rat, Reactome($"REACT_{i}")))
                .Concat(Enumerable.Range(1, 4).Select(i => P($"Q{71100 + i}", Rat, Reactome($"R-RNO-{i}"))))
                .ToList();
            var annotation = new ReactomeAccessionAnnotation(proteins, DbSha);

            Assert.That(annotation.SpeciesCodes, Is.Empty);
            Assert.That(annotation.UnvalidatedOrganisms, Is.EqualTo(new Dictionary<string, int> { ["NCBITaxon:10116"] = 10 }));
            Assert.That(annotation.DroppedForeignReferences, Is.EqualTo(0));
            Assert.That(annotation.Rows().Select(r => r.PathwayId), Does.Contain("REACT_1").And.Contain("R-RNO-1"));
        }

        [Test]
        public void Species_OrganismWithoutAnyReference_IsSpeciesNotCovered()
        {
            Assert.That(RowsOf("Q11111"), Is.EqualTo(new[]
            {
                new ReactomeMembershipRow("Q11111", "NCBITaxon:10090", null, null, null, null, ReactomeMembershipStatus.SpeciesNotCovered)
            }));
            Assert.That(RowsOf("Q22222").Single().Status, Is.EqualTo(ReactomeMembershipStatus.SpeciesNotCovered));
        }

        [Test]
        public void NoReference_InACoveredOrganism()
        {
            Assert.That(RowsOf("P55555"), Is.EqualTo(new[]
            {
                new ReactomeMembershipRow("P55555", "NCBITaxon:9606", null, null, null, null, ReactomeMembershipStatus.NoReference)
            }));
        }

        [Test]
        public void DuplicateAccession_RowsAreUnioned()
        {
            Assert.That(PathwaysOf("P66666"), Is.EqualTo(new[] { "R-HSA-6001", "R-HSA-6002" }));
        }

        [Test]
        public void DuplicateAccession_FirstTaxonAndFirstDisplayedIsoformWin()
        {
            // D21 (4): of an accession's copies, the first NCBI taxon and the first displayed isoform win. The second
            // copy's taxon would make the rows mouse, and its displayed isoform would make P88888-2 an other isoform.
            var proteins = new[]
            {
                Displaying("P88888", "P88888-2", Human, Reactome("R-HSA-8001", "P88888-2")),
                Displaying("P88888", "P88888-3", Mouse, Reactome("R-HSA-8002")),
            };

            var rows = new ReactomeAccessionAnnotation(proteins, DbSha).Rows();

            Assert.That(rows, Is.EqualTo(new[]
            {
                new ReactomeMembershipRow("P88888", "NCBITaxon:9606", "R-HSA-8001", "P88888-2", "P88888", false, ReactomeMembershipStatus.Annotated),
                new ReactomeMembershipRow("P88888", "NCBITaxon:9606", "R-HSA-8002", null, null, false, ReactomeMembershipStatus.Annotated),
            }));
        }

        [Test]
        public void Decoys_AreSkipped()
        {
            var annotation = Build();

            Assert.That(annotation.Accessions, Does.Not.Contain("DECOY_P11111"));
            Assert.That(new ReactomeAccessionAnnotation(new Protein[] { null, Fixture().Last() }, DbSha).Accessions, Is.Empty);
        }

        [Test]
        public void ShuffledEntrapment_CarriesNoPathway_EvenWithCopiedReferences()
        {
            // go's D39: a shuffled partner's references were copied from its target, so none of them is its own.
            Assert.That(RowsOf("Random_P11111_f0"), Is.EqualTo(new[]
            {
                new ReactomeMembershipRow("Random_P11111_f0", "NCBITaxon:9606", null, null, null, null, ReactomeMembershipStatus.ShuffledEntrapment)
            }));
            Assert.That(PathwaysOf("P11111"), Is.EqualTo(new[] { "R-HSA-1001", "R-HSA-1002" }), "its target keeps its own");
        }

        [Test]
        public void ShuffledEntrapment_StatusIsShuffledEntrapment_ForEveryEntrapmentEntryButAForeignOne()
        {
            // An entry only the database marks entrapment cannot be shown to own its references either (fail-safe, as GO).
            var proteins = new[]
            {
                new Protein("PEPTIDEK", "X1", isEntrapment: true,
                    databaseReferences: new List<DatabaseReference> { Taxon(Human), Reactome("R-HSA-1") }),
                P("Random_P1_f3", Human, Reactome("R-HSA-2")),
                P("Random_foreign_Q99999", Yeast, Reactome("R-SCE-7001")),
            };
            var rows = new ReactomeAccessionAnnotation(proteins, DbSha).Rows();

            Assert.That(rows.Select(r => (r.Accession, r.PathwayId, r.Status)), Is.EqualTo(new[]
            {
                ("Random_P1_f3", (string)null, ReactomeMembershipStatus.ShuffledEntrapment),
                ("Random_foreign_Q99999", "R-SCE-7001", ReactomeMembershipStatus.Annotated),
                ("X1", (string)null, ReactomeMembershipStatus.ShuffledEntrapment),
            }));
        }

        [Test]
        public void ForeignEntrapment_KeepsItsOwnReferences()
        {
            Assert.That(RowsOf("Random_foreign_Q99999"), Is.EqualTo(new[]
            {
                new ReactomeMembershipRow("Random_foreign_Q99999", "NCBITaxon:559292", "R-SCE-7001", null, null, false, ReactomeMembershipStatus.Annotated)
            }));
        }

        [Test]
        public void ShuffledEntrapment_ReferencesNeitherCountTowardTheCodeNorDrop()
        {
            // 9 human R-HSA references: below the minimum. The shuffled copy's R-HSA and R-MMU would make 11 if they counted,
            // a code, and one dropped.
            var proteins = Enumerable.Range(1, 9).Select(i => P($"Q{90000 + i}", Human, Reactome($"R-HSA-{i}"))).ToList();
            proteins.Add(P("Random_Q90001_f0", Human, Reactome("R-HSA-1"), Reactome("R-MMU-1")));
            var annotation = new ReactomeAccessionAnnotation(proteins, DbSha);

            Assert.That(annotation.SpeciesCodes, Is.Empty);
            Assert.That(annotation.UnvalidatedOrganisms, Is.EqualTo(new Dictionary<string, int> { ["NCBITaxon:9606"] = 9 }));
            Assert.That(annotation.DroppedForeignReferences, Is.EqualTo(0));
        }

        [Test]
        public void ShuffledEntrapment_NeverInherits()
        {
            // An isoform accession the database marks entrapment does not take its entry's rows: it owns no references,
            // which is not the same as having none.
            var proteins = new[]
            {
                P("P70000", Human, Reactome("R-HSA-100")),
                new Protein("PEPTIDEK", "P70000-2", isEntrapment: true, databaseReferences: new List<DatabaseReference> { Taxon(Human) }),
            };
            var rows = new ReactomeAccessionAnnotation(proteins, DbSha).Rows();

            Assert.That(rows.Where(r => r.Accession == "P70000-2"), Is.EqualTo(new[]
            {
                new ReactomeMembershipRow("P70000-2", "NCBITaxon:9606", null, null, null, null, ReactomeMembershipStatus.ShuffledEntrapment)
            }));
        }

        [TestCase("Random")]
        [TestCase("Trap")]
        [TestCase("Trap_foreign")] // its shuffled partner is Trap_foreign_P10000_f0, which must not read as a foreign entry
        public void EntrapmentIdentifier_OfTheGeneratedDatabase_ForeignKeepsItsOwnReferences_ShuffledHasNone(string identifier)
        {
            var rows = new ReactomeAccessionAnnotation(GeneratedDatabase(identifier), DbSha, identifier).Rows();

            Assert.That(rows.Select(r => (r.Accession, r.PathwayId, r.Status)), Is.EquivalentTo(new[]
            {
                ("P10000", "R-HSA-1001", ReactomeMembershipStatus.Annotated),
                ($"{identifier}_P10000_f0", (string)null, ReactomeMembershipStatus.ShuffledEntrapment),
                ($"{identifier}_foreign_Q99999", "R-SCE-7001", ReactomeMembershipStatus.Annotated),
            }));
        }

        [TestCase("Trap_X_foreign_1_f0", "Trap", false)] // a shuffled partner whose target's accession holds the marker
        [TestCase("trap_foreign_Q99999", "Trap", false)] // not as the generator spells it
        [TestCase("Trap_foreign_Q99999", "Random", true)] // marked by the loader, under an identifier the caller did not give
        [TestCase("Random_P10000_f0", "Trap", false)] // the default identifier still marks entrapment when another is given
        public void EntrapmentIdentifier_EntryNotShownToBeForeignUnderIt_OwnsNoReferences(string accession, string identifier, bool marked)
        {
            var protein = new Protein("PEPTIDEK", accession, isEntrapment: marked,
                databaseReferences: new List<DatabaseReference> { Taxon(Human), Reactome("R-HSA-1001") });
            var rows = new ReactomeAccessionAnnotation(new[] { protein }, DbSha, identifier).Rows();

            Assert.That(rows.Select(r => (r.PathwayId, r.Status)),
                Is.EqualTo(new[] { ((string)null, ReactomeMembershipStatus.ShuffledEntrapment) }));
        }

        [Test]
        public void Rows_AreInOrdinalOrder()
        {
            var rows = Build().Rows();
            var ordered = rows
                .OrderBy(r => r.Accession, StringComparer.Ordinal)
                .ThenBy(r => r.PathwayId ?? "", StringComparer.Ordinal)
                .ThenBy(r => r.Molecule ?? "", StringComparer.Ordinal);

            Assert.That(rows, Is.EqualTo(ordered));
        }

        [Test]
        public void Rows_IsoformRowsOfOnePathway_AreInMoleculeOrder()
        {
            // UniProt may list one pathway's molecules in any order; the rows follow the documented order, so a written
            // table is the same bytes whatever the XML's order.
            var proteins = new[] { P("P99999", Human, Reactome("R-HSA-9001", "P99999-3"), Reactome("R-HSA-9001", "P99999-2")) };

            var rows = new ReactomeAccessionAnnotation(proteins, DbSha).Rows();

            Assert.That(rows.Select(r => r.Molecule), Is.EqualTo(new[] { "P99999-2", "P99999-3" }));
        }

        [TestCase(null)]
        [TestCase("")]
        public void Constructor_RefusesMissingAnnotationDbSha(string sha)
        {
            Assert.Throws<ArgumentException>(() => new ReactomeAccessionAnnotation(Fixture(), sha));
        }

        [TestCase(null)]
        [TestCase("")]
        public void Constructor_RefusesAMissingEntrapmentIdentifier(string identifier)
        {
            // An empty database too: the check does not wait for a protein.
            Assert.Catch<ArgumentException>(() => new ReactomeAccessionAnnotation(GeneratedDatabase("Trap"), DbSha, identifier));
            Assert.Catch<ArgumentException>(() => new ReactomeAccessionAnnotation(Array.Empty<Protein>(), DbSha, identifier));
        }

        [Test]
        public void Constructor_RefusesNullProteins()
        {
            Assert.Throws<ArgumentNullException>(() => new ReactomeAccessionAnnotation(null, DbSha));
        }
    }
}
