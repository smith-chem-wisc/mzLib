using System;
using System.Collections.Generic;
using System.Linq;
using System.Reflection;
using Chemistry;
using NUnit.Framework;
using Omics;
using Omics.BioPolymer;
using Omics.Modifications;
using Proteomics;
using Transcriptomics;

namespace Test.Omics
{
    [TestFixture]
    public class TestCloneWithNewAccession
    {
        // Properties that legitimately differ between the original and the clone, each checked explicitly below.
        private static readonly HashSet<string> ExpectedToDiffer = new()
        {
            nameof(IBioPolymer.Accession),
            nameof(Protein.FullDescription), // embeds the accession
            nameof(IBioPolymer.ConsensusVariant),
            nameof(Protein.NonVariantProtein),
        };

        /// <summary>
        /// Every other public property must survive the copy, so a property added later is covered without
        /// touching this test.
        /// </summary>
        private static void AssertAllOtherPropertiesEqual(IBioPolymer original, IBioPolymer clone)
        {
            Assert.That(clone.GetType(), Is.EqualTo(original.GetType()));
            var properties = original.GetType()
                .GetProperties(BindingFlags.Public | BindingFlags.Instance)
                .Where(p => p.CanRead && p.GetIndexParameters().Length == 0 && !ExpectedToDiffer.Contains(p.Name))
                .ToList();
            Assert.That(properties, Is.Not.Empty);

            Assert.Multiple(() =>
            {
                foreach (var property in properties)
                {
                    Assert.That(property.GetValue(clone), Is.EqualTo(property.GetValue(original)), property.Name);
                }
            });
        }

        private static Modification MakeMod(string id, string target, double mass)
        {
            ModificationMotif.TryGetMotif(target, out var motif);
            return new Modification(_originalId: id, _modificationType: "Test", _target: motif,
                _locationRestriction: "Anywhere.", _monoisotopicMass: mass);
        }

        private static Protein MakeProtein()
        {
            var mods = new Dictionary<int, List<Modification>> { { 2, new List<Modification> { MakeMod("Ox", "M", 15.995) } } };
            var fixedMods = new Dictionary<int, Modification> { { 4, MakeMod("Carbamido", "C", 57.021) } };
            return new Protein("PMACKEDPEPTIDE", "P12345",
                organism: "Homo sapiens",
                geneNames: new List<Tuple<string, string>> { new("primary", "GENE1") },
                oneBasedModifications: mods,
                proteolysisProducts: new List<TruncationProduct> { new(2, 10, "chain") },
                name: "PROT_HUMAN",
                fullName: "Test protein",
                isDecoy: false,
                isContaminant: true,
                databaseReferences: new List<DatabaseReference> { new("EMBL", "X1", new List<Tuple<string, string>>()) },
                sequenceVariations: new List<SequenceVariation> { new(6, "E", "Q", "E6Q") },
                disulfideBonds: new List<DisulfideBond> { new(4, 12, "bond") },
                spliceSites: new List<SpliceSite> { new(3, "site") },
                databaseFilePath: "db.xml",
                uniProtEntryAttributes: new UniProtEntryAttributes("Swiss-Prot", "2020-01-01", "2021-01-01", "3"),
                uniProtSequenceAttributes: new UniProtSequenceAttributes(14, 1600, "ABC", new DateTime(2020, 1, 1), 2),
                isEntrapment: true,
                oneBasedFixedModifications: fixedMods);
        }

        private static RNA MakeRna()
        {
            var mods = new Dictionary<int, List<Modification>> { { 7, new List<Modification> { MakeMod("Methyl", "C", 14.016) } } };
            var fixedMods = new Dictionary<int, Modification> { { 6, MakeMod("Fixed", "G", 1.0) } };
            return new RNA("GUACUGCCUAG", "RNA1",
                oneBasedPossibleModifications: mods,
                fivePrimeTerminus: ChemicalFormula.ParseFormula("H"),
                threePrimeTerminus: ChemicalFormula.ParseFormula("OH"),
                name: "rna name",
                organism: "Homo sapiens",
                databaseFilePath: "db.fasta",
                isContaminant: true,
                isDecoy: false,
                geneNames: new List<Tuple<string, string>> { new("primary", "GENE1") },
                databaseAdditionalFields: new Dictionary<string, string> { { "key", "value" } },
                truncationProducts: new List<TruncationProduct> { new(2, 8, "fragment") },
                sequenceVariations: new List<SequenceVariation> { new(4, "C", "A", "C4A") },
                sampleNameForVariants: "sample",
                fullName: "rna full name",
                isEntrapment: true,
                oneBasedFixedModifications: fixedMods);
        }

        [Test]
        public void Protein_CopiesEverythingButTheAccession()
        {
            Protein original = MakeProtein();
            var clone = (Protein)original.CloneWithNewAccession("P12345_D1");

            Assert.That(clone.Accession, Is.EqualTo("P12345_D1"));
            Assert.That(original.Accession, Is.EqualTo("P12345"));
            Assert.That(clone.ConsensusVariant, Is.SameAs(clone));
            AssertAllOtherPropertiesEqual(original, clone);
        }

        [Test]
        public void ProteinVariant_KeepsItsConsensus()
        {
            Protein consensus = MakeProtein();
            var variation = consensus.SequenceVariations.Single();
            var variant = new Protein("PMACKQDPEPTIDE", consensus, new[] { variation }, consensus.TruncationProducts,
                consensus.OneBasedPossibleLocalizedModifications, "sample");
            Assume.That(variant.ConsensusVariant, Is.SameAs(consensus));

            var clone = (Protein)variant.CloneWithNewAccession("renamed");

            Assert.That(clone.Accession, Is.EqualTo("renamed"));
            Assert.That(clone.ConsensusVariant, Is.SameAs(consensus));
            Assert.That(clone.NonVariantProtein, Is.SameAs(consensus));
            AssertAllOtherPropertiesEqual(variant, clone);
        }

        [Test]
        public void Rna_CopiesEverythingButTheAccession()
        {
            RNA original = MakeRna();
            var clone = (RNA)original.CloneWithNewAccession("RNA1_D1");

            Assert.That(clone.Accession, Is.EqualTo("RNA1_D1"));
            Assert.That(original.Accession, Is.EqualTo("RNA1"));
            Assert.That(clone.ConsensusVariant, Is.SameAs(clone));
            AssertAllOtherPropertiesEqual(original, clone);
        }

        [Test]
        public void RnaVariant_KeepsItsConsensus()
        {
            RNA consensus = MakeRna();
            var variation = consensus.SequenceVariations.Single();
            var variant = new RNA("GUAAUGCCUAG", consensus, new[] { variation }, consensus.TruncationProducts,
                consensus.OneBasedPossibleLocalizedModifications, "sample");
            Assume.That(variant.ConsensusVariant, Is.SameAs(consensus));

            var clone = (RNA)variant.CloneWithNewAccession("renamed");

            Assert.That(clone.Accession, Is.EqualTo("renamed"));
            Assert.That(clone.ConsensusVariant, Is.SameAs(consensus));
            AssertAllOtherPropertiesEqual(variant, clone);
        }

        [Test]
        public void Rna_CloneDoesNotShareTheNucleotideArray()
        {
            RNA original = MakeRna();
            var clone = (RNA)original.CloneWithNewAccession("RNA1_D1");
            Assert.That(clone.NucleicAcidArray, Is.Not.SameAs(original.NucleicAcidArray));
        }

        [Test]
        public void NullAccession_Throws()
        {
            Assert.Throws<ArgumentNullException>(() => MakeProtein().CloneWithNewAccession(null!));
            Assert.Throws<ArgumentNullException>(() => MakeRna().CloneWithNewAccession(null!));
        }
    }
}
