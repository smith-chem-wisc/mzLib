using System.Collections.Generic;
using System.Diagnostics.CodeAnalysis;
using System.Linq;
using NUnit.Framework;
using Omics.SequenceConversion;
using Readers.ExternalResults.IndividualResultRecords;
using Readers.ExternalResults.ResultFiles;

namespace Test.FileReadingTests.ReadersInfrastructure
{
    /// <summary>
    /// <see cref="MzTabModifications"/> on inline cells, one per form of the modifications column. The cells are
    /// SYNTHETIC, written to the grammar and to the habits of the producers named. TestMzTabFile covers the same forms
    /// in real rows where a licensed file has them.
    /// </summary>
    [TestFixture]
    [ExcludeFromCodeCoverage]
    internal class TestMzTabModifications
    {
        private static readonly UnimodModificationLookup Lookup = new();

        private static MzTabMetadata Metadata(params (string Key, string Value)[] entries) =>
            new(new[] { ("mzTab-version", "1.0.0") }.Concat(entries));

        private static readonly MzTabMetadata Plain = Metadata();

        private static MzTabModifications.Placed Place(string cell, string sequence, MzTabMetadata metadata = null) =>
            MzTabModifications.Place(cell, sequence, metadata ?? Plain, Lookup);

        [TestCase(null)]
        [TestCase("")]
        [TestCase("null")]
        [TestCase("NULL")]
        [TestCase("0")]          // Mascot
        public void NoModificationsAreWrittenSeveralWays(string cell)
        {
            var placed = Place(cell, "PEPMTIDEK");

            Assert.That(placed.Mods, Is.Empty);
            Assert.That(placed.Unresolved, Is.Empty);
        }

        [TestCase("4-UNIMOD:35")]
        [TestCase("4-CHEMMOD:15.9949146221")]   // MaxQuant: unsigned
        [TestCase("4-CHEMMOD:+15.99")]          // the spec: signed
        [TestCase("4-CHEMMOD:O")]               // a formula
        [TestCase("4[MS, MS:1002380, false localization rate, 0.105]-UNIMOD:35")] // a score in the position (quantms)
        public void OxidationOnTheMethionineResolvesFromEveryForm(string cell)
        {
            var placed = Place(cell, "PEPMTIDEK");

            Assert.That(placed.Unresolved, Is.Empty);
            Assert.That(placed.Mods.Keys, Is.EqualTo(new[] { 5 }));
            Assert.That(placed.Mods[5].IdWithMotif, Is.EqualTo("Oxidation on M"));
        }

        /// <summary>
        /// The lookup's own mass match would make this the side-chain "Acetyl on S"; the reader resolves by Unimod id.
        /// </summary>
        [Test]
        public void AMassAtTheNTerminusResolvesToTheNTerminalModification()
        {
            var placed = Place("0-CHEMMOD:42.0105646863", "SAMPLER");

            Assert.That(placed.Mods.Keys, Is.EqualTo(new[] { 1 }));
            Assert.That(placed.Mods[1].IdWithMotif, Is.EqualTo("Acetyl on X"));
            Assert.That(placed.Mods[1].LocationRestriction, Does.Contain("N-terminal"));
        }

        /// <summary>
        /// Phospho (79.966331) and Sulfo (79.956815) are 0.0095 Da apart on S, T and Y, TMTpro and iTRAQ8plex 0.0018 Da
        /// apart on K. A mass written precisely enough to tell them apart names one.
        /// </summary>
        [TestCase("4-CHEMMOD:79.9663304084", "PEPSIDEK", "Phospho on S")]   // MaxQuant's ten decimals
        [TestCase("4-CHEMMOD:79.9663304084", "PEPTIDEK", "Phospho on T")]
        [TestCase("4-CHEMMOD:79.9663304084", "PEPYIDEK", "Phospho on Y")]
        [TestCase("4-CHEMMOD:+79.966", "PEPSIDEK", "Phospho on S")]
        [TestCase("4-CHEMMOD:+79.97", "PEPSIDEK", "Phospho on S")]
        [TestCase("4-CHEMMOD:+HPO3", "PEPSIDEK", "Phospho on S")]           // a formula is exact
        [TestCase("4-CHEMMOD:79.9568", "PEPYIDEK", "Sulfo on Y")]
        [TestCase("8-CHEMMOD:304.2071453", "PEPSIDEK", "TMT18 on K")]
        [TestCase("8-CHEMMOD:304.207", "PEPSIDEK", "TMT18 on K")]
        [TestCase("8-CHEMMOD:304.2053602", "PEPSIDEK", "iTRAQ-8plex on K")]
        public void AMassIsMatchedAsPreciselyAsItIsWritten(string cell, string sequence, string idWithMotif)
        {
            var placed = Place(cell, sequence);

            Assert.That(placed.Unresolved, Is.Empty);
            Assert.That(placed.Mods.Values.Single().IdWithMotif, Is.EqualTo(idWithMotif));
        }

        /// <summary>
        /// 79.96 is Phospho cut off at two decimals, or Sulfo rounded to them.
        /// </summary>
        [Test]
        public void AMassTooCoarseToTellTwoModificationsApartIsReported()
        {
            var placed = Place("4-CHEMMOD:+79.96", "PEPSIDEK");

            Assert.That(placed.Mods, Is.Empty);
            Assert.That(placed.Unresolved.Single().Reason,
                Is.EqualTo("CHEMMOD:+79.96 at location 4 matches more than one Unimod modification (UNIMOD:21, UNIMOD:40)"));
        }

        [Test]
        public void ANeutralLossIsIgnored()
        {
            var placed = Place("4-UNIMOD:35,4-[PSI-MS, MS:1001524, fragment neutral loss, 63.998285]", "PEPMTIDEK");

            Assert.That(placed.Unresolved, Is.Empty);
            Assert.That(placed.Mods.Keys, Is.EqualTo(new[] { 5 }));
        }

        [TestCase("4-MOD:00719", "MOD:00719 is a PSI-MOD accession, which this reader does not resolve yet")]
        [TestCase("4-SUBST:R", "SUBST:R is a substitution, not a modification")]
        [TestCase("3|4-UNIMOD:35", "the position 3|4 is ambiguous")]
        [TestCase("UNIMOD:35", "the modification has no position")]
        [TestCase("CHEMMOD:+15.99", "the modification has no position")]
        [TestCase("x-UNIMOD:35", "the position x is not a number")]
        [TestCase("4-FOO:1", "FOO:1 is not a modification accession this reader knows")]
        [TestCase("4-UNIMOD:x", "UNIMOD:x is not a Unimod accession")]
        [TestCase("4-UNIMOD:999999", "UNIMOD:999999 at location 4 does not resolve to a Unimod modification")]
        [TestCase("12-UNIMOD:35", "modification location 12 is not on the peptide")]
        [TestCase("4-CHEMMOD:+16", "CHEMMOD:+16 at location 4 gives the mass with fewer than two decimals, too coarse to name one modification")]
        [TestCase("4-CHEMMOD:+16.5", "CHEMMOD:+16.5 at location 4 gives the mass with fewer than two decimals, too coarse to name one modification")]
        [TestCase("4-CHEMMOD:+1234.5678", "CHEMMOD:+1234.5678 at location 4 matches no Unimod modification within 0.001 Da")]
        [TestCase("4-CHEMMOD:+1234.56", "CHEMMOD:+1234.56 at location 4 matches no Unimod modification within 0.01 Da")]
        [TestCase("4-CHEMMOD:Qq", "CHEMMOD:Qq at location 4 is neither a mass nor a chemical formula")]
        [TestCase("4-[MS, MS:1001460, unknown modification, ]", "a parameter stands where a modification accession should be")]
        public void AnEntryThatCannotBePlacedIsReportedWithItsReason(string cell, string reason)
        {
            var placed = Place(cell, "PEPMTIDEK");

            Assert.That(placed.Mods, Is.Empty);
            Assert.That(placed.Unresolved.Single(), Is.EqualTo(new MzTabUnresolvedModification(cell, reason)));
        }

        [Test]
        public void TheEntriesThatResolveAreKeptBesideTheOnesThatDoNot()
        {
            var placed = Place("4-UNIMOD:35, 6-MOD:00412", "PEPMTIDEK");

            Assert.That(placed.Mods.Keys, Is.EqualTo(new[] { 5 }));
            Assert.That(placed.Unresolved.Select(u => u.Entry), Is.EqualTo(new[] { "6-MOD:00412" }));
        }

        [Test]
        public void TwoModificationsOnOneResidueAreReported()
        {
            var placed = Place("4-UNIMOD:35,4-UNIMOD:1", "PEPMTIDEK");

            Assert.That(placed.Mods.Keys, Is.EqualTo(new[] { 5 }));
            Assert.That(placed.Unresolved.Single().Reason, Is.EqualTo("more than one modification at location 4"));
        }

        private static readonly MzTabMetadata ProteomeDiscoverer = Metadata(("software[1]", "[PSI-MS, MS:1000650, Proteome Discoverer, 2.5.0.400]"));
        private static readonly MzTabMetadata OpenMs = Metadata(("software[1]", "[MS, MS:1000752, TOPP software, 3.7.0]"));

        /// <summary>
        /// An entry at location 1 that resolves only to an N-terminal modification is the N-terminus, from any producer:
        /// mzLib keys such a modification there.
        /// </summary>
        [Test]
        public void AnNTerminalOnlyModificationWrittenAtTheFirstResidueGoesToTheNTerminus()
        {
            var aStart = Place("9-UNIMOD:737,1-UNIMOD:737", "AEPTIDEPK", OpenMs);
            Assert.That(aStart.Unresolved, Is.Empty);
            Assert.That(aStart.Mods.Keys, Is.EquivalentTo(new[] { 1, 10 }));
            Assert.That(aStart.Mods[1].LocationRestriction, Is.EqualTo("Peptide N-terminal."));

            // a modification allowed anywhere stays on the first residue
            Assert.That(Place("1-UNIMOD:35", "MPEPTIDE", ProteomeDiscoverer).Mods.Keys, Is.EqualTo(new[] { 2 }));
        }

        /// <summary>
        /// Proteome Discoverer 2.5 writes the N-terminal TMT at location 1, so a K-start peptide has two entries at 1:
        /// the second is the N-terminus.
        /// </summary>
        [Test]
        public void ProteomeDiscoverersSecondEntryAtTheFirstResidueIsTheNTerminus()
        {
            var kStart = Place("1-UNIMOD:737,1-UNIMOD:737", "KPEPTIDE", ProteomeDiscoverer);
            Assert.That(kStart.Unresolved, Is.Empty);
            Assert.That(kStart.Mods.Keys, Is.EquivalentTo(new[] { 1, 2 }));
            Assert.That(kStart.Mods[2].IdWithMotif, Is.EqualTo("TMT11 on K"));
            Assert.That(kStart.Mods[1].LocationRestriction, Is.EqualTo("Peptide N-terminal."));
        }

        /// <summary>
        /// Location 1 is the N-terminus for Proteome Discoverer's isobaric labels, whatever the first residue, and for
        /// any other modification that has an N-terminal form on S, T, Y and H, where the side chain is a rare site.
        /// </summary>
        [TestCase("1-UNIMOD:737", "SPEPTIDER", "TMT11 on X")]
        [TestCase("1-UNIMOD:737", "TPEPTIDER", "TMT11 on X")]
        [TestCase("1-UNIMOD:737", "YPEPTIDER", "TMT11 on X")]
        [TestCase("1-UNIMOD:737", "HPEPTIDER", "TMT11 on X")]
        [TestCase("1-UNIMOD:737", "KPEPTIDER", "TMT11 on X")]
        [TestCase("1-UNIMOD:2016", "SPEPTIDER", "TMT18 on X")]
        [TestCase("1-UNIMOD:214", "YPEPTIDER", "iTRAQ-4plex on X")]
        [TestCase("1-UNIMOD:1", "SPEPTIDER", "Acetyl on X")]
        [TestCase("1-UNIMOD:1", "TPEPTIDER", "Acetyl on X")]
        public void ProteomeDiscoverersNTerminalModificationDoesNotLandOnTheFirstSideChain(string cell, string sequence, string idWithMotif)
        {
            var placed = Place(cell, sequence, ProteomeDiscoverer);

            Assert.That(placed.Unresolved, Is.Empty);
            Assert.That(placed.Mods.Keys, Is.EqualTo(new[] { 1 }));
            Assert.That(placed.Mods[1].IdWithMotif, Is.EqualTo(idWithMotif));
            Assert.That(placed.Mods[1].LocationRestriction, Does.Contain("N-terminal"));
        }

        /// <summary>
        /// Unimod also gives most of these an N-terminal form, but the first residue is where they belong: moving them
        /// would take the Carbamidomethyl off every peptide that starts with C.
        /// </summary>
        [TestCase("1-UNIMOD:4", "CPEPTIDER", "Carbamidomethyl on C")]
        [TestCase("1-UNIMOD:121", "KPEPTIDER", "GG on K")]
        [TestCase("1-UNIMOD:1", "KPEPTIDER", "Acetyl on K")]
        [TestCase("1-UNIMOD:34", "RPEPTIDEK", "Methyl on R")]
        [TestCase("1-UNIMOD:21", "SPEPTIDER", "Phospho on S")]
        [TestCase("1-UNIMOD:35", "MPEPTIDER", "Oxidation on M")]
        public void ProteomeDiscoverersSideChainModificationStaysOnTheFirstResidue(string cell, string sequence, string idWithMotif)
        {
            var placed = Place(cell, sequence, ProteomeDiscoverer);

            Assert.That(placed.Unresolved, Is.Empty);
            Assert.That(placed.Mods.Keys, Is.EqualTo(new[] { 2 }));
            Assert.That(placed.Mods[2].IdWithMotif, Is.EqualTo(idWithMotif));
        }

        [TestCase("1-UNIMOD:21,1-UNIMOD:737", "SPEPTIDEK", new[] { 1, 2 }, "Phospho on S")]
        [TestCase("1-UNIMOD:737,1-UNIMOD:21", "SPEPTIDEK", new[] { 1, 2 }, "Phospho on S")]
        [TestCase("1-UNIMOD:121,1-UNIMOD:737", "KPEPTIDE", new[] { 1, 2 }, "GG on K")]
        [TestCase("1-UNIMOD:737,9-UNIMOD:737,1-UNIMOD:737", "SPEPTIDEK", new[] { 1, 2, 10 }, "TMT6plex on S")] // overlabelled
        public void ProteomeDiscoverersTwoEntriesAtTheFirstResidueAreItsSideChainAndTheNTerminus(string cell, string sequence,
            int[] keys, string onTheResidue)
        {
            var placed = Place(cell, sequence, ProteomeDiscoverer);

            Assert.That(placed.Unresolved, Is.Empty);
            Assert.That(placed.Mods.Keys, Is.EquivalentTo(keys));
            Assert.That(placed.Mods[1].IdWithMotif, Is.EqualTo("TMT11 on X"));
            Assert.That(placed.Mods[2].IdWithMotif, Is.EqualTo(onTheResidue));
        }

        /// <summary>
        /// Label-free: an acetylated N-terminus beside the first residue's own Carbamidomethyl, which keeps the C.
        /// </summary>
        [Test]
        public void ProteomeDiscoverersAcetylBesideAModifiedFirstResidueIsTheNTerminus()
        {
            var placed = Place("1-UNIMOD:4,1-UNIMOD:1", "CPEPTIDER", ProteomeDiscoverer);

            Assert.That(placed.Unresolved, Is.Empty);
            Assert.That(placed.Mods.Keys, Is.EquivalentTo(new[] { 1, 2 }));
            Assert.That(placed.Mods[1].IdWithMotif, Is.EqualTo("Acetyl on X"));
            Assert.That(placed.Mods[2].IdWithMotif, Is.EqualTo("Carbamidomethyl on C"));
        }

        /// <summary>
        /// Oxidation has no N-terminal form, so a second entry at 1 that names it cannot be the N-terminus.
        /// </summary>
        [Test]
        public void ProteomeDiscoverersSecondSideChainModificationOfTheFirstResidueIsReported()
        {
            var placed = Place("1-UNIMOD:21,1-UNIMOD:35", "SPEPTIDEK", ProteomeDiscoverer);

            Assert.That(placed.Mods.Keys, Is.EqualTo(new[] { 2 }));
            Assert.That(placed.Unresolved.Single(),
                Is.EqualTo(new MzTabUnresolvedModification("1-UNIMOD:35", "more than one modification at location 1")));
        }

        /// <summary>
        /// From a producer that numbers the N-terminus 0, location 1 is the first residue, here an overlabelled S.
        /// </summary>
        [Test]
        public void AnotherProducersLabelOnTheFirstResidueStaysThere()
        {
            var placed = Place("1-UNIMOD:737", "SPEPTIDER", OpenMs);

            Assert.That(placed.Unresolved, Is.Empty);
            Assert.That(placed.Mods.Keys, Is.EqualTo(new[] { 2 }));
            Assert.That(placed.Mods[2].IdWithMotif, Is.EqualTo("TMT6plex on S"));
        }

        /// <summary>
        /// From a producer that numbers the N-terminus 0, two entries at 1 are two modifications of the first residue.
        /// mzLib cannot hold both, so the second is reported rather than moved to the N-terminus.
        /// </summary>
        [Test]
        public void AnotherProducersSecondEntryAtTheFirstResidueIsReported()
        {
            var placed = Place("1-UNIMOD:121,1-UNIMOD:737", "KPEPTIDE", OpenMs);

            Assert.That(placed.Mods.Keys, Is.EqualTo(new[] { 2 }));
            Assert.That(placed.Mods[2].IdWithMotif, Is.EqualTo("GG on K"));
            Assert.That(placed.Unresolved.Single(),
                Is.EqualTo(new MzTabUnresolvedModification("1-UNIMOD:737", "more than one modification at location 1")));
        }

        private static readonly (string, string)[] MaxQuantFixedCarbamidomethyl =
        [
            ("software[1]", "[MS, MS:1001583, MaxQuant,1.6.3.1]"),
            ("fixed_mod[1]", "[, , CHEMMOD:57.0214637236,]"),
            ("fixed_mod[1]-site", "C"),
            ("fixed_mod[1]-position", "Anywhere"),
        ];

        [Test]
        public void MaxQuantsFixedModificationIsAddedAtEachSiteTheRowLeavesUnmodified()
        {
            var metadata = Metadata(MaxQuantFixedCarbamidomethyl);

            // C is residue 4 and residue 9: keys 5 and 10
            var none = Place("null", "PEPCTIDECK", metadata);
            Assert.That(none.Mods.Keys, Is.EquivalentTo(new[] { 5, 10 }));
            Assert.That(none.Mods.Values.Select(m => m.IdWithMotif), Is.All.EqualTo("Carbamidomethyl on C"));

            // a Cys that already carries a modification keeps it
            var carried = Place("4-UNIMOD:39", "PEPCTIDECK", metadata);
            Assert.That(carried.Mods[5].IdWithMotif, Is.EqualTo("Methylthio on C"));
            Assert.That(carried.Mods[10].IdWithMotif, Is.EqualTo("Carbamidomethyl on C"));
        }

        [Test]
        public void TheFixedModificationIsNotAddedForAnotherProducer()
        {
            var metadata = Metadata(MaxQuantFixedCarbamidomethyl.Skip(1).Append(("software[1]", "[MS, MS:1000752, TOPP software, 3.7.0]")).ToArray());

            Assert.That(Place("null", "PEPCTIDECK", metadata).Mods, Is.Empty);
        }

        [Test]
        public void AFixedModificationThatDoesNotResolveFlagsThePsm()
        {
            var metadata = Metadata(MaxQuantFixedCarbamidomethyl.Select(e => e.Item1 == "fixed_mod[1]" ? (e.Item1, "[, , CHEMMOD:+1,]") : e).ToArray());

            var placed = Place("null", "PEPCTIDE", metadata);

            Assert.That(placed.Unresolved.Single().Entry, Is.EqualTo("fixed_mod[1] at location 4"));
        }

        private static MzTabMetadata MaxQuantFixed(string param, string site, string position)
        {
            var entries = new List<(string, string)> { ("software[1]", "[MS, MS:1001583, MaxQuant,1.6.3.1]") };
            if (param != null)
            {
                entries.Add(("fixed_mod[1]", param));
            }

            if (site != null)
            {
                entries.Add(("fixed_mod[1]-site", site));
            }

            if (position != null)
            {
                entries.Add(("fixed_mod[1]-position", position));
            }

            return Metadata(entries.ToArray());
        }

        /// <summary>
        /// A terminal fixed modification is placed at its terminus. SYNTHETIC declarations: no MaxQuant file seen
        /// declares one.
        /// </summary>
        [TestCase("[UNIMOD, UNIMOD:1, Acetyl, ]", "N-term", "Any N-term", "PEPCTIDEK", 1, "Acetyl on X")]
        [TestCase("[UNIMOD, UNIMOD:1, Acetyl, ]", "N-term", null, "PEPCTIDEK", 1, "Acetyl on X")]
        [TestCase("[UNIMOD, UNIMOD:2, Amidated, ]", "C-term", "Any C-term", "PEPCTIDEK", 11, "Amidated on X")]
        [TestCase("[UNIMOD, UNIMOD:28, Gln->pyro-Glu, ]", "Q", "Any N-term", "QEPCTIDEK", 1, "Gln->pyro-Glu on Q")]
        [TestCase("[UNIMOD, UNIMOD:2, Amidated, ]", "K", "Any C-term", "PEPCTIDEK", 11, "Amidated on X")]
        public void ATerminalFixedModificationIsPlacedAtItsTerminus(string param, string site, string position,
            string sequence, int key, string idWithMotif)
        {
            var placed = Place("null", sequence, MaxQuantFixed(param, site, position));

            Assert.That(placed.Unresolved, Is.Empty);
            Assert.That(placed.Mods.Keys, Is.EqualTo(new[] { key }));
            Assert.That(placed.Mods[key].IdWithMotif, Is.EqualTo(idWithMotif));
        }

        [Test]
        public void ATerminalFixedModificationLeavesARowsOwnTerminalModificationAndOtherPeptides()
        {
            var acetyl = MaxQuantFixed("[UNIMOD, UNIMOD:1, Acetyl, ]", "N-term", "Any N-term");
            var carried = Place("0-UNIMOD:737", "PEPCTIDEK", acetyl);
            Assert.That(carried.Unresolved, Is.Empty);
            Assert.That(carried.Mods.Keys, Is.EqualTo(new[] { 1 }));
            Assert.That(carried.Mods[1].IdWithMotif, Does.StartWith("TMT"));

            // a residue at a terminus applies only where the peptide starts or ends with it
            Assert.That(Place("null", "PEPCTIDEQ", MaxQuantFixed("[UNIMOD, UNIMOD:28, Gln->pyro-Glu, ]", "Q", "Any N-term")).Mods, Is.Empty);
            Assert.That(Place("null", "PEPCTIDER", MaxQuantFixed("[UNIMOD, UNIMOD:2, Amidated, ]", "K", "Any C-term")).Mods, Is.Empty);
        }

        /// <summary>
        /// A fixed modification declared where the reader cannot place it is reported, so the PSM is not taken for fully
        /// resolved without it.
        /// </summary>
        [TestCase("[UNIMOD, UNIMOD:1, Acetyl, ]", "N-term", "Protein N-term",
            "the position Protein N-term depends on where the peptide lies in its proteins, and their pre and start do not settle it")]
        [TestCase("[UNIMOD, UNIMOD:2, Amidated, ]", "C-term", "Protein C-term",
            "the position Protein C-term depends on where the peptide lies in its proteins, and their post does not settle it")]
        [TestCase("[UNIMOD, UNIMOD:4, Carbamidomethyl, ]", "C", "Somewhere", "the position Somewhere is not one mzTab defines")]
        [TestCase("[UNIMOD, UNIMOD:1, Acetyl, ]", "N-term", "Protein middle", "the position Protein middle is not one mzTab defines")]
        [TestCase("[UNIMOD, UNIMOD:1, Acetyl, ]", "N-term", "Any C-term", "the site N-term does not lie at the position Any C-term")]
        [TestCase("[UNIMOD, UNIMOD:4, Carbamidomethyl, ]", "CK", "Anywhere", "the site CK is not a residue, N-term or C-term")]
        [TestCase("[UNIMOD, UNIMOD:4, Carbamidomethyl, ]", null, "Anywhere", "the declaration has no site")]
        [TestCase("[MOD, MOD:01060, S-carboxamidomethyl-L-cysteine, ]", "C", "Anywhere", "MOD:01060 is not a UNIMOD or CHEMMOD modification")]
        [TestCase("[, , Carbamidomethyl, ]", "C", "Anywhere", "Carbamidomethyl is not a UNIMOD or CHEMMOD modification")]
        [TestCase(null, "C", "Anywhere", "the declaration names no modification")]
        public void AFixedModificationThatCannotBePlacedIsReported(string param, string site, string position, string reason)
        {
            var placed = Place("null", "PEPCTIDEK", MaxQuantFixed(param, site, position));

            Assert.That(placed.Mods, Is.Empty);
            Assert.That(placed.Unresolved.Single(), Is.EqualTo(new MzTabUnresolvedModification("fixed_mod[1]", reason)));
        }

        /// <summary>
        /// Whether a peptide starts and ends its proteins, from pre, post and start. Each protein is written
        /// "pre,post,start"; an empty field is not given. PXD011194's MaxQuant puts its Protein N-term acetyl on MAAIRDYK
        /// (pre "-", start 1) and on ADFLLRPIK (pre "M", start 2, the initiator Met removed).
        /// </summary>
        [TestCase(new[] { "-,T,1" }, true, false)]
        [TestCase(new[] { ",,1" }, true, null)]
        [TestCase(new[] { "M,Q,2" }, true, false)]
        [TestCase(new[] { "K,K,13" }, false, false)]
        [TestCase(new[] { "K,-," }, false, true)]
        [TestCase(new[] { "M,K," }, null, false)]
        [TestCase(new[] { "M,K,5" }, false, false)]
        [TestCase(new[] { ",K,2" }, null, false)]
        [TestCase(new[] { ",K,7" }, false, false)]
        [TestCase(new[] { ",," }, null, null)]
        [TestCase(new[] { "-,K,1", "K,K,40" }, null, false)]
        [TestCase(new[] { "K,-,40", "R,-,12" }, false, true)]
        [TestCase(new string[0], null, null)]
        public void ProteinTerminiComeFromPrePostAndStartWhenTheProteinsAgree(string[] proteins, bool? starts, bool? ends)
        {
            var termini = MzTabModifications.ProteinTermini.Of(proteins.Select(p =>
            {
                string[] fields = p.Split(',');
                string Given(string text) => text.Length == 0 ? null : text;
                return new MzTabPsmProtein("P1", Given(fields[0]), Given(fields[1]), fields[2].Length == 0 ? null : int.Parse(fields[2]), null);
            }));

            Assert.That(termini.StartsProtein, Is.EqualTo(starts));
            Assert.That(termini.EndsProtein, Is.EqualTo(ends));
        }

        /// <summary>
        /// A fixed modification declared at a protein terminus is placed at the peptide's terminus when the peptide starts
        /// (or ends) its proteins, and not at all when it does not. SYNTHETIC declarations: no MaxQuant file seen declares
        /// one.
        /// </summary>
        [TestCase("N-term", "Protein N-term", true, null, "PEPCTIDEK", 1, "Acetyl on X")]
        [TestCase("N-term", "Protein N-term", false, null, "PEPCTIDEK", 0, null)]
        [TestCase("C-term", "Protein C-term", null, true, "PEPCTIDEK", 11, "Amidated on X")]
        [TestCase("C-term", "Protein C-term", null, false, "PEPCTIDEK", 0, null)]
        [TestCase("S", "Protein N-term", true, null, "SEPCTIDEK", 1, "Acetyl on X")]
        [TestCase("S", "Protein N-term", true, null, "PEPCTIDEK", 0, null)]
        [TestCase("S", "Protein N-term", false, null, "SEPCTIDEK", 0, null)]
        public void AProteinTerminalFixedModificationFollowsWhereThePeptideLies(string site, string position, bool? starts,
            bool? ends, string sequence, int key, string idWithMotif)
        {
            string param = position == "Protein C-term" ? "[UNIMOD, UNIMOD:2, Amidated, ]" : "[UNIMOD, UNIMOD:1, Acetyl, ]";

            var placed = MzTabModifications.Place("null", sequence, MaxQuantFixed(param, site, position), Lookup,
                new MzTabModifications.ProteinTermini(starts, ends));

            Assert.That(placed.Unresolved, Is.Empty);
            Assert.That(placed.Mods.Keys, key == 0 ? Is.Empty : Is.EqualTo(new[] { key }));
            if (key != 0)
            {
                Assert.That(placed.Mods[key].IdWithMotif, Is.EqualTo(idWithMotif));
            }
        }

        [Test]
        public void AProteinTerminalFixedModificationWithABadSiteIsReportedWhereverThePeptideLies()
        {
            var metadata = MaxQuantFixed("[UNIMOD, UNIMOD:1, Acetyl, ]", "CK", "Protein N-term");

            foreach (bool starts in new[] { true, false })
            {
                var placed = MzTabModifications.Place("null", "PEPCTIDEK", metadata, Lookup, new MzTabModifications.ProteinTermini(starts, null));
                Assert.That(placed.Unresolved.Single(),
                    Is.EqualTo(new MzTabUnresolvedModification("fixed_mod[1]", "the site CK is not a residue, N-term or C-term")));
            }

            var cTerm = MaxQuantFixed("[UNIMOD, UNIMOD:1, Acetyl, ]", "C-term", "Protein N-term");
            Assert.That(MzTabModifications.Place("null", "PEPCTIDEK", cTerm, Lookup, new MzTabModifications.ProteinTermini(false, null)).Unresolved.Single().Reason,
                Is.EqualTo("the site C-term does not lie at the position Protein N-term"));
        }

        [Test]
        public void AFixedModificationNamedWithoutAnAccessionIsReportedOnlyWhereItsSiteOccurs()
        {
            var metadata = MaxQuantFixed("[MOD, MOD:01060, S-carboxamidomethyl-L-cysteine, ]", "C", "Anywhere");

            Assert.That(Place("null", "PEPTIDEK", metadata).Unresolved, Is.Empty);
            // the row's own modification of the only C leaves nothing for the declaration to do
            Assert.That(Place("4-UNIMOD:39", "PEPCTIDEK", metadata).Unresolved, Is.Empty);
        }

        [Test]
        public void NoFixedModificationsSearchedDeclaresNone()
        {
            var placed = Place("null", "PEPCTIDEK", MaxQuantFixed("[MS, MS:1002453, No fixed modifications searched, ]", null, null));

            Assert.That(placed.Mods, Is.Empty);
            Assert.That(placed.Unresolved, Is.Empty);
        }
    }

    /// <summary>
    /// <see cref="MzTabCvParam"/>: the parameter shapes real files write. SYNTHETIC strings in those shapes.
    /// </summary>
    [TestFixture]
    [ExcludeFromCodeCoverage]
    internal class TestMzTabCvParam
    {
        [TestCase("[MS, MS:1001207, Mascot, ]", "MS", "MS:1001207", "Mascot", "")]
        [TestCase("[MS, MS:1001583, MaxQuant,1.6.3.1]", "MS", "MS:1001583", "MaxQuant", "1.6.3.1")]
        [TestCase("[, , CHEMMOD:57.0214637236,]", "", "", "CHEMMOD:57.0214637236", "")]                // MaxQuant user param
        [TestCase("[PSI-MS, MS:1000650, Proteome Discoverer]", "PSI-MS", "MS:1000650", "Proteome Discoverer", "")] // 3 fields
        [TestCase("[MS, MS:1001207, Mascot, \"2.3, build 1\"]", "MS", "MS:1001207", "Mascot", "2.3, build 1")]   // quoted comma
        [TestCase("[MS, MS:1001456, analysis software, Mascot v2.3, build 1]", "MS", "MS:1001456", "analysis software", "Mascot v2.3, build 1")]
        [TestCase("  [MS, MS:1, x, y]  ", "MS", "MS:1", "x", "y")]
        public void AParameterIsRead(string text, string label, string accession, string name, string value)
        {
            Assert.That(MzTabCvParam.TryParse(text, out var param), Is.True);
            Assert.That(param, Is.EqualTo(new MzLibUtil.CvParam(label, accession, name, value)));
        }

        [TestCase(null)]
        [TestCase("")]
        [TestCase("MS, MS:1, x, y")]
        [TestCase("[MS, MS:1]")]
        [TestCase("[MS, MS:1, x, y")]
        public void SomethingElseIsNotAParameter(string text)
        {
            Assert.That(MzTabCvParam.TryParse(text, out _), Is.False);
        }

        [Test]
        public void AListOfParametersIsSplitOnPipesOutsideBrackets()
        {
            var list = MzTabCvParam.ParseList("[MS, MS:1001207, Mascot, ]|[MS, MS:1001583, MaxQuant, 1|2]");

            Assert.That(list.Select(p => p.Name), Is.EqualTo(new[] { "Mascot", "MaxQuant" }));
            Assert.That(list[1].Value, Is.EqualTo("1|2"));
        }
    }

    /// <summary>
    /// <see cref="MzTabMetadata"/> on SYNTHETIC entries in producers' shapes; TestMzTabFile reads real metadata.
    /// </summary>
    [TestFixture]
    [ExcludeFromCodeCoverage]
    internal class TestMzTabMetadataEntries
    {
        [Test]
        public void KeysCompareWithoutCaseAndTheFirstValueWins()
        {
            var metadata = new MzTabMetadata([("mzTab-Version", "1.0"), ("mzTag-mode", "Complete"), ("description", "first"), ("description", "second")]);

            Assert.That(metadata.Version, Is.EqualTo("1.0"));       // Proteome Discoverer's capital V
            Assert.That(metadata.Mode, Is.EqualTo("Complete"));     // and its "mzTag-mode"
            Assert.That(metadata.Description, Is.EqualTo("first"));
            Assert.That(metadata.Values["DESCRIPTION"], Is.EqualTo("first"));
        }

        [Test]
        public void MsRunsAreGatheredByIndex()
        {
            var metadata = new MzTabMetadata([
                ("ms_run[2]-location", "file:///b.mzML"),
                ("ms_run[1]-location", "file:///a.mzML"),
                ("ms_run[1]-format", "[MS, MS:1000584, mzML file, ]"),
                ("ms_run[1]-id_format", "[MS, MS:1000768, Thermo nativeID format, ]")]);

            Assert.That(metadata.MsRuns.Keys, Is.EquivalentTo(new[] { 1, 2 }));
            Assert.That(metadata.MsRuns[1], Is.EqualTo(new MzTabMsRun(1, "file:///a.mzML",
                new MzLibUtil.CvParam("MS", "MS:1000584", "mzML file", ""),
                new MzLibUtil.CvParam("MS", "MS:1000768", "Thermo nativeID format", ""))));
            Assert.That(metadata.MsRuns[2].Format, Is.Null);
        }

        [TestCase("2.0.0-M", true)]
        [TestCase("1.0.0", false)]
        [TestCase("1.0 rc5", false)]
        public void MzTabMIsRecognisedByItsVersion(string version, bool isMzTabM)
        {
            Assert.That(new MzTabMetadata([("mzTab-version", version)]).IsMzTabM, Is.EqualTo(isMzTabM));
        }

        [TestCase("[MS, MS:1001583, MaxQuant, 2.0.3.0]", true)]
        [TestCase("[, , MaxQuant, 1.6.3.4]", true)]
        [TestCase("[MS, MS:1000752, TOPP software, 3.7.0]", false)]
        public void MaxQuantIsTheProducerThatLeavesFixedModificationsOut(string software, bool omits)
        {
            Assert.That(new MzTabMetadata([("software[1]", software)]).OmitsFixedModificationsFromPsms, Is.EqualTo(omits));
        }

        [TestCase("[PSI-MS, MS:1000650, Proteome Discoverer, 2.5.0.400]", true)]
        [TestCase("[, , Proteome Discoverer, 3.1]", true)]
        [TestCase("[MS, MS:1000752, TOPP software, 3.7.0]", false)]
        [TestCase("[MS, MS:1001583, MaxQuant, 2.0.3.0]", false)]
        public void ProteomeDiscovererIsTheProducerThatWritesTheNTerminusAtTheFirstResidue(string software, bool atFirstResidue)
        {
            Assert.That(new MzTabMetadata([("software[1]", software)]).WritesNTerminalModificationsAtFirstResidue, Is.EqualTo(atFirstResidue));
        }
    }
}
