using System.Collections.Generic;
using System.Linq;
using Chemistry;
using NUnit.Framework;
using Omics.Modifications;
using Proteomics;
using Proteomics.ProteolyticDigestion;
using Transcriptomics;
using Transcriptomics.Digestion;

namespace Test.Omics;

[TestFixture]
public class FixedModificationDigestionTests
{
    [Test]
    public void RnaDigestAppliesParentFixedBeforeVariableAndGlobalFixedMods()
    {
        var anchored = CreateModification("Anchored", 'U');
        var variable = CreateModification("Variable", 'U');
        var globalFixed = CreateModification("Global fixed", 'U');
        var rna = new RNA(
            "GUACUG",
            oneBasedFixedModifications: new Dictionary<int, Modification>
            {
                [2] = anchored,
            });

        var products = rna.Digest(
                new RnaDigestionParams { MaxMods = 2 },
                [globalFixed],
                [variable])
            .ToList();

        Assert.That(products, Is.Not.Empty);
        var productsContainingFixedResidue = products
            .Where(product => product.OneBasedStartResidue <= 2 && product.OneBasedEndResidue >= 2)
            .ToList();
        Assert.That(productsContainingFixedResidue, Is.Not.Empty);
        Assert.That(productsContainingFixedResidue.Any(product =>
            product.AllModsOneIsNterminus[2 - product.OneBasedStartResidue + 2] == anchored), Is.True);
        Assert.That(products.Any(product => product.NumFixedMods >= 1), Is.True);
    }

    [Test]
    public void ProteinDigestAppliesParentFixedBeforeVariableAndGlobalFixedMods()
    {
        var anchored = CreateModification("Anchored", 'P');
        var variable = CreateModification("Variable", 'P');
        var globalFixed = CreateModification("Global fixed", 'P');
        var protein = new Protein(
            "MPEPTIDE",
            "P1",
            oneBasedFixedModifications: new Dictionary<int, Modification>
            {
                [2] = anchored,
            });

        var products = protein.Digest(
                new DigestionParams("top-down") { MaxMods = 2 },
                [globalFixed],
                [variable])
            .ToList();

        Assert.That(products, Is.Not.Empty);
        var productsContainingFixedResidue = products
            .Where(product => product.OneBasedStartResidueInProtein <= 2 && product.OneBasedEndResidueInProtein >= 2)
            .ToList();
        Assert.That(productsContainingFixedResidue, Is.Not.Empty);
        Assert.That(productsContainingFixedResidue.Any(product =>
            product.AllModsOneIsNterminus[2 - product.OneBasedStartResidueInProtein + 2] == anchored), Is.True);
        Assert.That(products.Any(product => product.NumFixedMods >= 1), Is.True);
    }

    [Test]
    public void ProteinDigestAppliesParentFixedModsOnlyWhenResidueIsInsideProduct()
    {
        var modAtResidueFour = CreateModification("Anchored four", 'R');
        var modAtResidueSix = CreateModification("Anchored six", 'K');
        var protein = new Protein(
            "AKTRTKTR",
            "P1",
            oneBasedFixedModifications: new Dictionary<int, Modification>
            {
                [4] = modAtResidueFour,
                [6] = modAtResidueSix,
            });

        var products = protein.Digest(
                new DigestionParams("trypsin", maxMissedCleavages: 0, minPeptideLength: 1,
                    initiatorMethionineBehavior: InitiatorMethionineBehavior.Retain),
                new List<Modification>(),
                new List<Modification>())
            .ToList();

        Assert.That(products, Is.Not.Empty);

        var ak = products.Single(product => product.OneBasedStartResidueInProtein == 1);
        Assert.That(ak.AllModsOneIsNterminus.Values, Does.Not.Contain(modAtResidueFour));
        Assert.That(ak.AllModsOneIsNterminus.Values, Does.Not.Contain(modAtResidueSix));

        var tr = products.Single(product => product.OneBasedStartResidueInProtein == 3);
        Assert.That(tr.AllModsOneIsNterminus[4 - 3 + 2], Is.EqualTo(modAtResidueFour));
        Assert.That(tr.AllModsOneIsNterminus.Values, Does.Not.Contain(modAtResidueSix));

        var tk = products.Single(product => product.OneBasedStartResidueInProtein == 5);
        Assert.That(tk.AllModsOneIsNterminus[6 - 5 + 2], Is.EqualTo(modAtResidueSix));
        Assert.That(tk.AllModsOneIsNterminus.Values, Does.Not.Contain(modAtResidueFour));

        var secondTr = products.Single(product => product.OneBasedStartResidueInProtein == 7);
        Assert.That(secondTr.AllModsOneIsNterminus.Values, Does.Not.Contain(modAtResidueFour));
        Assert.That(secondTr.AllModsOneIsNterminus.Values, Does.Not.Contain(modAtResidueSix));
    }

    [Test]
    public void RnaDigestAppliesParentFixedModsOnlyWhenResidueIsInsideProduct()
    {
        var modAtResidueFour = CreateModification("Anchored four", 'A');
        var modAtResidueFive = CreateModification("Anchored five", 'C');
        var rna = new RNA(
            "GAUACG",
            oneBasedFixedModifications: new Dictionary<int, Modification>
            {
                [4] = modAtResidueFour,
                [5] = modAtResidueFive,
            });

        var products = rna.Digest(
                new RnaDigestionParams("RNase U2", minLength: 1),
                new List<Modification>(),
                new List<Modification>())
            .Cast<OligoWithSetMods>()
            .ToList();

        Assert.That(products, Is.Not.Empty);

        var g = products.Single(product => product.OneBasedStartResidue == 1);
        Assert.That(g.AllModsOneIsNterminus.Values, Does.Not.Contain(modAtResidueFour));
        Assert.That(g.AllModsOneIsNterminus.Values, Does.Not.Contain(modAtResidueFive));

        var a = products.Single(product => product.OneBasedStartResidue == 2);
        Assert.That(a.AllModsOneIsNterminus.Values, Does.Not.Contain(modAtResidueFour));
        Assert.That(a.AllModsOneIsNterminus.Values, Does.Not.Contain(modAtResidueFive));

        var ua = products.Single(product => product.OneBasedStartResidue == 3);
        Assert.That(ua.AllModsOneIsNterminus[4 - 3 + 2], Is.EqualTo(modAtResidueFour));
        Assert.That(ua.AllModsOneIsNterminus.Values, Does.Not.Contain(modAtResidueFive));

        var cg = products.Single(product => product.OneBasedStartResidue == 5);
        Assert.That(cg.AllModsOneIsNterminus[5 - 5 + 2], Is.EqualTo(modAtResidueFive));
        Assert.That(cg.AllModsOneIsNterminus.Values, Does.Not.Contain(modAtResidueFour));
    }

    [Test]
    public void RnaDigestAppliesParentFixedTerminalModificationsToFullLengthProduct()
    {
        var nTermModification = CreateModification("N-terminal fixed", 'G');
        var cTermModification = CreateModification("C-terminal fixed", 'G');
        var rna = new RNA(
            "GAUACG",
            oneBasedFixedModifications: new Dictionary<int, Modification>
            {
                [0] = nTermModification,
                [8] = cTermModification,
            });

        var fullLength = rna.Digest(
                new RnaDigestionParams("top-down", minLength: 1),
                new List<Modification>(),
                new List<Modification>())
            .Cast<OligoWithSetMods>()
            .Single(oligo => oligo.OneBasedStartResidue == 1 && oligo.OneBasedEndResidue == rna.Length);

        Assert.That(fullLength.AllModsOneIsNterminus[1], Is.EqualTo(nTermModification));
        Assert.That(fullLength.AllModsOneIsNterminus[rna.Length + 2], Is.EqualTo(cTermModification));
    }

    /// <summary>
    /// MASK and, after its Met is removed, ASK both start the protein; PEPCTK ends it.
    /// </summary>
    [TestCase("N-terminal.", "Peptide N-terminal.", "MASK", "ASK")]
    [TestCase("C-terminal.", "Peptide C-terminal.", "PEPCTK")]
    public void FixedModOfTheProteinTerminusIsKeptOverOneOfThePeptideTerminusInEitherOrder(string proteinTerminus, string peptideTerminus,
        params string[] peptidesAtTheProteinTerminus)
    {
        var proteinMod = CreateModification("Protein", 'X', proteinTerminus);
        var peptideMod = CreateModification("Peptide", 'X', peptideTerminus);

        foreach (List<Modification> fixedMods in new List<Modification>[] { [proteinMod, peptideMod], [peptideMod, proteinMod] })
        {
            foreach (var (peptide, mod) in DigestToTerminalMods(fixedMods))
            {
                Assert.That(mod, Is.EqualTo(peptidesAtTheProteinTerminus.Contains(peptide) ? proteinMod : peptideMod),
                    $"{peptide}, with {fixedMods[0].OriginalId} listed first");
            }
        }
    }

    [TestCase("N-terminal.", "MASK", "ASK")]
    [TestCase("C-terminal.", "PEPCTK")]
    [TestCase("Peptide N-terminal.", "MASK", "ASK", "PEPCTK")]
    [TestCase("Peptide C-terminal.", "MASK", "ASK", "PEPCTK")]
    public void LastFixedModOfATerminusIsUsedOnEveryPeptide(string terminus, params string[] modifiedPeptides)
    {
        var first = CreateModification("First", 'X', terminus);
        var last = CreateModification("Last", 'X', terminus);

        var terminalMods = DigestToTerminalMods([first, last]);
        Assert.That(terminalMods.Keys, Is.EquivalentTo(modifiedPeptides));
        Assert.That(terminalMods.Values, Is.All.EqualTo(last));
    }

    [TestCase("5'-terminal.", "Oligo 5'-terminal.", 1)]
    [TestCase("3'-terminal.", "Oligo 3'-terminal.", 8)]
    public void FixedModOfTheRnaTerminusIsKeptOverOneOfTheOligoTerminusInEitherOrder(string rnaTerminus, string oligoTerminus, int position)
    {
        var rnaMod = CreateModification("Rna", 'X', rnaTerminus);
        var oligoMod = CreateModification("Oligo", 'X', oligoTerminus);

        foreach (List<Modification> fixedMods in new List<Modification>[] { [rnaMod, oligoMod], [oligoMod, rnaMod] })
        {
            var fullLength = new RNA("GUACUG").Digest(new RnaDigestionParams("top-down"), fixedMods, []).Single();
            Assert.That(fullLength.AllModsOneIsNterminus[position], Is.EqualTo(rnaMod), $"{fixedMods[0].OriginalId} listed first");
        }
    }

    /// <summary>The terminal modification of each peptide that has one; each peptide can have only one here.</summary>
    private static Dictionary<string, Modification> DigestToTerminalMods(List<Modification> fixedMods)
    {
        var peptides = new Protein("MASKPEPCTK", "P1")
            .Digest(new DigestionParams(maxMissedCleavages: 0, minPeptideLength: 1), fixedMods, new List<Modification>())
            .ToList();
        Assert.That(peptides.Select(p => p.BaseSequence), Is.EquivalentTo(new[] { "MASK", "ASK", "PEPCTK" }));
        return peptides.Where(p => p.AllModsOneIsNterminus.Count > 0)
            .ToDictionary(p => p.BaseSequence, p => p.AllModsOneIsNterminus.Values.Single());
    }

    private static Modification CreateModification(string id, char target, string locationRestriction = "Anywhere.")
    {
        Assert.That(ModificationMotif.TryGetMotif(target.ToString(), out var motif), Is.True);
        return new Modification(
            _originalId: id,
            _modificationType: "Test",
            _target: motif,
            _locationRestriction: locationRestriction,
            _chemicalFormula: ChemicalFormula.ParseFormula("CH2"));
    }
}
