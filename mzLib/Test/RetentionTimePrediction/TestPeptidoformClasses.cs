using System;
using System.Diagnostics.CodeAnalysis;
using Chromatography.RetentionTimePrediction;
using NUnit.Framework;

namespace Test.RetentionTimePrediction;

/// <summary>
/// The classes the retention-time parity contract judges: a peptidoform's label class, and its modification class (one
/// class when all its modifications share one, "Two or more types" otherwise), from a MetaMorpheus full sequence.
/// </summary>
[TestFixture]
[ExcludeFromCodeCoverage]
public class TestPeptidoformClasses
{
    [TestCase("PEPTIDEK", "unlabelled", "unmodified")]
    [TestCase("PEPC[Common Fixed:Carbamidomethyl on C]TIDEK", "unlabelled", "unmodified")]
    [TestCase("[Multiplex Label:TMT18 on X]PEPTIDEK[Multiplex Label:TMT18 on K]", "TMTpro", "unmodified")]
    [TestCase("[Multiplex Label:TMT10 on X]PEPM[Common Variable:Oxidation on M]TIDEK[Multiplex Label:TMT10 on K]", "TMT", "Oxidation")]
    [TestCase("[Multiplex Label:iTRAQ-4plex on X]PEPTIDEK", "iTRAQ", "unmodified")]
    [TestCase("[Multiplex Label:TMT6-plex on X]PEPTIDEK", "TMT", "unmodified")]
    [TestCase("[Multiplex Label:SomeNewKit on X]PEPTIDEK", "other label", "unmodified")]
    [TestCase("PEPS[Common Biological:Phosphorylation on S]IDEK", "unlabelled", "Phosphorylation")]
    [TestCase("PEPS[Common Biological:Phosphorylation on S]IDES[Common Biological:Phosphorylation on S]K", "unlabelled", "Phosphorylation")]
    [TestCase("PEPS[Common Biological:Phosphorylation on S]IDEK[Common Biological:Acetylation on K]", "unlabelled", "Two or more types")]
    [TestCase("PEPTIDEK[Common Biological:Trimethylation on K]", "unlabelled", "Methylation")]
    [TestCase("PEPTIDEK[Common Biological:Hydroxybutyrylation on K]", "unlabelled", "Hydroxybutyrylation")]
    [TestCase("PEPTIDER[Common Biological:Citrullination on R]K", "unlabelled", "Citrullination")]
    [TestCase("[Common Artifact:Carbamyl on X]PEPTIDEK", "unlabelled", "Carbamylation")]
    [TestCase("PEPTID[Metal:Fe[III] on D]EK", "unlabelled", "Metal adduct")]
    [TestCase("[Multiplex Label:DiLeu-4plex on X]PEPTIDEK", "DiLeu", "unmodified")]
    [TestCase("PEPTIDEC[Common Fixed:N-ethylmaleimide on C]K", "unlabelled", "unmodified")]
    [TestCase("PEPTIDEC[Common Fixed:Methylthio on C]K", "unlabelled", "unmodified")]
    [TestCase("PEPTIDEK[Common Biological:Succinylation on K]K", "unlabelled", "Succinylation")]
    [TestCase("PEPTIDEK[Common Biological:Butyrylation on K]K", "unlabelled", "Butyrylation")]
    [TestCase("PEPTIDEK[Common Biological:Glutarylation on K]K", "unlabelled", "Glutarylation")]
    [TestCase("PEPTIDEK[Common Biological:Malonylation on K]K", "unlabelled", "Malonylation")]
    [TestCase("PEPTIDEK[Common Biological:Crotonylation on K]K", "unlabelled", "Crotonylation")]
    [TestCase("PEPTIDEK[Common Biological:2-hydroxyisobutyrylation on K]K", "unlabelled", "Hydroxybutyrylation")]
    [TestCase("PEPTIDEP[Common Biological:Hydroxylation on P]K", "unlabelled", "Hydroxylation")]
    [TestCase("PEPTIDEK[Common Biological:Formylation on K]K", "unlabelled", "Formylation")]
    [TestCase("PEPTIDEN[Common Artifact:Deamidation on N]K", "unlabelled", "Deamidation")]
    [TestCase("PEPTIDEN[Common Artifact:Ammonia loss on N]K", "unlabelled", "Ammonia loss")]
    [TestCase("PEPTIDEE[Common Artifact:Water Loss on E]K", "unlabelled", "Water loss")]
    [TestCase("PEPTIDEQ[Common Artifact:Pyro-glutamic acid on Q]K", "unlabelled", "Pyro-glutamate")]
    [TestCase("PEPTIDES[Common Biological:HexNAc on S]K", "unlabelled", "HexNAc")]
    [TestCase("PEPTIDEK[Trypsin Digested:GG (Ubiquitination Site) on K]K", "unlabelled", "Ubiquitination (GG)")]
    [TestCase("PEPTIDED[Metal:Cu[I] on D]K", "unlabelled", "Metal adduct")]
    [TestCase("PEPTIDED[Metal:Zn[II] on D]K", "unlabelled", "Metal adduct")]
    [TestCase("PEPTIDED[Metal:Ca[II] on D]K", "unlabelled", "Metal adduct")]
    [TestCase("PEPTIDED[Metal:Mg[II] on D]K", "unlabelled", "Metal adduct")]
    [TestCase("PEPTIDED[Metal:Ni[II] on D]K", "unlabelled", "Metal adduct")]
    [TestCase("PEPTIDED[Metal:Na on D]K", "unlabelled", "Metal adduct")]
    [TestCase("PEPTIDED[Metal:K on D]K", "unlabelled", "Metal adduct")]
    [TestCase("PEPTIDED[Metal:Sodium on D]K", "unlabelled", "Metal adduct")]
    [TestCase("PEPTIDED[Metal:Potassium on D]K", "unlabelled", "Metal adduct")]
    [TestCase("PEPTIDED[Metal:Magnesium on D]K", "unlabelled", "Metal adduct")]
    [TestCase("PEPTIDED[Metal:Calcium on D]K", "unlabelled", "Metal adduct")]
    [TestCase("PEPTIDED[Metal:Zinc on D]K", "unlabelled", "Metal adduct")]
    [TestCase("PEPTIDEY[Less Common:Nitrosylation on Y]K", "unlabelled", "Nitrosylation")]
    // Without the "Type:" prefix, or without the " on X" site, the name is read as it stands
    [TestCase("PEPM[Oxidation on M]TIDEK", "unlabelled", "Oxidation")]
    [TestCase("PEPTIDEK[Common Biological:Acetylation]K", "unlabelled", "Acetylation")]
    public void ItFoldsAPeptidoformIntoItsParityClasses(string fullSequence, string labelClass, string peptidoformClass)
    {
        Assert.That(PeptidoformClasses.LabelClassOf(fullSequence), Is.EqualTo(labelClass));
        Assert.That(PeptidoformClasses.PeptidoformClassOf(fullSequence), Is.EqualTo(peptidoformClass));
    }

    [Test]
    public void ItsNamesAreTheContractsOwn()
    {
        Assert.That(PeptidoformClasses.Unlabelled, Is.EqualTo("unlabelled"));
        Assert.That(PeptidoformClasses.TwoOrMoreTypes, Is.EqualTo("Two or more types"));
        Assert.That(PeptidoformClasses.Unmodified, Is.EqualTo("unmodified"));
        Assert.Throws<ArgumentNullException>(() => PeptidoformClasses.LabelClassOf(null!));
        Assert.Throws<ArgumentNullException>(() => PeptidoformClasses.PeptidoformClassOf(null!));
    }
}
