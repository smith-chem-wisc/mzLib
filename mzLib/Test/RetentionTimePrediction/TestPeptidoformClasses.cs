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
        Assert.That(RetentionTimeParity.Unmodified, Is.EqualTo("unmodified"));
        Assert.Throws<ArgumentNullException>(() => PeptidoformClasses.LabelClassOf(null!));
        Assert.Throws<ArgumentNullException>(() => PeptidoformClasses.PeptidoformClassOf(null!));
    }
}
