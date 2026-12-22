using System.Diagnostics.CodeAnalysis;
using System.Linq;
using NUnit.Framework;
using Omics.SequenceConversion;

namespace Test.Omics.SequenceConversion;

/// <summary>
/// Spectronaut's modified sequences. The sequences marked real are as written in MassIVE deposits:
/// MSV000087085 (Spectronaut 10: nominal masses, the formula [+O], and Acetyl D3), MSV000098115 ([Biotin], no site
/// list) and MSV000096226 (Spectronaut 19: [Acetyl (Protein N-term)], [Oxidation (M)], [Carbamidomethyl (C)]).
/// </summary>
[TestFixture]
[ExcludeFromCodeCoverage]
public class SpectronautSequenceConversionTests
{
    private static readonly SpectronautSequenceParser Parser = SpectronautSequenceParser.Instance;

    [TestCase("_PEPTIDE_", true)]
    [TestCase(" _[Acetyl (Protein N-term)]M[Oxidation (M)]PEPTIDE_ ", true)]
    [TestCase("_PEP TIDE_", true)]
    [TestCase("PEPTIDE", false)]
    [TestCase("_PEPTIDE_2", false)]
    [TestCase("_PEPTIDE_.2", false)]
    [TestCase("_PEP[Oxidation (M)TIDE_", false)]
    [TestCase("_PEP]TIDE_", false)]
    [TestCase("_PEP-TIDE_", false)]
    [TestCase("_[Acetyl (Protein N-term)]_", false)]
    [TestCase("__", false)]
    [TestCase("", false)]
    [TestCase(null, false)]
    public void CanParseRecognizesUnderscoreWrappedSequences(string input, bool expected)
    {
        Assert.That(Parser.CanParse(input), Is.EqualTo(expected));
    }

    [Test]
    public void DefaultServiceDetectsSpectronaut()
    {
        Assert.That(SequenceConversionService.Default.DetectFormat("_[Acetyl (Protein N-term)]M[Oxidation (M)]PEPTIDE_"),
            Is.EqualTo("Spectronaut"));
    }

    [Test]
    public void ModificationsAreReadOnTheirResiduesAndTermini()
    {
        var sequence = Parser.Parse("_[Acetyl (Protein N-term)]M[Oxidation (M)]PEPT[Phospho (STY)]IDEK[Amidated (Protein C-term)]_")!.Value;

        Assert.That(sequence.BaseSequence, Is.EqualTo("MPEPTIDEK"));
        Assert.That(sequence.SourceFormat, Is.EqualTo("Spectronaut"));
        var mods = sequence.Modifications;
        Assert.That(mods.Select(m => m.PositionType), Is.EqualTo(new[]
        {
            ModificationPositionType.NTerminus, ModificationPositionType.Residue, ModificationPositionType.Residue,
            ModificationPositionType.CTerminus,
        }));
        Assert.That(mods.Select(m => m.OriginalRepresentation), Is.EqualTo(new[]
        {
            "Acetyl (Protein N-term)", "Oxidation (M)", "Phospho (STY)", "Amidated (Protein C-term)",
        }));
        Assert.That(mods.Select(m => m.ResidueIndex), Is.EqualTo(new int?[] { null, 0, 4, null }));
        // the site list is the definition: the phospho sits on T, and the N-terminal acetyl on the first residue
        Assert.That(mods.Select(m => m.TargetResidue), Is.EqualTo(new char?[] { 'M', 'M', 'T', 'K' }));
    }

    [Test]
    public void AModificationAfterTheLastResidueSitsOnItUnlessItNamesTheCTerminus()
    {
        // real, MSV000098115: Biotin has no site list
        var biotin = Parser.Parse("_LSEGDSK[Biotin]_")!.Value.Modifications.Single();

        Assert.That(biotin.PositionType, Is.EqualTo(ModificationPositionType.Residue));
        Assert.That(biotin.ResidueIndex, Is.EqualTo(6));
        Assert.That(biotin.TargetResidue, Is.EqualTo('K'));
    }

    [Test]
    public void MassesAndFormulasAreReadWithTheirSign()
    {
        // real, MSV000087085 (Spectronaut 10)
        var sn10 = Parser.Parse("_K[Acetyl D3 (K)]K[Acetyl (K)]DLK[+42]M[+O]SVLISK_")!.Value.Modifications;
        Assert.That(sn10[2].MonoisotopicMass, Is.EqualTo(42));
        Assert.That(sn10[2].ChemicalFormula, Is.Null);
        Assert.That(sn10[3].ChemicalFormula!.Formula, Is.EqualTo("O"));
        Assert.That(sn10[3].MonoisotopicMass, Is.EqualTo(15.994915).Within(1e-6));

        var negative = Parser.Parse("_[-17.026549]QPEPTIDEM[-H2O]_")!.Value.Modifications;
        Assert.That(negative[0].MonoisotopicMass, Is.EqualTo(-17.026549));
        Assert.That(negative[1].MonoisotopicMass, Is.EqualTo(-18.010565).Within(1e-6));
    }

    [TestCase("PEPTIDE", "wrapped in underscores")]
    [TestCase("_[Acetyl (Protein N-term)][Carbamyl]PEPTIDE_", "More than one modification at the N-terminus")]
    [TestCase("_PEPM[Oxidation (M)][+16]TIDE_", "More than one modification on residue 4")]
    [TestCase("_PEP[Oxidation (M)TIDE_", "Unclosed bracket at position 4")]
    [TestCase("_PEP]TIDE_", "Unexpected character ']'")]
    [TestCase("_PEP.TIDE_", "Unexpected character '.'")]
    [TestCase("_[Acetyl (Protein N-term)]_", "No residues")]
    [TestCase("_PEP[]TIDE_", "An empty modification")]
    [TestCase("_PEP[+Xyz]TIDE_", "neither a mass nor a chemical formula")]
    [TestCase("   ", "null or empty")]
    public void AMalformedSequenceIsRefused(string input, string message)
    {
        var e = Assert.Throws<SequenceConversionException>(() => Parser.Parse(input));
        Assert.That(e!.Message, Does.Contain(message));

        var warnings = new ConversionWarnings();
        Assert.That(Parser.Parse(input, warnings, SequenceConversionHandlingMode.ReturnNull), Is.Null);
        Assert.That(warnings.HasFatalError, Is.True);
    }

    /// <summary>
    /// Each name resolves to the Unimod entry for its site. The site list is dropped; a name Spectronaut writes
    /// differently from Unimod is mapped. An N-terminal acetyl on a peptide starting with S is the N-terminal entry,
    /// not the side-chain Acetyl on S.
    /// </summary>
    [TestCase("_C[Carbamidomethyl (C)]PEPTIDE_", "[Unimod:Carbamidomethyl on C]")]
    [TestCase("_M[Oxidation (M)]PEPTIDE_", "[Unimod:Oxidation on M]")]
    [TestCase("_M[+O]PEPTIDE_", "[Unimod:Oxidation on M]")]
    [TestCase("_PEPT[Phospho (STY)]IDE_", "[Unimod:Phospho on T]")]
    [TestCase("_PEPN[Deamidation (NQ)]IDE_", "[Unimod:Deamidated on N]")]
    [TestCase("_PEPK[GlyGly (K)]IDE_", "[Unimod:GG on K]")]
    [TestCase("_PEPK[Acetyl (K)]IDE_", "[Unimod:Acetyl on K]")]
    [TestCase("_PEPK[Acetyl D3 (K)]IDE_", "[Unimod:Acetyl:2H(3) on K]")]
    [TestCase("_PEPTIDEK[Lys8]_", "[Unimod:Label:13C(6)15N(2) on K]")]
    [TestCase("_PEPTIDER[Arg10]_", "[Unimod:Label:13C(6)15N(4) on R]")]
    [TestCase("_LSEGDSK[Biotin]_", "[Unimod:Biotin on K]")]
    [TestCase("_PEPK[+42.010565]IDE_", "[Unimod:Acetyl on K]")]
    [TestCase("_[Acetyl (Protein N-term)]SEPTIDE_", "[Unimod:Acetyl on X]")]
    [TestCase("_[Acetyl (Protein N-term)]MPEPTIDE_", "[Unimod:Acetyl on X]")]
    [TestCase("_PEPTIDEK[Amidated (Protein C-term)]_", "[Unimod:Amidated on X]")]
    [TestCase("_[-17.026549]QPEPTIDE_", "[Unimod:Gln->pyro-Glu on Q]")]
    public void ModificationNamesResolveThroughUnimod(string spectronaut, string expectedModification)
    {
        string mzLib = SequenceConversionService.Default.Convert(spectronaut, "Spectronaut", "mzLib")!;

        Assert.That(mzLib, Does.Contain(expectedModification));
        Assert.That(mzLib.Replace(expectedModification, ""), Does.Not.Contain("["));
    }

    /// <summary>
    /// Spectronaut 10's nominal masses are about a dalton wide, and gave light and heavy acetyl the same one, so they are
    /// not resolved, though [+16] lies within 0.01 Da of Oxidation.
    /// </summary>
    [TestCase("_K[+42]PEPTIDE_")]
    [TestCase("_M[+16]PEPTIDE_")]
    [TestCase("_M[+16.0]PEPTIDE_")]
    public void ANominalMassIsNotResolved(string spectronaut)
    {
        var mod = Parser.Parse(spectronaut)!.Value.Modifications.Single();

        Assert.That(SpectronautModificationLookup.Instance.TryResolve(mod), Is.Null);
        Assert.Throws<SequenceConversionException>(() => SequenceConversionService.Default.Convert(spectronaut, "Spectronaut", "mzLib"));
    }

    [Test]
    public void TheLookupIsNamedForSpectronaut()
    {
        Assert.That(SpectronautModificationLookup.Instance.Name, Is.EqualTo("Spectronaut"));
        Assert.That(Parser.Schema.FormatName, Is.EqualTo("Spectronaut"));
        Assert.That(Parser.FormatName, Is.EqualTo("Spectronaut"));
    }
}
