using System.Diagnostics.CodeAnalysis;
using System.Linq;
using NUnit.Framework;
using Omics.SequenceConversion;

namespace Test.Omics.SequenceConversion;

/// <summary>
/// MaxQuant's modified sequences. The sequences marked real are as written in the Modified sequence column of PRIDE
/// deposits, with the MaxQuant version that wrote them: full names from 1.6.14.0 (PXD020255, PXD027734, PXD038328,
/// PXD049957), two-letter tokens up to 1.6.2.6 (PXD002467, PXD000572, PXD006216, PXD020462).
/// </summary>
[TestFixture]
[ExcludeFromCodeCoverage]
public class MaxQuantSequenceConversionTests
{
    private static readonly MaxQuantSequenceParser Parser = MaxQuantSequenceParser.Instance;

    [TestCase("_PEPTIDE_", true)]
    [TestCase(" _(Acetyl (Protein N-term))M(Oxidation (M))PEPTIDE_ ", true)]
    [TestCase("_(ac)AAAAAAAAGDS(ph)DSWDADTFSMEDPVRK_", true)]
    [TestCase("_[Acetyl (Protein N-term)]MPEPTIDE_", false)]
    [TestCase("PEPTIDE", false)]
    [TestCase("_PEP(Oxidation (M)TIDE_", false)]
    [TestCase("_PEP)TIDE_", false)]
    [TestCase("_PEP-TIDE_", false)]
    [TestCase("_(Acetyl (Protein N-term))_", false)]
    [TestCase("__", false)]
    [TestCase("", false)]
    [TestCase(null, false)]
    public void CanParseRecognizesUnderscoreWrappedSequencesInRoundBrackets(string input, bool expected)
    {
        Assert.That(Parser.CanParse(input), Is.EqualTo(expected));
    }

    /// <summary>An unmodified sequence is the same in both notations, and the Spectronaut parser, asked first, takes it.</summary>
    [TestCase("_(Acetyl (Protein N-term))M(Oxidation (M))PEPTIDE_", "MaxQuant")]
    [TestCase("_AAADLM(ox)AYCEAHAK_", "MaxQuant")]
    [TestCase("_[Acetyl (Protein N-term)]M[Oxidation (M)]PEPTIDE_", "Spectronaut")]
    [TestCase("_PEPTIDE_", "Spectronaut")]
    public void DefaultServiceDetectsMaxQuantAfterSpectronaut(string input, string format)
    {
        Assert.That(SequenceConversionService.Default.DetectFormat(input), Is.EqualTo(format));
    }

    [Test]
    public void ModificationsAreReadOnTheirResiduesAndTermini()
    {
        // real, PXD049957 (MaxQuant 2.4.2.0), with a C-terminal amidation added
        var sequence = Parser.Parse("_(Acetyl (Protein N-term))AAAAAAAAAAGDS(Phospho (STY))DSWDADTFSM(Oxidation (M))EDPVRK(Amidated (Protein C-term))_")!.Value;

        Assert.That(sequence.BaseSequence, Is.EqualTo("AAAAAAAAAAGDSDSWDADTFSMEDPVRK"));
        Assert.That(sequence.SourceFormat, Is.EqualTo("MaxQuant"));
        var mods = sequence.Modifications;
        Assert.That(mods.Select(m => m.PositionType), Is.EqualTo(new[]
        {
            ModificationPositionType.NTerminus, ModificationPositionType.Residue, ModificationPositionType.Residue,
            ModificationPositionType.CTerminus,
        }));
        Assert.That(mods.Select(m => m.OriginalRepresentation), Is.EqualTo(new[]
        {
            "Acetyl (Protein N-term)", "Phospho (STY)", "Oxidation (M)", "Amidated (Protein C-term)",
        }));
        Assert.That(mods.Select(m => m.ResidueIndex), Is.EqualTo(new int?[] { null, 12, 22, null }));
        Assert.That(mods.Select(m => m.TargetResidue), Is.EqualTo(new char?[] { 'A', 'S', 'M', 'K' }));
    }

    /// <summary>A two-letter token is its name's first two letters, lower-cased, and is written over with that name.</summary>
    [TestCase("_(ac)AAAAAAAAGDS(ph)DSWDADTFSMEDPVRK_", "Acetyl (Protein N-term),Phospho (STY)", new[] { "Acetyl (Protein N-term)", "Phospho (STY)" })] // real, PXD002467 (1.2.2.5)
    [TestCase("_AAADLM(ox)AYCEAHAK_", "Oxidation (M)", new[] { "Oxidation (M)" })] // real, PXD000572 (1.3.0.5)
    [TestCase("_AAAAATAATKGN(de)GGGSGR_", "Deamidation (NQ)", new[] { "Deamidation (NQ)" })] // real, PXD006216 (1.5.2.8)
    [TestCase("_(fo)AAADFATHGK_", "Formyl n-Term", new[] { "Formyl n-Term" })] // real, PXD006216
    [TestCase("_AFR(mg)LH(hi)SHLIQ(de)H(hi)QR_", "Deamidation (NQ),2 His->Asp,MG-adduct", new[] { "MG-adduct", "His->Asp", "Deamidation (NQ)", "His->Asp" })] // real, PXD020462 (1.6.2.6)
    [TestCase("_AGEDGHP(hy)GKP(hy)GRP(hy)GER_", "3 Hydroxyproline", new[] { "Hydroxyproline", "Hydroxyproline", "Hydroxyproline" })] // real, PXD020462
    public void TwoLetterTokensAreReadAsTheNamesTheyAbbreviate(string input, string modificationsColumn, string[] names)
    {
        var parser = new MaxQuantSequenceParser(modificationsColumn.Split(','));
        var sequence = parser.Parse(input)!.Value;

        Assert.That(sequence.Modifications.Select(m => m.OriginalRepresentation), Is.EqualTo(names));
        Assert.That(sequence.BaseSequence, Does.Not.Contain("("));
        Assert.That(parser.CanParse(input), Is.True);
    }

    /// <summary>
    /// Acetyl (K) and Acetyl (Protein N-term) are both (ac): the position decides. A token after the last residue is a
    /// C-terminal modification when only a C-terminal name fits, and is placed at the C-terminus.
    /// </summary>
    [Test]
    public void APositionDecidesBetweenNamesThatShareAToken()
    {
        var parser = new MaxQuantSequenceParser(["Acetyl (K)", "Acetyl (Protein N-term)", "Amidated (Protein C-term)", "Unmodified", " "]);
        var mods = parser.Parse("_(ac)AAAAYEHLK(ac)LHITPEK(am)_")!.Value.Modifications;

        Assert.That(mods.Select(m => m.OriginalRepresentation), Is.EqualTo(new[] { "Acetyl (Protein N-term)", "Acetyl (K)", "Amidated (Protein C-term)" }));
        Assert.That(mods.Select(m => m.PositionType), Is.EqualTo(new[]
        {
            ModificationPositionType.NTerminus, ModificationPositionType.Residue, ModificationPositionType.CTerminus,
        }));
    }

    [TestCase("_M(ox)PEPTIDE_", new string[0], "needs the modification names it abbreviates")]
    [TestCase("_M(ox)PEPTIDE_", new[] { "Phospho (STY)" }, "abbreviates none of Phospho (STY)")]
    [TestCase("_PEPN(de)TIDE_", new[] { "Deamidation (NQ)", "Deamidation 18O (NQ)" }, "could be Deamidation (NQ) or Deamidation 18O (NQ)")]
    [TestCase("_PEPS(ac)TIDE_", new[] { "Acetyl (K)", "Acetyl (Protein N-term)" }, "could be Acetyl (K) or Acetyl (Protein N-term)")]
    public void ATokenNoNameOrNoPositionDecidesIsRefused(string input, string[] names, string message)
    {
        var parser = new MaxQuantSequenceParser(names);
        var e = Assert.Throws<SequenceConversionException>(() => parser.Parse(input));
        Assert.That(e!.Message, Does.Contain(message).And.Contain(input));

        var warnings = new ConversionWarnings();
        Assert.That(parser.Parse(input, warnings, SequenceConversionHandlingMode.ReturnNull), Is.Null);
        Assert.That(warnings.FailureReason, Is.EqualTo(ConversionFailureReason.IncompatibleModifications));
        Assert.That(warnings.IncompatibleItems, Is.EqualTo(new[] { input.Split('(', ')')[1] }));
    }

    /// <summary>Each refusal quotes the sequence as MaxQuant wrote it, round brackets and all.</summary>
    [TestCase("PEPTIDE", "wrapped in underscores")]
    [TestCase("_(Acetyl (Protein N-term))(Carbamyl)PEPTIDE_", "More than one modification at the N-terminus")]
    [TestCase("_PEPM(Oxidation (M))(Oxidation (M))TIDE_", "More than one modification on residue 4")]
    [TestCase("_PEP(Oxidation (M)TIDE_", "Unclosed bracket at position 4")]
    [TestCase("_PEP)TIDE_", "Unexpected character ')' at position 4")]
    [TestCase("_PEP[Oxidation (M)]TIDE_", "Unexpected character '[' at position 4")]
    [TestCase("_PEPM(Ox[idation)TIDE_", "Unexpected character '[' at position 8")]
    [TestCase("_PEP.TIDE_", "Unexpected character '.' at position 4")]
    [TestCase("_(Acetyl (Protein N-term))_", "No residues")]
    [TestCase("_PEP()TIDE_", "An empty modification")]
    [TestCase("_PEP(+Xyz)TIDE_", "neither a mass nor a chemical formula")]
    [TestCase("   ", "null or empty")]
    public void AMalformedSequenceIsRefusedQuotingIt(string input, string message)
    {
        var e = Assert.Throws<SequenceConversionException>(() => Parser.Parse(input));
        Assert.That(e!.Message, Does.Contain(message));
        if (input.Trim().Length > 0)
        {
            Assert.That(e.Message, Does.Contain($"'{input}'").Or.Contain($"'+Xyz'"));
        }

        var warnings = new ConversionWarnings();
        Assert.That(Parser.Parse(input, warnings, SequenceConversionHandlingMode.ReturnNull), Is.Null);
        Assert.That(warnings.HasFatalError, Is.True);
    }

    /// <summary>
    /// The names measured in deposits, and the C-terminal amidation, resolve to Unimod as Spectronaut's do, through
    /// <see cref="SpectronautModificationLookup"/>: the site list is dropped and the residue or terminus decides.
    /// </summary>
    [TestCase("_(Acetyl (Protein N-term))AAAAAAAAAAGAAGGR_", "[Unimod:Acetyl on X]")] // real, PXD020255 (1.6.14.0)
    [TestCase("_(Acetyl (Protein N-term))SEPTIDE_", "[Unimod:Acetyl on X]")]
    [TestCase("_HICNHNPLEKDPM(Oxidation (M))ELGCGQECTVR_", "[Unimod:Oxidation on M]")]
    [TestCase("_AAAAAWEEPSSGN(Deamidation (NQ))GTAR_", "[Unimod:Deamidated on N]")] // real, PXD027734 (1.6.17.0)
    [TestCase("_AAAAEPPPPPPPPPREDDPAQDS(Phospho (STY))GPEELPLAR_", "[Unimod:Phospho on S]")]
    [TestCase("_AAAAYEHLK(Acetyl (K))LHITPEK_", "[Unimod:Acetyl on K]")] // real, PXD038328 (2.0.3.0)
    [TestCase("_PEPTIDEK(Amidated (Protein C-term))_", "[Unimod:Amidated on X]")]
    [TestCase("_AFRLH(His->Asp)SHLIQH_", "[Unimod:His->Asp on H]")] // real form, PXD020462 (1.6.2.6)
    public void ModificationNamesResolveThroughUnimod(string maxQuant, string expectedModification)
    {
        string mzLib = SequenceConversionService.Default.Convert(maxQuant, "MaxQuant", "mzLib")!;

        Assert.That(mzLib, Does.Contain(expectedModification));
        Assert.That(mzLib.Replace(expectedModification, ""), Does.Not.Contain("["));
    }

    /// <summary>
    /// Three names measured in deposits have no Unimod entry of that name, and MaxQuant's definitions of them are in its
    /// own modifications.xml, which no deposit carries. They are refused, not guessed.
    /// </summary>
    [TestCase("_AGEDGHP(Hydroxyproline)GKPGRPGER_", "Hydroxyproline")] // real form, PXD020462 (1.6.2.6)
    [TestCase("_(Formyl n-Term)AAADFATHGK_", "Formyl n-Term")] // real form, PXD006216 (1.5.2.8)
    [TestCase("_AEAPWLR(MG-adduct)AEGPGPR_", "MG-adduct")] // real form, PXD020462
    public void ANameUnimodDoesNotHaveIsRefused(string maxQuant, string name)
    {
        Assert.Throws<SequenceConversionException>(() => SequenceConversionService.Default.Convert(maxQuant, "MaxQuant", "mzLib"));

        var warnings = new ConversionWarnings();
        Assert.That(SequenceConversionService.Default.Convert(maxQuant, "MaxQuant", "mzLib", warnings, SequenceConversionHandlingMode.ReturnNull), Is.Null);
        Assert.That(warnings.IncompatibleItems, Has.Some.Contains(name));
    }

    [Test]
    public void ATokenParsedWithItsNamesConvertsToMzLib()
    {
        // real, PXD002467 (MaxQuant 1.2.2.5), with its row's Modifications
        var converter = new SequenceConverter(new MaxQuantSequenceParser("Acetyl (Protein N-term),Phospho (STY)".Split(',')),
            new MzLibSequenceSerializer(SpectronautModificationLookup.Instance));

        Assert.That(converter.Convert("_(ac)AAAAAAAAGDS(ph)DSWDADTFSMEDPVRK_"),
            Is.EqualTo("[Unimod:Acetyl on X]AAAAAAAAGDS[Unimod:Phospho on S]DSWDADTFSMEDPVRK"));
    }

    [Test]
    public void TheParserIsNamedForMaxQuant()
    {
        Assert.That(Parser.FormatName, Is.EqualTo("MaxQuant"));
        Assert.That(Parser.Schema.FormatName, Is.EqualTo("MaxQuant"));
        Assert.Throws<System.ArgumentNullException>(() => new MaxQuantSequenceParser(null!));
    }
}
