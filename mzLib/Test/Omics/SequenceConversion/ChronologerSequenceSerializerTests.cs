using System.Linq;
using NUnit.Framework;
using Omics.SequenceConversion;

namespace Test.Omics.SequenceConversion;

[TestFixture]
public class ChronologerSequenceSerializerTests
{
    private ChronologerSequenceSerializer _serializer = null!;

    [SetUp]
    public void SetUp()
    {
        _serializer = new ChronologerSequenceSerializer();
    }

    [Test]
    public void SchemaReferencesSingleton()
    {
        Assert.That(_serializer.Schema, Is.SameAs(ChronologerSequenceFormatSchema.Instance));
        Assert.That(_serializer.Schema.FormatName, Is.EqualTo(_serializer.FormatName));
    }

    [Test]
    public void CanSerialize_RejectsNonCanonicalAminoAcids()
    {
        var canonical = CanonicalSequence.Unmodified("AX");

        Assert.That(_serializer.CanSerialize(canonical), Is.False);
    }

    [Test]
    public void Serialize_ReturnNullForEmptySequenceAndRecordsFailure()
    {
        var warnings = new ConversionWarnings();

        var result = _serializer.Serialize(CanonicalSequence.Empty, warnings, SequenceConversionHandlingMode.ReturnNull);

        Assert.That(result, Is.Null);
        Assert.That(warnings.FailureReason, Is.EqualTo(ConversionFailureReason.InvalidSequence));
    }

    [Test]
    public void Serialize_ThrowsWhenSequenceExceedsMaxLength()
    {
        var longSequence = new string('A', ChronologerSequenceFormatSchema.MaxSequenceLength + 1);
        var canonical = CanonicalSequence.Unmodified(longSequence);

        Assert.That(() => _serializer.Serialize(canonical), Throws.TypeOf<SequenceConversionException>());
    }

    [Test]
    public void Serialize_InvalidAminoAcid_ReturnsNullInReturnNullMode()
    {
        var canonical = CanonicalSequence.Unmodified("AX");
        var warnings = new ConversionWarnings();

        var result = _serializer.Serialize(canonical, warnings, SequenceConversionHandlingMode.ReturnNull);

        Assert.That(result, Is.Null);
        Assert.That(warnings.FailureReason, Is.EqualTo(ConversionFailureReason.InvalidSequence));
    }

    [Test]
    public void Serialize_UsesUnimodMappingsForResidueModifications()
    {
        var canonical = new CanonicalSequenceBuilder("M")
            .AddResidueModification(0, "Oxidation on M", unimodId: 35)
            .Build();

        var result = _serializer.Serialize(canonical);

        Assert.That(result, Is.EqualTo("-m_"));
    }

    [Test]
    public void Serialize_MassFallbackMappingHandlesRetentionMetadata()
    {
        var canonical = new CanonicalSequenceBuilder("AK")
            .WithSourceFormat("RetentionTimePrediction")
            .AddResidueModification(1, "RetentionAcetyl", mass: 42.01)
            .Build();

        var result = _serializer.Serialize(canonical);

        Assert.That(result, Is.EqualTo("-Aa_"));
    }

    [Test]
    public void Serialize_EmitsNterminusTokenForAcetylation()
    {
        var canonical = new CanonicalSequenceBuilder("PEPTIDE")
            .AddNTerminalModification("Common Biological:Acetylation on X", unimodId: 1)
            .Build();

        var result = _serializer.Serialize(canonical);

        Assert.That(result, Is.EqualTo("^PEPTIDE_"));
    }

    [Test]
    public void Serialize_UnrecognizedNTerm_ReturnNullAndRecordsWarning()
    {
        var canonical = new CanonicalSequenceBuilder("PEPTIDE")
            .AddNTerminalModification("RareNterm", mass: 13.3)
            .Build();
        var warnings = new ConversionWarnings();

        var result = _serializer.Serialize(canonical, warnings, SequenceConversionHandlingMode.ReturnNull);

        Assert.That(result, Is.Null);
        Assert.That(warnings.HasWarnings, Is.True);
        Assert.That(warnings.IncompatibleItems, Has.Some.EqualTo("N-terminal: RareNterm"));
    }

    [Test]
    public void Serialize_UnsupportedResidue_RemoveModeKeepsUnmodifiedSequence()
    {
        var canonical = CreateSequenceWithUnsupportedResidue();
        var warnings = new ConversionWarnings();

        var result = _serializer.Serialize(canonical, warnings, SequenceConversionHandlingMode.RemoveIncompatibleElements);

        var residueMod = canonical.Modifications.Single(m => m.PositionType == ModificationPositionType.Residue);

        Assert.That(result, Is.EqualTo("-PEPTIDE_"));
        Assert.That(warnings.HasWarnings, Is.True);
        Assert.That(warnings.IncompatibleItems, Has.Some.EqualTo(residueMod.ToString()));
    }

    [Test]
    public void Serialize_UnsupportedResidue_UsePrimarySequenceReturnsBase()
    {
        var canonical = CreateSequenceWithUnsupportedResidue();

        var result = _serializer.Serialize(canonical, null, SequenceConversionHandlingMode.UsePrimarySequence);

        Assert.That(result, Is.EqualTo("-PEPTIDE_"));
    }

    [Test]
    public void Serialize_UnsupportedResidue_ThrowModeFails()
    {
        var canonical = CreateSequenceWithUnsupportedResidue();

        Assert.That(() => _serializer.Serialize(canonical), Throws.TypeOf<SequenceConversionException>());
    }

    private static CanonicalSequence CreateSequenceWithUnsupportedResidue()
    {
        return new CanonicalSequenceBuilder("PEPTIDE")
            .AddResidueModification(1, "UnsupportedRetention", mass: 123.45)
            .Build();
    }

    /// <summary>
    /// Chronologer writes its two N-terminal cyclizations as an N-terminal token and a residue code together
    /// (searlelab/chronologer, tensorize.py, modseq_to_codedseq): pyroglutamate from E or Q is "(e", and a cyclized
    /// carbamidomethylcysteine is ")d". MetaMorpheus writes the latter as an N-terminal ammonia loss beside a
    /// carbamidomethylated C.
    /// </summary>
    [TestCase("CPEPTIDEK", "Common Artifact:Ammonia loss on C", -17.026549, ")dPEPTIDEK_")]
    [TestCase("QPEPTIDEK", "Common Artifact:Ammonia loss on Q", -17.026549, "(ePEPTIDEK_")]
    [TestCase("EPEPTIDEK", "Common Artifact:Water Loss on E", -18.010565, "(ePEPTIDEK_")]
    public void Serialize_NTerminalCyclization_IsChronologersTokenAndResidueCode(string baseSequence, string name, double mass, string expected)
    {
        var builder = new CanonicalSequenceBuilder(baseSequence).AddNTerminalModification(name, mass: mass);
        if (baseSequence[0] == 'C')
            builder = builder.AddResidueModification(0, "Common Fixed:Carbamidomethyl on C", unimodId: 4);

        Assert.That(_serializer.Serialize(builder.Build()), Is.EqualTo(expected));
    }

    /// <summary>Pyroglutamate written on the residue itself (MetaMorpheus's "Glu to PyroGlu on Q" at position 0), or by its UNIMOD id.</summary>
    [Test]
    public void Serialize_PyroglutamateOnTheResidueOrByUnimod_IsTheSameEncoding()
    {
        var onResidue = new CanonicalSequenceBuilder("QPEPTIDE").AddResidueModification(0, "Common Biological:Glu to PyroGlu on Q", mass: -17.026549).Build();
        var byUnimod = new CanonicalSequenceBuilder("QPEPTIDE").AddNTerminalModification("Gln->pyro-Glu", unimodId: 28).Build();

        Assert.That(_serializer.Serialize(onResidue), Is.EqualTo("(ePEPTIDE_"));
        Assert.That(_serializer.Serialize(byUnimod), Is.EqualTo("(ePEPTIDE_"));
    }

    /// <summary>A cyclization's mass at the N-terminus of a residue that cannot cyclize is not guessed at: it is refused.</summary>
    [Test]
    public void Serialize_NTerminalAmmoniaLossOnAResidueThatCannotCyclize_IsRefused()
    {
        var canonical = new CanonicalSequenceBuilder("NPEPTIDEK").AddNTerminalModification("Common Artifact:Ammonia loss on N", mass: -17.026549).Build();

        Assert.That(_serializer.Serialize(canonical, new ConversionWarnings(), SequenceConversionHandlingMode.ReturnNull), Is.Null);
    }
}