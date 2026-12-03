using NUnit.Framework;
using Omics.Digestion;
using Omics.Modifications;
using Proteomics;
using Proteomics.ProteolyticDigestion;
using System;
using System.Collections.Generic;
using System.Linq;
using Chemistry;
using Omics;
using Omics.SequenceConversion;
using Readers.ProForma;

namespace Test.Omics.SequenceConversion;
[TestFixture]
public class PeptideAndProteinConversion
{
    #region PeptideWithSetModifications Conversion Tests

    [TestCase("Unimod", "Methyl on X", "N-terminal.")]
    [TestCase("Unimod", "Methyl on X", "Peptide N-terminal.")]
    [TestCase("Unimod", "Methyl on X", "Peptide C-terminal.")]
    [TestCase("Unimod", "Ethyl on X", "N-terminal.")]
    [TestCase("Unimod", "Ethyl on X", "Peptide N-terminal.")]
    [TestCase("Unimod", "Ethyl on X", "Peptide C-terminal.")]
    [TestCase("Unimod", "Propyl on X", "Peptide N-terminal.")]
    [TestCase("Unimod", "Propyl on X", "Peptide C-terminal.")]
    [TestCase("Unimod", "Propyl on X", "C-terminal.")]
    [TestCase("Less Common", "Methylation on X", "N-terminal.")]
    [TestCase("Less Common", "Methylation on X", "C-terminal.")]
    public static void TestDigestedTerminalModificationSharingItsName_ResolvesToItsTerminus(
        string modificationType, string idWithMotif, string locationRestriction)
    {
        var catalog = modificationType == "Unimod" ? Mods.UnimodModifications : Mods.MetaMorpheusProteinModifications;
        var mod = catalog.Single(m => m.ModificationType == modificationType && m.IdWithMotif == idWithMotif
                                      && m.LocationRestriction == locationRestriction);
        var nTerminal = locationRestriction.Contains("N-terminal");
        var digestionParams = new DigestionParams("trypsin", maxMissedCleavages: 0, minPeptideLength: 1,
            initiatorMethionineBehavior: InitiatorMethionineBehavior.Retain);
        var peptide = new Protein("ACDEFGHIKLMNPQRSTVWYRACDEFGHIKLMNPQRSTVWY", "P1")
            .Digest(digestionParams, new List<Modification>(), new List<Modification> { mod })
            .First(p => p.AllModsOneIsNterminus.Values.Any(m => ReferenceEquals(m, mod)));
        var written = peptide.FullSequence;
        Assert.That(written, nTerminal ? Does.StartWith($"[{modificationType}:{idWithMotif}]") : Does.EndWith($"-[{modificationType}:{idWithMotif}]"));

        var parsed = MzLibSequenceParser.Instance.Parse(written)!.Value.Modifications.Single();
        var ownLookup = modificationType == "Unimod" ? (IModificationLookup)UnimodModificationLookup.Instance : MzLibModificationLookup.Instance;
        foreach (var lookup in new[] { ownLookup, GlobalModificationLookup.Instance })
        {
            var resolved = lookup.TryResolve(parsed)?.MzLibModification;

            Assert.That(resolved, Is.Not.Null, $"{lookup.Name}: {written}");
            Assert.That(resolved!.LocationRestriction, Does.Contain(nTerminal ? "N-terminal" : "C-terminal"), $"{lookup.Name}: {written}");
            Assert.That(resolved.MonoisotopicMass, Is.EqualTo(mod.MonoisotopicMass).Within(1e-6), $"{lookup.Name}: {written}");
        }
    }

    [Test]
    public static void TestConvertModificationsOnPeptideWithSetModifications()
    {
        // Create a protein with MetaMorpheus-style modifications
        ModificationMotif.TryGetMotif("S", out var motifS);
        ModificationMotif.TryGetMotif("K", out var motifK);

        var phosphoMM = new Modification(
            _originalId: "Phosphorylation",
            _modificationType: "Common Biological",
            _target: motifS,
            _locationRestriction: "Anywhere.",
            _chemicalFormula: ChemicalFormula.ParseFormula("H1O3P1"));

        var acetylMM = new Modification(
            _originalId: "Acetylation",
            _modificationType: "Common Biological",
            _target: motifK,
            _locationRestriction: "Anywhere.",
            _chemicalFormula: ChemicalFormula.ParseFormula("C2H2O1"));

        var protein = new Protein("PEPTKSDE", "TestProtein");

        var modsOneIsNterm = new Dictionary<int, Modification>
           {
               { 1, acetylMM }, // N-terminal acetylation
               { 4, acetylMM }, // Acetyl on K at position 4 (P-E-P-T-K)
               { 6, phosphoMM }  // Phospho on S at position 6 (P-E-P-T-K-S)
           };

        var digestionParams = new DigestionParams(protease: "trypsin");
        var peptide = new PeptideWithSetModifications(
            protein,
            digestionParams,
            oneBasedStartResidueInProtein: 1,
            oneBasedEndResidueInProtein: 8,
            cleavageSpecificity: CleavageSpecificity.Full,
            peptideDescription: "Test",
            missedCleavages: 0,
            allModsOneIsNterminus: modsOneIsNterm,
            numFixedMods: 0);

        // Verify original mods are MetaMorpheus style
        Assert.That(peptide.AllModsOneIsNterminus[1].ModificationType, Is.EqualTo("Common Biological"));
        Assert.That(peptide.AllModsOneIsNterminus[4].ModificationType, Is.EqualTo("Common Biological"));
        Assert.That(peptide.AllModsOneIsNterminus[6].ModificationType, Is.EqualTo("Common Biological"));

        // Convert to Unimod convention
        peptide.ConvertModifications(UnimodModificationLookup.Instance);

        // Verify conversions
        Assert.That(peptide.AllModsOneIsNterminus[1].ModificationType, Is.EqualTo("Unimod"));
        Assert.That(peptide.AllModsOneIsNterminus[4].ModificationType, Is.EqualTo("Unimod"));
        Assert.That(peptide.AllModsOneIsNterminus[6].ModificationType, Is.EqualTo("Unimod"));

        // Verify chemical formulas are preserved
        Assert.That(peptide.AllModsOneIsNterminus[1].ChemicalFormula, Is.Not.Null);
        Assert.That(peptide.AllModsOneIsNterminus[4].ChemicalFormula, Is.Not.Null);
        Assert.That(peptide.AllModsOneIsNterminus[6].ChemicalFormula, Is.Not.Null);
    }

    [Test]
    public static void TestConvertModificationsOnPeptidePreservesMotifs()
    {
        // Test that conversion preserves amino acid targets
        ModificationMotif.TryGetMotif("M", out var motifM);

        var oxidationMM = new Modification(
            _originalId: "Oxidation",
            _modificationType: "Common Variable",
            _target: motifM,
            _locationRestriction: "Anywhere.",
            _chemicalFormula: ChemicalFormula.ParseFormula("O1"));

        var protein = new Protein("PEPTMIDE", "TestProtein");

        var modsOneIsNterm = new Dictionary<int, Modification>
           {
               { 7, oxidationMM } // Oxidation on M
           };

        var digestionParams = new DigestionParams(protease: "trypsin");
        var peptide = new PeptideWithSetModifications(
            protein,
            digestionParams,
            oneBasedStartResidueInProtein: 1,
            oneBasedEndResidueInProtein: 8,
            cleavageSpecificity: CleavageSpecificity.Full,
            peptideDescription: "Test",
            missedCleavages: 0,
            allModsOneIsNterminus: modsOneIsNterm,
            numFixedMods: 0);

        // Get original target
        var originalTarget = peptide.AllModsOneIsNterminus[7].Target.ToString();

        // Convert to Unimod
        peptide.ConvertModifications(UnimodModificationLookup.Instance);

        // Verify target is preserved
        Assert.That(peptide.AllModsOneIsNterminus[7].Target.ToString(), Is.EqualTo(originalTarget));
        Assert.That(peptide.AllModsOneIsNterminus[7].Target.ToString(), Does.Contain("M"));
    }

    [Test]
    public static void TestConvertModificationsOnPeptideWithCTerminalMod()
    {
        // Test conversion with C-terminal modification
        ModificationMotif.TryGetMotif("X", out var motifX);

        var amidationMM = new Modification(
            _originalId: "Amidation",
            _modificationType: "Common Biological",
            _target: motifX,
            _locationRestriction: "Peptide C-terminal.",
            _chemicalFormula: ChemicalFormula.ParseFormula("H1N1"));

        var protein = new Protein("PEPTIDE", "TestProtein");

        var modsOneIsNterm = new Dictionary<int, Modification>
           {
               { 9, amidationMM } // C-terminal mod (length 7 + 2)
           };

        var digestionParams = new DigestionParams(protease: "trypsin");
        var peptide = new PeptideWithSetModifications(
            protein,
            digestionParams,
            oneBasedStartResidueInProtein: 1,
            oneBasedEndResidueInProtein: 7,
            cleavageSpecificity: CleavageSpecificity.Full,
            peptideDescription: "Test",
            missedCleavages: 0,
            allModsOneIsNterminus: modsOneIsNterm,
            numFixedMods: 0);

        // Convert to Unimod
        peptide.ConvertModifications(UnimodModificationLookup.Instance);

        // Verify C-terminal mod was converted
        Assert.That(peptide.AllModsOneIsNterminus.ContainsKey(9), Is.True);
        Assert.That(peptide.AllModsOneIsNterminus[9].ModificationType, Is.EqualTo("Unimod"));
    }

    [Test]
    public static void TestConvertModificationsOnEmptyPeptide()
    {
        // Test that conversion works with no modifications
        var protein = new Protein("PEPTIDE", "TestProtein");

        var modsOneIsNterm = new Dictionary<int, Modification>();

        var digestionParams = new DigestionParams(protease: "trypsin");
        var peptide = new PeptideWithSetModifications(
            protein,
            digestionParams,
            oneBasedStartResidueInProtein: 1,
            oneBasedEndResidueInProtein: 7,
            cleavageSpecificity: CleavageSpecificity.Full,
            peptideDescription: "Test",
            missedCleavages: 0,
            allModsOneIsNterminus: modsOneIsNterm,
            numFixedMods: 0);

        // Should not throw
        Assert.DoesNotThrow(() => peptide.ConvertModifications(UnimodModificationLookup.Instance));

        // Should still have no mods
        Assert.That(peptide.AllModsOneIsNterminus.Count, Is.EqualTo(0));
    }

    [Test]
    public static void TestPeptideConversionRoundTrip()
    {
        // Test converting from MetaMorpheus to Unimod and back preserves chemistry
        ModificationMotif.TryGetMotif("S", out var motifS);

        var phosphoMM = new Modification(
            _originalId: "Phosphorylation",
            _modificationType: "Common Biological",
            _target: motifS,
            _locationRestriction: "Anywhere.",
            _chemicalFormula: ChemicalFormula.ParseFormula("H1O3P1"));

        var protein = new Protein("PEPTSIDE", "TestProtein");

        var modsOneIsNterm = new Dictionary<int, Modification>
           {
               { 7, phosphoMM }
           };

        var digestionParams = new DigestionParams(protease: "trypsin");
        var peptide = new PeptideWithSetModifications(
            protein,
            digestionParams,
            oneBasedStartResidueInProtein: 1,
            oneBasedEndResidueInProtein: 8,
            cleavageSpecificity: CleavageSpecificity.Full,
            peptideDescription: "Test",
            missedCleavages: 0,
            allModsOneIsNterminus: modsOneIsNterm,
            numFixedMods: 0);

        var originalFormula = peptide.AllModsOneIsNterminus[7].ChemicalFormula;
        var originalTarget = peptide.AllModsOneIsNterminus[7].Target.ToString();

        // Convert to Unimod
        peptide.ConvertModifications(UnimodModificationLookup.Instance);

        var UnimodFormula = peptide.AllModsOneIsNterminus[7].ChemicalFormula;

        // Convert back to MetaMorpheus
        peptide.ConvertModifications(MzLibModificationLookup.Instance);

        var finalFormula = peptide.AllModsOneIsNterminus[7].ChemicalFormula;
        var finalTarget = peptide.AllModsOneIsNterminus[7].Target.ToString();

        // Verify chemistry is preserved
        Assert.That(originalFormula.Equals(UnimodFormula), Is.True);
        Assert.That(originalFormula.Equals(finalFormula), Is.True);
        Assert.That(originalTarget, Is.EqualTo(finalTarget));
    }

    #endregion

    #region Full sequences written for digested peptides

    private static readonly Lazy<List<PeptideWithSetModifications>> DigestedCatalogPeptides = new(() =>
    {
        var peptides = new List<PeptideWithSetModifications>();
        var digestionParams = new DigestionParams(protease: "trypsin", maxMissedCleavages: 0, minPeptideLength: 1,
            maxModsForPeptides: 2, initiatorMethionineBehavior: InitiatorMethionineBehavior.Retain);
        var catalogs = Mods.MetaMorpheusProteinModifications.Concat(Mods.IsobaricLabelModifications)
            .Concat(Mods.UniprotModifications).Concat(Mods.UnimodModifications);
        foreach (var mod in catalogs.Where(m => m.Target != null && m.MonoisotopicMass.HasValue && m.ValidModification))
        {
            var residues = new string(mod.Target.ToString().Select(c => c is 'X' or 'x' ? 'A' : char.ToUpperInvariant(c)).ToArray());
            var sequence = residues + "GGGGK" + residues + "GGGGK" + "GGG" + residues;
            Dictionary<int, List<Modification>> Localized() => new[] { 1, residues.Length + 6, sequence.Length }
                .ToDictionary(position => position, _ => new List<Modification> { mod });
            var proteins = new[]
            {
                (Protein: new Protein(sequence, "P"), Variable: new List<Modification> { mod }),
                (Protein: new Protein(sequence, "P", oneBasedModifications: Localized()), Variable: new List<Modification>()),
                (Protein: new Protein(sequence, "DECOY_P", isDecoy: true, oneBasedModifications: Localized()), Variable: new List<Modification>())
            };
            foreach (var (protein, variable) in proteins)
            {
                peptides.AddRange(protein.Digest(digestionParams, new List<Modification>(), variable)
                    .Cast<PeptideWithSetModifications>()
                    .Where(p => p.AllModsOneIsNterminus.Count > 0));
            }
        }
        return peptides;
    });

    private static int KeyOf(CanonicalModification mod, int length) => mod.PositionType switch
    {
        ModificationPositionType.NTerminus => 1,
        ModificationPositionType.CTerminus => length + 2,
        _ => mod.ResidueIndex!.Value + 2
    };

    [Test]
    public static void MzLibParser_DigestedCatalogModification_CarriesItsCatalogEntryAndUnimodId()
    {
        var digested = DigestedCatalogPeptides.Value.SelectMany(p => p.AllModsOneIsNterminus.Values).ToHashSet<object>(ReferenceEqualityComparer.Instance);
        Assert.That(Mods.AllProteinModsList.Where(m => m.ValidModification && m.MonoisotopicMass.HasValue && !digested.Contains(m))
            .Select(m => $"{m.ModificationType}:{m.IdWithMotif}"), Is.Empty, "Catalog modifications that no digested peptide carries.");

        var allowedOnAnyResidue = Mods.AllProteinModsList.Concat(Mods.AllRnaModsList)
            .Where(m => !ModificationLookupBase.IsNTerminalRestriction(m.LocationRestriction) && !ModificationLookupBase.IsCTerminalRestriction(m.LocationRestriction))
            .Select(m => (m.ModificationType, m.IdWithMotif))
            .ToHashSet();
        int identical = 0, withoutMismatchedId = 0;
        foreach (var peptide in DigestedCatalogPeptides.Value)
        {
            var parsed = MzLibSequenceParser.Instance.Parse(peptide.FullSequence)!.Value;
            Assert.That(parsed.Modifications.Length, Is.EqualTo(peptide.AllModsOneIsNterminus.Count), peptide.FullSequence);
            foreach (var mod in parsed.Modifications)
            {
                var original = peptide.AllModsOneIsNterminus[KeyOf(mod, parsed.BaseSequence.Length)];
                var attached = mod.MzLibModification;
                Assert.That(attached, Is.Not.Null, peptide.FullSequence);
                var cited = CanonicalModification.GetUnimodId(original);
                if (cited.HasValue && mod.UnimodId == null)
                {
                    var recordMass = Mods.UnimodModifications.First(m => m.ModificationType == "Unimod" && CanonicalModification.GetUnimodId(m) == cited).MonoisotopicMass!.Value;
                    Assert.That(Math.Abs(recordMass - original.MonoisotopicMass!.Value), Is.GreaterThan(1), peptide.FullSequence);
                    withoutMismatchedId++;
                }
                else
                    Assert.That(mod.UnimodId, Is.EqualTo(cited), peptide.FullSequence);
                var unrestricted = mod.PositionType == ModificationPositionType.Residue
                                   && !ModificationLookupBase.IsNTerminalRestriction(attached!.LocationRestriction) && !ModificationLookupBase.IsCTerminalRestriction(attached.LocationRestriction);
                if (mod.PositionType == ModificationPositionType.Residue)
                    Assert.That(unrestricted, Is.EqualTo(allowedOnAnyResidue.Contains((original.ModificationType, original.IdWithMotif))), peptide.FullSequence);
                if (ReferenceEquals(attached, original))
                {
                    identical++;
                    continue;
                }

                // Entries that share a name and differ only in location restriction can't be told apart by the name.
                Assert.That(attached.ModificationType, Is.EqualTo(original.ModificationType), peptide.FullSequence);
                Assert.That(attached.IdWithMotif, Is.EqualTo(original.IdWithMotif), peptide.FullSequence);
                Assert.That(attached.MonoisotopicMass, Is.EqualTo(original.MonoisotopicMass), peptide.FullSequence);
                var firstResidueNTerminal = mod.PositionType == ModificationPositionType.Residue && mod.ResidueIndex == 0
                                            && ModificationLookupBase.IsNTerminalRestriction(original.LocationRestriction);
                var lastResidueCTerminal = mod.PositionType == ModificationPositionType.Residue && mod.ResidueIndex == parsed.BaseSequence.Length - 1
                                           && ModificationLookupBase.IsCTerminalRestriction(original.LocationRestriction);
                if (mod.PositionType == ModificationPositionType.NTerminus || firstResidueNTerminal)
                    Assert.That(ModificationLookupBase.IsNTerminalRestriction(attached.LocationRestriction) || unrestricted, peptide.FullSequence);
                if (mod.PositionType == ModificationPositionType.CTerminus || lastResidueCTerminal)
                    Assert.That(ModificationLookupBase.IsCTerminalRestriction(attached.LocationRestriction) || unrestricted, peptide.FullSequence);
            }
        }
        Assert.That(identical, Is.GreaterThan(0));
        Assert.That(withoutMismatchedId, Is.GreaterThan(0));
    }

    [TestCase("Less Common", "Methylation on X", "N-terminal")]
    [TestCase("Less Common", "Methylation on X", "C-terminal")]
    [TestCase("Unimod", "Methyl on X", "N-terminal")]
    [TestCase("Unimod", "Methyl on X", "Peptide C-terminal")]
    [TestCase("Unimod", "Ethyl on X", "N-terminal")]
    [TestCase("Unimod", "Ethyl on X", "Peptide C-terminal")]
    [TestCase("Unimod", "Propyl on X", "Peptide N-terminal")]
    [TestCase("Unimod", "Propyl on X", "C-terminal")]
    public static void MzLibParserAndBuilder_NameSharedByTerminalEntries_KeepTheEntryForItsTerminus(string type, string id, string restriction)
    {
        var mod = Mods.AllProteinModsList.Single(m => m.ModificationType == type && m.IdWithMotif == id && m.LocationRestriction == restriction + ".");
        var digestionParams = new DigestionParams(protease: "trypsin", maxMissedCleavages: 0, minPeptideLength: 1);
        var peptide = new Protein("AGGGGKAGGGGKGGGA", "P")
            .Digest(digestionParams, new List<Modification>(), new List<Modification> { mod })
            .Cast<PeptideWithSetModifications>()
            .First(p => p.AllModsOneIsNterminus.Count == 1);
        var (key, original) = peptide.AllModsOneIsNterminus.Single();

        var parsed = MzLibSequenceParser.Instance.Parse(peptide.FullSequence)!.Value;
        var attached = parsed.Modifications.Single().MzLibModification!;
        var built = PeptideWithSetModifications.FromCanonicalSequence(parsed);

        Assert.That(ModificationLookupBase.IsNTerminalRestriction(attached.LocationRestriction), Is.EqualTo(ModificationLookupBase.IsNTerminalRestriction(original.LocationRestriction)));
        Assert.That(ModificationLookupBase.IsCTerminalRestriction(attached.LocationRestriction), Is.EqualTo(ModificationLookupBase.IsCTerminalRestriction(original.LocationRestriction)));
        Assert.That(built.FullSequence, Is.EqualTo(peptide.FullSequence));
        Assert.That(built.AllModsOneIsNterminus.Keys, Is.EqualTo(new[] { key }));
        Assert.That(built.AllModsOneIsNterminus[key], Is.SameAs(attached));
    }

    [Test]
    public static void FromCanonicalSequence_DigestedPeptides_MatchTheOriginalPeptide()
    {
        int digested = 0;
        foreach (var peptide in DigestedCatalogPeptides.Value)
        {
            var parsed = MzLibSequenceParser.Instance.Parse(peptide.FullSequence)!.Value;
            var built = PeptideWithSetModifications.FromCanonicalSequence(parsed);

            Assert.That(built.BaseSequence, Is.EqualTo(peptide.BaseSequence));
            Assert.That(built.FullSequence, Is.EqualTo(peptide.FullSequence));
            Assert.That(built.MonoisotopicMass, Is.EqualTo(peptide.MonoisotopicMass).Within(1e-6), peptide.FullSequence);
            Assert.That(built.AllModsOneIsNterminus.Keys.Order(), Is.EqualTo(peptide.AllModsOneIsNterminus.Keys.Order()), peptide.FullSequence);
            foreach (var (key, mod) in built.AllModsOneIsNterminus)
                Assert.That(mod, Is.SameAs(parsed.Modifications.Single(m => KeyOf(m, parsed.BaseSequence.Length) == key).MzLibModification));
            digested++;
        }
        Assert.That(digested, Is.GreaterThan(0));
    }

    [Test]
    public static void FromCanonicalSequence_DecoyWithCTerminalModificationsOnTheLastResidueAndTheCTerminus_KeepsBoth()
    {
        var amide = Mods.UniprotModifications.Single(m => m.IdWithMotif == "Arginine amide on R");
        var amidation = Mods.MetaMorpheusProteinModifications.Single(m => m.IdWithMotif == "Amidation on X");
        var localized = new Dictionary<int, List<Modification>> { [12] = new() { amide } };
        var peptide = new Protein("APEPTIDEKAAR", "DECOY_P", isDecoy: true, oneBasedModifications: localized)
            .Digest(new DigestionParams(protease: "trypsin", maxMissedCleavages: 0, minPeptideLength: 1, maxModsForPeptides: 2),
                new List<Modification>(), new List<Modification> { amidation })
            .Cast<PeptideWithSetModifications>()
            .Single(p => p.AllModsOneIsNterminus.Count == 2);
        Assert.That(peptide.FullSequence, Is.EqualTo("AAR[UniProt:Arginine amide on R]-[Less Common:Amidation on X]"));

        var built = PeptideWithSetModifications.FromCanonicalSequence(MzLibSequenceParser.Instance.Parse(peptide.FullSequence)!.Value);

        Assert.That(built.FullSequence, Is.EqualTo(peptide.FullSequence));
        Assert.That(built.AllModsOneIsNterminus[4], Is.SameAs(amide));
        Assert.That(built.AllModsOneIsNterminus[5], Is.SameAs(amidation));
    }

    [Test]
    public static void FromCanonicalSequence_ProFormaWrittenPeptide_ResolvesThroughTheFallbackLookup()
    {
        var oxidation = Mods.MetaMorpheusProteinModifications.Single(m => m.ModificationType == "Common Variable" && m.IdWithMotif == "Oxidation on M");
        var phospho = Mods.MetaMorpheusProteinModifications.Single(m => m.ModificationType == "Common Biological" && m.IdWithMotif == "Phosphorylation on S");
        var peptide = new Protein("PEPMSIDEK", "P")
            .Digest(new DigestionParams(protease: "trypsin", maxModsForPeptides: 2), new List<Modification>(), new List<Modification> { oxidation, phospho })
            .Cast<PeptideWithSetModifications>()
            .Single(p => p.AllModsOneIsNterminus.Count == 2);

        var proForma = peptide.ToProFormaString();
        var parsed = ProFormaSequenceParser.Instance.Parse(proForma)!.Value;
        Assert.That(parsed.Modifications.All(m => m.MzLibModification == null), proForma);

        var byDefault = PeptideWithSetModifications.FromCanonicalSequence(parsed);
        var byUnimod = PeptideWithSetModifications.FromCanonicalSequence(parsed, UnimodModificationLookup.Instance);

        foreach (var built in new[] { byDefault, byUnimod })
        {
            Assert.That(built.AllModsOneIsNterminus.Keys.Order(), Is.EqualTo(peptide.AllModsOneIsNterminus.Keys.Order()));
            Assert.That(built.MonoisotopicMass, Is.EqualTo(peptide.MonoisotopicMass).Within(1e-6));
        }
        Assert.That(byUnimod.AllModsOneIsNterminus.Values.Select(m => m.ModificationType), Is.All.EqualTo("Unimod"));
    }

    [Test]
    public static void ProFormaParser_DigestedCatalogModificationWrittenByAccession_CarriesItsCatalogEntry()
    {
        static bool WrittenByAccession(Modification m) =>
            !(CanonicalModification.GetUnimodId(m) is int unimodId && Mods.MatchesUnimodRecordMass(m, unimodId))
            && m.DatabaseReference != null && (m.DatabaseReference.ContainsKey("PSI-MOD") || m.DatabaseReference.ContainsKey("RESID"));
        int byAccession = 0, expectedByAccession = 0;
        foreach (var peptide in DigestedCatalogPeptides.Value)
        {
            var fromFullSequence = MzLibSequenceParser.Instance.Parse(peptide.FullSequence)!.Value;
            var written = new[]
            {
                (ProForma: peptide.ToProFormaString(), Mods: (IDictionary<int, Modification>)peptide.AllModsOneIsNterminus),
                (ProForma: ProFormaSequenceSerializer.Instance.Serialize(fromFullSequence),
                    Mods: fromFullSequence.Modifications.ToDictionary(m => KeyOf(m, fromFullSequence.BaseSequence.Length), m => m.MzLibModification!))
            };
            expectedByAccession += written.Sum(w => w.Mods.Values.Count(WrittenByAccession));
            foreach (var (proForma, mods) in written.Where(w => w.ProForma!.Contains("[MOD:") || w.ProForma.Contains("[RESID:")))
            {
                var parsed = ProFormaSequenceParser.Instance.Parse(proForma!)!.Value;
                Assert.That(parsed.Modifications.Length, Is.EqualTo(mods.Count), proForma);
                foreach (var mod in parsed.Modifications)
                {
                    var original = mods[KeyOf(mod, parsed.BaseSequence.Length)];
                    var attached = mod.MzLibModification;
                    Assert.That(attached, Is.Not.Null, proForma);
                    Assert.That(mod.UnimodId, Is.Null, proForma);
                    byAccession++;
                    if (ReferenceEquals(attached, original))
                        continue;

                    // UniProt lists MOD:00165 for both N-linked (Hex) and N-linked (Man) tryptophan.
                    Assert.That(Mods.AllProteinModsList.Count(m => m.Target?.ToString() == original.Target.ToString()
                                                                   && ProFormaConverter.BuildDescriptor(m).Value == mod.OriginalRepresentation),
                        Is.GreaterThan(1), proForma);
                    Assert.That(ProFormaConverter.BuildDescriptor(attached!).Value, Is.EqualTo(mod.OriginalRepresentation), proForma);
                    Assert.That(attached.Target.ToString(), Is.EqualTo(original.Target.ToString()), proForma);
                    Assert.That(attached.LocationRestriction, Is.EqualTo(original.LocationRestriction), proForma);
                    Assert.That(attached.MonoisotopicMass, Is.EqualTo(original.MonoisotopicMass), proForma);
                }
            }
        }
        Assert.That(byAccession, Is.EqualTo(expectedByAccession));
    }

    [Test]
    public static void FromCanonicalSequence_ModificationInNoCatalog_ThrowsNamingIt()
    {
        ModificationMotif.TryGetMotif("K", out var motifK);
        var custom = new Modification(_originalId: "Nameless", _modificationType: "Custom", _target: motifK,
            _locationRestriction: "Anywhere.", _monoisotopicMass: 100.0);
        var peptide = new Protein("PEPKR", "P")
            .Digest(new DigestionParams(protease: "top-down", minPeptideLength: 1), new List<Modification>(), new List<Modification> { custom })
            .Cast<PeptideWithSetModifications>()
            .First(p => p.AllModsOneIsNterminus.Count > 0);
        var parsed = MzLibSequenceParser.Instance.Parse(peptide.FullSequence)!.Value;

        Assert.That(parsed.Modifications.Single().MzLibModification, Is.Null);
        Assert.That(() => PeptideWithSetModifications.FromCanonicalSequence(parsed),
            Throws.TypeOf<SequenceConversionException>().With.Message.Contains("Custom:Nameless on K"));
    }

    [TestCase("PEPM[MyCustomType:Oxidation on M]K")]
    [TestCase("PEPTIDE-[Common Biological:Amidation on X]")]
    [TestCase("GLSS[O-linked glycosylation:Hex on S]DEFK")]
    [TestCase("GLSA[2+ nucleotide substitution:A->I on A]DEFK")]
    public static void MzLibParser_CatalogNameUnderAnotherType_AttachesNothingAndIsWrittenBackUnchanged(string fullSequence)
    {
        var parsed = MzLibSequenceParser.Instance.Parse(fullSequence)!.Value;
        var mod = parsed.Modifications.Single();

        var id = mod.MzLibId![(mod.MzLibId.IndexOf(':') + 1)..];
        Assert.That(Mods.AllProteinModsList.Concat(Mods.AllRnaModsList).Any(m => m.IdWithMotif == id), "The name is in a catalog.");
        Assert.That(mod.MzLibModification, Is.Null);
        Assert.That(mod.UnimodId, Is.Null);
        Assert.That(MzLibSequenceSerializer.Instance.Serialize(parsed), Is.EqualTo(fullSequence));
    }

    [Test]
    public static void FromCanonicalSequence_SubstitutionNamedLikeAnRnaModification_ThrowsNamingIt()
    {
        var parsed = MzLibSequenceParser.Instance.Parse("GLSA[2+ nucleotide substitution:A->I on A]DEFK")!.Value;

        Assert.That(() => PeptideWithSetModifications.FromCanonicalSequence(parsed),
            Throws.TypeOf<SequenceConversionException>().With.Message.Contains("2+ nucleotide substitution:A->I on A"));
    }

    [Test]
    public static void GlobalModificationLookupProteinOnly_LeavesOutRnaModifications()
    {
        var rnaOnly = Mods.MetaMorpheusRnaModifications.First(m => Mods.AllProteinModsList.All(p => p.IdWithMotif != m.IdWithMotif));
        var rnaName = $"{rnaOnly.ModificationType}:{rnaOnly.IdWithMotif}";
        var rnaMod = CanonicalModification.AtResidue(0, rnaOnly.Target.ToString()[0], rnaName, mzLibId: rnaName);
        var acetyllysine = Mods.UniprotModifications.Single(m => m.IdWithMotif == "N6-acetyllysine on K");
        var proteinMod = CanonicalModification.AtResidue(0, 'K', "UniProt:N6-acetyllysine on K", mzLibId: "UniProt:N6-acetyllysine on K");

        Assert.That(GlobalModificationLookup.Instance.TryResolve(rnaMod)?.MzLibModification, Is.SameAs(rnaOnly));
        Assert.That(GlobalModificationLookup.ProteinOnly.TryResolve(rnaMod), Is.Null);
        Assert.That(GlobalModificationLookup.ProteinOnly.TryResolve(proteinMod)?.MzLibModification, Is.SameAs(acetyllysine));
    }

    #endregion
}
