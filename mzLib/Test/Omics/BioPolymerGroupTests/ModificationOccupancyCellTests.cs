using System;
using System.Diagnostics.CodeAnalysis;
using System.Linq;
using NUnit.Framework;
using Omics.BioPolymerGroup;

namespace Test.Omics.BioPolymerGroupTests
{
    /// <summary>
    /// <see cref="ModificationOccupancyCell"/> is the inverse of
    /// <see cref="SiteSpecificModificationOccupancy.ToModInfoString"/>; these tests hold it to that.
    /// </summary>
    [TestFixture]
    [ExcludeFromCodeCoverage]
    public class ModificationOccupancyCellTests
    {
        [TestCase("Oxidation on M")]
        [TestCase("N6,N6,N6-trimethyllysine on K")]
        [TestCase("HexNAc(1)Hex(1)[glycan] on S")]
        public void RoundTripsTheCountFormatter(string name)
        {
            var site = new SiteSpecificModificationOccupancy(53, name) { ModifiedCount = 3, TotalCount = 7 };
            var parsed = ModificationOccupancyCell.Parse(site.ToModInfoString()).Sites.Single();
            Assert.That(parsed, Is.EqualTo(new OccupancySite(52, name, 0.43, 3, 7)));
        }

        [Test]
        public void RoundTripsTheIntensityFormatterExactly()
        {
            var site = new SiteSpecificModificationOccupancy(1, "Acetylation on X")
            { ModifiedIntensity = 1234567.0, TotalIntensity = 98765432.0 };
            var parsed = ModificationOccupancyCell.Parse(site.ToModInfoString(intensityBased: true)).Sites.Single();
            Assert.That(parsed.IsNTerminus);
            Assert.That(parsed.Fraction, Is.EqualTo(0.0125));
            Assert.That((parsed.Numerator, parsed.Denominator), Is.EqualTo((1234567.0, 98765432.0)), "the pair is exact");
        }

        /// <summary>A value G4 rounds (to 1.235E+05) survives the cell exactly, so the fraction can be recomputed from
        /// the pair.</summary>
        [Test]
        public void AnIntensityThatG4WouldRoundSurvivesTheCell()
        {
            var site = new SiteSpecificModificationOccupancy(5, "Phosphorylation on S")
            { ModifiedCount = 1, TotalCount = 2, ModifiedIntensity = 123456.7, TotalIntensity = 0.1 + 0.2 + 123456.7 };
            string text = site.ToModInfoString(intensityBased: true);
            var parsed = ModificationOccupancyCell.Parse(text).Sites.Single();
            Assert.That(text, Does.Contain("(123456.7/"));
            Assert.That(parsed.Numerator, Is.EqualTo(site.ModifiedIntensity));
            Assert.That(parsed.Denominator, Is.EqualTo(site.TotalIntensity));
            Assert.That(parsed.Numerator / parsed.Denominator, Is.EqualTo(site.IntensityBasedStoichiometry));
        }

        /// <summary>
        /// A cell copied from MetaMorpheus 1.1.16 output (PXD036557, group O14950|P19105, IntensityOccupancy_progeria_7):
        /// G4 pairs, every member with sites. It parses as it always did, and lines up with its two accessions.
        /// </summary>
        [Test]
        public void ACellFromMetaMorpheus1116ParsesAsBefore()
        {
            var cell = ModificationOccupancyCell.Parse(
                "pos95[Deamidation on N,info:fraction=1.0000(2.95E+05/2.95E+05)]|pos94[Deamidation on N,info:fraction=1.0000(2.95E+05/2.95E+05)]");
            Assert.That(cell.Entities.Select(e => e.Single()), Is.EqualTo(new[]
            {
                new OccupancySite(95, "Deamidation on N", 1, 295000, 295000),
                new OccupancySite(94, "Deamidation on N", 1, 295000, 295000),
            }));
            Assert.That(cell.IsTruncated, Is.False);
            Assert.That(cell.CanZipWith(["O14950", "P19105"]));
        }

        /// <summary>
        /// A cell from MetaMorpheus 1.1.12 output (PXD035446, group A0A075B5S9|A0A0B4J1J5, CountOccupancy_all_1) that
        /// dropped the member without a site: one entity for two accessions, which cannot be paired.
        /// </summary>
        [Test]
        public void AnOldCellThatDroppedAMemberCannotBeZipped()
        {
            var cell = ModificationOccupancyCell.Parse("pos0[Glu to PyroGlu on Q,info:fraction=0.75(3/4)]");
            Assert.That(cell.Entities, Has.Count.EqualTo(1));
            Assert.That(cell.CanZipWith(["A0A075B5S9", "A0A0B4J1J5"]), Is.False);
        }

        /// <summary>An empty segment, leading, inner or trailing, is a member with no sites, and is kept.</summary>
        [TestCase("|A", new[] { 0, 1 })]
        [TestCase("A||A", new[] { 1, 0, 1 })]
        [TestCase("A|", new[] { 1, 0 })]
        [TestCase("A||", new[] { 1, 0, 0 })]
        [TestCase("||A;A", new[] { 0, 0, 2 })]
        public void EmptySegmentsAreMembersWithNoSites(string shape, int[] sitesPerEntity)
        {
            const string site = "pos3[Phosphorylation on D,info:fraction=0.50(1/2)]";
            var cell = ModificationOccupancyCell.Parse(shape.Replace("A", site));
            Assert.That(cell.Entities.Select(e => e.Count), Is.EqualTo(sitesPerEntity));
            Assert.That(cell.IsTruncated, Is.False);
            Assert.That(cell.CanZipWith(sitesPerEntity.Select(i => $"P{i}").ToList()));
        }

        /// <summary>
        /// A three-member group whose middle member has no sites writes an empty middle segment in both cells, which
        /// pairs with the accessions; the old shape, the same sites without it, reads as two entities and does not.
        /// </summary>
        [Test]
        public void AThreeMemberGroupWithASitelessMiddleMemberLinesUp()
        {
            string[] accessions = ["P1", "P2", "P3"];
            var result = new SampleGroupResult("", 0);
            foreach (var accession in new[] { "P1", "P3" })
                result.ParentOccupancy[accession] = new() { [4] = [new SiteSpecificModificationOccupancy(4, "Phosphorylation on D")
                    { ModifiedCount = 1, TotalCount = 2, ModifiedIntensity = 100, TotalIntensity = 400 }] };

            string count = result.FormatOccupancy(accessions);
            string intensity = result.FormatOccupancy(accessions, intensityBased: true);
            Assert.That(count, Is.EqualTo("pos3[Phosphorylation on D,info:fraction=0.50(1/2)]||pos3[Phosphorylation on D,info:fraction=0.50(1/2)]"));
            Assert.That(intensity, Is.EqualTo("pos3[Phosphorylation on D,info:fraction=0.2500(100/400)]||pos3[Phosphorylation on D,info:fraction=0.2500(100/400)]"));

            foreach (string text in new[] { count, intensity })
            {
                var cell = ModificationOccupancyCell.Parse(text);
                Assert.That(cell.CanZipWith(accessions));
                Assert.That(cell.Entities.Select(e => e.Count), Is.EqualTo(new[] { 1, 0, 1 }));

                var old = ModificationOccupancyCell.Parse(text.Replace("||", "|"));
                Assert.That(old.Entities, Has.Count.EqualTo(2));
                Assert.That(old.CanZipWith(accessions), Is.False);
            }
        }

        /// <summary>A cell stays blank when no member has an entry, so a group with no sites prints as it always did.</summary>
        [Test]
        public void ACellWithNoEntriesStaysBlank()
        {
            var result = new SampleGroupResult("", 0);
            result.ParentOccupancy["P2"] = new() { [4] = [new SiteSpecificModificationOccupancy(4, "Phosphorylation on D")
                { ModifiedCount = 1, TotalCount = 1 }] };
            Assert.That(result.FormatOccupancy(["P1", "P2", "P3"], intensityBased: true), Is.Empty, "no intensity entry anywhere");
            Assert.That(result.FormatOccupancy(["P1", "P3"]), Is.Empty, "no member has an entry");
            Assert.That(result.FormatOccupancy(["P1", "P2", "P3"]), Is.EqualTo("|pos3[Phosphorylation on D,info:fraction=1.00(1/1)]|"));
        }

        [Test]
        public void SemicolonsJoinSitesAndPipesJoinEntities()
        {
            var cell = ModificationOccupancyCell.Parse(
                "pos1[A on K,info:fraction=1.00(1/1)];pos5[B on S,info:fraction=0.50(1/2)]|pos9[C on T,info:fraction=0.25(1/4)]");
            Assert.That(cell.Entities.Select(e => e.Count), Is.EqualTo(new[] { 2, 1 }));
            Assert.That(cell.IsTruncated, Is.False);
        }

        [TestCase(null)]
        [TestCase("")]
        [TestCase("   ")]
        public void BlankIsNoSites(string? text)
        {
            var cell = ModificationOccupancyCell.Parse(text);
            Assert.That(cell.Sites, Is.Empty);
            Assert.That(cell.IsTruncated, Is.False);
        }

        /// <summary>MetaMorpheus 1.1.x replaces an over-long cell wholesale. That is not an empty cell.</summary>
        [Test]
        public void TheExcelPlaceholderIsTruncatedNotEmpty()
        {
            var cell = ModificationOccupancyCell.Parse(ModificationOccupancyCell.ExcelTruncationText);
            Assert.That(cell.IsTruncated);
            Assert.That(cell.Sites, Is.Empty);
        }

        /// <summary>mzLib's writer cuts at <see cref="BioPolymerGroupTsvSchema.MaxStringLength"/>, mid-site.
        /// The complete sites before the cut are kept and the cell says it was cut.</summary>
        [Test]
        public void ACutAtTheLengthLimitKeepsTheCompleteSites()
        {
            string one = "pos12[Phosphorylation on S,info:fraction=0.50(1/2)]";
            string full = string.Join(";", Enumerable.Repeat(one, BioPolymerGroupTsvSchema.MaxStringLength / one.Length + 2));
            var cell = ModificationOccupancyCell.Parse(full[..BioPolymerGroupTsvSchema.MaxStringLength]);
            Assert.That(cell.IsTruncated);
            Assert.That(cell.Sites.Count(), Is.EqualTo(BioPolymerGroupTsvSchema.MaxStringLength / (one.Length + 1)));
        }

        /// <summary>The limit is a writer setting the reader cannot know, so a cut is recognised at any
        /// length and at any character of the unfinished site, including inside a bracketed name.</summary>
        [Test]
        public void ACutIsRecognisedWhateverTheLimitWas()
        {
            string done = "pos1[A on K,info:fraction=1.00(1/1)];";
            string last = "pos7[HexNAc(1)Hex(1)[glycan] on S,info:fraction=0.50(1/2)]";
            for (int cut = 1; cut < last.Length; cut++)
            {
                if (last[..cut].EndsWith(']'))
                    continue; // a cut straight after a "]" in the name cannot be told from a finished site
                var cell = ModificationOccupancyCell.Parse(done + last[..cut]);
                Assert.That(cell.IsTruncated, $"cut after {cut} characters");
                Assert.That(cell.Sites.Single().ModificationIdWithMotif, Is.EqualTo("A on K"));
            }
            Assert.That(ModificationOccupancyCell.Parse("pos12[Phospho").IsTruncated, "a cut inside the first site");
        }

        /// <summary>An older mzLib could cut a cell just after a ";". The sites before it are kept, and the cell says it was
        /// cut.</summary>
        [TestCase("A;", new[] { 1 })]
        [TestCase("A|A;A;", new[] { 1, 2 })]
        public void ACutAfterASemicolonKeepsTheSitesBeforeIt(string shape, int[] sitesPerEntity)
        {
            var cell = ModificationOccupancyCell.Parse(shape.Replace("A", "pos3[Phosphorylation on D,info:fraction=0.50(1/2)]"));
            Assert.That(cell.IsTruncated);
            Assert.That(cell.Entities.Select(e => e.Count), Is.EqualTo(sitesPerEntity));
        }

        /// <summary>The cell is the same in a culture that writes a decimal comma, so it can be read back.</summary>
        [Test]
        [SetCulture("de-DE")]
        public void TheCellIsTheSameInAnyCulture()
        {
            var site = new SiteSpecificModificationOccupancy(4, "Phosphorylation on D")
            { ModifiedCount = 1, TotalCount = 3, ModifiedIntensity = 123456.7, TotalIntensity = 123757 };
            string count = site.ToModInfoString(), intensity = site.ToModInfoString(intensityBased: true);
            Assert.That(count, Is.EqualTo("pos3[Phosphorylation on D,info:fraction=0.33(1/3)]"));
            Assert.That(intensity, Is.EqualTo("pos3[Phosphorylation on D,info:fraction=0.9976(123456.7/123757)]"));
            Assert.That(ModificationOccupancyCell.Parse(intensity).Sites.Single().Fraction, Is.EqualTo(0.9976));
        }

        [TestCase("not an occupancy cell")]
        [TestCase("pos3[Oxidation on M,info:occupancy=0.50(1/2)]")]
        [TestCase("pos1[A on K,info:fraction=1.00(1/1)];pos3[Oxidation on M,info:occupancy=0.50(1/2)]")]
        [TestCase("pos1[A on K,info:fraction=1.00(1/1)];pos3[Oxidation on M,info:fraction=0.50(1/2)]x")]
        [TestCase("pos1[A on K,info:fraction=1.00(1/1)];pos3[B on M];pos5[C on S,info:fraction=1.00(1/1)]")]
        [TestCase("pos1[A on K,info:fraction=1.00(1/1)]pos2[B on K,info:fraction=1.00(1/1)]")]
        [TestCase("pos1[A on K,info:fraction=1.00(1/1)];pos2[B on K,info:fraction=1.00(1/1)]pos3[C on K,info:fraction=1.00(1/1)]")]
        [TestCase("pos1[A on K,info:fraction=1.00(1/1)];|pos3[C on K,info:fraction=1.00(1/1)]")]
        public void AnythingElseIsRefusedNotGuessed(string text)
        {
            Assert.Throws<FormatException>(() => ModificationOccupancyCell.Parse(text));
        }
    }
}
