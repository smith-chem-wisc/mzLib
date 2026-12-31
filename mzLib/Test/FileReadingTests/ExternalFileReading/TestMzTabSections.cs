using System;
using System.Diagnostics.CodeAnalysis;
using System.IO;
using System.IO.Compression;
using System.Linq;
using MzLibUtil;
using NUnit.Framework;
using Readers.ExternalResults.IndividualResultRecords;
using Readers.ExternalResults.ResultFiles;

namespace Test.FileReadingTests.ExternalFileReading
{
    /// <summary>
    /// The protein (PRT) and peptide (PEP) sections of mzTab 1.0, read by <see cref="MzTabFile.Proteins"/> and
    /// <see cref="MzTabFile.Peptides"/>. The fixtures are the PSM-section ones (MZTAB_PROVENANCE.md):
    /// <list type="bullet">
    /// <item>OpenMS 3.7's ProteomicsLFQ output: 43 proteins and 43 peptides, abundances by assay and study variable;</item>
    /// <item>MaxQuant 1.6.3.1 (PXD011194): 3 contaminant proteins, its decoy_peptide column on proteins too;</item>
    /// <item>Proteome Discoverer 2.5 (MSV000096151): counts per run, no PEP section;</item>
    /// <item>Mascot 2.3 (jmzTab): a score per run;</item>
    /// <item>PRIDE's converter (jmzTab): 105 proteins and its Decoy_hit column.</item>
    /// </list>
    /// </summary>
    [TestFixture]
    [ExcludeFromCodeCoverage]
    internal class TestMzTabSections
    {
        private const string OpenMs = "OpenMS3.7_ProteomicsLFQ_1_out.mzTab";

        private static string Fixture(string name) =>
            Path.Combine(TestContext.CurrentContext.TestDirectory, "FileReadingTests", "ExternalFileTypes", "MzTab", name);

        private string _outputDirectory;

        [OneTimeSetUp]
        public void OneTimeSetUp()
        {
            _outputDirectory = Path.Combine(TestContext.CurrentContext.TestDirectory, "MzTabSectionTests");
            Directory.CreateDirectory(_outputDirectory);
        }

        [OneTimeTearDown]
        public void OneTimeTearDown()
        {
            if (Directory.Exists(_outputDirectory))
            {
                Directory.Delete(_outputDirectory, true);
            }
        }

        private string Write(string name, string text)
        {
            string path = Path.Combine(_outputDirectory, name);
            File.WriteAllText(path, text);
            return path;
        }

        private const string Metadata = "MTD\tmzTab-version\t1.0.0\nMTD\tmzTab-mode\tSummary\nMTD\tmzTab-type\tQuantification\n";

        [Test]
        public void OpenMsProteinsAreReadInFileOrder()
        {
            var proteins = new MzTabFile(Fixture(OpenMs)).Proteins;

            Assert.That(proteins, Has.Count.EqualTo(43));
            var first = proteins[0];
            Assert.That(first.Accession, Is.EqualTo("tr|A9GPT8|A9GPT8_SORC5"));
            Assert.That(first.Description, Does.StartWith("Putative uncharacterized protein OS=Sorangium cellulosum"));
            Assert.That(first.Database, Is.EqualTo("18Protein_SoCe_Tr_detergents_trace_target_decoy"));
            Assert.That(first.BestSearchEngineScores[1], Is.EqualTo(0.038461538461538));
            Assert.That(first.ProteinCoverage, Is.EqualTo(0.035897435897436));
            Assert.That(first.IsDecoy, Is.False);
            Assert.That(first.OptionalColumns["opt_global_result_type"], Is.EqualTo("protein_details"));
            Assert.That(first.AmbiguityMembers, Is.Empty);
        }

        [Test]
        public void OpenMsProteinAbundancesAreKeyedByAssayAndStudyVariable()
        {
            // OpenMS writes trypsin twice: once among a group's protein_details, without abundances, then as a single_protein
            var trypsins = new MzTabFile(Fixture(OpenMs)).Proteins.Where(p => p.Accession == "P00761|TRYP_PIG").ToList();
            Assert.That(trypsins.Select(p => p.OptionalColumns["opt_global_result_type"]), Is.EqualTo(new[] { "protein_details", "single_protein" }));
            Assert.That(trypsins[0].AbundanceByAssay.Values, Is.All.Null);
            var trypsin = trypsins[1];

            Assert.That(trypsin.AbundanceByAssay, Is.EqualTo(new System.Collections.Generic.Dictionary<int, double?>
                { [1] = 2.0622054e07, [2] = 0.0, [3] = 0.0 }));
            Assert.That(trypsin.AbundanceByStudyVariable[1], Is.EqualTo(2.0622054e07));
            Assert.That(trypsin.AbundanceStdevByStudyVariable.Keys, Is.EquivalentTo(new[] { 1, 2, 3 }));
            Assert.That(trypsin.AbundanceStdevByStudyVariable.Values, Is.All.Null);
            Assert.That(trypsin.AbundanceStdErrorByStudyVariable.Values, Is.All.Null);
            // its cell lists only itself, so it is not ambiguous
            Assert.That(trypsin.AmbiguityMembers, Is.Empty);
        }

        [Test]
        public void OpenMsPeptidesCarryScoresPerRunAbundancesAndPeptidoforms()
        {
            var peptides = new MzTabFile(Fixture(OpenMs)).Peptides;

            Assert.That(peptides, Has.Count.EqualTo(43));
            var first = peptides[0];
            Assert.That(first.BaseSequence, Is.EqualTo("DGDIEAEISR"));
            Assert.That(first.FullSequence, Is.EqualTo("DGDIEAEISR"));
            Assert.That(first.ModificationsResolved, Is.True);
            Assert.That(first.Accession, Is.EqualTo("tr|A9EY18|A9EY18_SORC5"));
            Assert.That(first.Unique, Is.True);
            Assert.That(first.BestSearchEngineScores[1], Is.EqualTo(8.620689655172414e-03));
            Assert.That(first.SearchEngineScoresByRun[(1, 2)], Is.EqualTo(8.620689655172414e-03));
            Assert.That(first.SearchEngineScoresByRun[(1, 1)], Is.Null);
            Assert.That(first.SearchEngineScoresByRun.Keys.Select(k => k.MsRun), Is.EquivalentTo(new[] { 1, 2, 3, 4, 5, 6 }));
            Assert.That(first.RetentionTimeText, Is.EqualTo("1523.368918748952638"));
            Assert.That(first.RetentionTime, Is.EqualTo(1523.368918748952638));
            Assert.That(first.Charge, Is.EqualTo(3));
            Assert.That(first.MassToCharge, Is.EqualTo(368.843772909670918));
            Assert.That(first.SpectraRef, Is.EqualTo("ms_run[2]:spectrum=2311"));
            Assert.That(first.AbundanceByStudyVariable[2], Is.EqualTo(2787.2265625));
            Assert.That(first.AbundanceByStudyVariable[1], Is.Null);
            Assert.That(first.OptionalColumns["opt_global_cv_MS:1002217_decoy_peptide"], Is.EqualTo("0"));

            // This file declares no fixed modification; its carbamidomethyl is a variable one
            // SHCIAEVEK is written three times, once with its carbamidomethyl
            var forms = peptides.Where(p => p.BaseSequence == "SHCIAEVEK").ToList();
            Assert.That(forms.Select(p => p.Modifications), Is.EqualTo(new[] { null, "3-UNIMOD:4", null }));
            var modified = forms[1];
            Assert.That(modified.FullSequence, Is.EqualTo("SHC[Unimod:Carbamidomethyl on C]IAEVEK"));
        }

        [Test]
        public void MaxQuantProteinsUseItsDecoyPeptideColumn()
        {
            var proteins = new MzTabFile(Fixture("MaxQuant1.6.3.1_PXD011194_excerpt.mzTab")).Proteins;

            Assert.That(proteins.Select(p => p.Accession), Is.EqualTo(new[] { "CON__P00761", "CON__P02533", "CON__P02538" }));
            var first = proteins[0];
            Assert.That(first.SearchEngines.Single().Name, Is.EqualTo("Andromeda"));
            Assert.That(first.BestSearchEngineScores[1], Is.EqualTo(114.1956988017));
            Assert.That(first.Modifications, Is.EqualTo("94-CHEMMOD:15.9949146221"));
            Assert.That(first.ProteinCoverage, Is.EqualTo(0.329));
            Assert.That(first.IsDecoy, Is.False);
            Assert.That(new MzTabFile(Fixture("MaxQuant1.6.3.1_PXD011194_excerpt.mzTab")).Peptides, Is.Empty);
        }

        [Test]
        public void CountsAndScoresPerRunAreKeyedByRun()
        {
            var pd = new MzTabFile(Fixture("ProteomeDiscoverer2.5_MSV000096151_excerpt.mzTab")).Proteins.First();
            Assert.That(pd.Accession, Is.EqualTo("M0R019"));
            Assert.That(pd.NumberOfPsmsByRun[1], Is.EqualTo(3));
            Assert.That(pd.Database, Is.EqualTo("contaminants_for_human_database.fasta; uniprot_Human_230605.fasta.fasta"));

            var mascot = new MzTabFile(Fixture("Mascot2.3_jmzTab_small_excerpt.mzTab")).Proteins.First();
            Assert.That(mascot.Accession, Is.EqualTo("L1CAM_HUMAN"));
            Assert.That(mascot.SearchEngineScoresByRun[(1, 1)], Is.EqualTo(53.83));
            Assert.That(mascot.DatabaseVersion, Is.EqualTo("SwissProt_57.15.fasta"));
        }

        [Test]
        public void PrideConverterProteinsReadTheirDecoyHitColumn()
        {
            var proteins = new MzTabFile(Fixture("PrideConverter_jmzTab_PRIDE_Example.mzTab")).Proteins;

            Assert.That(proteins, Has.Count.EqualTo(105));
            Assert.That(proteins.Select(p => p.IsDecoy), Is.All.False);
            Assert.That(proteins[0].OptionalColumns.Keys, Has.Some.EqualTo("opt_global_cv_PRIDE:0000303_Decoy_hit"));
        }

        [Test]
        public void TheSectionsAreReadFromAGzippedFileToo()
        {
            string path = Path.Combine(_outputDirectory, OpenMs + ".gz");
            using (var source = File.OpenRead(Fixture(OpenMs)))
            using (var target = File.Create(path))
            using (var gzip = new GZipStream(target, CompressionLevel.Optimal))
            {
                source.CopyTo(gzip);
            }

            var file = new MzTabFile(path);
            Assert.That(file.Proteins, Has.Count.EqualTo(43));
            Assert.That(file.Peptides, Has.Count.EqualTo(43));
        }

        [Test]
        public void TheSectionsAreReadOncePerPath()
        {
            var file = new MzTabFile(Fixture(OpenMs));
            var proteins = file.Proteins;
            Assert.That(file.Proteins, Is.SameAs(proteins));
            Assert.That(file.Peptides, Is.SameAs(file.Peptides));

            file.FilePath = Fixture("MaxQuant1.6.3.1_PXD011194_excerpt.mzTab");
            Assert.That(file.Proteins, Has.Count.EqualTo(3));
        }

        /// <summary>
        /// Every column the sections define, in one synthetic file. A number with an index too large for an int is left
        /// out; of two columns with the same index, the first is kept.
        /// </summary>
        [Test]
        public void EveryColumnIsReadUnderItsMzTabName()
        {
            string path = Write("every_column.mzTab", Metadata +
                "PRH\taccession\tdescription\ttaxid\tspecies\tdatabase\tdatabase_version\tsearch_engine\treliability\turi\tgo_terms\t" +
                "num_peptides_distinct_ms_run[1]\tnum_peptides_unique_ms_run[1]\tprotein_abundance_assay[1]\tprotein_abundance_assay[01]\t" +
                "protein_abundance_assay[99999999999]\tprotein_abundance_stdev_study_variable[1]\tprotein_abundance_std_error_study_variable[1]\t" +
                "search_engine_score[1]_ms_run[99999999999]\n" +
                "PRT\tREV__P12345\tA decoy\t9606\tHomo sapiens\tdb\t2026_01\t[MS, MS:1001207, Mascot, ]|[MS, MS:1001208, SEQUEST, ]\t2\t" +
                "http://example.org/P12345\tGO:0005737| GO:0005634 |\t4\t2\tNaN\t7\t8\t0.5\t0.25\t9\n" +
                "PRT\tP99999\tA target\tnot-a-number\tnull\tnull\tnull\tnull\tnull\tnull\tnull\tnull\tnull\t1e5\tnull\tnull\tnull\tnull\tnull\n" +
                "PEH\tsequence\taccession\tunique\tmodifications\tretention_time\tretention_time_window\tcharge\tmass_to_charge\turi\treliability\tpeptide_abundance_assay[2]\n" +
                "PEP\tPEPMTIDE\tP99999\t0\t4-UNIMOD:35\t12.5|13.0\t12.0|14.0\t2.0\t450.5\thttp://example.org/pep\t1\t100\n" +
                "PEP\tnull\tP99999\tnull\t4-UNIMOD:35\tnull\tnull\tnull\tnull\tnull\tnull\tnull\n");

            var file = new MzTabFile(path);
            var decoy = file.Proteins[0];
            Assert.That(decoy.IsDecoy, Is.True);
            Assert.That(decoy.Taxid, Is.EqualTo(9606));
            Assert.That(decoy.Species, Is.EqualTo("Homo sapiens"));
            Assert.That(decoy.DatabaseVersion, Is.EqualTo("2026_01"));
            Assert.That(decoy.SearchEngines.Select(s => s.Name), Is.EqualTo(new[] { "Mascot", "SEQUEST" }));
            Assert.That(decoy.Reliability, Is.EqualTo(2));
            Assert.That(decoy.Uri, Is.EqualTo("http://example.org/P12345"));
            Assert.That(decoy.GoTerms, Is.EqualTo(new[] { "GO:0005737", "GO:0005634" }));
            Assert.That(decoy.NumberOfDistinctPeptidesByRun[1], Is.EqualTo(4));
            Assert.That(decoy.NumberOfUniquePeptidesByRun[1], Is.EqualTo(2));
            Assert.That(decoy.AbundanceByAssay.Keys, Is.EqualTo(new[] { 1 }));
            Assert.That(decoy.SearchEngineScoresByRun, Is.Empty);
            Assert.That(decoy.AbundanceByAssay[1], Is.NaN);
            Assert.That(decoy.AbundanceStdevByStudyVariable[1], Is.EqualTo(0.5));
            Assert.That(decoy.AbundanceStdErrorByStudyVariable[1], Is.EqualTo(0.25));

            var target = file.Proteins[1];
            Assert.That(target.IsDecoy, Is.False);
            Assert.That(target.Taxid, Is.Null);
            Assert.That(target.SearchEngines, Is.Empty);
            Assert.That(target.AbundanceByAssay[1], Is.EqualTo(1e5));

            var peptide = file.Peptides[0];
            Assert.That(peptide.Unique, Is.False);
            Assert.That(peptide.FullSequence, Is.EqualTo("PEPM[Unimod:Oxidation on M]TIDE"));
            Assert.That(peptide.RetentionTime, Is.EqualTo(12.5));
            Assert.That(peptide.RetentionTimeWindow, Is.EqualTo("12.0|14.0"));
            Assert.That(peptide.Charge, Is.EqualTo(2));
            Assert.That(peptide.MassToCharge, Is.EqualTo(450.5));
            Assert.That(peptide.Uri, Is.EqualTo("http://example.org/pep"));
            Assert.That(peptide.Reliability, Is.EqualTo(1));
            Assert.That(peptide.AbundanceByAssay[2], Is.EqualTo(100));

            // a peptide row with no sequence is kept, flagged
            var noSequence = file.Peptides[1];
            Assert.That(noSequence.BaseSequence, Is.Empty);
            Assert.That(noSequence.FullSequence, Is.Empty);
            Assert.That(noSequence.ModificationsResolved, Is.False);
            Assert.That(noSequence.UnresolvedModifications.Single().Reason, Is.EqualTo("the row has no sequence"));
            Assert.That(noSequence.Unique, Is.Null);
        }

        [TestCase("1", true)]
        [TestCase("true", true)]
        [TestCase("0", false)]
        [TestCase("null", true)]
        public void TheDecoyColumnDecidesAndAnAccessionPrefixStandsInForANullOne(string cell, bool decoy)
        {
            string path = Write($"decoy_{cell}.mzTab", Metadata +
                "PRH\taccession\topt_global_cv_PRIDE:0000303_decoy_hit\n" +
                $"PRT\tDECOY_P1\t{cell}\n");

            Assert.That(new MzTabFile(path).Proteins.Single().IsDecoy, Is.EqualTo(decoy));
        }

        /// <summary>
        /// The spec puts PRT and PEP before PSM, and every surveyed file does. Reading stops at the PSM header, so a
        /// protein row written after it is not read.
        /// </summary>
        [Test]
        public void ReadingStopsAtThePsmSection()
        {
            string path = Write("after_psm.mzTab", Metadata +
                "PRH\taccession\nPRT\tP1\n" +
                "PSH\tsequence\tPSM_ID\nPSM\tPEPTIDE\t1\n" +
                "PRT\tP2\n");

            Assert.That(new MzTabFile(path).Proteins.Select(p => p.Accession), Is.EqualTo(new[] { "P1" }));
        }

        [Test]
        public void OpenMsGroupsListTheirOtherMembersOnly()
        {
            var proteins = new MzTabFile(Fixture(OpenMs)).Proteins;

            Assert.That(proteins.Count(p => p.AmbiguityMembers.Count > 0), Is.EqualTo(2));
            Assert.That(proteins.Where(p => p.AmbiguityMembers.Contains(p.Accession)), Is.Empty);
        }

        [TestCase("P02919;P02919-2", "P02919-2")]
        [TestCase("P02919, P02919-2,Q1", "P02919-2,Q1")]
        [TestCase("Q1,Q2", "Q1,Q2")]
        [TestCase("P02919", "")]
        [TestCase("null", "")]
        public void AmbiguityMembersAreTheGroupsOtherAccessions(string cell, string expected)
        {
            string path = Write("members.mzTab", Metadata + "PRH\taccession\tambiguity_members\n" + $"PRT\tP02919\t{cell}\n");

            Assert.That(string.Join(",", new MzTabFile(path).Proteins.Single().AmbiguityMembers), Is.EqualTo(expected));
        }

        private const string FixedCarbamidomethyl =
            "MTD\tfixed_mod[1]\t[UNIMOD, UNIMOD:4, Carbamidomethyl, ]\nMTD\tfixed_mod[1]-site\tC\nMTD\tfixed_mod[1]-position\tAnywhere\n";

        private const string FixedProteinNTerminalAcetyl =
            "MTD\tfixed_mod[2]\t[UNIMOD, UNIMOD:1, Acetyl, ]\nMTD\tfixed_mod[2]-site\tN-term\nMTD\tfixed_mod[2]-position\tProtein N-term\n";

        private MzTabPeptide[] PeptidesOf(string declarations, params string[] rows) =>
            new MzTabFile(Write("fixed.mzTab", Metadata + declarations + "PEH\tsequence\tmodifications\n"
                                               + string.Concat(rows.Select(r => $"PEP\t{r}\n")))).Peptides.ToArray();

        /// <summary>The spec's form: PEP rows leave fixed modifications out, so the declared ones are added.</summary>
        [Test]
        public void AFixedModificationNoPeptideRowWritesIsAddedToAll()
        {
            var peptides = PeptidesOf(FixedCarbamidomethyl, "ACDEK\tnull", "ACMC\t3-UNIMOD:35", "PEPTIDE\tnull", "ACDEK\tnull");

            Assert.That(peptides.Select(p => p.ModificationsResolved), Is.All.True);
            Assert.That(peptides.Select(p => p.FullSequence), Is.EqualTo(new[]
            {
                "AC[Unimod:Carbamidomethyl on C]DEK",
                "AC[Unimod:Carbamidomethyl on C]M[Unimod:Oxidation on M]C[Unimod:Carbamidomethyl on C]",
                "PEPTIDE",
                "AC[Unimod:Carbamidomethyl on C]DEK",
            }));
            Assert.That(peptides[0].AllModsOneIsNterminus[3].MonoisotopicMass, Is.EqualTo(57.021464).Within(1e-5));
        }

        /// <summary>
        /// OpenMS's and quantms's form: the rows write their fixed modifications, so one a row does not list is not there.
        /// One of the declarations of quantms's PXD005942-Sample-25 is at the protein's N-terminus, which a PEP row cannot
        /// settle; it must not leave the peptides unresolved.
        /// </summary>
        [TestCase("2-UNIMOD:4")]
        [TestCase("2-CHEMMOD:57.021464")]
        public void WhenAPeptideRowWritesAFixedModificationAllAreTakenAsWritten(string written)
        {
            // the row that writes it comes last, so the rule cannot be decided row by row
            var peptides = PeptidesOf(FixedCarbamidomethyl + FixedProteinNTerminalAcetyl,
                "PEPTIDE\tnull", "MCK\tnull", "AAK\t0-UNIMOD:1", $"ACDEK\t{written}");

            Assert.That(peptides.Select(p => p.ModificationsResolved), Is.All.True);
            Assert.That(peptides.Take(2).Select(p => p.FullSequence), Is.EqualTo(new[] { "PEPTIDE", "MCK" }));
            Assert.That(peptides[2].AllModsOneIsNterminus.Keys, Is.EqualTo(new[] { 1 }));
            Assert.That(peptides[3].FullSequence, Is.EqualTo("AC[Unimod:Carbamidomethyl on C]DEK"));
        }

        /// <summary>A row's variable modification is not taken for a fixed one: another mass at the site, or another site.</summary>
        [TestCase("ACK\t2-UNIMOD:35")]
        [TestCase("AHK\t2-UNIMOD:4")]
        public void AnotherModificationIsNotTakenForTheFixedOne(string row)
        {
            Assert.That(PeptidesOf(FixedCarbamidomethyl, row, "ACDEK\tnull")[1].FullSequence,
                Is.EqualTo("AC[Unimod:Carbamidomethyl on C]DEK"));
        }

        [Test]
        public void AnOmittedFixedModificationThatCannotBePlacedIsReported()
        {
            var peptide = PeptidesOf(FixedCarbamidomethyl + FixedProteinNTerminalAcetyl, "ACDEK\tnull").Single();

            Assert.That(peptide.ModificationsResolved, Is.False);
            Assert.That(peptide.FullSequence, Is.Empty);
            Assert.That(peptide.UnresolvedModifications.Single().Entry, Is.EqualTo("fixed_mod[2]"));
        }

        [TestCase(true)]
        [TestCase(false)]
        public void EachSectionIsReadOnItsOwnInEitherOrder(bool proteinsFirst)
        {
            const string proteins = "PRH\taccession\nPRT\tP1\n";
            const string peptides = "PEH\tsequence\nPEP\tPEPTIDE\n";
            var file = new MzTabFile(Write("ordered.mzTab", Metadata + proteins + peptides));
            if (proteinsFirst)
            {
                Assert.That(file.Proteins.Single().Accession, Is.EqualTo("P1"));
            }

            Assert.That(file.Peptides.Single().BaseSequence, Is.EqualTo("PEPTIDE"));
            Assert.That(file.Proteins.Single().Accession, Is.EqualTo("P1"));

            file.FilePath = Write("reversed.mzTab", Metadata + peptides.Replace("PEPTIDE", "OTHER") + proteins.Replace("P1", "P2"));
            Assert.That(file.Peptides.Single().BaseSequence, Is.EqualTo("OTHER"));
            Assert.That(file.Proteins.Single().Accession, Is.EqualTo("P2"));
        }

        [Test]
        public void ReadingTheProteinsStopsAtThePeptideSection()
        {
            string path = Write("stops.mzTab", Metadata + "PRH\taccession\nPRT\tP1\nPEH\tsequence\nPEP\tPEPTIDE\nPRT\tP2\n");

            Assert.That(new MzTabFile(path).Proteins.Select(p => p.Accession), Is.EqualTo(new[] { "P1" }));
        }

        [TestCase("PRT", "PRH", 4)]
        [TestCase("PEP", "PEH", 5)]
        public void ARowBeforeItsHeaderThrowsMzLibExceptionNamingTheLine(string row, string header, int line)
        {
            // a comment line before the PEP row, so the line number counts it
            string body = row == "PEP" ? "COM\tnote\nPEP\tPEPTIDE\n" : "PRT\tP1\n";
            string path = Write($"before_{header}.mzTab", Metadata + body);

            var e = Assert.Throws<MzLibException>(() => _ = new MzTabFile(path).Proteins);
            Assert.That(e!.Message, Does.Contain($"a {row} row comes before the {header} header").And.Contain(path)
                .And.Contain($"line {line}"));
        }

        [TestCase("MTD\tmzTab-version\t2.0.0-M\n", "mzTab-M")]
        [TestCase("MTD\tmzTab-mode\tSummary\n", "no mzTab-version")]
        public void ARefusedVersionIsRefusedHereToo(string metadata, string message)
        {
            string path = Write($"refused_{message.Length}.mzTab", metadata);

            Assert.That(Assert.Throws<MzLibException>(() => _ = new MzTabFile(path).Peptides)!.Message, Does.Contain(message));
        }

        [Test]
        public void AFileWithNoSectionsHasNoProteinsOrPeptides()
        {
            string path = Write("metadata_only.mzTab", Metadata);

            var file = new MzTabFile(path);
            Assert.That(file.Proteins, Is.Empty);
            Assert.That(file.Peptides, Is.Empty);
        }

        [Test]
        public void AMissingFileThrowsFileNotFound()
        {
            var file = new MzTabFile(Fixture("no_such_file.mzTab"));
            Assert.Throws<FileNotFoundException>(() => _ = file.Proteins);
        }
    }
}
