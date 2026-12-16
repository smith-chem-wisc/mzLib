using NUnit.Framework;
using Omics.Modifications;
using Proteomics;
using System;
using System.Collections.Generic;
using System.IO;
using System.Linq;
using UsefulProteomicsDatabases;

namespace Test.DatabaseTests
{
    [TestFixture]
    [System.Diagnostics.CodeAnalysis.ExcludeFromCodeCoverage]
    public class ProteinDbLoaderTests
    {
        [Test]
        public void SanitizeAminoAcidSequence_ValidSequence_ReturnsUnchanged()
        {
            string input = "ACDEFGHIKLMNPQRSTVWY";
            string result = ProteinDbLoader.SanitizeAminoAcidSequence(input, 'X');
            Assert.That(result, Is.EqualTo(input));
        }

        [Test]
        public void SanitizeAminoAcidSequence_SequenceWithUnicode_ReplacesWithX()
        {
            string input = "ACD\u03A9EFG"; // \u03A9 is Greek Omega
            string expected = "ACDXEFG";
            string result = ProteinDbLoader.SanitizeAminoAcidSequence(input, 'X');
            Assert.That(result, Is.EqualTo(expected));
        }

        [Test]
        public void SanitizeAminoAcidSequence_SequenceWithInvalidCharacters_ReplacesWithX()
        {
            string input = "ACD*EFG#HIK";
            string expected = "ACDXEFGXHIK";
            string result = ProteinDbLoader.SanitizeAminoAcidSequence(input, 'X');
            Assert.That(result, Is.EqualTo(expected));
        }

        [Test]
        public void SanitizeAminoAcidSequence_SequenceWithWhitespace_ReplacesWithX()
        {
            string input = "ACD EFG\tHIK";
            string expected = "ACDXEFGXHIK";
            string result = ProteinDbLoader.SanitizeAminoAcidSequence(input, 'X');
            Assert.That(result, Is.EqualTo(expected));
        }

        [Test]
        public void SanitizeAminoAcidSequence_EmptyString_ReturnsEmpty()
        {
            string input = "";
            string result = ProteinDbLoader.SanitizeAminoAcidSequence(input, 'X');
            Assert.That(result, Is.EqualTo(""));
        }

        [Test]
        public void SanitizeAminoAcidSequence_AllInvalidCharacters_ReplacesAllWithX()
        {
            string input = "!@#$%^&*()";
            string expected = new string('X', input.Length);
            string result = ProteinDbLoader.SanitizeAminoAcidSequence(input, 'X');
            Assert.That(result, Is.EqualTo(expected));
        }

        [Test]
        public void SanitizeAminoAcidSequence_NullInput_ThrowsArgumentNullException()
        {
            Assert.Throws<ArgumentNullException>(() =>
            {
                ProteinDbLoader.SanitizeAminoAcidSequence(null, 'X');
            });
        }

        [Test]
        public void SanitizeAminoAcidSequence_ValidAndInvalidMix_ReplacesOnlyInvalid()
        {
            string input = "ACD*EFGZ";
            // Assuming Z is not a valid residue
            string expected = "ACDXEFGX";
            string result = ProteinDbLoader.SanitizeAminoAcidSequence(input, 'X');
            Assert.That(result, Is.EqualTo(expected));
        }

        [Test]
        public void SanitizeAminoAcidSequence_ValidSequenceWithLowercase_ReplacesLowercaseWithX()
        {
            string input = "ACDefgHIK";
            string expected = "ACDXXXHIK";
            string result = ProteinDbLoader.SanitizeAminoAcidSequence(input, 'X');
            Assert.That(result, Is.EqualTo(expected));
        }

        [Test]
        public void SanitizeAminoAcidSequence_CountsEachReplacement()
        {
            var replacements = new Dictionary<string, int>();
            string result = ProteinDbLoader.SanitizeAminoAcidSequence("AC*D**EzK\u03A9\u03A9GX", 'X', replacements);

            Assert.That(result, Is.EqualTo("ACXDXXEXKXGX"));
            Assert.That(replacements, Is.EquivalentTo(new Dictionary<string, int>
            {
                { "*", 3 },
                { "z", 1 },
                { "\u03A9\u03A9", 1 }, // a non-ASCII run is replaced as one character
            }));
        }

        [Test]
        public void SanitizeAminoAcidSequence_ReplacementCharacterIsNotCounted()
        {
            var replacements = new Dictionary<string, int>();
            string result = ProteinDbLoader.SanitizeAminoAcidSequence("PEPXTIDEX", 'X', replacements);

            Assert.That(result, Is.EqualTo("PEPXTIDEX"));
            Assert.That(replacements, Is.Empty);
        }

        [Test]
        public void LoadProteinFasta_WarnsOnceAboutUnrecognizedResidues()
        {
            string path = WriteTempFile("unrecognizedResidues.fasta",
                ">sp|P00001|ONE_HUMAN One\nPEP*TIDE*K\n" +
                ">sp|P00002|TWO_HUMAN Two\nPEPTIDEK\n" +
                ">sp|P00003|THR_HUMAN Three\nPEP#TIDEK\n");
            try
            {
                var proteins = ProteinDbLoader.LoadProteinFasta(path, true, DecoyType.None, false, out var errors, ProteinDbLoader.UniprotAccessionRegex);

                Assert.That(proteins.Single(p => p.Accession == "P00001").BaseSequence, Is.EqualTo("PEPXTIDEXK"));
                var warning = errors.Single(e => e.StartsWith(ProteinDbLoader.UnrecognizedResidueWarningPrefix));
                Assert.That(warning, Does.Contain("2 sequences"));
                Assert.That(warning, Does.Contain("'*' (2), '#' (1)"));
                Assert.That(warning, Does.Contain("First affected entries: P00001, P00003."));
            }
            finally
            {
                File.Delete(path);
            }
        }

        [Test]
        public void LoadProteinFasta_CleanDatabaseHasNoUnrecognizedResidueWarning()
        {
            string path = WriteTempFile("recognizedResidues.fasta", ">sp|P00001|ONE_HUMAN One\nPEPXTIDEK\n");
            try
            {
                ProteinDbLoader.LoadProteinFasta(path, true, DecoyType.None, false, out var errors, ProteinDbLoader.UniprotAccessionRegex);
                Assert.That(errors, Is.Empty);
            }
            finally
            {
                File.Delete(path);
            }
        }

        [Test]
        public void LoadProteinXml_ReportsUnrecognizedResidues()
        {
            string path = Path.Combine(TestContext.CurrentContext.TestDirectory, "DatabaseTests", "unrecognizedResidues.xml");
            // Protein cannot be built from the bad sequence, so swap it in after writing.
            ProteinDbWriter.WriteXmlDatabase(new Dictionary<string, HashSet<Tuple<int, Modification>>>(),
                new List<Protein> { new Protein("PEPAAAAK", "P00001"), new Protein("PEPTIDEK", "P00002") }, path);
            File.WriteAllText(path, File.ReadAllText(path).Replace("PEPAAAAK", "PEP\u00E9TIDEK"));
            try
            {
                var proteins = ProteinDbLoader.LoadProteinXML(path, true, DecoyType.None, new List<Modification>(), false,
                    new List<string>(), out _, out List<string> errors);

                Assert.That(proteins.Single(p => p.Accession == "P00001").BaseSequence, Is.EqualTo("PEPXTIDEK"));
                Assert.That(errors.Single(), Does.StartWith(ProteinDbLoader.UnrecognizedResidueWarningPrefix + " 1 sequence contained"));
                Assert.That(errors.Single(), Does.Contain("'\u00E9' (U+00E9) (1)"));
            }
            finally
            {
                File.Delete(path);
            }
        }

        private static string WriteTempFile(string fileName, string contents)
        {
            string path = Path.Combine(TestContext.CurrentContext.TestDirectory, "DatabaseTests", fileName);
            File.WriteAllText(path, contents);
            return path;
        }
    }
}
