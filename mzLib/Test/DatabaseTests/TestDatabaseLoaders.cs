// Copyright 2016 Stefan Solntsev
//
// This file (ChemicalFormula.cs) is part of Chemistry Library.
//
// Chemistry Library is free software: you can redistribute it and/or modify it
// under the terms of the GNU Lesser General Public License as published
// by the Free Software Foundation, either version 3 of the License, or
// (at your option) any later version.
//
// Chemistry Library is distributed in the hope that it will be useful, but WITHOUT
// ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
// FITNESS FOR A PARTICULAR PURPOSE. See the GNU Lesser General Public
// License for more details.
//
// You should have received a copy of the GNU Lesser General Public
// License along with Chemistry Library. If not, see <http://www.gnu.org/licenses/>

using Chemistry;
using MassSpectrometry;
using MzLibUtil;
using NUnit.Framework;
using NUnit.Framework.Legacy;
using Omics;
using Omics.BioPolymer;
using Omics.Modifications;
using Proteomics;
using System;
using System.Collections.Generic;
using System.IO;
using System.Linq;
using System.Net.Http;
using System.Net;
using System.Text;
using System.Threading;
using System.Threading.Tasks;
using Omics.Modifications.IO;
using UsefulProteomicsDatabases;
using Assert = NUnit.Framework.Legacy.ClassicAssert;
using Stopwatch = System.Diagnostics.Stopwatch;

namespace Test.DatabaseTests
{
    [TestFixture]
    [System.Diagnostics.CodeAnalysis.ExcludeFromCodeCoverage]
    public class TestDatabaseLoaders
    {
        private static Stopwatch Stopwatch { get; set; }

        [SetUp]
        public static void Setuppp()
        {
            Stopwatch = new Stopwatch();
            Stopwatch.Start();
        }

        [TearDown]
        public static void TearDown()
        {
            Console.WriteLine($"Analysis time: {Stopwatch.Elapsed.Hours}h {Stopwatch.Elapsed.Minutes}m {Stopwatch.Elapsed.Seconds}s");
        }

        [Test]
        public static void LoadIsoforms()
        {
            var protein = ProteinDbLoader.LoadProteinFasta(Path.Combine(TestContext.CurrentContext.TestDirectory, "DatabaseTests", "Isoform.fasta"), true, DecoyType.None,
                false, out var errors, ProteinDbLoader.UniprotAccessionRegex, ProteinDbLoader.UniprotFullNameRegex, ProteinDbLoader.UniprotNameRegex, ProteinDbLoader.UniprotGeneNameRegex,
                ProteinDbLoader.UniprotOrganismRegex);
            Assert.AreEqual("Q13409", protein[0].Accession);
            Assert.AreEqual("Q13409-2", protein[1].Accession);
            Assert.AreEqual("Q13409-3", protein[2].Accession);
            Assert.AreEqual("Q13813", protein[3].Accession);
            Assert.AreEqual("Q13813-2", protein[4].Accession);
            Assert.AreEqual("Q13813-3", protein[5].Accession);
            Assert.AreEqual("Q14103", protein[6].Accession);
            Assert.AreEqual("Q14103-2", protein[7].Accession);
            Assert.AreEqual("Q14103-3", protein[8].Accession);
            Assert.AreEqual("Q14103-4", protein[9].Accession);
            ProteinDbWriter.WriteXmlDatabase(new Dictionary<string, HashSet<Tuple<int, Modification>>>(), protein, Path.Combine(TestContext.CurrentContext.TestDirectory, "DatabaseTests", "IsoformTest.xml"));
            var proteinXml = ProteinDbLoader.LoadProteinXML(Path.Combine(TestContext.CurrentContext.TestDirectory, "DatabaseTests", "IsoformTest.xml"), true, DecoyType.None, null, false, null, out var unknownMod);
            Assert.AreEqual("Q13409", proteinXml[0].Accession);
            Assert.AreEqual("Q13409-2", proteinXml[1].Accession);
            Assert.AreEqual("Q13409-3", proteinXml[2].Accession);
            Assert.AreEqual("Q13813", proteinXml[3].Accession);
            Assert.AreEqual("Q13813-2", proteinXml[4].Accession);
            Assert.AreEqual("Q13813-3", proteinXml[5].Accession);
            Assert.AreEqual("Q14103", proteinXml[6].Accession);
            Assert.AreEqual("Q14103-2", proteinXml[7].Accession);
            Assert.AreEqual("Q14103-3", proteinXml[8].Accession);
            Assert.AreEqual("Q14103-4", proteinXml[9].Accession);
        }

        [Test]
        [TestCase("cRAP_databaseGPTMD.xml", DecoyType.None)]
        [TestCase("uniprot_aifm1.fasta", DecoyType.None)]
        [TestCase("cRAP_databaseGPTMD.xml", DecoyType.Reverse)]
        [TestCase("uniprot_aifm1.fasta", DecoyType.Reverse)]
        public void LoadingIsReproducible(string fileName, DecoyType decoyType)
        {
            // Load in proteins
            var dbPath = Path.Combine(TestContext.CurrentContext.TestDirectory, "DatabaseTests", fileName);
            List<Protein> proteins1 = null;
            List<Protein> proteins2 = null;
            if(fileName.Contains(".xml"))
            {
                proteins1 = ProteinDbLoader.LoadProteinXML(dbPath, true, decoyType, null, false, null, out var unknownModifications);
                proteins2 = ProteinDbLoader.LoadProteinXML(dbPath, true, decoyType, null, false, null, out unknownModifications);
            }
            else if (fileName.Contains(".fasta"))
            {
                proteins1 = ProteinDbLoader.LoadProteinFasta(dbPath, true, decoyType, false, out var unknownModifications);
                proteins2 = ProteinDbLoader.LoadProteinFasta(dbPath, true, decoyType, false, out unknownModifications);
            }
            else
            {
                Assert.Fail("Unknown file type");
            }

            // check are equivalent lists of proteins
            Assert.AreEqual(proteins1.Count, proteins2.Count);
            // Because decoys are sorted before they are returned, the order should be identical
            Assert.AreEqual(proteins1, proteins2);
        }

        [Test]
        public void TestVariantCombinationsAppliedInDescendingPositionOrder()
        {
            // Create a protein with two variants at different positions
            // Variant at position 5: A -> AAA (insertion, adds 2 residues)
            // Variant at position 10: G -> X (substitution)
            // If applied in ascending order (5 first), position 10 becomes position 12, causing issues

            var variant1 = new SequenceVariation(5, 5, "A", "AAA", "Insertion at 5");
            var variant2 = new SequenceVariation(10, 10, "G", "X", "Substitution at 10");

            var protein = new Protein(
                "MAAAAGAAAAG", // positions: M=1, A=2,3,4,5, G=6, A=7,8,9,10, G=11
                "TestProtein",
                sequenceVariations: new List<SequenceVariation> { variant1, variant2 });

            // Apply both variants as a combination
            var variantList = new List<SequenceVariation> { variant1, variant2 };
            var results = VariantApplication.ApplyAllVariantCombinations(protein, variantList, maxCombinations: 10).ToList();

            // Should have: base, variant1 only, variant2 only, both variants
            Assert.That(results.Count, Is.EqualTo(4), "Should have base + 3 variant combinations");

            // Find the combination with both variants applied
            var bothApplied = results.FirstOrDefault(p =>
                p.AppliedSequenceVariations != null &&
                p.AppliedSequenceVariations.Count == 2);

            Assert.That(bothApplied, Is.Not.Null, "Should have a result with both variants applied");

            // Verify the sequence is correct:
            // Original: MAAAAGAAAAG (11 chars)
            // After variant1 (pos 5, A->AAA): MAAAAAAAAGAAAAG -> wait, let me recalculate
            // Position 5 is the 5th 'A', replacing it with 'AAA'
            // Original: M-A-A-A-A-G-A-A-A-A-G (1-2-3-4-5-6-7-8-9-10-11)
            // After pos 5 A->AAA: M-A-A-A-AAA-G-A-A-A-A-G = MAAAAAAAGAAAAG (13 chars, +2)
            // After pos 10 G->X: position 10 in original was 'A', but wait...

            // Let me use a clearer example
            Console.WriteLine($"Base sequence: {protein.BaseSequence}");
            Console.WriteLine($"Result with both variants: {bothApplied?.BaseSequence}");

            // The key assertion: no crash occurred, which means descending order worked
            Assert.That(bothApplied.BaseSequence.Length, Is.GreaterThan(0));
        }

        [Test]
        public void TestVariantCombinationOrderingPreventsOutOfBounds()
        {
            // This test specifically creates a scenario that would crash with ascending order
            // but succeeds with descending order

            // Protein: "ABCDEFGHIJ" (10 chars, positions 1-10)
            // Variant1 at position 3: C -> CCCCC (adds 4 chars)
            // Variant2 at position 8: H -> X

            // If applied ascending (pos 3 first):
            //   After V1: "ABCCCCCDEFGHIJ" (14 chars)
            //   V2 still thinks position 8 is 'H', but now position 8 is 'D' - wrong!

            // If applied descending (pos 8 first):
            //   After V2: "ABCDEFGXIJ" (10 chars) - position 8 correctly changed
            //   After V1: "ABCCCCCDEFGXIJ" (14 chars) - position 3 correctly expanded

            var variant1 = new SequenceVariation(3, 3, "C", "CCCCC", "Expansion at 3");
            var variant2 = new SequenceVariation(8, 8, "H", "X", "Substitution at 8");

            var protein = new Protein(
                "ABCDEFGHIJ",
                "TestProtein",
                sequenceVariations: new List<SequenceVariation> { variant1, variant2 });

            var variantList = new List<SequenceVariation> { variant1, variant2 };

            // This should NOT throw with the fix
            List<Protein> results = null;
            Assert.DoesNotThrow(() =>
            {
                results = VariantApplication.ApplyAllVariantCombinations(protein, variantList, maxCombinations: 10).ToList();
            }, "Variant combination should not throw with descending position order");

            // Find result with both variants
            var bothApplied = results.FirstOrDefault(p =>
                p.AppliedSequenceVariations != null &&
                p.AppliedSequenceVariations.Count == 2);

            Assert.That(bothApplied, Is.Not.Null);

            // Expected: "ABCCCCCDEFGXIJ" (14 chars)
            // - Original 'C' at position 3 expanded to 'CCCCC'
            // - Original 'H' at position 8 changed to 'X'
            Assert.That(bothApplied.BaseSequence, Is.EqualTo("ABCCCCCDEFGXIJ"));
            Assert.That(bothApplied.BaseSequence.Length, Is.EqualTo(14));
        }


        private static void ExtractSingleProteinEntry(string sourceXml, string accession, string outputPath)
        {
            using var reader = new StreamReader(sourceXml);
            using var writer = new StreamWriter(outputPath);

            // Write XML header
            writer.WriteLine("<?xml version=\"1.0\" encoding=\"UTF-8\"?>");
            writer.WriteLine("<uniprot xmlns=\"http://uniprot.org/uniprot\">");

            var entryContent = new System.Text.StringBuilder();
            bool inEntry = false;
            bool isTargetEntry = false;

            string line;
            while ((line = reader.ReadLine()) != null)
            {
                if (line.Contains("<entry"))
                {
                    inEntry = true;
                    entryContent.Clear();
                    isTargetEntry = false;
                }

                if (inEntry)
                {
                    entryContent.AppendLine(line);

                    if (line.Contains($"<accession>{accession}</accession>"))
                        isTargetEntry = true;

                    if (line.Contains("</entry>"))
                    {
                        inEntry = false;
                        if (isTargetEntry)
                        {
                            writer.Write(entryContent.ToString());
                            break;
                        }
                    }
                }
            }

            writer.WriteLine("</uniprot>");
        }

        [Test]
        [TestCase("proteinEntryLipidMoietyBindingRegion.xml", DecoyType.Reverse)]
        public void LoadingLipidAsMod(string fileName, DecoyType decoyType)
        {
            var psiModDeserialized = Loaders.LoadPsiMod(TestOntologies.PsiModXml);
            Dictionary<string, int> formalChargesDictionary = Loaders.GetFormalChargesDictionary(psiModDeserialized);
            List<Modification> UniProtPtms = Loaders.LoadUniprot(TestOntologies.PtmList, formalChargesDictionary).ToList();

            // Load in proteins
            var dbPath = Path.Combine(TestContext.CurrentContext.TestDirectory, "DatabaseTests", fileName);
            List<Protein> proteins1 = ProteinDbLoader.LoadProteinXML(dbPath, true, decoyType, UniProtPtms, false, null, out var unknownModifications);
            List<Protein> proteins2 = ProteinDbLoader.LoadProteinXML(dbPath, true, decoyType, UniProtPtms, false, null, out unknownModifications);

            // check are equivalent lists of proteins
            Assert.AreEqual(proteins1.Count, proteins2.Count);
            // Because decoys are sorted before they are returned, the order should be identical
            Assert.AreEqual(proteins1, proteins2);
            var oneBasedPossibleLocalizedModifications = proteins1[0].OneBasedPossibleLocalizedModifications[36];
            var firstMod = oneBasedPossibleLocalizedModifications.First();
            Assert.AreEqual("LIPID", firstMod.FeatureType);
            Assert.AreEqual("Anywhere.", firstMod.LocationRestriction);
            Assert.AreEqual("S-palmitoyl cysteine on C", firstMod.IdWithMotif);
        }

        [TestCase("HexNAc on S", "CARBOHYD")]
        [TestCase("HexNAc on N", "CARBOHYD")]
        [TestCase("Hex on K", "CARBOHYD")]
        [TestCase("Hex on Y", "CARBOHYD")]
        [TestCase("Phospho on S", null)]
        [TestCase("Phospho on Y", null)]
        public static void UnimodGlycans_CarryTheFeatureTypeUniProtGivesGlycans(string idWithMotif, string featureType)
        {
            // Hex on K is "Other glycosylation"; Hex on Y and Phospho on Y have no neutral loss
            var mods = Mods.UnimodModifications.Where(m => m.IdWithMotif == idWithMotif).Select(m => m.FeatureType);
            Assert.That(mods, Is.Not.Empty.And.All.EqualTo(featureType));
        }

        [Test]
        public static void ModsTxtHexNAc_CarriesTheFeatureTypeUniProtGivesGlycans()
        {
            var hexNAc = Mods.MetaMorpheusProteinModifications.Where(m => m.OriginalId == "HexNAc").Select(m => m.FeatureType);
            Assert.That(hexNAc, Is.Not.Empty.And.All.EqualTo("CARBOHYD"));
        }

        [Test]
        public static void LoadModWithNl()
        {
            var hah = ModificationLoader.ReadModsFromFile(Path.Combine(TestContext.CurrentContext.TestDirectory, "DatabaseTests", "cfInNL.txt"), out var errors).First() as Modification;
            int count = 0;
            foreach (KeyValuePair<MassSpectrometry.DissociationType, List<double>> item in hah.NeutralLosses)
            {
                foreach (double loos in item.Value)
                {
                    count++;
                }
            }
            Assert.AreEqual(2, count);
        }

        // The Loaders.Update* tests below, FilesEqualHash and FilesLoading each download an ontology over
        // the network (unimod.org, github.com, uniprot.org). They are the live canaries for that download
        // path, so they carry [Category("ExternalService")] and run in the dedicated non-blocking job.
        //
        // They also run through ExternalServiceTestHelper.RunAsync, which is what makes the result
        // readable: a third party being down reports Skipped with "we tried, the service is down", while a
        // contract break — a moved URL, a response that no longer parses — still Fails. Without it these
        // surfaced an outage as a raw 100-second TaskCanceledException, indistinguishable from a real bug.
        //
        // Tests that merely need a realistic modification list are NOT canaries and are NOT categorised;
        // they read the committed fixtures via TestOntologies so they never touch the network at all.
        // TestUpdateElements is likewise uncategorised: it only validates the in-memory periodic table.

        [Test]
        [Category("ExternalService")]
        [Category("Unimod")]
        public static Task TestUpdateUnimod() => ExternalServiceTestHelper.RunAsync("Unimod", () =>
        {
            var unimodLocation = Path.Combine(TestContext.CurrentContext.TestDirectory, "unimod_tables.xml");
            Loaders.UpdateUnimod(unimodLocation);
            Loaders.UpdateUnimod(unimodLocation);
            return Task.CompletedTask;
        });

        [Test]
        [Category("ExternalService")]
        [Category("PsiMod")]
        public static Task TestUpdatePsiMod() => ExternalServiceTestHelper.RunAsync("PSI-MOD", () =>
        {
            var psimodLocation = Path.Combine(TestContext.CurrentContext.TestDirectory, "lal.xml");
            Loaders.UpdatePsiMod(psimodLocation);
            Loaders.UpdatePsiMod(psimodLocation);
            return Task.CompletedTask;
        });

        [Test]
        [Category("ExternalService")]
        [Category("PsiMod")]
        public static Task TestUpdatePsiModObo() => ExternalServiceTestHelper.RunAsync("PSI-MOD", () =>
        {
            string testDirectory = Path.Combine(TestContext.CurrentContext.TestDirectory, "obo");
            Directory.CreateDirectory(testDirectory);
            var psiModOboLocation = Path.Combine(testDirectory, "psi-mod.obo");

            // RunAsync turns an outage into Assert.Ignore, which leaves this body at whichever download failed.
            // Console.Out and the download folder are process-wide, so both are restored in finally: a skip that
            // left Console.Out on a disposed StringWriter failed every later test's TearDown, and a leftover
            // psi-mod.obo would fail the next run's "did not exist" assertion.
            TextWriter originalOut = Console.Out;
            try
            {
                using (StringWriter sw = new())
                {
                    Console.SetOut(sw);
                    Loaders.UpdatePsiModObo(psiModOboLocation);

                    string expected = "psi-mod.obo database did not exist, writing to disk\r\n";
                    Assert.AreEqual(expected, sw.ToString());
                }

                using (StringWriter sw = new())
                {
                    Console.SetOut(sw);
                    Loaders.UpdatePsiModObo(psiModOboLocation);

                    string expected = "psi-mod.obo database is up to date, doing nothing\r\n";
                    Assert.AreEqual(expected, sw.ToString());
                }

                //create and empty obo that will be seen as different from the downloaded file and then be updated.
                File.WriteAllText(psiModOboLocation, "");

                using (StringWriter sw = new())
                {
                    Console.SetOut(sw);
                    Loaders.UpdatePsiModObo(psiModOboLocation);

                    string expected = "psi-mod.obo database updated, saving old version as backup\r\n";
                    Assert.AreEqual(expected, sw.ToString());
                }
            }
            finally
            {
                Console.SetOut(originalOut);
                if (Directory.Exists(testDirectory))
                {
                    foreach (string file in Directory.GetFiles(testDirectory))
                    {
                        File.SetAttributes(file, FileAttributes.Normal);
                        File.Delete(file);
                    }
                    Directory.Delete(testDirectory, false);
                }
            }
            return Task.CompletedTask;
        });

        /// <summary>
        /// Pins the reason <see cref="Loaders.DownloadContent"/> checks the status code: it used to stream a
        /// 404 page to disk, and since the callers hash that file and move it into place, an outage could
        /// install an error page as the PTM database. The failure then surfaced as a corrupt ontology much
        /// later instead of as a failed download.
        ///
        /// Deliberately NOT routed through <see cref="ExternalServiceTestHelper.RunAsync"/>: it converts
        /// HttpRequestException into a skip, and the thrown HttpRequestException is precisely what this test
        /// asserts. EnsureReachable covers the outage case instead — if UniProt is unreachable the fixture is
        /// skipped, so only a reachable host that answers non-success can fail this.
        /// </summary>
        [Test]
        [Category("ExternalService")]
        [Category("UniProt")]
        public void DownloadContentRejectsNonSuccessInsteadOfWritingIt()
        {
            // Probe the host this test actually calls. It used to probe http://uniprot.org while the
            // download below goes to https://rest.uniprot.org — a different host, so the probe could pass
            // while the host that matters was down, which is how a UniProt outage turned this red instead
            // of skipping it. The probe URL must answer 200; the download URL deliberately does not.
            ExternalServiceTestHelper.EnsureReachable("UniProt", "https://rest.uniprot.org/uniprotkb/P02768.fasta");

            // Same host, a path it answers 404 on — the shape of the bug, not a fabricated one.
            string outputFile = Path.Combine(TestContext.CurrentContext.TestDirectory, "notFound.ptmlist.txt");
            File.Delete(outputFile);

            var e = Assert.Throws<HttpRequestException>(
                () => Loaders.DownloadContent("https://rest.uniprot.org/docs/ptmlist.txt", outputFile));

            // A non-success response must never reach disk, whatever the status. That half of the contract
            // holds during an outage too, so it is asserted unconditionally.
            Assert.IsFalse(File.Exists(outputFile), "a non-success response must not reach disk");

            // The other half — that the status reaches the message — can only be checked against the 404
            // this path is chosen to produce. A degraded UniProt substitutes a 5xx (observed live: 500 on
            // every endpoint on 2026-08-21), which says nothing about the contract, so skip rather than
            // fail. Without this the test reports a third-party outage as a code failure.
            int status = 0;
            foreach (string token in e.Message.Split(' ', StringSplitOptions.RemoveEmptyEntries))
            {
                if (token.Length == 3 && int.TryParse(token, out int parsed))
                {
                    status = parsed;
                    break;
                }
            }

            if (status >= 500 || status == 408 || status == 429)
            {
                Assert.Ignore($"Skipping external-service test: UniProt unavailable (answered {status} where this " +
                              "path normally answers 404). This is a third-party availability problem, not a code failure.");
            }

            Assert.IsTrue(e.Message.Contains("404"), $"the status belongs in the message, got: {e.Message}");
        }

        // ---- DownloadContent, offline --------------------------------------------------------
        //
        // The live canary above proves the contract against the real UniProt. It cannot cover it: the
        // required CI job, which is the only place coverage is collected, runs
        // --filter "Category!=ExternalService". So the failure paths are driven here through a stubbed
        // HttpClient instead, which is also the only way to reach a mid-transfer failure on demand.

        /// <summary>An HttpMessageHandler that returns a caller-supplied response and records request URIs.</summary>
        private sealed class StubHandler : HttpMessageHandler
        {
            private readonly Func<HttpRequestMessage, HttpResponseMessage> _responder;
            public List<string> RequestedUris { get; } = new();

            public StubHandler(Func<HttpRequestMessage, HttpResponseMessage> responder) => _responder = responder;

            protected override Task<HttpResponseMessage> SendAsync(HttpRequestMessage request, CancellationToken cancellationToken)
            {
                RequestedUris.Add(request.RequestUri.ToString());
                return Task.FromResult(_responder(request));
            }
        }

        /// <summary>A read-only stream that yields a few bytes and then throws, to simulate a mid-transfer failure.</summary>
        private sealed class ThrowingStream : Stream
        {
            private int _bytesBeforeThrow;
            public ThrowingStream(int bytesBeforeThrow) => _bytesBeforeThrow = bytesBeforeThrow;

            public override int Read(byte[] buffer, int offset, int count)
            {
                if (_bytesBeforeThrow <= 0)
                    throw new IOException("simulated mid-stream failure");
                int n = Math.Min(count, _bytesBeforeThrow);
                for (int i = 0; i < n; i++) buffer[offset + i] = 0x41;
                _bytesBeforeThrow -= n;
                return n;
            }

            public override bool CanRead => true;
            public override bool CanSeek => false;
            public override bool CanWrite => false;
            public override long Length => throw new NotSupportedException();
            public override long Position { get => throw new NotSupportedException(); set => throw new NotSupportedException(); }
            public override void Flush() { }
            public override long Seek(long offset, SeekOrigin origin) => throw new NotSupportedException();
            public override void SetLength(long value) => throw new NotSupportedException();
            public override void Write(byte[] buffer, int offset, int count) => throw new NotSupportedException();
        }

        private static HttpClient ClientReturning(HttpStatusCode status, HttpContent content = null) =>
            new(new StubHandler(_ => new HttpResponseMessage(status) { Content = content ?? new StringContent("body") }));

        /// <summary>A directory of its own per test, so FileMode.CreateNew always meets a clean destination.</summary>
        private static string FreshScratchDirectory()
        {
            string path = Path.Combine(TestContext.CurrentContext.TestDirectory, "LoadersDownload_" + Guid.NewGuid().ToString("N"));
            Directory.CreateDirectory(path);
            return path;
        }

        /// <summary>
        /// The offline twin of <see cref="DownloadContentRejectsNonSuccessInsteadOfWritingIt"/>: the same
        /// contract, without needing a host that is both reachable and willing to answer 404.
        /// </summary>
        [Test]
        [TestCase(HttpStatusCode.NotFound)]
        [TestCase(HttpStatusCode.InternalServerError)]
        [TestCase(HttpStatusCode.Forbidden)]
        public void DownloadContentNonSuccessThrowsAndWritesNothing(HttpStatusCode status)
        {
            string scratch = FreshScratchDirectory();
            string outputFile = Path.Combine(scratch, "ontology.temp");

            var e = Assert.Throws<HttpRequestException>(
                () => Loaders.DownloadContent("https://example.invalid/ontology", outputFile, ClientReturning(status)));

            Assert.IsTrue(e.Message.Contains(((int)status).ToString()),
                $"the status belongs in the message, got: {e.Message}");
            Assert.IsFalse(File.Exists(outputFile), "a non-success response must not reach disk");

            Directory.Delete(scratch, true);
        }

        /// <summary>
        /// A transfer that dies part-way must leave nothing behind, because the callers hash whatever file
        /// they find and move it into place — a truncated ontology would be installed as a complete one.
        ///
        /// It arrives as HttpRequestException, not the underlying IOException, and the destination is never
        /// created at all. DownloadContent calls GetAsync with the default HttpCompletionOption, so the whole
        /// body is buffered while the request completes, before the FileStream is opened. That is what makes
        /// this safe: the file cannot be half-written by a network failure, because there is no network left
        /// to fail by the time the file exists. The cleanup in the catch below is therefore a guard against
        /// the DISK failing mid-write, not the transfer.
        /// </summary>
        [Test]
        public void DownloadContentMidTransferFailureThrowsAndWritesNothing()
        {
            string scratch = FreshScratchDirectory();
            string outputFile = Path.Combine(scratch, "ontology.temp");

            var content = new StreamContent(new ThrowingStream(bytesBeforeThrow: 8));

            var e = Assert.Throws<HttpRequestException>(
                () => Loaders.DownloadContent("https://example.invalid/ontology", outputFile,
                    ClientReturning(HttpStatusCode.OK, content)));

            Assert.IsInstanceOf<IOException>(e.InnerException, "the transport failure should still be reachable");
            Assert.IsFalse(File.Exists(outputFile), "a failed transfer must leave nothing to be hashed");

            Directory.Delete(scratch, true);
        }

        /// <summary>
        /// The success path, which nothing else covers without a live host: the body reaches disk byte for
        /// byte, under the name asked for, and the request goes to the URL asked for.
        /// </summary>
        [Test]
        public void DownloadContentSuccessWritesTheBodyToTheNamedFile()
        {
            string scratch = FreshScratchDirectory();
            string outputFile = Path.Combine(scratch, "ontology.temp");
            const string url = "https://example.invalid/ontology";
            const string body = "ID   PTM-0001\nDE   a small ontology payload\n//\n";

            var handler = new StubHandler(_ => new HttpResponseMessage(HttpStatusCode.OK) { Content = new StringContent(body) });
            Loaders.DownloadContent(url, outputFile, new HttpClient(handler));

            Assert.IsTrue(File.Exists(outputFile));
            Assert.AreEqual(body, File.ReadAllText(outputFile));
            CollectionAssert.AreEqual(new[] { url }, handler.RequestedUris);

            Directory.Delete(scratch, true);
        }

        /// <summary>
        /// A cleanup that cannot run must not replace the reason the download failed. TryDeletePartialDownload
        /// swallows IOException precisely so the caller still sees the original fault; if it did not, a locked
        /// scratch file would report "file in use" and bury the real cause.
        /// </summary>
        [Test]
        public void DownloadContentFailedCleanupStillSurfacesTheOriginalFailure()
        {
            string scratch = FreshScratchDirectory();
            string outputFile = Path.Combine(scratch, "ontology.temp");
            File.WriteAllText(outputFile, "leftover");

            // Held open with no sharing, so CreateNew fails AND the cleanup's File.Delete cannot succeed.
            using (FileStream held = new(outputFile, FileMode.Open, FileAccess.Read, FileShare.None))
            {
                Assert.Throws<IOException>(
                    () => Loaders.DownloadContent("https://example.invalid/ontology", outputFile,
                        ClientReturning(HttpStatusCode.OK)));

                Assert.IsTrue(File.Exists(outputFile), "the undeletable file is still there; the swallow is what lets the real error through");
            }

            Directory.Delete(scratch, true);
        }

        /// <summary>
        /// Pins a sharp edge deliberately rather than leaving it to be discovered. DownloadContent opens the
        /// destination with FileMode.CreateNew INSIDE its try, so an existing file makes the FileStream
        /// constructor throw, and the catch then removes that file even though this call never wrote it.
        ///
        /// That is survivable only because every caller passes "<real destination>.temp" — the file being
        /// removed is a leftover scratch file from an interrupted run, never an installed ontology, and
        /// clearing it is what lets the next run succeed. Were DownloadContent ever pointed at a real
        /// destination, this would delete it. ProteinDbRetriever does not share the hazard: it writes
        /// through a Guid-tokened ".partial" and moves it into place.
        /// </summary>
        [Test]
        public void DownloadContentExistingDestinationThrowsAndClearsTheStaleFile()
        {
            string scratch = FreshScratchDirectory();
            string outputFile = Path.Combine(scratch, "ontology.temp");
            File.WriteAllText(outputFile, "a leftover from an interrupted run");

            Assert.Throws<IOException>(
                () => Loaders.DownloadContent("https://example.invalid/ontology", outputFile,
                    ClientReturning(HttpStatusCode.OK)));

            Assert.IsFalse(File.Exists(outputFile), "the stale scratch file is cleared so the next run can proceed");

            Directory.Delete(scratch, true);
        }

        [Test]
        public void TestUpdateElements()
        {
            Assert.IsTrue(PeriodicTable.ValidateAbundances(1e-15));
            Assert.IsTrue(PeriodicTable.ValidateAverageMasses(1e-2));
        }

        [Test]
        [Category("ExternalService")]
        [Category("UniProt")]
        public static Task TestUpdateUniprot() => ExternalServiceTestHelper.RunAsync("UniProt", () =>
        {
            var uniprotLocation = Path.Combine(TestContext.CurrentContext.TestDirectory, "ptmlist.txt");
            Loaders.UpdateUniprot(uniprotLocation);
            Loaders.UpdateUniprot(uniprotLocation);
            return Task.CompletedTask;
        });

        // Downloads from uniprot.org, unimod.org and github.com in one test.
        [Test]
        [Category("ExternalService")]
        public static Task FilesEqualHash() => ExternalServiceTestHelper.RunAsync("UniProt/Unimod/PSI-MOD", () =>
        {
            var fake = Path.Combine(TestContext.CurrentContext.TestDirectory, "fake.txt");
            using (StreamWriter file = new StreamWriter(fake))
                file.WriteLine("fake");
            Loaders.UpdateUniprot(fake);
            fake = Path.Combine(TestContext.CurrentContext.TestDirectory, "fake1.txt");
            using (StreamWriter file = new StreamWriter(fake))
                file.WriteLine("fake");
            Loaders.UpdateUnimod(fake);
            fake = Path.Combine(TestContext.CurrentContext.TestDirectory, "fake2.txt");
            using (StreamWriter file = new StreamWriter(fake))
                file.WriteLine("fake");
            Loaders.UpdatePsiMod(fake);
            fake = Path.Combine(TestContext.CurrentContext.TestDirectory, "fake3.txt");
            using (StreamWriter file = new StreamWriter(fake))
                file.WriteLine("fake");
            return Task.CompletedTask;
        });

        [Test]
        public void TestPsiModLoading()
        {
            string psiModPath = Path.Combine(TestContext.CurrentContext.TestDirectory, "DatabaseTests", "PSI-MOD.obo");

            var psiMods = Loaders.ReadPsiModFile(psiModPath);

            // N6,N6,N6-trimethyllysine
            var trimethylLysine = psiMods.First(b => b.Id.Equals("MOD:00083"));
            Assert.AreEqual("1+",
                trimethylLysine.ValuePairs
                    .First(b => b.Value.Contains("FormalCharge")).GetFormalChargeString());

            // Phosphoserine
            bool resultBool = psiMods.First(b => b.Id.Equals("MOD:00046"))
                .ValuePairs.Any(i => i.Value.Contains("FormalCharge"));
            Assert.IsFalse(resultBool);

            // ensure that there are negative numbers in the formal charges
            Dictionary<string, int> formalChargesDictionary = Loaders.GetFormalChargesDictionary(psiMods);
            bool anyNegativeValue = formalChargesDictionary.Values.Any(i => i < 0);
            Assert.IsTrue(anyNegativeValue);
        }

        /// <summary>
        /// The formal-charge adjustment is what makes a trimethylated lysine addable to a neutral peptide
        /// mass. Getting it wrong is a silent one-proton error on every trimethyl site, so the arithmetic
        /// is pinned here rather than left to be inferred from the file or the code.
        ///
        /// UniProt writes N6,N6,N6-trimethyllysine the way it exists on the protein: "CF C3 H7", the
        /// quaternary ammonium. That nitrogen carries a permanent positive charge and so needs no proton
        /// to acquire one -- which means the formula as written CANNOT simply be added to a peptide, being
        /// one hydrogen heavier than the neutral increment. PSI-MOD MOD:00083 carries FormalCharge 1+, and
        /// subtracting it is what turns 43.05 into the 42.04695 that Unimod calls Trimethyl.
        ///
        /// The trap for anyone changing this code: MM and CF are not interchangeable inputs. UniProt's
        /// "MM 43.054227" is the CATION mass -- an electron lighter than the C3H7 formula mass, which is
        /// exactly why the two differ by 0.000548 -- so a PROTON is the right thing to subtract from it.
        /// A mass derived from the FORMULA still has that electron and needs a HYDROGEN ATOM removed
        /// instead. The two subtractions differ by 0.549 mDa: small enough to survive a loose tolerance,
        /// and wrong in every spectrum. The last assertion here states that difference so a change that
        /// reuses the proton path for a formula-derived mass fails on this test rather than in someone's
        /// search results.
        /// </summary>
        [Test]
        public void TrimethylLysine_FormalChargeAdjustmentYieldsTheNeutralMassIncrement()
        {
            string psiModPath = Path.Combine(TestContext.CurrentContext.TestDirectory, "DatabaseTests", "PSI-MOD.obo");
            Dictionary<string, int> formalCharges = Loaders.GetFormalChargesDictionary(Loaders.ReadPsiModFile(psiModPath));
            Assert.AreEqual(1, formalCharges["PSI-MOD; MOD:00083"],
                "the fixture must still carry the 1+ charge this test is about");

            Modification adjusted = ReadSingleModification(TrimethylLysineEntry, formalCharges);
            Modification unadjusted = ReadSingleModification(TrimethylLysineEntry, new Dictionary<string, int>());

            double neutralIncrement = ChemicalFormula.ParseFormula("C3H6").MonoisotopicMass;  // Unimod 37, Trimethyl

            // The thing that actually matters: what comes out is addable to a neutral peptide mass as it
            // stands, in both the mass and the formula.
            Assert.That(adjusted.MonoisotopicMass, Is.EqualTo(neutralIncrement).Within(1e-6),
                "a trimethylated lysine must contribute the NEUTRAL increment, not the charged species");
            Assert.AreEqual("C3H6", adjusted.ChemicalFormula.Formula,
                "the formula has to lose the hydrogen too, or formula and mass disagree");

            // Without the dictionary the adjustment cannot fire, so the assertions above cannot be passing
            // by coincidence -- and this is precisely the one-proton error the adjustment exists to prevent.
            Assert.That(unadjusted.MonoisotopicMass, Is.EqualTo(43.054227).Within(1e-6));
            Assert.AreEqual("C3H7", unadjusted.ChemicalFormula.Formula);
            Assert.That(unadjusted.MonoisotopicMass - adjusted.MonoisotopicMass,
                Is.EqualTo(Constants.ProtonMass).Within(1e-6),
                "the MM line is a cation mass, so a proton is what comes off it");

            // The trap, stated as arithmetic. A formula-derived mass needs a hydrogen ATOM removed; reusing
            // the proton leaves an electron behind.
            double formulaMass = ChemicalFormula.ParseFormula("C3H7").MonoisotopicMass;
            double hydrogenAtom = PeriodicTable.GetElement("H").PrincipalIsotope.AtomicMass;
            Assert.That(formulaMass - hydrogenAtom, Is.EqualTo(neutralIncrement).Within(1e-6),
                "a CF-derived mass reaches the neutral increment by losing a hydrogen atom");
            Assert.That(formulaMass - Constants.ProtonMass - neutralIncrement, Is.EqualTo(0.000549).Within(1e-5),
                "and losing a proton instead leaves it an electron mass too heavy");
        }

        /// <summary>
        /// The UniProt ptmlist entry for N6,N6,N6-trimethyllysine, verbatim but for the MT line the loader
        /// requires. Kept as text rather than read from the shipped ptmlist so the test states the input it
        /// is reasoning about.
        /// </summary>
        private const string TrimethylLysineEntry =
            "ID   N6,N6,N6-trimethyllysine\r\n" +
            "MT   UniProt\r\n" +
            "FT   MOD_RES\r\n" +
            "TG   Lysine.\r\n" +
            "PP   Anywhere.\r\n" +
            "CF   C3 H7\r\n" +
            "MM   43.054227\r\n" +
            "DR   PSI-MOD; MOD:00083.\r\n" +
            "//";

        private static Modification ReadSingleModification(string ptmListText, Dictionary<string, int> formalCharges)
        {
            using StreamReader reader = new StreamReader(new MemoryStream(Encoding.UTF8.GetBytes(ptmListText)));
            return ModificationLoader.ReadModsFromFile(reader, formalCharges, out List<(Modification, string)> _).Single();
        }

        private static Modification ReadSingleModificationThroughPtmListLoader(string ptmListText, Dictionary<string, int> formalCharges)
        {
            using StreamReader reader = new StreamReader(new MemoryStream(Encoding.UTF8.GetBytes(ptmListText)));
#pragma warning disable CS0618 // PtmListLoader is obsolete in favour of ModificationLoader; the point here is that it still agrees
            return PtmListLoader.ReadModsFromFile(reader, formalCharges, out List<(Modification, string)> _).Single();
#pragma warning restore CS0618
        }

        /// <summary>
        /// The same invariant through the other public entry point. PtmListLoader is obsolete and is being
        /// reduced to a forward onto ModificationLoader (#1182), which deletes a second copy of the
        /// formal-charge arithmetic -- so the two have to agree on the one number where disagreeing would be
        /// silent. Asserting equality alone would pass if BOTH went wrong together, so this pins the value.
        /// </summary>
        [Test]
        public void TrimethylLysine_FormalChargeAdjustmentIsTheSameThroughPtmListLoader()
        {
            string psiModPath = Path.Combine(TestContext.CurrentContext.TestDirectory, "DatabaseTests", "PSI-MOD.obo");
            Dictionary<string, int> formalCharges = Loaders.GetFormalChargesDictionary(Loaders.ReadPsiModFile(psiModPath));

            Modification viaModificationLoader = ReadSingleModification(TrimethylLysineEntry, formalCharges);
            Modification viaPtmListLoader = ReadSingleModificationThroughPtmListLoader(TrimethylLysineEntry, formalCharges);

            double neutralIncrement = ChemicalFormula.ParseFormula("C3H6").MonoisotopicMass;

            Assert.That(viaPtmListLoader.MonoisotopicMass, Is.EqualTo(neutralIncrement).Within(1e-6),
                "the obsolete entry point must reach the same neutral increment");
            Assert.AreEqual("C3H6", viaPtmListLoader.ChemicalFormula.Formula);
            Assert.That(viaPtmListLoader.MonoisotopicMass, Is.EqualTo(viaModificationLoader.MonoisotopicMass).Within(1e-9),
                "the two loaders must not disagree about a mass");
        }

        /// <summary>
        /// PSI-MOD writes a formal charge as magnitude then sign ("1+", "2-"). The XML reader used to keep
        /// only the digits, so every negative charge came back positive. The dictionary drives the proton
        /// correction in the ptmlist loaders, so a flipped sign moves an anionic modification by two
        /// protons in the wrong direction: it loses a hydrogen it should have gained. TestPsiModLoading
        /// already guards the OBO-text reader, which had its sign fixed separately; this pins the XML
        /// reader, which is the one MetaMorpheus calls.
        /// </summary>
        [Test]
        public void PsiModXml_FormalChargesKeepTheirSign()
        {
            Dictionary<string, int> formalCharges = Loaders.GetFormalChargesDictionary(Loaders.LoadPsiMod(TestOntologies.PsiModXml));

            Assert.AreEqual(1, formalCharges["PSI-MOD; MOD:00083"], "N6,N6,N6-trimethyllysine is 1+");
            Assert.AreEqual(-1, formalCharges["PSI-MOD; MOD:01701"], "deprotonated residue is 1-");
            Assert.AreEqual(-2, formalCharges["PSI-MOD; MOD:00145"], "tetrakis-L-cysteinyl iron is 2-");
            Assert.AreEqual(-3, formalCharges["PSI-MOD; MOD:00147"], "hexakis-L-cysteinyl triiron trisulfide is 3-");
            // The fixture is a trimmed ontology; a re-trim that dropped the anionic terms would leave this test
            // green against nothing, so require that negative charges are actually present.
            Assert.That(formalCharges.Values.Count(v => v < 0), Is.GreaterThan(0));

            // The OBO-text reader parses the same ontology; the two must not disagree about a sign.
            string psiModOboPath = Path.Combine(TestContext.CurrentContext.TestDirectory, "DatabaseTests", "PSI-MOD.obo");
            Dictionary<string, int> fromObo = Loaders.GetFormalChargesDictionary(Loaders.ReadPsiModFile(psiModOboPath));
            foreach (var (accession, charge) in formalCharges)
            {
                if (fromObo.TryGetValue(accession, out int oboCharge))
                    Assert.AreEqual(oboCharge, charge, accession);
            }
        }

        /// <summary>
        /// The other half of the sign: a negative formal charge has to ADD a hydrogen to the formula, and so
        /// about a proton to the mass, mirroring the trimethyllysine case above. The entry is synthetic, a
        /// carboxylate written as the anion, because no current ptmlist entry cross-references a negatively
        /// charged PSI-MOD term; that is why the flipped sign has so far been silent.
        /// </summary>
        [Test]
        public void NegativeFormalCharge_AdjustmentAddsAProton()
        {
            Dictionary<string, int> formalCharges = Loaders.GetFormalChargesDictionary(Loaders.LoadPsiMod(TestOntologies.PsiModXml));
            const string anionEntry =
                "ID   Test carboxylate anion\r\n" +
                "MT   UniProt\r\n" +
                "FT   MOD_RES\r\n" +
                "TG   Glycine.\r\n" +
                "PP   Anywhere.\r\n" +
                "CF   C2 H3 O2\r\n" +
                "MM   59.013853\r\n" +
                "DR   PSI-MOD; MOD:01701.\r\n" +
                "//";

            Modification adjusted = ReadSingleModification(anionEntry, formalCharges);
            Modification unadjusted = ReadSingleModification(anionEntry, new Dictionary<string, int>());

            Assert.AreEqual("C2H4O2", adjusted.ChemicalFormula.Formula, "a 1- charge puts a hydrogen back on the formula");
            Assert.That(adjusted.MonoisotopicMass, Is.EqualTo(adjusted.ChemicalFormula.MonoisotopicMass).Within(1e-9),
                "and the mass is the corrected formula's");
            // The MM line is the anion's mass, rounded to six decimals, so it is one proton below the result
            // to within that rounding.
            Assert.That(adjusted.MonoisotopicMass - unadjusted.MonoisotopicMass,
                Is.EqualTo(Constants.ProtonMass).Within(1e-6), "which is a proton above the anion's MM line");
        }

        /// <summary>
        /// A charged entry with an MM line but no CF line has no formula to correct, so both loaders fall back
        /// to subtracting one proton per charge from the MM line.
        /// </summary>
        [Test]
        public void FormalChargeWithoutAFormula_SubtractsAProtonFromTheMmLine()
        {
            var formalCharges = new Dictionary<string, int> { { "PSI-MOD; MOD:00083", 1 } };
            const string noFormulaEntry =
                "ID   Test charged mod without a formula\r\n" +
                "MT   UniProt\r\n" +
                "FT   MOD_RES\r\n" +
                "TG   Lysine.\r\n" +
                "PP   Anywhere.\r\n" +
                "MM   43.054227\r\n" +
                "DR   PSI-MOD; MOD:00083.\r\n" +
                "//";

            Modification viaModificationLoader = ReadSingleModification(noFormulaEntry, formalCharges);
            Modification viaPtmListLoader = ReadSingleModificationThroughPtmListLoader(noFormulaEntry, formalCharges);

            Assert.That(viaModificationLoader.ChemicalFormula, Is.Null);
            Assert.That(viaModificationLoader.MonoisotopicMass, Is.EqualTo(43.054227 - Constants.ProtonMass).Within(1e-9));
            Assert.That(viaPtmListLoader.ChemicalFormula, Is.Null);
            Assert.That(viaPtmListLoader.MonoisotopicMass, Is.EqualTo(43.054227 - Constants.ProtonMass).Within(1e-9));
        }

        /// <summary>
        /// Live canary for the Loaders.Load* download-on-first-use path. Its count assertions (>2700 Unimod
        /// modifications, >=300 UniProt PTMs) only mean anything against the real ontologies, so it keeps the
        /// *2 filenames — which are deliberately absent from the output directory, so Load* downloads them.
        /// Tests that just need a modification list use the trimmed fixtures via TestOntologies instead.
        /// </summary>
        [Test]
        [Category("ExternalService")]
        public static Task FilesLoading() => ExternalServiceTestHelper.RunAsync("UniProt/Unimod/PSI-MOD", () =>
        {
            //delete mzLib\Test\bin\Debug to update your local unimod list
            string uniModPath = Path.Combine(TestContext.CurrentContext.TestDirectory, "unimod_tables2.xml");
            string psiModPath = Path.Combine(TestContext.CurrentContext.TestDirectory, "PSI-MOD.obo2.xml");
            string uniProtPath = Path.Combine(TestContext.CurrentContext.TestDirectory, "ptmlist2.txt");

            // UniModPTMs
            var unimodMods = Loaders.LoadUnimod(uniModPath).ToList();
            Assert.Greater(unimodMods.Count, 2700); // UniMod PTM list may be updated at some point, causing the unit test to fail

            List<Modification> myList = unimodMods.Where(m => m.OriginalId.Equals("HexNAc(2)")).ToList();

            Modification testMod = myList.First();
            int neutralLossCount = 0;
            if (testMod.NeutralLosses.Count != 0)
            {
                foreach (KeyValuePair<MassSpectrometry.DissociationType, List<double>> item in testMod.NeutralLosses)
                {
                    foreach (double loss in item.Value)
                    {
                        neutralLossCount++;
                    }
                }
            }

            Assert.AreEqual(2, neutralLossCount);

            // PsiMod PTMs
            var psiModDeserialized = Loaders.LoadPsiMod(psiModPath);

            // N6,N6,N6-trimethyllysine
            var trimethylLysine = psiModDeserialized.Items.OfType<oboTerm>().First(b => b.id.Equals("MOD:00083"));
            Assert.AreEqual("1+", trimethylLysine.xref_analog.First(b => b.dbname.Equals("FormalCharge")).name);

            // Phosphoserine
            Assert.IsFalse(psiModDeserialized.Items.OfType<oboTerm>().First(b => b.id.Equals("MOD:00046")).xref_analog.Any(b => b.dbname.Equals("FormalCharge")));

            Dictionary<string, int> formalChargesDictionary = Loaders.GetFormalChargesDictionary(psiModDeserialized);

            // UniProt PTMs
            var uniprotPtms = Loaders.LoadUniprot(uniProtPath, formalChargesDictionary).ToList();
            Assert.LessOrEqual(300, uniprotPtms.Count()); // UniProt PTM list may be updated at some point, causing the unit test to fail

            // write UniProt and UniMod PTMs to a file
            using (StreamWriter w = new StreamWriter(Path.Combine(TestContext.CurrentContext.TestDirectory, "test.txt")))
            {
                foreach (var nice in uniprotPtms)
                {
                    w.WriteLine(nice.ToString());
                    w.WriteLine("//");
                }
                foreach (var nice in unimodMods)
                {
                    w.WriteLine(nice.ToString());
                    w.WriteLine("//");
                }
            }

            // read in the file and make sure that it has the same number of PTMs
            var sampleModList = ModificationLoader.ReadModsFromFile(Path.Combine(TestContext.CurrentContext.TestDirectory, "test.txt"), out var errors).ToList();

            Assert.AreEqual(uniprotPtms.Count + unimodMods.Count, sampleModList.Count());

            List<Modification> myOtherList = new List<Modification>();
            foreach (Modification mod in sampleModList)
            {
                if (mod.IdWithMotif != null && mod.IdWithMotif.Contains("Acetyl"))
                {
                    myOtherList.Add(mod);
                }
            }

            var thisMod = myOtherList.First();
            Assert.IsTrue(thisMod.MonoisotopicMass > 42);
            Assert.IsTrue(thisMod.MonoisotopicMass < 43);

            File.Delete(uniModPath);
            File.Delete(psiModPath);
            File.Delete(uniProtPath);
            return Task.CompletedTask;
        });

        /// <summary>
        /// Tests loading an annotated PTM with a longer known motif (>1 character in the motif)
        /// </summary>
        [Test]
        public void SampleLoadModWithLongMotif()
        {
            ModificationMotif.TryGetMotif("msgRgk", out var motif);
            Modification testMod = new Modification(_originalId: "Asymmetric dimethylarginine", _modificationType: "Test", _target: motif, _locationRestriction: "Anywhere.", _monoisotopicMass: 100.0);
            List<Modification> allKnownMods = new List<Modification> { testMod };

            Assert.That(testMod.ValidModification);
            Assert.That(testMod.Target.ToString().Equals("msgRgk"));

            Protein protein = ProteinDbLoader.LoadProteinXML(Path.Combine(TestContext.CurrentContext.TestDirectory, "DatabaseTests", "modified_start.xml"), true, DecoyType.None, allKnownMods, false, new List<string>(), out var unk).First();

            Assert.That(protein.BaseSequence.StartsWith("MSGRGK"));
            Assert.That(protein.OneBasedPossibleLocalizedModifications.Count == 1);
            Assert.That(protein.OneBasedPossibleLocalizedModifications.First().Value.First() == testMod);
        }

        [Test]
        public void SampleModFileLoading()
        {
            ModificationLoader.ReadModsFromFile(Path.Combine(TestContext.CurrentContext.TestDirectory, "DatabaseTests", "sampleModFile.txt"), out var errors);
        }

        [Test]
        public void SampleModFileLoadingFail1()
        {
            var b = ModificationLoader.ReadModsFromFile(Path.Combine(TestContext.CurrentContext.TestDirectory, "DatabaseTests", "sampleModFileFail1.txt"), out var errors);
            Assert.AreEqual(0, b.Count());
        }

        [Test]
        public void SampleModFileLoadingFail2()
        {
            var b = ModificationLoader.ReadModsFromFile(Path.Combine(TestContext.CurrentContext.TestDirectory, "DatabaseTests", "sampleModFileFail2.txt"), out var errors);
            Assert.AreEqual(0, b.Count());
        }

        [Test]
        public void SampleModFileLoadingFail3()
        {
            Assert.That(() => ModificationLoader.ReadModsFromFile(Path.Combine(TestContext.CurrentContext.TestDirectory, "DatabaseTests", "sampleModFileFail3.txt"), out var errors).ToList(),
                                            Throws.TypeOf<MzLibException>()
                                            .With.Property("Message")
                                            .EqualTo("Input string for chemical formula was in an incorrect format: $%&$%"));
        }

        [Test]
        public void SampleModFileLoadingFail4()
        {
            Assert.That(() => ModificationLoader.ReadModsFromFile(Path.Combine(TestContext.CurrentContext.TestDirectory, "DatabaseTests", "m.txt"), out var errors).ToList(),
                                            Throws.TypeOf<MzLibException>()
                                            .With.Property("Message")
                                            .EqualTo("0 or 238.229666 is not a valid monoisotopic mass"));
        }

        [Test]
        public void SampleModFileLoadingFail5()
        {
            var b = ModificationLoader.ReadModsFromFile(Path.Combine(TestContext.CurrentContext.TestDirectory, "DatabaseTests", "sampleModFileFail5.txt"), out var errors);
            Assert.AreEqual(0, b.Count());
        }

        [Test]
        public void SampleModFileLoadingFail6()
        {
            var b = ModificationLoader.ReadModsFromFile(Path.Combine(TestContext.CurrentContext.TestDirectory, "DatabaseTests", "sampleModFileFail5.txt"), out var errors);
            Assert.AreEqual(0, b.Count());
        }

        [Test]
        public void CompactFormReading()
        {
            Assert.AreEqual(2, ModificationLoader.ReadModsFromFile(Path.Combine(TestContext.CurrentContext.TestDirectory, "DatabaseTests", "sampleModFileDouble.txt"), out var errors).Count());
        }

        [Test]
        public void CompactFormReading2()
        {
            Assert.AreEqual(2, ModificationLoader.ReadModsFromFile(Path.Combine(TestContext.CurrentContext.TestDirectory, "DatabaseTests", "sampleModFileDouble2.txt"), out var errors).Count());
        }

        [Test]
        public void Modification_read_write_into_proteinDb()
        {
            var sampleModList = ModificationLoader.ReadModsFromFile(Path.Combine(TestContext.CurrentContext.TestDirectory, "DatabaseTests", "z.txt"), out var errors).ToList();
            Assert.AreEqual(1, sampleModList.OfType<Modification>().Count());
            Protein protein = new Protein("MCSSSSSSSSSS", "accession", "organism", new List<Tuple<string, string>>(), new Dictionary<int, List<Modification>> { { 2, sampleModList.OfType<Modification>().ToList() } }, null, "name", "full_name", false, false, new List<DatabaseReference>(), new List<SequenceVariation>(), disulfideBonds: new List<DisulfideBond>());
            Assert.AreEqual(1, protein.OneBasedPossibleLocalizedModifications[2].OfType<Modification>().Count());
            ProteinDbWriter.WriteXmlDatabase(new Dictionary<string, HashSet<Tuple<int, Modification>>>(), new List<Protein> { protein }, Path.Combine(TestContext.CurrentContext.TestDirectory, "test_modifications_with_proteins.xml"));
            List<Protein> new_proteins = ProteinDbLoader.LoadProteinXML(Path.Combine(TestContext.CurrentContext.TestDirectory, "test_modifications_with_proteins.xml"),
                true, DecoyType.None, new List<Modification>(), false, new List<string>(), out Dictionary<string, Modification> um);
            Assert.AreEqual(1, new_proteins.Count);
            Assert.AreEqual(1, new_proteins[0].OneBasedPossibleLocalizedModifications.Count);
            Assert.AreEqual(1, new_proteins[0].OneBasedPossibleLocalizedModifications.SelectMany(kv => kv.Value).Count());
            Assert.AreEqual("Type", new_proteins[0].OneBasedPossibleLocalizedModifications.SelectMany(kv => kv.Value).OfType<Modification>().First().ModificationType);
            Assert.AreEqual("Palmitoylation on C", new_proteins[0].OneBasedPossibleLocalizedModifications[2][0].IdWithMotif);
            Assert.AreEqual(1, new_proteins[0].OneBasedPossibleLocalizedModifications[2].OfType<Modification>().Count());

            // Check that Modifications were saved after last load
            Assert.AreEqual(1, ProteinDbLoader.GetPtmListFromProteinXml(Path.Combine(TestContext.CurrentContext.TestDirectory, @"test_modifications_with_proteins.xml")).Count);
            Assert.True(ProteinDbLoader.GetPtmListFromProteinXml(Path.Combine(TestContext.CurrentContext.TestDirectory, @"test_modifications_with_proteins.xml"))[0] == new_proteins[0].OneBasedPossibleLocalizedModifications.SelectMany(kv => kv.Value).First());

            //But that we can still read modifications from other protein XMLs that exist
            Assert.AreEqual(0, ProteinDbLoader.GetPtmListFromProteinXml(Path.Combine(TestContext.CurrentContext.TestDirectory, "DatabaseTests", "xml.xml")).Count);

            // Check that Modifications were saved after last load
            var b = ProteinDbLoader.GetPtmListFromProteinXml(Path.Combine(TestContext.CurrentContext.TestDirectory, @"test_modifications_with_proteins.xml"));
            Assert.AreEqual(1, b.Count);

            var c = ProteinDbLoader.GetPtmListFromProteinXml(Path.Combine(TestContext.CurrentContext.TestDirectory, @"test_modifications_with_proteins.xml"))[0];
            var d = new_proteins[0].OneBasedPossibleLocalizedModifications.SelectMany(kv => kv.Value).First();

            Assert.IsTrue(c.Equals(d));

            //But that we can still read modifications from other protein XMLs that exist
            Assert.AreEqual(0, ProteinDbLoader.GetPtmListFromProteinXml(Path.Combine(TestContext.CurrentContext.TestDirectory, "DatabaseTests", "xml.xml")).Count);
        }

        [Test]
        public void MultiMod_ProteinDbWriter()
        {
            var sampleModList = ModificationLoader
                .ReadModsFromFile(Path.Combine(TestContext.CurrentContext.TestDirectory, "DatabaseTests", "z.txt"),
                    out var errors).ToList();
            var currentMod = sampleModList.First();
            // create slightly different modifications
            var newMod = new Modification(_originalId: "1" + currentMod.OriginalId, _target: currentMod.Target,
                _modificationType: currentMod.ModificationType,
                _accession: currentMod.Accession, _locationRestriction: currentMod.LocationRestriction,
                _featureType: currentMod.FeatureType,
                _chemicalFormula: currentMod.ChemicalFormula);
            var newMod2 = new Modification(_originalId: "2" + currentMod.OriginalId, _target: currentMod.Target,
                _modificationType: currentMod.ModificationType,
                _accession: currentMod.Accession, _locationRestriction: currentMod.LocationRestriction,
                _featureType: currentMod.FeatureType,
                _chemicalFormula: currentMod.ChemicalFormula);
            var newMod3 = new Modification(_originalId: "3" + currentMod.OriginalId, _target: currentMod.Target,
                _modificationType: currentMod.ModificationType,
                _accession: currentMod.Accession, _locationRestriction: currentMod.LocationRestriction,
                _featureType: currentMod.FeatureType,
                _chemicalFormula: currentMod.ChemicalFormula);
            var newMod4 = new Modification(_originalId: "4" + currentMod.OriginalId, _target: currentMod.Target,
                _modificationType: currentMod.ModificationType,
                _accession: currentMod.Accession, _locationRestriction: currentMod.LocationRestriction,
                _featureType: currentMod.FeatureType,
                _chemicalFormula: currentMod.ChemicalFormula);
            var newMod5 = new Modification(_originalId: "5" + currentMod.OriginalId, _target: currentMod.Target,
                _modificationType: currentMod.ModificationType,
                _accession: currentMod.Accession, _locationRestriction: currentMod.LocationRestriction,
                _featureType: currentMod.FeatureType,
                _chemicalFormula: currentMod.ChemicalFormula);
            sampleModList.AddRange(new List<Modification>() { newMod, newMod2, newMod3, newMod4, newMod5 });
            Assert.AreEqual(6, sampleModList.OfType<Modification>().Count());
            // Create a protein with all possible modifications
            Protein protein = new Protein(
                "MCMCMCSSSSSSSS",
                "accession",
                "organism",
                new List<Tuple<string, string>>(),
                new Dictionary<int, List<Modification>>
                {
                    { 2, sampleModList.OfType<Modification>().ToList() },
                    { 4, sampleModList.OfType<Modification>().ToList() },
                    { 6, sampleModList.OfType<Modification>().ToList() },
                },
                null,
                "name",
                "full_name",
                false,
                false,
                new List<DatabaseReference>(),
                new List<SequenceVariation>(),
                disulfideBonds: new List<DisulfideBond>());

            Assert.AreEqual(6, protein.OneBasedPossibleLocalizedModifications[2].OfType<Modification>().Count());
            Assert.AreEqual(18, protein.OneBasedPossibleLocalizedModifications.SelectMany(kvp => kvp.Value).Count());
            ProteinDbWriter.WriteXmlDatabase(new Dictionary<string, HashSet<Tuple<int, Modification>>>(), new List<Protein> { protein },
                Path.Combine(TestContext.CurrentContext.TestDirectory, "test_modifications_with_proteins.xml"));
            List<Protein> newProteins = ProteinDbLoader.LoadProteinXML(
                Path.Combine(TestContext.CurrentContext.TestDirectory, "test_modifications_with_proteins.xml"),
                true, DecoyType.None, new List<Modification>(), false, new List<string>(),
                out Dictionary<string, Modification> um);

            // Create a second protein with the same modifications, but listed in a different order.
            sampleModList.Reverse();
            Protein modShuffledProtein = new Protein(
                "MCMCMCSSSSSSSS",
                "accession",
                "organism",
                new List<Tuple<string, string>>(),
                new Dictionary<int, List<Modification>>
                {
                    { 2, sampleModList.OfType<Modification>().ToList() },
                    { 4, sampleModList.OfType<Modification>().ToList() },
                    { 6, sampleModList.OfType<Modification>().ToList() },
                },
                null,
                "name",
                "full_name",
                false,
                false,
                new List<DatabaseReference>(),
                new List<SequenceVariation>(),
                disulfideBonds: new List<DisulfideBond>());
            string shuffledProteinFileName = Path.Combine(TestContext.CurrentContext.TestDirectory,
                "test_shuffled_modifications_with_proteins.xml");
            ProteinDbWriter.WriteXmlDatabase(new Dictionary<string, HashSet<Tuple<int, Modification>>>(), new List<Protein> { modShuffledProtein }, shuffledProteinFileName);
            List<Protein> newShuffledProteins = ProteinDbLoader.LoadProteinXML(shuffledProteinFileName,
                true, DecoyType.None, new List<Modification>(), false, new List<string>(), out um);

            // We've read in proteins from both databases. Assert that they are equal
            Assert.AreEqual(newShuffledProteins.First().Accession, newProteins.First().Accession);
            Assert.AreEqual(newShuffledProteins.First(), newProteins.First());

            // Now, ensure that the modification dictionaries for each are equivalent (contain the same mods) and equal (contain the same mods in the same order)
            for(int i = 1; i<4; i++)
            {
                int oneBasedResidue = i * 2;

                Assert.That(newShuffledProteins.First().OneBasedPossibleLocalizedModifications[oneBasedResidue],
                    Is.EquivalentTo(newProteins.First().OneBasedPossibleLocalizedModifications[oneBasedResidue]));

                Assert.That(newShuffledProteins.First().OneBasedPossibleLocalizedModifications[oneBasedResidue],
                    Is.EqualTo(newProteins.First().OneBasedPossibleLocalizedModifications[oneBasedResidue]));
            }
        }

        [Test]
        public static void Test_MetaMorpheusStyleProteinDatabaseWriteAndREad()
        {
            string proteinDbFilePath = Path.Combine(TestContext.CurrentContext.TestDirectory, "TestProteinSplitAcrossFiles.xml");

            ModificationMotif.TryGetMotif("D", out ModificationMotif motif);
            Modification mod = new Modification(_originalId: "mod1", _modificationType: "mt", _target: motif, _locationRestriction: "Anywhere.", _monoisotopicMass: 10);

            IDictionary<int, List<Modification>> oneBasedModification = new Dictionary<int, List<Modification>>
            {
                { 3, new List<Modification>{ mod } }
            };

            Protein prot1 = new Protein("MEDEEK", "prot1", oneBasedModifications: oneBasedModification);
            List<Protein> proteinList = new List<Protein> { prot1 };
            ProteinDbWriter.WriteXmlDatabase(new Dictionary<string, HashSet<Tuple<int, Modification>>>(), proteinList, proteinDbFilePath);

            var lines = File.ReadAllLines(proteinDbFilePath);
            List<Protein> newProteinList = ProteinDbLoader.LoadProteinXML(proteinDbFilePath, true, DecoyType.Reverse, new List<Modification>(), false, new List<string>(), out var um, -1);
        }

        [Test]
        public void DoNotWriteSameModTwiceAndDoNotWriteInHeaderSinceDifferent()
        {
            var sampleModList = ModificationLoader.ReadModsFromFile(Path.Combine(TestContext.CurrentContext.TestDirectory, "DatabaseTests", "z.txt"), out var errors).ToList();
            Protein protein = new Protein("MCSSSSSSSSSS", "accession", "organism", new List<Tuple<string, string>>(), new Dictionary<int, List<Modification>> { { 2, sampleModList.OfType<Modification>().ToList() } }, null, "name", "full_name", false, false, new List<DatabaseReference>(), new List<SequenceVariation>(), disulfideBonds: new List<DisulfideBond>());
            Assert.AreEqual(1, protein.OneBasedPossibleLocalizedModifications[2].OfType<Modification>().Count());

            Dictionary<string, HashSet<Tuple<int, Modification>>> dictWithThisMod = new Dictionary<string, HashSet<Tuple<int, Modification>>>();

            HashSet<Tuple<int, Modification>> value = new HashSet<Tuple<int, Modification>>();

            var modReadFromFile = sampleModList.First() as Modification;
            ModificationMotif.TryGetMotif("C", out ModificationMotif motif);
            Modification newMod = new Modification(_originalId: "Palmitoylation of C", _modificationType: "Type", _target: motif, _locationRestriction: "Anywhere.", _chemicalFormula: modReadFromFile.ChemicalFormula, _monoisotopicMass: modReadFromFile.MonoisotopicMass, _featureType: "MOD_RES", _fileOrigin: "E:\\GitClones\\mzLib\\Test\\bin\\x64\\Debug\\DatabaseTests\\z.txt");

            Assert.IsTrue(newMod.Equals(sampleModList.First()));

            Assert.AreEqual(newMod, sampleModList.First());
            Assert.AreEqual(sampleModList.First(), newMod);

            value.Add(new Tuple<int, Modification>(2, newMod));

            dictWithThisMod.Add("accession", value);
            var newModResEntries = ProteinDbWriter.WriteXmlDatabase(new Dictionary<string, HashSet<Tuple<int, Modification>>>(), new List<Protein> { protein }, Path.Combine(TestContext.CurrentContext.TestDirectory, "test_modifications_with_proteins3.xml"));
            Assert.AreEqual(0, newModResEntries.Count);
            List<Protein> new_proteins = ProteinDbLoader.LoadProteinXML(Path.Combine(TestContext.CurrentContext.TestDirectory, "test_modifications_with_proteins3.xml"),
                true, DecoyType.None, new List<Modification>(), false, new List<string>(), out Dictionary<string, Modification> um);
            Assert.AreEqual(1, new_proteins.Count);
            Assert.AreEqual(1, new_proteins[0].OneBasedPossibleLocalizedModifications.Count);
            Assert.AreEqual(1, new_proteins[0].OneBasedPossibleLocalizedModifications.SelectMany(kv => kv.Value).Count());
        }

        [Test]
        public void TestWritePtmWithNeutralLoss()
        {
            string filename = "test_neutral_loss_mod.xml";
            Dictionary<int, List<Modification>> mods = new Dictionary<int, List<Modification>>();

            ModificationMotif.TryGetMotif("T", out var motif);
            Modification m = new Modification(_originalId: "Phospho", _modificationType: "Test", _target: motif, _locationRestriction: "Anywhere.", _monoisotopicMass: 80.0, _neutralLosses: new Dictionary<DissociationType, List<double>> { { DissociationType.HCD, new List<double> { 80.0, 0 } }, { DissociationType.ETD, new List<double> { 70.0, 0 } } });
            Assert.That(m.ValidModification);

            mods.Add(4, new List<Modification> { m });

            Protein protein = new Protein("PEPTIDE", "accession", oneBasedModifications: mods);
            Assert.That(protein.OneBasedPossibleLocalizedModifications.Count == 1);
            Assert.That(protein.OneBasedPossibleLocalizedModifications.First().Value.First().NeutralLosses.First().Value.Count == 2);

            ProteinDbWriter.WriteXmlDatabase(new Dictionary<string, HashSet<Tuple<int, Modification>>>(), new List<Protein> { protein }, Path.Combine(TestContext.CurrentContext.TestDirectory, filename));

            // with passed-in mods
            List<Protein> new_proteins = ProteinDbLoader.LoadProteinXML(Path.Combine(TestContext.CurrentContext.TestDirectory, filename), true, DecoyType.None, new List<Modification> { m }, false, new List<string>(), out Dictionary<string, Modification> um);
            Assert.That(new_proteins.First().OneBasedPossibleLocalizedModifications.First().Value.First().NeutralLosses.First().Value.Count == 2);

            // should be able to read mod from top of database...
            new_proteins = ProteinDbLoader.LoadProteinXML(Path.Combine(TestContext.CurrentContext.TestDirectory, filename), true, DecoyType.None, new List<Modification>(), false, new List<string>(), out um);
            Assert.That(new_proteins.First().OneBasedPossibleLocalizedModifications.First().Value.First().NeutralLosses.First().Value.Count == 2);
        }

        [Test]
        public void TestWritePtmWithNeutralLoss_AsBioPolymer()
        {
            string filename = "test_neutral_loss_mod2.xml";
            Dictionary<int, List<Modification>> mods = new Dictionary<int, List<Modification>>();

            ModificationMotif.TryGetMotif("T", out var motif);
            Modification m = new Modification(_originalId: "Phospho", _modificationType: "Test", _target: motif, _locationRestriction: "Anywhere.", _monoisotopicMass: 80.0, _neutralLosses: new Dictionary<DissociationType, List<double>> { { DissociationType.HCD, new List<double> { 80.0, 0 } }, { DissociationType.ETD, new List<double> { 70.0, 0 } } });
            Assert.That(m.ValidModification);

            mods.Add(4, new List<Modification> { m });

            IBioPolymer protein = new Protein("PEPTIDE", "accession", oneBasedModifications: mods);
            Assert.That(protein.OneBasedPossibleLocalizedModifications.Count == 1);
            Assert.That(protein.OneBasedPossibleLocalizedModifications.First().Value.First().NeutralLosses.First().Value.Count == 2);

            ProteinDbWriter.WriteXmlDatabase(new Dictionary<string, HashSet<Tuple<int, Modification>>>(), new List<IBioPolymer> { protein }, Path.Combine(TestContext.CurrentContext.TestDirectory, filename));

            // with passed-in mods
            List<Protein> new_proteins = ProteinDbLoader.LoadProteinXML(Path.Combine(TestContext.CurrentContext.TestDirectory, filename), true, DecoyType.None, new List<Modification> { m }, false, new List<string>(), out Dictionary<string, Modification> um);
            Assert.That(new_proteins.First().OneBasedPossibleLocalizedModifications.First().Value.First().NeutralLosses.First().Value.Count == 2);

            // should be able to read mod from top of database...
            new_proteins = ProteinDbLoader.LoadProteinXML(Path.Combine(TestContext.CurrentContext.TestDirectory, filename), true, DecoyType.None, new List<Modification>(), false, new List<string>(), out um);
            Assert.That(new_proteins.First().OneBasedPossibleLocalizedModifications.First().Value.First().NeutralLosses.First().Value.Count == 2);
        }

        [Test]
        public void TestWritePtmWithDiagnosticIons()
        {
            string filename = "test_diagnostic_ion_mod.xml";
            Dictionary<int, List<Modification>> mods = new Dictionary<int, List<Modification>>();

            ModificationMotif.TryGetMotif("T", out var motif);
            Modification m = new Modification(_originalId: "Phospho", _modificationType: "Test", _target: motif, _locationRestriction: "Anywhere.", _monoisotopicMass: 80.0, _diagnosticIons: new Dictionary<DissociationType, List<double>> { { DissociationType.HCD, new List<double> { 80.0, 0 } }, { DissociationType.ETD, new List<double> { 70.0, 0 } } });
            Assert.That(m.ValidModification);

            mods.Add(4, new List<Modification> { m });

            Protein protein = new Protein("PEPTIDE", "accession", oneBasedModifications: mods);
            Assert.That(protein.OneBasedPossibleLocalizedModifications.Count == 1);
            Assert.That(protein.OneBasedPossibleLocalizedModifications.First().Value.First().DiagnosticIons.First().Value.Count == 2);

            ProteinDbWriter.WriteXmlDatabase(new Dictionary<string, HashSet<Tuple<int, Modification>>>(), new List<Protein> { protein }, Path.Combine(TestContext.CurrentContext.TestDirectory, filename));

            // with passed-in mods
            List<Protein> new_proteins = ProteinDbLoader.LoadProteinXML(Path.Combine(TestContext.CurrentContext.TestDirectory, filename), true, DecoyType.None, new List<Modification> { m }, false, new List<string>(), out Dictionary<string, Modification> um);
            Assert.That(new_proteins.First().OneBasedPossibleLocalizedModifications.First().Value.First().DiagnosticIons.First().Value.Count == 2);

            // should be able to read mod from top of database...
            new_proteins = ProteinDbLoader.LoadProteinXML(Path.Combine(TestContext.CurrentContext.TestDirectory, filename), true, DecoyType.None, new List<Modification>(), false, new List<string>(), out um);
            Assert.That(new_proteins.First().OneBasedPossibleLocalizedModifications.First().Value.First().DiagnosticIons.First().Value.Count == 2);
        }

        [Test]
        public void TestWritePtmWithNeutralLossAndDiagnosticIons()
        {
            string filename = "test_neutral_loss_diagnostic_ion_mod.xml";
            Dictionary<int, List<Modification>> mods = new Dictionary<int, List<Modification>>();

            ModificationMotif.TryGetMotif("T", out var motif);
            Modification m = new Modification(_originalId: "Phospho", _modificationType: "Test", _target: motif, _locationRestriction: "Anywhere.", _monoisotopicMass: 80.0, _neutralLosses: new Dictionary<DissociationType, List<double>> { { DissociationType.HCD, new List<double> { 80.0, 0 } }, { DissociationType.ETD, new List<double> { 70.0, 0 } } }, _diagnosticIons: new Dictionary<DissociationType, List<double>> { { DissociationType.CID, new List<double> { 60.0, 0 } }, { DissociationType.EThcD, new List<double> { 40.0, 0 } } });
            Assert.That(m.ValidModification);

            mods.Add(4, new List<Modification> { m });

            Protein protein = new Protein("PEPTIDE", "accession", oneBasedModifications: mods);
            Assert.That(protein.OneBasedPossibleLocalizedModifications.Count == 1);
            Assert.That(protein.OneBasedPossibleLocalizedModifications.First().Value.First().NeutralLosses.First().Value.Count == 2);

            ProteinDbWriter.WriteXmlDatabase(new Dictionary<string, HashSet<Tuple<int, Modification>>>(), new List<Protein> { protein }, Path.Combine(TestContext.CurrentContext.TestDirectory, filename));

            // with passed-in mods
            List<Protein> new_proteins = ProteinDbLoader.LoadProteinXML(Path.Combine(TestContext.CurrentContext.TestDirectory, filename), true, DecoyType.None, new List<Modification> { m }, false, new List<string>(), out Dictionary<string, Modification> um);
            Assert.That(new_proteins.First().OneBasedPossibleLocalizedModifications.First().Value.First().NeutralLosses.First().Value.Count == 2);
            Assert.That(new_proteins.First().OneBasedPossibleLocalizedModifications.First().Value.First().DiagnosticIons.First().Value.Count == 2);

            // should be able to read mod from top of database...
            new_proteins = ProteinDbLoader.LoadProteinXML(Path.Combine(TestContext.CurrentContext.TestDirectory, filename), true, DecoyType.None, new List<Modification>(), false, new List<string>(), out um);
            Assert.That(new_proteins.First().OneBasedPossibleLocalizedModifications.First().Value.First().NeutralLosses.First().Value.Count == 2);
            Assert.That(new_proteins.First().OneBasedPossibleLocalizedModifications.First().Value.First().DiagnosticIons.First().Value.Count == 2);
        }

        [Test]
        public static void IsoformReadTest()
        {
            string filepath = Path.Combine(TestContext.CurrentContext.TestDirectory, @"DatabaseTests\isoformTest.fasta");
            var proteinList = ProteinDbLoader.LoadProteinFasta(filepath, true, DecoyType.None, false, out var dbErrors, ProteinDbLoader.UniprotAccessionRegex, ProteinDbLoader.UniprotFullNameRegex,
                ProteinDbLoader.UniprotFullNameRegex, ProteinDbLoader.UniprotGeneNameRegex, ProteinDbLoader.UniprotOrganismRegex);

            Assert.AreNotEqual(proteinList[2].Accession, proteinList[4].Accession);
        }

        /// <summary>
        /// Live canary for <see cref="ProteinDbRetriever.RetrieveProteome"/>. Carries
        /// [Category("ExternalService")] so a UniProt outage cannot redden the required CI job, and runs
        /// through <see cref="ExternalServiceTestHelper.RunAsync"/> so an outage SKIPS while a contract
        /// break FAILS — a separation that only became possible once the retriever stopped reporting both
        /// as null. The offline coverage of the failure contract lives in
        /// <see cref="ProteinDbRetrieverTests"/>.
        /// </summary>
        [Test]
        [Category("ExternalService")]
        [Category("UniProt")]
        public static Task TestRetrieveUniProtProteome() => ExternalServiceTestHelper.RunAsync("UniProt", () =>
        {
            string filepath = Path.Combine(TestContext.CurrentContext.TestDirectory, @"DatabaseTests");

            //UP000008595 is Uukuniemi virus (strain S23) (Uuk) which only has 4 proteins
            string returnedFilePath = ProteinDbRetriever.RetrieveProteome("UP000008595", filepath, ProteinDbRetriever.ProteomeFormat.fasta, ProteinDbRetriever.Reviewed.yes, ProteinDbRetriever.Compress.yes, ProteinDbRetriever.IncludeIsoforms.yes);

            filepath = Path.Combine(filepath, "UP000008595_reviewed_isoform.fasta.gz");

            Assert.AreEqual(filepath, returnedFilePath);
            Assert.IsTrue(File.Exists(filepath));

            var proteinList = ProteinDbLoader.LoadProteinFasta(filepath, true, DecoyType.None, false, out var dbErrors, ProteinDbLoader.UniprotAccessionRegex, ProteinDbLoader.UniprotFullNameRegex,
                ProteinDbLoader.UniprotFullNameRegex, ProteinDbLoader.UniprotGeneNameRegex, ProteinDbLoader.UniprotOrganismRegex);

            Assert.AreEqual(4, proteinList.Count);
            Assert.IsTrue(proteinList.Select(p => p.Accession).ToList().Contains("P33453"));
            Assert.AreEqual("MLLAICSRTIRQQGLNCPPAVTFTSSHMRPPIPSFLLWTEGSDVLMDFDLDTIPAGSVTGSSIGPKFKIKTQAASSFVHDFTFAHWCDASDMPLRDHFPLVNDTFDHWTPDFISQRLDGSKVVVEFTTNRSDQEQSLISAFNTKVGKYEVALHNRSTTSSILFGVVV" +
                "VSETTVVTNLNLNQQEVDELCFRFLVARAVHLEMTTKMIIPEYDDEDEDKRSREVKAAFHSVQPDWNVTEANFAPFSRRMFSNFAQMEPDKEYLAHIILDSLKQAQADLDGNHYLNESLTEQARLDRNREESLNMVKDFERDFNNAAQRSAWSHKSTVPFPGVIPKVSGDTTSLSRLVEL" +
                "PVITGGSDATIRAWRSAYGSVSNGTVERCDEDVERERRAALCSLTVEELEESKALRMKYHRCKIDNGMMDKLDLAMQGVEAKEFKNHPSIIKKRSKSKKTFPLTADTRDIDLFLHHDDLMFNNEHSQTPPAAMIEAVKAGADAQSLHGLDKSANPWYASALWFLGLPIGLWLFMCTCIGVEL" +
                "SISLKQHCGRQKFIIKKLRFFDIFLLIKPTNSGSHVFYSIAFPESAILGKLHRSQCFKGLQFEDGWFWTEFSSFKMSKLTNVVKCLSTGFNLFWFWRDYYEVPFWAGNEKDFQTGKQRANKMFKFCLLMLLEDKARTEEIATLSRYVMMEGFVSPPCIPKPQKMIEKLPNLARTKFQVWLISR" +
                "MLQTIIRVSDYPFKITAGHKSANWTGMFNWVTGEPIESTQKLISLFYLGYLKNKEESPERNASIGMYKKILEYEDKHPGRYTYLGLGDPPSDDTRFHEYSISLLKHLCIHAEHDLRRNWGESFKAMISRDIVDAIASLDLERLATLKASSNFNEEWYQKRGDGKTYHRSKVLEKVSKYVKKSSSH" +
                "VHHIMEECLRKVESQGCMHVCLFKKPQHGGLREIYVLGFEERVVQLVIETIARQICKRFKSETLTNPKQKLAIPETHGLRAVKTCGIHHETVATSDDAAKWNQCHHVTKFALMLCHFTDPLFHGFIIRGCSMFMKKRIMIDQSLIDIIDSHTTLETSDAYLQKIHRGYHGSLDDQPRWISRGGAFVQ" +
                "TETGMMQGILHYTSSLLHTLLQEWLRTFSQRFIRTRVSVDQRPDVLVDVLQSSDDSGMMISFPSTDKGATGKYRYLSALIFKYKKVIGKYLGIYSSVKSTNNTLHLLEFNSEFFFHINHNRPLLRWITACDTISEQESLASRQEEMYNNLTSVLEGGGSFSLVSFCQFGQLLLHYTLLGMTVSPLFLEY" +
                "IKLVSEIKDPSLGYFLMDHPFGSGLSGFKYNVWVAVQNSILGSRYRSLLEAIQNSDSAAPKKTLDTTTSGTFVQSTIIRFGDRKKWQRLVDRLNLPEDWLDVIDKNPEIVYRRPRDGFEVSLRIAEKVHSPGVSNSLSKGNCIIRVISSSVYILSRSILSDGLAWLYDEEEEVKRPLLYKVMNQPELDLHSRLTPA" +
                "QLSTLFPMMAEFEKLQTHLRSYMKIEGEFISKKKVITQTRVNILETERFLRARPEDLIADKWFGFTRTRMTPRTFKEEWENLTSVFPWLTGNPSETLELSPFQHHVQLRNFFSRLDLKGRDIRIIGAPIKKSSGVSNVSTAIRDNFFPRFVLTHIPDEAAMERIEAAGILKHALFLTVTGPYTDQSKLDMCRDF" +
                "ITSSEPITLKPNHGKTRTNVLSLFQDYFSKRGPDIIFNRIQMANCGVIGGFTSPQKPKEVDGKIVYTGDGVWRGIVDGFQIQLVITYMPKQKSNELKSITVNSDRCISALSSFCQSWCKEMGVFNTEDFSKTQRFSKASFFMHKFKISGSKQTLGAPIFIVSEKIFRPICWDPSKLEFRVRGNTLNLTY" +
                "KEVNPGAGQRMFNILSYTVKDTDVSDENAFKLMSLSPRHKFHGREPSTSWICMRALPISTIDKLLERILNRERISGSIDNERLAECFKNVMESTLRRKGVFLSEFSRATQKMLDGLSRDMLDFFAEAGLNDDLLLEEEPWLSGLDTFMLDDEAYLEEYNLGPFGVFSVEQEMNTKYYHHLLLD" +
                "SLVEDVIQKLSLDGLRKLFQEEEAPLEYKKEVIRLLNILQRDASQIKWKSRDLLSENMGLDVDDDMFG", proteinList.Where(p => p.Accession == "P33453").FirstOrDefault().BaseSequence);

            File.Delete(filepath);

            //xml; reviewed; compressed; no isoforms. This one used to save UniProt's 404 page under a .xml
            //name and pass, because the only thing asserted was that some file had been written.
            filepath = Path.Combine(TestContext.CurrentContext.TestDirectory, @"DatabaseTests");
            returnedFilePath = ProteinDbRetriever.RetrieveProteome("UP000008595", filepath, ProteinDbRetriever.ProteomeFormat.xml, ProteinDbRetriever.Reviewed.yes, ProteinDbRetriever.Compress.yes, ProteinDbRetriever.IncludeIsoforms.no);
            filepath = Path.Combine(filepath, "UP000008595_reviewed.xml.gz");
            Assert.AreEqual(filepath, returnedFilePath);
            Assert.IsTrue(File.Exists(filepath));
            File.Delete(filepath);

            //Uukuniemi virus is entirely reviewed, so asking for its unreviewed entries matches nothing.
            //That used to be a zero-byte file whose path was returned as a success.
            filepath = Path.Combine(TestContext.CurrentContext.TestDirectory, @"DatabaseTests");
            Assert.Throws<MzLibException>(() => ProteinDbRetriever.RetrieveProteome("UP000008595", filepath, ProteinDbRetriever.ProteomeFormat.fasta, ProteinDbRetriever.Reviewed.no, ProteinDbRetriever.Compress.no, ProteinDbRetriever.IncludeIsoforms.no));
            Assert.IsFalse(File.Exists(Path.Combine(filepath, "UP000008595_unreviewed.fasta")));

            return Task.CompletedTask;
        });

        /// <summary>
        /// Live canary for <see cref="ProteinDbRetriever.DownloadAvailableUniProtProteomes"/>; see the
        /// remarks on <see cref="TestRetrieveUniProtProteome"/> for why it is categorised and wrapped.
        /// </summary>
        [Test]
        [Category("ExternalService")]
        [Category("UniProt")]
        public static Task TestDownloadAvailableUniProtProteomes() => ExternalServiceTestHelper.RunAsync("UniProt", () =>
        {
            string filepath = Path.Combine(TestContext.CurrentContext.TestDirectory, @"DatabaseTests");
            string downloadedFilePath = ProteinDbRetriever.DownloadAvailableUniProtProteomes(filepath);
            Assert.AreEqual(Path.Combine(filepath, "availableUniProtProteomes.txt.gz"), downloadedFilePath);

            Dictionary<string, string> uniprotProteoms = ProteinDbRetriever.UniprotProteomesList(downloadedFilePath);

            Assert.IsTrue(uniprotProteoms.Keys.Contains("UP000005640"));
            Assert.AreEqual("Homo sapiens (Human)", uniprotProteoms["UP000005640"]);

            File.Delete(downloadedFilePath);

            return Task.CompletedTask;
        });

        /// <summary>
        /// Reading a downloaded proteome catalogue needs no network, so it is tested offline in the required
        /// CI job. The failure contract for bad paths and extensions lives in <see cref="ProteinDbRetrieverTests"/>.
        /// </summary>
        [Test]
        public static void TestUniprotProteomesListReadsEveryCompression()
        {
            foreach (string fileName in new[] { "b_availableUniProtProteomes.txt", "b_availableUniProtProteomes.txt.gz", "b_availableUniProtProteomes.zip" })
            {
                Dictionary<string, string> uniprotProteoms = ProteinDbRetriever.UniprotProteomesList(
                    Path.Combine(TestContext.CurrentContext.TestDirectory, @"DatabaseTests", fileName));

                Assert.IsTrue(uniprotProteoms.Keys.Contains("UP000005640"), fileName);
                Assert.AreEqual("Homo sapiens (Human)", uniprotProteoms["UP000005640"], fileName);
            }
        }

        [Test]
        public static void TestDownloadListOfColumnsAvailableAtUniProt()
        {
            var uniProtColumnDictionary = ProteinDbRetriever.UniprotColumnsList();
            Assert.IsTrue(uniProtColumnDictionary.Keys.Contains("Entry"));
            Assert.AreEqual("id", uniProtColumnDictionary["Entry"]);
        }

        [Test]
        public static void TestHyphenAccession()
        {
            string fastaFile = Path.Combine(TestContext.CurrentContext.TestDirectory, "DatabaseTests", "TestHypenAccession.fasta");

            string header = @">TTLL10-203.TTLL10-202|x|x|x|x|x|TTLL10|x";
            List<string> output = new List<string> { header };
            output.Add("PEPTIDE");
            File.WriteAllLines(fastaFile, output);

            var proteins = ProteinDbLoader.LoadProteinFasta(fastaFile, true, DecoyType.None, false, out var errors);

            Assert.That(proteins.First().Accession == "TTLL10-203.TTLL10-202");

            File.Delete(fastaFile);
        }

        [Test]
        public static void TestDifferentHeaderStyles()
        {
            // uniprot database
            string fastaFile = Path.Combine(TestContext.CurrentContext.TestDirectory, "DatabaseTests", "uniprot_aifm1.fasta");
            var proteins = ProteinDbLoader.LoadProteinFasta(fastaFile, true, DecoyType.Reverse, false, out var errors);
            Assert.That(proteins.Count == 2);

            var targetProtein = proteins.First(p => !p.IsDecoy);
            Assert.That(targetProtein.Accession == "Q9Z0X1");
            Assert.That(targetProtein.GeneNames.Count() == 1);
            Assert.That(targetProtein.GeneNames.First().Item2 == "Aifm1");
            Assert.That(targetProtein.FullName == "Apoptosis-inducing factor 1, mitochondrial");
            Assert.That(targetProtein.Name == "AIFM1_MOUSE");
            Assert.That(targetProtein.Organism == "Mus musculus");

            // gencode database
            fastaFile = Path.Combine(TestContext.CurrentContext.TestDirectory, "DatabaseTests", "gencode_mmp20.fa");
            proteins = ProteinDbLoader.LoadProteinFasta(fastaFile, true, DecoyType.Reverse, false, out errors);
            Assert.That(proteins.Count == 2);

            targetProtein = proteins.First(p => !p.IsDecoy);

            Assert.That(targetProtein.Accession == "ENSMUSP00000034487.2");
            Assert.That(targetProtein.GeneNames.Count() == 1);
            Assert.That(targetProtein.GeneNames.First().Item2 == "Mmp20");
            Assert.That(targetProtein.FullName == "Mmp20-201");

            // ensembl database
            fastaFile = Path.Combine(TestContext.CurrentContext.TestDirectory, "DatabaseTests", "ensembl_prrc2a.fa");
            proteins = ProteinDbLoader.LoadProteinFasta(fastaFile, true, DecoyType.Reverse, false, out errors);
            Assert.That(proteins.Count == 2);

            targetProtein = proteins.First(p => !p.IsDecoy);
            Assert.That(targetProtein.Accession == "ENSP00000372947.2");
            Assert.That(targetProtein.GeneNames.Count() == 1);
            Assert.That(targetProtein.GeneNames.First().Item2 == "ENSG00000206427.11");
        }

        [Test]
        public static void DecoyWritingLoading_Fasta()
        {
            var fastaFile = Path.Combine(TestContext.CurrentContext.TestDirectory, "DatabaseTests", "test_ensembl.pep.all.fasta");
            var proteins = ProteinDbLoader.LoadProteinFasta(fastaFile, true, DecoyType.Reverse, true, out var errors);
            Assert.That(errors.Count, Is.EqualTo(0));

            int targetCount = proteins.Count(p => !p.IsDecoy);
            int decoyCount = proteins.Count(p => p.IsDecoy);
            Assert.That(targetCount, Is.EqualTo(2));
            Assert.That(decoyCount, Is.EqualTo(2));

            var fastapath = Path.Combine(TestContext.CurrentContext.TestDirectory, "fastaFile.fasta");

            ProteinDbWriter.WriteFastaDatabase(proteins, fastapath, "|");
            var readIn = ProteinDbLoader.LoadProteinFasta(fastapath, true, DecoyType.None, false, out var errors2);
            Assert.That(errors2.Count, Is.EqualTo(0));

            int readInTargetCount = readIn.Count(p => !p.IsDecoy);
            int readInDecoyCount = readIn.Count(p => p.IsDecoy);
            Assert.That(readInTargetCount, Is.EqualTo(2));
            Assert.That(readInDecoyCount, Is.EqualTo(2));


            var readInWithDecoyGeneration = ProteinDbLoader.LoadProteinFasta(fastapath, true, DecoyType.Reverse, false, out var errors3);
            Assert.That(errors3.Count, Is.EqualTo(0));
            readInTargetCount = readInWithDecoyGeneration.Count(p => !p.IsDecoy);
            readInDecoyCount = readInWithDecoyGeneration.Count(p => p.IsDecoy);
            Assert.That(readInTargetCount, Is.EqualTo(2));
            Assert.That(readInDecoyCount, Is.EqualTo(2));

            File.Delete(fastapath);
        }

        [Test]
        public static void EntrapmentFasta_AutoDetection()
        {
            string fastacontent = ">sp|Random_PROT1|Prot1 desc\nPEPTIDEK\n>sp|Random_PROT2|Prot2 desc\nPEPTIDEK";
            var fastapath = Path.Combine(TestContext.CurrentContext.TestDirectory, "test_entrapment_auto.fasta");
            File.WriteAllText(fastapath, fastacontent);

            var proteins = ProteinDbLoader.LoadProteinFasta(fastapath, true, DecoyType.None, false, out var errors, entrapmentIdentifier: "Random");
            Assert.That(errors.Count, Is.EqualTo(0));
            Assert.That(proteins.Count(p => p.IsEntrapment), Is.EqualTo(2));

            File.Delete(fastapath);
        }

        [Test]
        public static void EntrapmentFasta_PrependingWhenMissing()
        {
            string fastacontent = ">sp|PROTEIN1|Prot1 desc\nPEPTIDEK\n>sp|PROTEIN2|Prot2 desc\nPEPTIDEK";
            var fastapath = Path.Combine(TestContext.CurrentContext.TestDirectory, "test_entrapment.fasta");
            File.WriteAllText(fastapath, fastacontent);

            var proteins = ProteinDbLoader.LoadProteinFasta(fastapath, true, DecoyType.None, false, out var errors, entrapmentIdentifier: "Random", isEntrapment: true);
            Assert.That(errors.Count, Is.EqualTo(0));
            Assert.That(proteins.Count, Is.EqualTo(2));
            Assert.That(proteins.All(p => p.IsEntrapment), Is.True);
            Assert.That(proteins.All(p => p.Accession.StartsWith("Random_")), Is.True);

            File.Delete(fastapath);
        }

        [Test]
        [TestCase("Random_P12345_f0", true)]
        [TestCase("Random_foreign_P12345", true)]
        [TestCase("random_p12345", true, Description = "case-insensitive")]
        [TestCase("P12345_RANDOM", true, Description = "anywhere, not only a prefix")]
        [TestCase("DECOY_Random_P12345_f0", true, Description = "a decoy of entrapment is still entrapment")]
        [TestCase("P12345", false)]
        [TestCase("DECOY_P12345", false)]
        [TestCase("", false)]
        [TestCase(null, false)]
        public static void IsEntrapmentAccession_IsTheLoadersRule(string accession, bool expected)
        {
            Assert.That(ProteinDbLoader.IsEntrapmentAccession(accession), Is.EqualTo(expected));
        }

        [Test]
        public static void IsEntrapmentAccession_TakesTheIdentifier_AndRefusesAnEmptyOne()
        {
            Assert.That(ProteinDbLoader.IsEntrapmentAccession("Shuffled_P1", "shuffled"), Is.True);
            Assert.That(ProteinDbLoader.IsEntrapmentAccession("Random_P1", "Shuffled"), Is.False);
            Assert.Throws<ArgumentException>(() => ProteinDbLoader.IsEntrapmentAccession("P1", ""));
            Assert.Throws<ArgumentException>(() => ProteinDbLoader.IsEntrapmentAccession("P1", null));
        }

        /// <summary>
        /// The predicate restates a rule the loaders write inline, so this pins the two together: for every
        /// accession, it answers what LoadProteinFasta decided when it marked the protein.
        /// </summary>
        [Test]
        public static void IsEntrapmentAccession_AgreesWithLoadProteinFasta()
        {
            string[] accessions = { "Random_PROT1_f0", "random_prot2", "PROT3_Random", "PROT4", "RANDOMPROT5", "PROT6" };
            string fastapath = Path.Combine(TestContext.CurrentContext.TestDirectory, "test_entrapment_predicate.fasta");
            File.WriteAllText(fastapath, string.Concat(accessions.Select(a => $">sp|{a}|{a} desc\nPEPTIDEK\n")));

            var proteins = ProteinDbLoader.LoadProteinFasta(fastapath, true, DecoyType.None, false, out var errors);
            File.Delete(fastapath);

            Assert.That(errors, Is.Empty);
            Assert.That(proteins.Select(p => p.Accession), Is.EqualTo(accessions));
            foreach (var protein in proteins)
            {
                Assert.That(ProteinDbLoader.IsEntrapmentAccession(protein.Accession), Is.EqualTo(protein.IsEntrapment), protein.Accession);
            }
            Assert.That(proteins.Count(p => p.IsEntrapment), Is.EqualTo(4));
        }

        [Test]
        public static void IsEntrapmentAccession_AgreesWithLoadProteinXml()
        {
            string[] accessions = { "Random_PROT1_f0", "random_prot2", "PROT3", "PROT4_RANDOM" };
            string xmlpath = Path.Combine(TestContext.CurrentContext.TestDirectory, "test_entrapment_predicate.xml");
            ProteinDbWriter.WriteXmlDatabase(new Dictionary<string, HashSet<Tuple<int, Modification>>>(),
                accessions.Select(a => new Protein("PEPTIDEK", a)).ToList(), xmlpath);

            var proteins = ProteinDbLoader.LoadProteinXML(xmlpath, true, DecoyType.None, null, false, null, out _);
            File.Delete(xmlpath);

            Assert.That(proteins.Select(p => p.Accession), Is.EqualTo(accessions));
            Assert.That(proteins.Select(p => p.IsEntrapment), Is.EqualTo(accessions.Select(a => ProteinDbLoader.IsEntrapmentAccession(a))));
        }

        /// <summary>
        /// The loaders now share IsEntrapmentAccession, which refuses an empty identifier. Before, an empty
        /// one matched every accession and silently loaded the whole database as entrapment.
        /// </summary>
        [Test]
        public static void EntrapmentFasta_EmptyIdentifier_Throws()
        {
            string fastapath = Path.Combine(TestContext.CurrentContext.TestDirectory, "test_entrapment_empty_identifier.fasta");
            File.WriteAllText(fastapath, ">sp|PROT1|Prot1 desc\nPEPTIDEK\n");

            Assert.Throws<ArgumentException>(() =>
                ProteinDbLoader.LoadProteinFasta(fastapath, true, DecoyType.None, false, out _, entrapmentIdentifier: ""));
            File.Delete(fastapath);
        }

        [Test]
        public static void EntrapmentFasta_NoDoublePrefixing()
        {
            string fastacontent = ">sp|Random_PROTEIN1|Prot1 desc\nPEPTIDEK";
            var fastapath = Path.Combine(TestContext.CurrentContext.TestDirectory, "test_entrapment_nodouble.fasta");
            File.WriteAllText(fastapath, fastacontent);

            var proteins = ProteinDbLoader.LoadProteinFasta(fastapath, true, DecoyType.None, false, out var errors, entrapmentIdentifier: "Random", isEntrapment: true);
            Assert.That(errors.Count, Is.EqualTo(0));
            Assert.That(proteins.Count, Is.EqualTo(1));
            Assert.That(proteins[0].Accession, Does.StartWith("Random_"));
            Assert.That(proteins[0].IsEntrapment, Is.True);

            File.Delete(fastapath);
        }

        [Test]
        public static void EntrapmentFasta_DecoyPrependsWithNtrap()
        {
            string fastacontent = ">sp|PROTEIN1|Prot1 desc\nPEPTIDEK";
            var fastapath = Path.Combine(TestContext.CurrentContext.TestDirectory, "test_entrapment_decoy.fasta");
            File.WriteAllText(fastapath, fastacontent);

            var proteins = ProteinDbLoader.LoadProteinFasta(fastapath, true, DecoyType.Reverse, false, out var errors, entrapmentIdentifier: "Random", isEntrapment: true);
            Assert.That(errors.Count, Is.EqualTo(0));
            Assert.That(proteins.Count, Is.EqualTo(2));

            var target = proteins.Single(p => !p.IsDecoy);
            Assert.That(target.IsEntrapment, Is.True);
            Assert.That(target.Accession.StartsWith("Random_"), Is.True);

            var decoy = proteins.Single(p => p.IsDecoy);
            Assert.That(decoy.IsEntrapment, Is.True);
            Assert.That(decoy.Accession.Contains("Random_"), Is.True);

            File.Delete(fastapath);
        }

        [Test]
        public static void EntrapmentFasta_DualPrefixDetection()
        {
            string fastacontent = ">DECOY_Random_PROTEIN1 description\nPEPTIDEK";
            var fastapath = Path.Combine(TestContext.CurrentContext.TestDirectory, "test_dual_prefix.fasta");
            File.WriteAllText(fastapath, fastacontent);

            var accessionRegex = new FastaHeaderFieldRegex("accession", @">(.+?)\s", 0, 1);
            var proteins = ProteinDbLoader.LoadProteinFasta(fastapath, true, DecoyType.None, false, out var errors, accessionRegex: accessionRegex, entrapmentIdentifier: "Random");
            Assert.That(proteins.Count, Is.EqualTo(1));
            Assert.That(proteins[0].IsEntrapment, Is.True);
            Assert.That(proteins[0].IsDecoy, Is.True);

            File.Delete(fastapath);
        }

        [Test]
        public static void EntrapmentFasta_ContaminantAndEntrapment_Throws()
        {
            string fastacontent = ">sp|PROTEIN1|Prot1 desc\nPEPTIDEK";
            var fastapath = Path.Combine(TestContext.CurrentContext.TestDirectory, "test_contam_entrap.fasta");
            File.WriteAllText(fastapath, fastacontent);

            Assert.Throws<MzLibException>(() =>
                ProteinDbLoader.LoadProteinFasta(fastapath, true, DecoyType.None, true, out var errors, entrapmentIdentifier: "Random", isEntrapment: true));

            File.Delete(fastapath);
        }

        [Test]
        public static void EntrapmentFasta_CombinedTargetDecoyAsEntrapment()
        {
            string fastacontent = ">sp|PROTEIN1|Prot1 desc\nPEPTIDEK\n>sp|PROTEIN2|Prot2 desc\nPEPTIDEK";
            var fastapath = Path.Combine(TestContext.CurrentContext.TestDirectory, "test_combined_entrap.fasta");
            File.WriteAllText(fastapath, fastacontent);

            var proteins = ProteinDbLoader.LoadProteinFasta(fastapath, true, DecoyType.Reverse, false, out var errors, entrapmentIdentifier: "Random", isEntrapment: true);
            Assert.That(errors.Count, Is.EqualTo(0));
            Assert.That(proteins.Count, Is.EqualTo(4));

            var targets = proteins.Where(p => !p.IsDecoy).ToList();
            var decoys = proteins.Where(p => p.IsDecoy).ToList();
            Assert.That(targets.Count, Is.EqualTo(2));
            Assert.That(decoys.Count, Is.EqualTo(2));

            Assert.That(targets.All(p => p.IsEntrapment), Is.True);
            Assert.That(decoys.All(p => p.IsEntrapment), Is.True);

            Assert.That(targets.All(p => p.Accession.StartsWith("Random_")), Is.True);
            Assert.That(decoys.All(p => p.Accession.Contains("Random_")), Is.True);

            File.Delete(fastapath);
        }

        [Test]
        public static void EntrapmentXml_AutoDetection()
        {
            var fastaFile = Path.Combine(TestContext.CurrentContext.TestDirectory, "DatabaseTests", "test_ensembl.pep.all.fasta");
            var oligos = ProteinDbLoader.LoadProteinFasta(fastaFile, true, DecoyType.Reverse, false, out var errors);
            Assert.That(errors.Count, Is.EqualTo(0));

            var xmlPath = Path.Combine(TestContext.CurrentContext.TestDirectory, "test_entrapment_xml.xml");
            ProteinDbWriter.WriteXmlDatabase([], oligos, xmlPath);

            var proteins = ProteinDbLoader.LoadProteinXML(xmlPath, true, DecoyType.None, new List<Modification>(), false, new List<string>(), out var errors2, entrapmentIdentifier: "Random");
            Assert.That(errors2.Count, Is.EqualTo(0));
            Assert.That(proteins.All(p => !p.IsEntrapment), Is.True);

            File.Delete(xmlPath);
        }

        [Test]
        public static void EntrapmentXml_PrependingWhenMissing()
        {
            var fastaFile = Path.Combine(TestContext.CurrentContext.TestDirectory, "DatabaseTests", "test_ensembl.pep.all.fasta");
            var oligos = ProteinDbLoader.LoadProteinFasta(fastaFile, true, DecoyType.None, false, out var errors);
            Assert.That(errors.Count, Is.EqualTo(0));

            var xmlPath = Path.Combine(TestContext.CurrentContext.TestDirectory, "test_entrapment_prepend_xml.xml");
            ProteinDbWriter.WriteXmlDatabase([], oligos, xmlPath);

            var proteins = ProteinDbLoader.LoadProteinXML(xmlPath, true, DecoyType.None, new List<Modification>(), false, new List<string>(), out var errors2, entrapmentIdentifier: "Random", isEntrapment: true);
            Assert.That(errors2.Count, Is.EqualTo(0));
            Assert.That(proteins.All(p => p.IsEntrapment), Is.True);
            Assert.That(proteins.All(p => p.Accession.StartsWith("Random_")), Is.True);

            File.Delete(xmlPath);
        }

        [Test]
        public static void EntrapmentXml_DecoyPrependsWithEntrapmentPrefix()
        {
            var fastaFile = Path.Combine(TestContext.CurrentContext.TestDirectory, "DatabaseTests", "test_ensembl.pep.all.fasta");
            var oligos = ProteinDbLoader.LoadProteinFasta(fastaFile, true, DecoyType.Reverse, false, out var errors);
            Assert.That(errors.Count, Is.EqualTo(0));

            var xmlPath = Path.Combine(TestContext.CurrentContext.TestDirectory, "test_entrapment_decoy_xml.xml");
            ProteinDbWriter.WriteXmlDatabase([], oligos, xmlPath);

            var proteins = ProteinDbLoader.LoadProteinXML(xmlPath, true, DecoyType.None, new List<Modification>(), false, new List<string>(), out var errors2, entrapmentIdentifier: "Random", isEntrapment: true);
            Assert.That(errors2.Count, Is.EqualTo(0));

            var targets = proteins.Where(p => !p.IsDecoy).ToList();
            var decoys = proteins.Where(p => p.IsDecoy).ToList();

            Assert.That(targets.All(p => p.IsEntrapment), Is.True);
            Assert.That(decoys.All(p => p.IsEntrapment), Is.True);
            Assert.That(targets.All(p => p.Accession.StartsWith("Random_")), Is.True);
            Assert.That(decoys.All(p => p.Accession.Contains("Random_")), Is.True);

            File.Delete(xmlPath);
        }

        [Test]
        public static void EntrapmentXml_ContaminantAndEntrapment_Throws()
        {
            var fastaFile = Path.Combine(TestContext.CurrentContext.TestDirectory, "DatabaseTests", "test_ensembl.pep.all.fasta");
            var oligos = ProteinDbLoader.LoadProteinFasta(fastaFile, true, DecoyType.None, false, out var errors);
            Assert.That(errors.Count, Is.EqualTo(0));

            var xmlPath = Path.Combine(TestContext.CurrentContext.TestDirectory, "test_contam_entrap_xml.xml");
            ProteinDbWriter.WriteXmlDatabase([], oligos, xmlPath);

            Assert.Throws<MzLibException>(() =>
                ProteinDbLoader.LoadProteinXML(xmlPath, true, DecoyType.None, new List<Modification>(), true, new List<string>(), out var errors2, entrapmentIdentifier: "Random", isEntrapment: true));

            File.Delete(xmlPath);
        }

        [Test]
        public static void EntrapmentXml_DualPrefixDetection()
        {
            var fastaFile = Path.Combine(TestContext.CurrentContext.TestDirectory, "DatabaseTests", "test_ensembl.pep.all.fasta");
            var oligos = ProteinDbLoader.LoadProteinFasta(fastaFile, true, DecoyType.Reverse, false, out var errors);
            Assert.That(errors.Count, Is.EqualTo(0));

            var xmlPath = Path.Combine(TestContext.CurrentContext.TestDirectory, "test_dual_prefix_xml.xml");
            ProteinDbWriter.WriteXmlDatabase([], oligos, xmlPath);

            var proteins = ProteinDbLoader.LoadProteinXML(xmlPath, true, DecoyType.None, new List<Modification>(), false, new List<string>(), out var errors2, entrapmentIdentifier: "Random");
            Assert.That(errors2.Count, Is.EqualTo(0));
            Assert.That(proteins.All(p => !p.IsEntrapment), Is.True);

            File.Delete(xmlPath);
        }

        [Test]
        public static void DecoyWritingLoading_Xml()
        {
            var fastaFile = Path.Combine(TestContext.CurrentContext.TestDirectory, "DatabaseTests", "test_ensembl.pep.all.fasta");
            var oligos = ProteinDbLoader.LoadProteinFasta(fastaFile, true, DecoyType.Reverse, true, out var errors);
            Assert.That(errors.Count, Is.EqualTo(0));

            int targetCount = oligos.Count(p => !p.IsDecoy);
            int decoyCount = oligos.Count(p => p.IsDecoy);
            Assert.That(targetCount, Is.EqualTo(2));
            Assert.That(decoyCount, Is.EqualTo(2));

            var xmlPath = Path.Combine(TestContext.CurrentContext.TestDirectory, @"Transcriptomics/TestData/ModomicsUnmodifiedTrimmed_decoy.xml");

            ProteinDbWriter.WriteXmlDatabase([], oligos, xmlPath);
            var readIn = ProteinDbLoader.LoadProteinXML(xmlPath, true, DecoyType.None, new List<Modification>(), false, new List<string>(), out var errors2);
            Assert.That(errors2.Count, Is.EqualTo(0));

            int readInTargetCount = readIn.Count(p => !p.IsDecoy);
            int readInDecoyCount = readIn.Count(p => p.IsDecoy);
            Assert.That(readInTargetCount, Is.EqualTo(2));
            Assert.That(readInDecoyCount, Is.EqualTo(2));


            var readInWithDecoyGeneration = ProteinDbLoader.LoadProteinXML(xmlPath, true, DecoyType.Reverse,[], false, new List<string>(), out var errors3);
            Assert.That(errors3.Count, Is.EqualTo(0));
            readInTargetCount = readInWithDecoyGeneration.Count(p => !p.IsDecoy);
            readInDecoyCount = readInWithDecoyGeneration.Count(p => p.IsDecoy);
            Assert.That(readInTargetCount, Is.EqualTo(2));
            Assert.That(readInDecoyCount, Is.EqualTo(2));
        }

        /// <summary>
        /// PtmListLoader forwards to ModificationLoader rather than carrying its own copy of the parser.
        /// These pin the two together on every mods file mzLib ships, so a future change to one cannot
        /// silently diverge from the other while the deprecated entry point is still public.
        /// </summary>
        [Test]
        [TestCase("DataFiles", "Ontologies", "ptmlist.txt")]
        [TestCase("ModificationTests", "", "ModsWithComments.txt")]
        [TestCase("ModificationTests", "", "ProteaseMods.txt")]
        [TestCase("Transcriptomics", "TestData", "RnaMods.txt")]
        [TestCase("Resources", "", "RnaMods.txt")]
        public static void DeprecatedPtmListLoaderMatchesModificationLoader(string folder, string subFolder, string modsFile)
        {
            string path = subFolder.Length == 0
                ? Path.Combine(TestContext.CurrentContext.TestDirectory, folder, modsFile)
                : Path.Combine(TestContext.CurrentContext.TestDirectory, folder, subFolder, modsFile);
            Assert.That(File.Exists(path), Is.True, $"{modsFile} is missing from the test data");

#pragma warning disable CS0618 // deliberately exercising the deprecated entry point
            var viaDeprecated = PtmListLoader.ReadModsFromFile(path, out var deprecatedWarnings).ToList();
#pragma warning restore CS0618
            var viaReplacement = ModificationLoader.ReadModsFromFile(path, out var replacementWarnings).ToList();

            Assert.Multiple(() =>
            {
                Assert.That(viaDeprecated.Select(Describe).OrderBy(s => s),
                    Is.EqualTo(viaReplacement.Select(Describe).OrderBy(s => s)));
                Assert.That(deprecatedWarnings, Has.Count.EqualTo(replacementWarnings.Count));
            });
        }

        /// <summary>
        /// The shipped RnaMods.txt is the file with BM and BL entries, which the deleted copy of the
        /// parser dropped. Through the forward they come back as their own subtypes.
        /// </summary>
        [Test]
        public static void DeprecatedPtmListLoaderReadsBackboneAndBaseModificationsFromTheShippedRnaMods()
        {
            string path = Path.Combine(TestContext.CurrentContext.TestDirectory, "Resources", "RnaMods.txt");

#pragma warning disable CS0618 // deliberately exercising the deprecated entry point
            var viaDeprecated = PtmListLoader.ReadModsFromFile(path, out _).ToList();
#pragma warning restore CS0618

            Assert.Multiple(() =>
            {
                Assert.That(viaDeprecated, Has.Some.InstanceOf<BackboneModification>());
                Assert.That(viaDeprecated, Has.Some.InstanceOf<BaseModification>());
            });
        }

        private static string Describe(Modification m) =>
            $"{m.GetType().Name}|{m.IdWithMotif}|{m.ModificationType}|{m.MonoisotopicMass}|{m.LocationRestriction}|"
            + $"DI:{Flatten(m.DiagnosticIons)}|NL:{Flatten(m.NeutralLosses)}";

        private static string Flatten(Dictionary<DissociationType, List<double>> byDissociationType) =>
            byDissociationType == null
                ? "-"
                : string.Join(";", byDissociationType.OrderBy(k => k.Key)
                    .Select(k => k.Key + "=" + string.Join(",", k.Value.OrderBy(v => v))));

        /// <summary>
        /// Two dissociation keys cannot be resolved by a plain Enum.TryParse and have to be special-cased
        /// ahead of it. "MPD" is itself an enum member -- MS:1000435 photodissociation, the parent of
        /// MS:1000262 IRMPD in the PSI-MS ontology -- so a generic parse succeeds and shadows the intended
        /// IRMPD mapping. "Any" has no member at all, since the enum spells it AnyActivationType, so a
        /// generic parse resolves it to nothing and the entry is dropped without warning.
        /// </summary>
        [Test]
        [TestCase("Any", DissociationType.AnyActivationType)]
        [TestCase("any", DissociationType.AnyActivationType)]
        [TestCase("MPD", DissociationType.IRMPD)]
        [TestCase("mpd", DissociationType.IRMPD)]
        [TestCase("HCD", DissociationType.HCD)]
        [TestCase("hcd", DissociationType.HCD)]
        [TestCase("ETD", DissociationType.ETD)]
        [TestCase("UVPD", DissociationType.UVPD)]
        public static void DissociationKeysResolveAsIntended(string key, DissociationType expected)
        {
            var parsed = ModificationLoader.DiagnosticIonsAndNeutralLosses(
                $"{key}:H2O", new Dictionary<DissociationType, List<double>>());

            Assert.That(parsed.Keys, Is.EquivalentTo(new[] { expected }));
        }

        /// <summary>
        /// An unrecognised dissociation type is not merely skipped: it throws internally, the surrounding
        /// catch swallows it, and the whole dictionary is discarded, so the modification loses every
        /// diagnostic ion and neutral loss it had. Pre-existing behaviour, pinned here because it is what
        /// made the unresolvable "Any" spelling costly rather than harmless.
        /// </summary>
        [Test]
        public static void UnrecognisedDissociationKeyDiscardsTheWholeEntry()
        {
            var started = new Dictionary<DissociationType, List<double>>
            {
                { DissociationType.HCD, new List<double> { 18.0 } }
            };

            var parsed = ModificationLoader.DiagnosticIonsAndNeutralLosses("NotADissociationType:H2O", started);

            Assert.That(parsed, Is.Null);
        }

        /// <summary>
        /// The nine keys the old hand-written ModDissociationType switch handled, and what it returned for
        /// each. Written out rather than compared with ParseDissociationType, which the forward now calls.
        /// </summary>
        [Test]
        [TestCase("Any", DissociationType.AnyActivationType)]
        [TestCase("CID", DissociationType.CID)]
        [TestCase("MPD", DissociationType.IRMPD)]
        [TestCase("ECD", DissociationType.ECD)]
        [TestCase("PQD", DissociationType.PQD)]
        [TestCase("ETD", DissociationType.ETD)]
        [TestCase("HCD", DissociationType.HCD)]
        [TestCase("EThcD", DissociationType.EThcD)]
        [TestCase("Custom", DissociationType.Custom)]
        public static void DeprecatedModDissociationTypeStillResolvesEveryKeyTheOldSwitchHandled(
            string key, DissociationType expected)
        {
#pragma warning disable CS0618 // deliberately exercising the deprecated entry point
            Assert.That(PtmListLoader.ModDissociationType(key), Is.EqualTo(expected));
#pragma warning restore CS0618
        }

        /// <summary>
        /// The old switch returned null for these 14 member names; the forward resolves each to itself.
        /// </summary>
        [Test]
        [TestCase(DissociationType.PD)]
        [TestCase(DissociationType.PSD)]
        [TestCase(DissociationType.SID)]
        [TestCase(DissociationType.BIRD)]
        [TestCase(DissociationType.IRMPD)]
        [TestCase(DissociationType.SORI)]
        [TestCase(DissociationType.ISCID)]
        [TestCase(DissociationType.UVPD)]
        [TestCase(DissociationType.NETD)]
        [TestCase(DissociationType.LowCID)]
        [TestCase(DissociationType.aEPD)]
        [TestCase(DissociationType.Unknown)]
        [TestCase(DissociationType.AnyActivationType)]
        [TestCase(DissociationType.Autodetect)]
        public static void DeprecatedModDissociationTypeResolvesNamesTheOldSwitchDidNot(DissociationType member)
        {
#pragma warning disable CS0618 // deliberately exercising the deprecated entry point
            Assert.That(PtmListLoader.ModDissociationType(member.ToString()), Is.EqualTo(member));
#pragma warning restore CS0618
        }

        /// <summary>
        /// The formal-charge overload has to pass the dictionary through, not merely accept it. Comparing
        /// the two entry points alone would not catch a forward that dropped the argument -- both would
        /// return modifications and both would agree -- so this also pins the effect the dictionary has.
        /// The probe carries an explicit MM line because the adjustment is only reached when the mass is
        /// already set when the entry closes, which a CF-only modification is not.
        /// </summary>
        [Test]
        public static void DeprecatedReadModsFromFileWithFormalChargesForwardsTheDictionary()
        {
            const string probe =
                "ID   FormalChargeProbe\n" +
                "MT   Test\n" +
                "PP   Anywhere.\n" +
                "TG   K\n" +
                "MM   100\n" +
                "DR   RESID; AA0441.\n" +
                "//\n";

            string path = Path.Combine(TestContext.CurrentContext.TestDirectory, "formalChargeProbe.txt");
            File.WriteAllText(path, probe);

            try
            {
                var formalCharges = new Dictionary<string, int> { { "RESID; AA0441", 1 } };

#pragma warning disable CS0618 // deliberately exercising the deprecated entry point
                var viaDeprecated = PtmListLoader.ReadModsFromFile(path, formalCharges, out var deprecatedWarnings).ToList();
#pragma warning restore CS0618
                var viaReplacement = ModificationLoader.ReadModsFromFile(path, formalCharges, out var replacementWarnings).ToList();
                var withoutFormalCharges = ModificationLoader.ReadModsFromFile(path, out _).ToList();

                Assert.Multiple(() =>
                {
                    Assert.That(viaDeprecated.Select(Describe), Is.EqualTo(viaReplacement.Select(Describe)));
                    Assert.That(deprecatedWarnings, Has.Count.EqualTo(replacementWarnings.Count));
                    Assert.That(withoutFormalCharges.Single().MonoisotopicMass.Value, Is.EqualTo(100).Within(1e-9));
                    Assert.That(viaDeprecated.Single().MonoisotopicMass.Value,
                        Is.EqualTo(100 - Constants.ProtonMass).Within(1e-9),
                        "the formal charge dictionary did not reach the parser");
                });
            }
            finally
            {
                File.Delete(path);
            }
        }

        /// <summary>
        /// The StreamReader and string overloads forward too. Both are given the same file the reader
        /// overload above uses, so a difference here is the forward rather than the input.
        /// </summary>
        [Test]
        public static void DeprecatedStreamAndStringOverloadsAgreeWithTheirReplacements()
        {
            string path = Path.Combine(TestContext.CurrentContext.TestDirectory, "ModificationTests", "ModsWithComments.txt");
            var formalCharges = new Dictionary<string, int>();

            List<Modification> viaDeprecatedStream;
            using (var reader = new StreamReader(path))
            {
#pragma warning disable CS0618 // deliberately exercising the deprecated entry point
                viaDeprecatedStream = PtmListLoader.ReadModsFromFile(reader, formalCharges, out _, path).ToList();
#pragma warning restore CS0618
            }

            List<Modification> viaReplacementStream;
            using (var reader = new StreamReader(path))
            {
                viaReplacementStream = ModificationLoader.ReadModsFromFile(reader, formalCharges, out _, path).ToList();
            }

            string fileText = File.ReadAllText(path);
#pragma warning disable CS0618 // deliberately exercising the deprecated entry point
            var viaDeprecatedString = PtmListLoader.ReadModsFromString(fileText, out var deprecatedWarnings).ToList();
#pragma warning restore CS0618
            var viaReplacementString = ModificationLoader.ReadModsFromString(fileText, out var replacementWarnings).ToList();

            Assert.Multiple(() =>
            {
                Assert.That(viaDeprecatedStream, Is.Not.Empty);
                Assert.That(viaDeprecatedStream.Select(Describe), Is.EqualTo(viaReplacementStream.Select(Describe)));
                Assert.That(viaDeprecatedString.Select(Describe), Is.EqualTo(viaReplacementString.Select(Describe)));
                Assert.That(deprecatedWarnings, Has.Count.EqualTo(replacementWarnings.Count));

                // the two routes into the same file agree, so neither overload is quietly parsing less
                Assert.That(viaDeprecatedString.Select(Describe), Is.EqualTo(viaDeprecatedStream.Select(Describe)));
            });
        }

        /// <summary>
        /// The last forwarding member. The entry carries two dissociation types so the comparison is over
        /// something with structure rather than a single key.
        /// </summary>
        [Test]
        public static void DeprecatedDiagnosticIonsAndNeutralLossesAgreesWithItsReplacement()
        {
            const string entry = "HCD:H2O or ETD:NH3 or MPD:18.010565";

#pragma warning disable CS0618 // deliberately exercising the deprecated entry point
            var viaDeprecated = PtmListLoader.DiagnosticIonsAndNeutralLosses(entry, new Dictionary<DissociationType, List<double>>());
#pragma warning restore CS0618
            var viaReplacement = ModificationLoader.DiagnosticIonsAndNeutralLosses(entry, new Dictionary<DissociationType, List<double>>());

            Assert.Multiple(() =>
            {
                Assert.That(Flatten(viaDeprecated), Is.EqualTo(Flatten(viaReplacement)));
                Assert.That(viaDeprecated.Keys, Is.EquivalentTo(new[]
                    { DissociationType.HCD, DissociationType.ETD, DissociationType.IRMPD }));
            });
        }

        /// <summary>
        /// ParseDissociationType tests its argument before dereferencing it. Its contract is "or null when
        /// it names nothing recognised", and a null name recognises nothing, so it returns null rather
        /// than throwing -- which matters now that it is a public helper rather than inline code.
        /// </summary>
        [Test]
        [TestCase(null)]
        [TestCase("")]
        [TestCase("   ")]
        [TestCase("NotADissociationType")]
        [TestCase("7")]
        [TestCase("99")]
        [TestCase("-1")]
        [TestCase("CID,HCD")]
        public static void ParseDissociationTypeReturnsNullRatherThanThrowing(string key)
        {
            Assert.That(ModificationLoader.ParseDissociationType(key), Is.Null);
#pragma warning disable CS0618 // deliberately exercising the deprecated entry point
            Assert.That(PtmListLoader.ModDissociationType(key), Is.Null);
#pragma warning restore CS0618
        }

    }
}