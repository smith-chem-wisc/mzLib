using System;
using System.Collections.Generic;
using System.ComponentModel;
using System.Linq;
using System.Threading;
using System.Threading.Tasks;
using Chemistry;
using MassSpectrometry;
using NUnit.Framework;
using Omics.Fragmentation;
using Omics.Modifications;
using Omics.SequenceConversion;
using Omics.SpectrumMatch;
using PredictionClients.Koina.AbstractClasses;
using PredictionClients.Koina.Util;
using Proteomics;
using Proteomics.ProteolyticDigestion;
using Readers.ProForma;
using PredictionClients.Koina.SupportedModels.CCSModels;
using PredictionClients.Koina.SupportedModels.CrosslinkIntensityModels;
using PredictionClients.Koina.SupportedModels.FlyabilityModels;
using PredictionClients.Koina.SupportedModels.FragmentIntensityModels;
using PredictionClients.Koina.SupportedModels.RetentionTimeModels;

namespace Test.KoinaTests
{
    /// <summary>
    /// Drives the full batched prediction pipeline (validation -> ToBatchedRequests -> transport
    /// -> ResponseToPredictions -> realignment) for each model family without network, by
    /// overriding the SendInferenceRequestAsync seam with a canned response.
    /// </summary>
    [TestFixture]
    public class KoinaPipelineTests
    {
        // One peptide, two fragments — shared by the intensity-style families.
        private const string IntensityJson =
            "{\"outputs\":[" +
            "{\"name\":\"annotation\",\"datatype\":\"BYTES\",\"shape\":[2],\"data\":[\"b1+1\",\"y1+1\"]}," +
            "{\"name\":\"mz\",\"datatype\":\"FP32\",\"shape\":[2],\"data\":[100.0,200.0]}," +
            "{\"name\":\"intensities\",\"datatype\":\"FP32\",\"shape\":[2],\"data\":[0.5,0.6]}]}";

        [Test]
        public void FragmentIntensity_Predict_RunsPipelineWithFakeTransport()
        {
            var predictions = new FakeFragmentModel().Predict(new List<FragmentIntensityPredictionInput>
            {
                new("PEPTIDEK", 2, 30, null, null)
            });

            Assert.That(predictions.Count, Is.EqualTo(1));
            Assert.That(predictions[0].FragmentAnnotations, Is.EquivalentTo(new[] { "b1+1", "y1+1" }));
            Assert.That(predictions[0].FragmentIntensities, Is.EquivalentTo(new[] { 0.5, 0.6 }));
        }

        private const string CarbamidomethylPeptide = "PEPTIDEC[Common Fixed:Carbamidomethyl on C]K";

        [TestCase(CarbamidomethylPeptide, false, CarbamidomethylPeptide, FragmentIonMappingMode.MapToValidatedFullSequence)]
        [TestCase(CarbamidomethylPeptide, false, CarbamidomethylPeptide, FragmentIonMappingMode.MapToInputFullSequence)]
        [TestCase("PEPTIDEC[UNIMOD:4]K", true, "PEPTIDEC[Unimod:Carbamidomethyl on C]K", FragmentIonMappingMode.MapToValidatedFullSequence)]
        [TestCase("PEPTIDEC[UNIMOD:4]K", true, "PEPTIDEC[Unimod:Carbamidomethyl on C]K", FragmentIonMappingMode.MapToInputFullSequence)]
        public void FragmentIntensity_ModifiedPeptide_BuildsALibrarySpectrum(string sequence, bool proForma, string expectedLabel, FragmentIonMappingMode mappingMode)
        {
            var model = new CannedHcdModel(mappingMode);
            var input = new FragmentIntensityPredictionInput(sequence, 2, 30, null, null) { SequenceParser = proForma ? ProFormaSequenceParser.Instance : null };

            var predictions = model.Predict(new List<FragmentIntensityPredictionInput> { input });
            var spectra = model.GenerateLibrarySpectraFromPredictions(new double?[] { 12.0 }, out _);

            Assert.That(SentSequences(model.Requests), Is.EqualTo(new[] { "PEPTIDEC[UNIMOD:4]K" }));
            Assert.That(predictions[0].ValidatedFullSequence, Is.EqualTo(sequence));
            Assert.That(predictions[0].SequenceParser, Is.SameAs(input.SequenceParser));
            Assert.That(spectra.Count, Is.EqualTo(1));
            Assert.That(spectra[0].Sequence, Is.EqualTo(expectedLabel), "an mzLib name keeps its label; any other format gets an mzLib one");
            Assert.That(spectra[0].PrecursorMz, Is.EqualTo(new PeptideWithSetModifications(CarbamidomethylPeptide).MonoisotopicMass.ToMz(2)).Within(1e-4));
            Assert.That(spectra[0].PrecursorMz - new PeptideWithSetModifications("PEPTIDECK").MonoisotopicMass.ToMz(2), Is.EqualTo(57.02146 / 2).Within(1e-3));
            Assert.That(FragmentMz(spectra[0], ProductType.y, 3) - UnmodifiedFragmentMz("PEPTIDECK", ProductType.y, 3), Is.EqualTo(57.02146).Within(1e-3));
        }

        [Test]
        public void FragmentIntensity_TmtLabeledPeptide_BuildsALibrarySpectrum(
            [Values(FragmentIonMappingMode.MapToValidatedFullSequence, FragmentIonMappingMode.MapToInputFullSequence)] FragmentIonMappingMode mappingMode)
        {
            const string sequence = "[Multiplex Label:TMT6-plex on X]PEPTIDEK";
            var model = new CannedTmtModel(mappingMode);

            var predictions = model.Predict(new List<FragmentIntensityPredictionInput> { new(sequence, 2, 30, null, "HCD") });
            var spectra = model.GenerateLibrarySpectraFromPredictions(new double?[] { 12.0 }, out _);

            Assert.That(SentSequences(model.Requests), Is.EqualTo(new[] { "[UNIMOD:737]-PEPTIDEK" }));
            Assert.That(predictions[0].ValidatedFullSequence, Is.EqualTo("[Multiplex Label:TMT6-plex on X]PEPTIDEK"));
            Assert.That(spectra.Count, Is.EqualTo(1));
            var labeled = new PeptideWithSetModifications("[Multiplex Label:TMT6-plex on X]PEPTIDEK");
            Assert.That(spectra[0].PrecursorMz, Is.EqualTo(labeled.MonoisotopicMass.ToMz(2)).Within(1e-4));
            Assert.That(FragmentMz(spectra[0], ProductType.b, 2) - UnmodifiedFragmentMz("PEPTIDEK", ProductType.b, 2), Is.EqualTo(229.16293).Within(1e-3));
            Assert.That(spectra[0].Sequence, Is.EqualTo(sequence), "a name mzLib knows keeps its label");
        }

        private static Modification Catalog(string type, string id) =>
            Mods.AllProteinModsList.Single(m => m.ModificationType == type && m.IdWithMotif == id);

        private static PeptideWithSetModifications Digested(string protein, string protease, Modification[] fixedMods, Modification[] variableMods, Func<PeptideWithSetModifications, bool> pick) =>
            new Protein(protein, "P")
                .Digest(new DigestionParams(protease, maxMissedCleavages: 0, minPeptideLength: 1, maxModsForPeptides: 2), fixedMods.ToList(), variableMods.ToList())
                .First(pick);

        [TestCase("ProForma", "PEPSIDECK", "PEPSIDEC[UNIMOD:4]K")]
        [TestCase("FullSequence", "PEPTIDEK", "PEPTIDEK")]
        [TestCase("MassShifts", "GLSWDEFK", "GLSWDEFK")]
        public void FragmentIntensity_AllowListModelRemovingAModification_BuildsTheInputWithIt(string writer, string baseSequence, string sent)
        {
            var peptide = baseSequence switch
            {
                "PEPSIDECK" => Digested(baseSequence, "trypsin", new[] { Catalog("Common Fixed", "Carbamidomethyl on C") },
                    new[] { Catalog("Common Biological", "Phosphorylation on S") }, p => p.AllModsOneIsNterminus.Count == 2),
                "PEPTIDEK" => Digested(baseSequence, "trypsin", new[] { Catalog("Multiplex Label", "TMT6-plex on X"), Catalog("Multiplex Label", "TMT6-plex on K") },
                    Array.Empty<Modification>(), p => p.AllModsOneIsNterminus.Count == 2),
                _ => Digested(baseSequence, "trypsin", Array.Empty<Modification>(),
                    new[] { Catalog("UniProt", "3'-geranyl-2',N2-cyclotryptophan on W") }, p => p.AllModsOneIsNterminus.Count == 1),
            };
            var (sequence, parser) = writer switch
            {
                "ProForma" => (peptide.ToProFormaString(), (ISequenceParser?)ProFormaSequenceParser.Instance),
                "MassShifts" => (peptide.FullSequenceWithMassShifts, MassShiftSequenceParser.Instance),
                _ => (peptide.FullSequence, null)
            };
            var model = new CannedHcdModel(FragmentIonMappingMode.MapToInputFullSequence, SequenceConversionHandlingMode.RemoveIncompatibleElements);

            var predictions = model.Predict(new List<FragmentIntensityPredictionInput> { new(sequence, 2, 30, null, null) { SequenceParser = parser } });
            var spectra = model.GenerateLibrarySpectraFromPredictions(new double?[] { 1.0 }, out _);

            Assert.That(SentSequences(model.Requests), Is.EqualTo(new[] { sent }));
            Assert.That(model.ValidInputsMask, Is.EqualTo(new[] { true }), predictions[0].Warning?.Message);
            Assert.That(spectra.Count, Is.EqualTo(1));
            Assert.That(spectra[0].PrecursorMz, Is.EqualTo(peptide.MonoisotopicMass.ToMz(2)).Within(1e-4));
            if (parser == null)
                Assert.That(spectra[0].Sequence, Is.EqualTo(sequence), "the label names the modification the masses include");
        }

        [TestCase("GLSADEFK", "Unimod", "Ala->Val on A")]
        [TestCase("GLSDEFQ", "Unimod", "Dehydrated on Q")]
        public void FragmentIntensity_MassShiftAnRnaModificationAlsoMatches_BuildsTheProteinModification(string protein, string type, string id)
        {
            var peptide = Digested(protein, "trypsin", Array.Empty<Modification>(), new[] { Catalog(type, id) }, p => p.AllModsOneIsNterminus.Count == 1);
            var model = new CannedHcdModel(FragmentIonMappingMode.MapToInputFullSequence, SequenceConversionHandlingMode.RemoveIncompatibleElements);
            var input = new FragmentIntensityPredictionInput(peptide.FullSequenceWithMassShifts, 2, 30, null, null) { SequenceParser = MassShiftSequenceParser.Instance };

            var predictions = model.Predict(new List<FragmentIntensityPredictionInput> { input });
            var spectra = model.GenerateLibrarySpectraFromPredictions(new double?[] { 1.0 }, out _);

            Assert.That(spectra.Count, Is.EqualTo(1), predictions[0].Warning?.Message);
            var rnaNames = Mods.AllRnaModsList.Select(m => $"[{m.ModificationType}:{m.IdWithMotif}]").ToHashSet();
            Assert.That(rnaNames.Any(spectra[0].Sequence.Contains), Is.False, spectra[0].Sequence);
            Assert.That(spectra[0].PrecursorMz, Is.EqualTo(peptide.MonoisotopicMass.ToMz(2)).Within(1e-4));
        }

        [Test]
        public void FragmentIntensity_MapToInputFullSequence_PeptideMzLibCannotBuildFailsAlone()
        {
            ModificationMotif.TryGetMotif("K", out var motifK);
            var nameless = new Modification(_originalId: "Nameless", _modificationType: "Custom", _target: motifK,
                _locationRestriction: "Anywhere.", _monoisotopicMass: 100.0);
            var custom = Digested("PEPKR", "top-down", Array.Empty<Modification>(), new[] { nameless }, p => p.AllModsOneIsNterminus.Count == 1);
            var model = new CannedHcdModel(FragmentIonMappingMode.MapToInputFullSequence, SequenceConversionHandlingMode.RemoveIncompatibleElements);

            var predictions = model.Predict(new List<FragmentIntensityPredictionInput> { new(custom.FullSequence, 2, 30, null, null), new("PEPTIDECK", 2, 30, null, null) });
            var spectra = model.GenerateLibrarySpectraFromPredictions(new double?[] { 1.0, 2.0 }, out _);

            Assert.That(custom.FullSequence, Is.EqualTo("PEPK[Custom:Nameless on K]R"));
            Assert.That(SentSequences(model.Requests), Is.EqualTo(new[] { "PEPKR", "PEPTIDECK" }));
            Assert.That(predictions[0].FragmentAnnotations, Is.Null);
            Assert.That(predictions[0].Warning?.Message, Does.Contain(custom.FullSequence));
            Assert.That(model.ValidInputsMask, Is.EqualTo(new[] { false, true }));
            Assert.That(spectra.Select(s => s.Sequence), Is.EqualTo(new[] { "PEPTIDECK" }));
        }

        [Test]
        public void FragmentIntensity_CatalogNameUnderAnotherType_KeepsItsNameOnTheLibrarySpectrum(
            [Values(FragmentIonMappingMode.MapToValidatedFullSequence, FragmentIonMappingMode.MapToInputFullSequence)] FragmentIonMappingMode mappingMode,
            [Values] bool callersParser)
        {
            const string sequence = "GLSS[O-linked glycosylation:Hex on S]DEFK";
            var model = new CannedMs2PipModel(mappingMode);
            var input = new FragmentIntensityPredictionInput(sequence, 2, 30, null, null) { SequenceParser = callersParser ? new CountingParser() : null };

            var predictions = model.Predict(new List<FragmentIntensityPredictionInput> { input });
            var spectra = model.GenerateLibrarySpectraFromPredictions(new double?[] { 1.0 }, out _);

            Assert.That(SentSequences(model.Requests), Is.EqualTo(new[] { "GLSS[UNIMOD:41]DEFK" }));
            Assert.That(predictions[0].ValidatedFullSequence, Is.EqualTo(sequence));
            Assert.That(spectra.Select(s => s.Sequence), Is.EqualTo(new[] { sequence }));
            Assert.That(spectra[0].PrecursorMz - new PeptideWithSetModifications("GLSSDEFK").MonoisotopicMass.ToMz(2), Is.EqualTo(162.05282 / 2).Within(1e-3));
        }

        [Test]
        public void FragmentIntensity_SubstitutionNamedLikeAnRnaModification_FailsAlone()
        {
            const string sequence = "GLSA[2+ nucleotide substitution:A->I on A]DEFK";
            var model = new CannedMs2PipModel(FragmentIonMappingMode.MapToInputFullSequence, SequenceConversionHandlingMode.RemoveIncompatibleElements);

            var predictions = model.Predict(new List<FragmentIntensityPredictionInput> { new(sequence, 2, 30, null, null), new("PEPTIDEK", 2, 30, null, null) });
            var spectra = model.GenerateLibrarySpectraFromPredictions(new double?[] { 1.0, 2.0 }, out _);

            Assert.That(predictions[0].Warning?.Message, Does.Contain("Could not build the peptide").And.Contain(sequence));
            Assert.That(model.ValidInputsMask, Is.EqualTo(new[] { false, true }));
            Assert.That(spectra.Select(s => s.Sequence), Is.EqualTo(new[] { "PEPTIDEK" }));
        }

        [TestCase("PEPS[Common Biological:Phosphorylation on S]IDEC[Common Fixed:Carbamidomethyl on C]K", false, "PEPSIDEC[Common Fixed:Carbamidomethyl on C]K")]
        [TestCase("PEPS[UNIMOD:21]IDEC[UNIMOD:4]K", true, "PEPSIDEC[UNIMOD:4]K")]
        public void FragmentIntensity_RemoveIncompatibleElements_DropsTheModificationFromWhatIsSentAndValidated(string sequence, bool proForma, string expectedValidated)
        {
            var model = new CannedHcdModel(FragmentIonMappingMode.MapToValidatedFullSequence, SequenceConversionHandlingMode.RemoveIncompatibleElements);
            var input = new FragmentIntensityPredictionInput(sequence, 2, 30, null, null) { SequenceParser = proForma ? ProFormaSequenceParser.Instance : null };

            var predictions = model.Predict(new List<FragmentIntensityPredictionInput> { input });
            var spectra = model.GenerateLibrarySpectraFromPredictions(new double?[] { 12.0 }, out _);

            Assert.That(SentSequences(model.Requests), Is.EqualTo(new[] { "PEPSIDEC[UNIMOD:4]K" }));
            Assert.That(predictions[0].ValidatedFullSequence, Is.EqualTo(expectedValidated));
            Assert.That(spectra[0].PrecursorMz, Is.EqualTo(new PeptideWithSetModifications("PEPSIDEC[Common Fixed:Carbamidomethyl on C]K").MonoisotopicMass.ToMz(2)).Within(1e-4));
        }

        [Test]
        public void RetentionTime_Predict_RunsPipelineWithFakeTransport()
        {
            var predictions = new FakeRtModel().Predict(new List<RetentionTimePredictionInput> { new("PEPTIDEK") });

            Assert.That(predictions.Count, Is.EqualTo(1));
            Assert.That(predictions[0].PredictedRetentionTime, Is.EqualTo(42.5));
        }

        [Test]
        public void Ccs_Predict_RunsPipelineWithFakeTransport()
        {
            var predictions = new FakeCcsModel().Predict(new List<CCSPredictionInput> { new("PEPTIDEK", 2) });

            Assert.That(predictions.Count, Is.EqualTo(1));
            Assert.That(predictions[0].PredictedCCS, Is.EqualTo(321.5));
        }

        [Test]
        public void Crosslink_Predict_RunsPipelineWithFakeTransport()
        {
            var predictions = new FakeCrosslinkModel().Predict(new List<CrosslinkIntensityPredictionInput>
            {
                new("PEPTIDEK[UNIMOD:1896]", "ACDEK[UNIMOD:1896]", 2, 30)
            });

            Assert.That(predictions.Count, Is.EqualTo(1));
            Assert.That(predictions[0].FragmentIntensities, Is.EquivalentTo(new[] { 0.5, 0.6 }));
        }

        [Test]
        public void Detectability_Predict_RunsPipelineWithFakeTransport()
        {
            var predictions = new FakeDetectabilityModel().Predict(new List<DetectabilityPredictionInput> { new("PEPTIDEK") });

            Assert.That(predictions.Count, Is.EqualTo(1));
            Assert.That(predictions[0].DetectabilityProbabilities, Is.Not.Null);
            Assert.That(predictions[0].DetectabilityProbabilities!.Value.HighDetectability, Is.EqualTo(0.4));
        }

        [Test]
        public void Ccs_RefusedInputBeforeAValidOne_KeepsTheirPredictionsApart()
        {
            var model = new FakeCcsModel();
            var predictions = model.Predict(new List<CCSPredictionInput> { new("PEP*TIDEK", 2), new("ELVISK", 2) });

            Assert.That(model.ValidInputsMask, Is.EqualTo(new[] { false, true }));
            Assert.That(predictions.Select(p => p.FullSequence), Is.EqualTo(new[] { "PEP*TIDEK", "ELVISK" }));
            Assert.That(predictions.Select(p => p.PredictedCCS), Is.EqualTo(new double?[] { null, 321.5 }));
        }

        [Test]
        public void Detectability_RefusedInputBeforeAValidOne_KeepsTheirPredictionsApart()
        {
            var model = new FakeDetectabilityModel();
            var predictions = model.Predict(new List<DetectabilityPredictionInput> { new("PEP*TIDEK"), new("ELVISK") });

            Assert.That(model.ValidInputsMask, Is.EqualTo(new[] { false, true }));
            Assert.That(predictions.Select(p => p.FullSequence), Is.EqualTo(new[] { "PEP*TIDEK", "ELVISK" }));
            Assert.That(predictions.Select(p => p.DetectabilityProbabilities?.HighDetectability), Is.EqualTo(new double?[] { null, 0.4 }));
        }

        [Test]
        public void EveryFamily_Predict_ParsesWithTheInputsOwnSequenceParser()
        {
            var fragmentParser = new CountingParser();
            var rtParser = new CountingParser();
            var ccsParser = new CountingParser();
            var detectabilityParser = new CountingParser();

            new FakeFragmentModel().Predict(new List<FragmentIntensityPredictionInput> { new("PEPTIDEK", 2, 30, null, null) { SequenceParser = fragmentParser } });
            new FakeRtModel().Predict(new List<RetentionTimePredictionInput> { new("PEPTIDEK") { SequenceParser = rtParser } });
            new FakeCcsModel().Predict(new List<CCSPredictionInput> { new("PEPTIDEK", 2) { SequenceParser = ccsParser } });
            new FakeDetectabilityModel().Predict(new List<DetectabilityPredictionInput> { new("PEPTIDEK") { SequenceParser = detectabilityParser } });

            Assert.Multiple(() =>
            {
                Assert.That(fragmentParser.Calls, Is.EqualTo(1), "fragment intensity");
                Assert.That(rtParser.Calls, Is.EqualTo(1), "retention time");
                Assert.That(ccsParser.Calls, Is.EqualTo(1), "CCS");
                Assert.That(detectabilityParser.Calls, Is.EqualTo(1), "detectability");
            });
        }

        private static double FragmentMz(LibrarySpectrum spectrum, ProductType type, int number) =>
            spectrum.MatchedFragmentIons.Single(ion => ion.NeutralTheoreticalProduct.ProductType == type
                && ion.NeutralTheoreticalProduct.FragmentNumber == number).Mz;

        private static double UnmodifiedFragmentMz(string baseSequence, ProductType type, int number)
        {
            var products = new List<Product>();
            new PeptideWithSetModifications(baseSequence).Fragment(DissociationType.HCD, FragmentationTerminus.Both, products);
            return products.Single(p => p.ProductType == type && p.FragmentNumber == number).NeutralMass.ToMz(1);
        }

        private static List<string> SentSequences(List<Dictionary<string, object>> requests) =>
            requests.SelectMany(request => PeptideSequences(request)).ToList();

        private static string[] PeptideSequences(Dictionary<string, object> request)
        {
            var input = ((IEnumerable<object>)request["inputs"]).Single(i => (string)i.GetType().GetProperty("name")!.GetValue(i)! == "peptide_sequences");
            return ((Array)input.GetType().GetProperty("data")!.GetValue(input)!).Cast<string>().ToArray();
        }

        private static Task<string> CannedFragments(List<Dictionary<string, object>> requests, Dictionary<string, object> request)
        {
            requests.Add(request);
            int peptides = PeptideSequences(request).Length;
            string Repeat(string values) => string.Join(",", Enumerable.Repeat(values, peptides));
            string Output(string name, string datatype, string data) =>
                "{\"name\":\"" + name + "\",\"datatype\":\"" + datatype + "\",\"shape\":[" + 2 * peptides + "],\"data\":[" + data + "]}";
            return Task.FromResult("{\"outputs\":[" +
                Output("annotation", "BYTES", Repeat("\"b2+1\",\"y3+1\"")) + "," +
                Output("mz", "FP32", Repeat("0.0,0.0")) + "," +
                Output("intensities", "FP32", Repeat("0.5,1.0")) + "]}");
        }

        private sealed class CannedHcdModel : Prosit2020IntensityHCD
        {
            public CannedHcdModel(FragmentIonMappingMode mappingMode, SequenceConversionHandlingMode modHandlingMode = SequenceConversionHandlingMode.ReturnNull)
                : base(modHandlingMode, fragmentIonMappingMode: mappingMode) { }

            public List<Dictionary<string, object>> Requests { get; } = new();

            protected override Task<string> SendInferenceRequestAsync(string modelName, Dictionary<string, object> request, CancellationToken ct)
                => CannedFragments(Requests, request);
        }

        private sealed class CannedTmtModel : Prosit2020IntensityTMT
        {
            public CannedTmtModel(FragmentIonMappingMode mappingMode) : base(fragmentIonMappingMode: mappingMode) { }

            public List<Dictionary<string, object>> Requests { get; } = new();

            protected override Task<string> SendInferenceRequestAsync(string modelName, Dictionary<string, object> request, CancellationToken ct)
                => CannedFragments(Requests, request);
        }

        private sealed class CannedMs2PipModel : Ms2PipHCD2021
        {
            public CannedMs2PipModel(FragmentIonMappingMode mappingMode, SequenceConversionHandlingMode modHandlingMode = SequenceConversionHandlingMode.ReturnNull)
                : base(modHandlingMode, fragmentIonMappingMode: mappingMode) { }

            public List<Dictionary<string, object>> Requests { get; } = new();

            protected override Task<string> SendInferenceRequestAsync(string modelName, Dictionary<string, object> request, CancellationToken ct)
                => CannedFragments(Requests, request);
        }

        private sealed class CountingParser : ISequenceParser
        {
            public int Calls { get; private set; }
            public string FormatName => MzLibSequenceParser.Instance.FormatName;
            public SequenceFormatSchema Schema => MzLibSequenceParser.Instance.Schema;
            public bool CanParse(string input) => MzLibSequenceParser.Instance.CanParse(input);

            public CanonicalSequence? Parse(string input, ConversionWarnings? warnings = null, SequenceConversionHandlingMode mode = SequenceConversionHandlingMode.ThrowException)
            {
                Calls++;
                return MzLibSequenceParser.Instance.Parse(input, warnings, mode);
            }
        }

        // ── canned-transport subclasses of real models ─────────────────────────────

        private sealed class FakeFragmentModel : Prosit2019Intensity
        {
            protected override Task<string> SendInferenceRequestAsync(string modelName, Dictionary<string, object> request, CancellationToken ct)
                => Task.FromResult(IntensityJson);
        }

        private sealed class FakeRtModel : Prosit2019iRT
        {
            protected override Task<string> SendInferenceRequestAsync(string modelName, Dictionary<string, object> request, CancellationToken ct)
                => Task.FromResult("{\"outputs\":[{\"name\":\"irt\",\"datatype\":\"FP32\",\"shape\":[1],\"data\":[42.5]}]}");
        }

        private sealed class FakeCcsModel : IM2Deep
        {
            protected override Task<string> SendInferenceRequestAsync(string modelName, Dictionary<string, object> request, CancellationToken ct)
                => Task.FromResult("{\"outputs\":[{\"name\":\"ccs\",\"datatype\":\"FP32\",\"shape\":[1],\"data\":[321.5]}]}");
        }

        private sealed class FakeCrosslinkModel : Prosit2023IntensityXLCMS2
        {
            protected override Task<string> SendInferenceRequestAsync(string modelName, Dictionary<string, object> request, CancellationToken ct)
                => Task.FromResult(IntensityJson);
        }

        private sealed class FakeDetectabilityModel : PFly2024FineTuned
        {
            protected override Task<string> SendInferenceRequestAsync(string modelName, Dictionary<string, object> request, CancellationToken ct)
                => Task.FromResult("{\"outputs\":[{\"name\":\"detectability\",\"datatype\":\"FP32\",\"shape\":[4],\"data\":[0.1,0.2,0.3,0.4]}]}");
        }
    }
}
