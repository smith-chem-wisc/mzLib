using System;
using System.Collections.Concurrent;
using System.Collections.Generic;
using System.IO;
using System.Linq;
using System.Text.RegularExpressions;
using System.Threading;
using System.Threading.Tasks;
using NUnit.Framework;
using PredictionClients.Koina.AbstractClasses;
using PredictionClients.Koina.SupportedModels;
using Omics.SequenceConversion;
using PredictionClients.LocalModels;
using static TorchSharp.torch;

namespace Test.LocalModelTests;

/// <summary>
/// Made-up weights, since mzLib does not include the real ones. With the real ones this network gives the numbers of a port that
/// matches Koina's Prosit 2025 40PTM.
/// </summary>
[TestFixture]
[System.Diagnostics.CodeAnalysis.ExcludeFromCodeCoverage]
public class Prosit2026MetaMorpheusPTMTests
{
    private const string ThirtyFive = "PEPTIDEKPEPTIDEKPEPTIDEKPEPTIDEKPEK"; // residues
    private const string Phospho = "PES[Unimod:Phospho on S]TIDEK";
    private static readonly string Weights = Path.Combine(TestContext.CurrentContext.WorkDirectory, "Prosit2026MetaMorpheusPTM.dat");

    [OneTimeSetUp]
    public void WriteWeights()
    {
        using var network = new PrositNetwork();
        using (no_grad())
            foreach (var (_, p) in network.named_parameters())
                p.copy_((arange(p.numel(), dtype: ScalarType.Float32) * 1.7).sin().reshape(p.shape) * 0.3);
        network.save(Weights);
    }

    [OneTimeTearDown]
    public void DeleteWeights() => File.Delete(Weights);

    private static FragmentIntensityPredictionInput Input(string sequence, int charge = 2, int energy = 30, string fragmentation = "HCD") =>
        new(sequence, charge, energy, null, fragmentation);

    private static List<PeptideFragmentIntensityPrediction> Predict(params FragmentIntensityPredictionInput[] inputs) => new Prosit2026MetaMorpheusPTM(Weights).Predict(inputs.ToList());

    [TestCase("PEPTIDEK", 2, 30, "HCD", new[] { "y1+1", "y1+2", "b1+1", "b1+2", "y2+1" }, new[] { 0.25058, 0.83585, 0, 0.80103, 0.20542 })]
    [TestCase(Phospho, 3, 27, "CID", new[] { "y1+1", "y1+2", "y1+3", "b1+1", "b1+2" }, new[] { 0.25472, 0.83181, 0, 0, 0.80443 })]
    [TestCase(ThirtyFive, 3, 30, "HCD", new[] { "y1+1", "y1+2", "y1+3", "b1+1", "b1+2" }, new[] { 0.19945, 0.82679, 0, 0, 0.71249 })]
    public void Predict_IsTheNetworks(string sequence, int charge, int energy, string fragmentation, string[] ions, double[] intensities)
    {
        var p = Predict(Input(sequence, charge, energy, fragmentation)).Single();
        Assert.That(p.FragmentAnnotations.Take(5), Is.EqualTo(ions));
        Assert.That(p.FragmentIntensities.Take(5), Is.EqualTo(intensities).Within(2e-5));
        Assert.That(p.FragmentIntensities.Max(), Is.EqualTo(1).Within(1e-6));
    }

    [TestCase("K", 64, new float[] { 6, 4, 1, 3, 0, 0, 2, 0, 1, 0, 0, 0 }, TestName = "AtomCounts_OfAnUntrainedPair_AreItsAttachmentGroupAndComposition")]
    [TestCase("", 737, new float[] { 22, 12, 3, 2, 0, 0, 2, 0, 1, 0, 0, 0 }, TestName = "AtomCounts_CountIsotopesAsTheirElement")]
    [TestCase("Q", 28, new float[] { 6, 4, 1, 1, 0, 0, 9, 4, 2, 1, 0, 0 }, TestName = "AtomCounts_OfATrainedPair_AreKoinasTables")]
    [TestCase("R", 267, new float[] { 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0 }, TestName = "AtomCounts_OfHeavyArginine_AreNone")]
    public void AtomCounts(string residue, int unimod, float[] counts) => Assert.That(Prosit2025ModificationRules.AtomCounts(residue, unimod), Is.EqualTo(counts));

    /// <summary>Those RefusalReason accepts must have atom counts, or a prediction would throw.</summary>
    [Test]
    public void AtomCounts_OfEveryTrainedPair() =>
        Assert.That(() => Prosit2025ModificationRules.TrainedTokens.Select(t => Regex.Match(t, @"^([A-Z]?)-?\[UNIMOD:(\d+)").Groups)
            .Select(g => Prosit2025ModificationRules.AtomCounts(g[1].Value, int.Parse(g[2].Value))).ToList(), Has.Count.EqualTo(69).And.All.Length.EqualTo(12));

    /// <summary>In ProForma's notation, from which a PeptideWithSetModifications cannot be made.</summary>
    [TestCase("[UNIMOD:737]-PEPTIDEK")]
    [TestCase("PEPT[UNIMOD:21]IDEK")]
    [TestCase("PEPTIDEK-[UNIMOD:34]")]
    public void Predict_SeesAModificationWhereverItIs(string sequence)
    {
        var modified = Predict(Input(sequence) with { SequenceParser = Readers.ProForma.ProFormaSequenceParser.Instance }).Single();
        Assert.That(modified.FragmentAnnotations, Has.Count.EqualTo(7 * 2 * 2).And.Unique);
        Assert.That(modified.FragmentIntensities, Is.Not.EqualTo(Predict(Input("PEPTIDEK")).Single().FragmentIntensities).Within(1e-5));
    }

    /// <summary>One modification in mzLib and two in Koina's notation, on one lysine; the peptide's other label stays a label.</summary>
    [TestCase("TMT18", "[UNIMOD:2016]")]
    [TestCase("TMT10", "[UNIMOD:737]")]
    public void Predict_ALabelledUbiquitinRemnant_IsTheLabelThenGg(string kit, string unimod)
    {
        string label = $"[Multiplex Label:{kit} on K]", remnant = $"[Trypsin Digested:{kit}-GG (Ubiquitination Site) on K]";
        string sequence = $"[Multiplex Label:{kit} on X]PEK{remnant}AK{label}";
        var p = Predict(Input(sequence, 3)).Single();
        Assert.That(p.ValidatedFullSequence, Is.EqualTo($"{unimod}-PEK{unimod}[UNIMOD:121]AK{unimod}"));
        Assert.That(p.CleanedFullSequence, Is.EqualTo(sequence));
        Assert.That(p.FragmentIntensities, Is.Not.EqualTo(Predict(Input(sequence.Replace(remnant, label), 3)).Single().FragmentIntensities).Within(1e-5));
        Assert.That(p.FragmentIntensities, Is.Not.EqualTo(Predict(Input(sequence.Replace(remnant, "[Trypsin Digested:GG (Ubiquitination Site) on K]"), 3)).Single().FragmentIntensities).Within(1e-5));
    }

    /// <summary>The mode that predicts the bare peptide must not leave a remnant's GG behind on it.</summary>
    [Test]
    public void Predict_ALabelledRemnantWithoutItsModifications_IsThePlainPeptide()
    {
        var model = new Prosit2026MetaMorpheusPTM(Weights) { ModHandlingMode = SequenceConversionHandlingMode.UsePrimarySequence };
        var p = model.Predict([Input("PEK[Trypsin Digested:TMT18-GG (Ubiquitination Site) on K]AK")]).Single();
        Assert.That(p.ValidatedFullSequence, Is.EqualTo("PEKAK"));
        Assert.That(p.FragmentIntensities, Is.EqualTo(Predict(Input("PEKAK")).Single().FragmentIntensities).Within(1e-6));
    }

    /// <summary>
    /// The remnant is a lysine's, so at a terminus there is no residue to carry its label. Refuse it by name: reported as a bare
    /// peptide it would say the ubiquitin site was not there.
    /// </summary>
    [Test]
    public void Predict_ALabelledRemnantWithNoResidueToCarryIt_IsRefusedByName()
    {
        var p = Predict(Input("[Trypsin Digested:TMT18-GG (Ubiquitination Site) on K]PEPTIDEK")).Single();
        Assert.That(p.ValidatedFullSequence, Is.Null);
        Assert.That(p.FragmentIntensities, Is.Null);
        Assert.That(p.Warning!.Message, Does.Contain("TMT18-GG (Ubiquitination Site) on K").And.Contains("its label was not kept"));
    }

    [Test]
    public void Predict_KeepsTheOrderAndSaysWhatItRefuses()
    {
        var model = new Prosit2026MetaMorpheusPTM(Weights);
        var predictions = model.Predict([Input(new string('A', 51)), Input("PEPTIDEK"), Input("PEPE[UNIMOD:954]TIDEK"), Input("ELVISK")]);
        Assert.That(predictions.Select(p => p.FragmentIntensities?.Count), Is.EqualTo(new int?[] { null, 28, null, 20 }));
        Assert.That(predictions.Select(p => p.Warning is null), Is.EqualTo(new[] { false, true, false, true }));
    }

    [Test]
    public void Predict_APeptideAtSeveralCharges_IsAsIfEachWereAlone()
    {
        FragmentIntensityPredictionInput[] inputs = [Input("PEPTIDEK"), Input("ELVISK"), Input("PEPTIDEK", 3), Input(ThirtyFive), Input("PEPTIDEK", 2, 20), Input("PEPTIDEK", 2, 30, "CID")];
        var model = new Prosit2026MetaMorpheusPTM(Weights);
        var together = model.Predict(inputs.ToList());
        Assert.That(together.Select(p => p.FullSequence), Is.EqualTo(inputs.Select(i => i.FullSequence)));
        for (int i = 0; i < inputs.Length; i++)
            Assert.That(together[i].FragmentIntensities, Is.EqualTo(model.Predict([inputs[i]]).Single().FragmentIntensities).Within(1e-5));
        Assert.That(together.Select(p => p.FragmentIntensities![4]).Distinct().Count(), Is.EqualTo(inputs.Length), "and each is its own");
    }

    [Test]
    public void Predict_LeavesTorchsThreadsAsTheyWere()
    {
        int before = get_num_threads();
        Predict(Enumerable.Range(5, 25).SelectMany(n => Enumerable.Range(1, 6).SelectMany(z => Enumerable.Range(20, 10).Select(e => Input(new string('A', n), z, e)))).ToArray());
        var after = new ConcurrentBag<int>();
        Parallel.For(0, 300, _ => { after.Add(get_num_threads()); Thread.Sleep(1); }); // the pool's threads, which did the work
        Assert.That(after, Is.All.EqualTo(before));
    }

    [Test]
    public void Predict_WithoutTheWeights_SaysWhichFile() =>
        Assert.That(() => new Prosit2026MetaMorpheusPTM("nowhere.dat").Predict([Input("PEPTIDEK")]), Throws.TypeOf<FileNotFoundException>().With.Message.Contains("nowhere.dat"));

    [Test]
    public void GenerateLibrarySpectra_TakesALongPeptide()
    {
        var model = new Prosit2026MetaMorpheusPTM(Weights);
        model.Predict([Input(ThirtyFive, 3), Input(Phospho)]);
        var spectra = model.GenerateLibrarySpectraFromPredictions([1.0, 2.0], out _);
        Assert.That(spectra.Select(s => s.Sequence), Is.EqualTo(new[] { ThirtyFive, Phospho }));
        Assert.That(spectra[0].MatchedFragmentIons.Max(i => i.NeutralTheoreticalProduct.FragmentNumber), Is.GreaterThan(30));
    }
}
