using System;
using System.Collections.Generic;
using System.Diagnostics.CodeAnalysis;
using System.IO;
using System.Linq;
using Chromatography.RetentionTimePrediction;
using Chromatography.RetentionTimePrediction.Chronologer;
using NUnit.Framework;
using Omics.SequenceConversion;

namespace Test.RetentionTimePrediction;

/// <summary>
/// The shipped modification-aware Chronologer (fine-tuned on public reanalysed data, with user slots): it encodes the
/// modifications the published weights refuse, and it predicts unmodified peptides as the published weights do, since
/// its unmodified targets were the published model's own predictions.
/// </summary>
[TestFixture]
[ExcludeFromCodeCoverage]
public class TestChronologerPtm
{
    private sealed record SequenceOnly(string FullSequence, string BaseSequence) : IRetentionPredictable
    {
        public double MonoisotopicMass => 0;
        public string FullSequenceWithMassShifts => FullSequence;
    }

    [TestCase("PEPTIDEN[Common Artifact:Deamidation on N]K", "PEPTIDENK")]
    [TestCase("[Common Artifact:Carbamyl on X]PEPTIDEK", "PEPTIDEK")]
    [TestCase("[Multiplex Label:TMT18 on X]PEPTIDEK[Multiplex Label:TMT18 on K]", "PEPTIDEK")]
    [TestCase("PEPTIDER[Common Biological:Citrullination on R]K", "PEPTIDERK")]
    [TestCase("PEPTIDEK[Common Biological:Formylation on K]GR", "PEPTIDEKGR")]
    [TestCase("PEPTIDEC[Unimod:Nethylmaleimide on C]K", "PEPTIDECK")]
    public void ItEncodesWhatThePublishedWeightsRefuse(string fullSequence, string baseSequence)
    {
        using var published = new ChronologerRetentionTimePredictor(SequenceConversionHandlingMode.ReturnNull);
        using var ptm = ChronologerRetentionTimePredictor.CreatePtm(SequenceConversionHandlingMode.ReturnNull);
        var peptide = new SequenceOnly(fullSequence, baseSequence);

        Assert.That(published.PredictRetentionTimeEquivalent(peptide, out _), Is.Null, "premise: the published weights refuse it");
        Assert.That(ptm.PredictRetentionTimeEquivalent(peptide, out _), Is.Not.Null.And.Matches<double?>(v => double.IsFinite(v!.Value)));
    }

    /// <summary>
    /// The ubiquitin remnant labelled after digestion, named as mzLib's Mods.txt names it, encodes to its own slot in either
    /// mode. Without the name, RemoveIncompatibleElements (the mode MetaMorpheus uses) would drop the remnant and encode a
    /// bare K, with no error.
    /// </summary>
    [TestCase("TMT18-GG", "-PEPTIDEhGR_")]
    [TestCase("TMT10-GG", "-PEPTIDEiGR_")]
    public void ItEncodesTheLabelledUbiquitinRemnantToItsSlot(string remnant, string expected)
    {
        var peptide = new SequenceOnly($"PEPTIDEK[Trypsin Digested:{remnant} (Ubiquitination Site) on K]GR", "PEPTIDEKGR");
        Assert.Multiple(() =>
        {
            foreach (var mode in new[] { SequenceConversionHandlingMode.ReturnNull, SequenceConversionHandlingMode.RemoveIncompatibleElements })
            {
                using var ptm = ChronologerRetentionTimePredictor.CreatePtm(mode);

                Assert.That(ptm.GetFormattedSequence(peptide, out var failureReason), Is.EqualTo(expected), mode.ToString());
                Assert.That(failureReason, Is.Null, mode.ToString());
            }
        });
    }

    /// <summary>A report that names the predictor (MetaMorpheus's results.txt) can tell the two sets of weights apart.</summary>
    [Test]
    public void ItReportsItsOwnName()
    {
        using var ptm = ChronologerRetentionTimePredictor.CreatePtm();

        Assert.That(ptm.PredictorName, Is.EqualTo(nameof(PredictorType.ChronologerPtm)));
    }

    /// <summary>
    /// The embedded weights load while another process holds files of their names open in the temporary directory. MetaMorpheus
    /// runs started together collided there: the loser's predictor threw, and its PEP used a worse model with only a warning.
    /// </summary>
    [Test, NonParallelizable] // it moves the process's temporary directory, so as not to lock a file a real search may want
    public void TheEmbeddedWeightsLoadWhileAnotherProcessHoldsTheirNamesInTheTemporaryDirectory()
    {
        string temp = Path.Combine(Path.GetTempPath(), "TestChronologerPtm_" + Guid.NewGuid().ToString("N"));
        Directory.CreateDirectory(temp);
        var original = new[] { "TMP", "TEMP", "TMPDIR" }.ToDictionary(name => name, Environment.GetEnvironmentVariable);
        try
        {
            foreach (string name in original.Keys)
                Environment.SetEnvironmentVariable(name, temp);
            Assert.That(Path.TrimEndingDirectorySeparator(Path.GetTempPath()), Is.EqualTo(temp), "premise: the temporary directory moved");
            using var published = new FileStream(Path.Combine(temp, Chronologer.PublishedWeightsFile), FileMode.CreateNew, FileAccess.Write, FileShare.None);
            using var ptm = new FileStream(Path.Combine(temp, ChronologerRetentionTimePredictor.PtmWeightsFile), FileMode.CreateNew, FileAccess.Write, FileShare.None);
            using var steepness = new FileStream(Path.Combine(temp, PeptideSteepnessPredictor.PtmWeightsFile), FileMode.CreateNew, FileAccess.Write, FileShare.None);
            var slots = ChronologerUserSlots.ParseTsv(Chronologer.ReadEmbeddedText(ChronologerRetentionTimePredictor.PtmSlotsFile));

            Assert.Multiple(() =>
            {
                Assert.DoesNotThrow(() => new ChronologerRetentionTimePredictor().Dispose(), "the published weights");
                Assert.DoesNotThrow(() => ChronologerRetentionTimePredictor.CreatePtm().Dispose(), "ChronologerPtm's weights");
                Assert.DoesNotThrow(() => PeptideSteepnessPredictor.CreatePtm().Dispose(), "the steepness weights shipped beside ChronologerPtm's");
                Assert.DoesNotThrow(() => new ChronologerRetentionTimePredictor(SequenceConversionHandlingMode.ReturnNull, weightsPath: null, slots).Dispose(),
                    "the published weights, extended for user slots");
            });
        }
        finally
        {
            foreach (var (name, value) in original)
                Environment.SetEnvironmentVariable(name, value);
            Directory.Delete(temp, recursive: true);
        }
    }

    [Test]
    public void ItPredictsUnmodifiedPeptidesAsThePublishedWeightsDo()
    {
        var random = new Random(3);
        const string residues = "ADEFGHIKLMNPQRSTVWY";
        var peptides = Enumerable.Range(0, 300)
            .Select(_ => new string(Enumerable.Range(0, random.Next(8, 25)).Select(_ => residues[random.Next(residues.Length)]).ToArray()) + "K")
            .Distinct().Select(s => (IRetentionPredictable)new SequenceOnly(s, s)).ToList();
        using var published = new ChronologerRetentionTimePredictor(SequenceConversionHandlingMode.ReturnNull);
        using var ptm = ChronologerRetentionTimePredictor.CreatePtm(SequenceConversionHandlingMode.ReturnNull);

        var a = published.PredictRetentionTimeEquivalents(peptides).Select(r => r.PredictedValue!.Value).ToArray();
        var b = ptm.PredictRetentionTimeEquivalents(peptides).Select(r => r.PredictedValue!.Value).ToArray();
        var differences = a.Zip(b, (x, y) => Math.Abs(x - y)).Order().ToArray();

        Assert.That(differences[differences.Length / 2], Is.LessThan(0.5), "median |difference|, %ACN");
    }

    [Test]
    public void ItCanBeDisposedTwice()
    {
        var ptm = ChronologerRetentionTimePredictor.CreatePtm();
        ptm.Dispose();
        Assert.DoesNotThrow(() => ptm.Dispose());
    }

    /// <summary>
    /// The Biognosys iRT kit's eleven peptides and the values that define the iRT scale (Escher et al., Proteomics 2012),
    /// as Skyline's "Biognosys-11 (iRT-C18)" standard lists them.
    /// </summary>
    private static readonly (string Sequence, double Irt)[] BiognosysKit =
    [
        ("LGGNEQVTR", -24.92), ("GAGSSEPVTGLDAK", 0.00), ("VEATFGVDESNAK", 12.39), ("YILAGVENSK", 19.79),
        ("TPVISGGPYEYR", 28.71), ("TPVITGAPYEYR", 33.38), ("DGLDAASYYAPVR", 42.26), ("ADVTPADFSEWSK", 54.62),
        ("GTFIIDPGGVIR", 70.52), ("GTFIIDPAAVIR", 87.23), ("LFLQFGAQGSPFLK", 100.00),
    ];

    /// <summary>
    /// Standards whose iRT values are on the kit's scale but which the kit's line never saw, as Skyline lists them: Pierce's
    /// retention-time calibration mixture, and the short list of common internal iRT peptides (CiRT, Parker et al. 2015).
    /// </summary>
    private static readonly (string Sequence, double Irt)[] OtherIrtStandards =
    [
        ("SSAAPPPPPR", -27.60), ("GISNEGQNASIK", -17.47), ("HVLTSIGEK", -9.98), ("DIPVPKPK", -3.88), ("IGDYAGIK", 7.84),
        ("TASEFDSAIAQDK", 18.42), ("SAAGAFGPELSR", 26.22), ("ELGQSGVDTYLQTK", 32.61), ("SFANQPLEVVYSK", 51.41),
        ("GLILVGGYGTR", 52.36), ("GILFVGSGVSGGEEGAR", 54.27), ("LTILEELR", 71.78), ("ELASGLSFPVGFK", 79.61),
        ("LSSEAPALFQFDLK", 90.41),
        ("DSYVGDEAQSK", -14.83), ("AGFAGDDAPR", -8.72), ("ATAGDTHLGGEDFDNR", 5.18), ("VATVSLPR", 13.40),
        ("ELISNASDALDK", 25.06), ("IGPLGLSPK", 29.44), ("TTPSYVAFTDTER", 34.81),
        ("VC[Common Fixed:Carbamidomethyl on C]ENIPIVLC[Common Fixed:Carbamidomethyl on C]GNK", 54.97), ("DLTDYLMK", 59.78),
        ("LGEHNIDVLEGNEQFINAAK", 60.00), ("SYELPDGQVITIGNER", 66.92), ("YFPTQALNFAFK", 93.51), ("SNYNFEKPFLWLAR", 93.98),
        ("DSTLIMQLLR", 101.79),
    ];

    /// <summary>Each standard's predicted value beside its defined iRT, and the least-squares line of one on the other.</summary>
    private static (double[] Predicted, double[] Defined, double Slope, double Intercept) OnStandards(IRetentionTimePredictor predictor,
        (string Sequence, double Irt)[] standards)
    {
        var peptides = standards.Select(k => (IRetentionPredictable)new SequenceOnly(k.Sequence,
            System.Text.RegularExpressions.Regex.Replace(k.Sequence, @"\[[^\]]*\]", ""))).ToList();
        double[] predicted = predictor.PredictRetentionTimeEquivalents(peptides).Select(r => r.PredictedValue!.Value).ToArray();
        double[] defined = standards.Select(k => k.Irt).ToArray();
        double meanX = defined.Average(), meanY = predicted.Average();
        double slope = defined.Zip(predicted, (x, y) => (x - meanX) * (y - meanY)).Sum() / defined.Sum(x => (x - meanX) * (x - meanX));
        return (predicted, defined, slope, meanY - slope * meanX);
    }

    private static double Median(IEnumerable<double> values)
    {
        var s = values.Order().ToArray();
        return s.Length % 2 == 1 ? s[s.Length / 2] : (s[s.Length / 2 - 1] + s[s.Length / 2]) / 2;
    }

    /// <summary>
    /// On the kit's scale, the kit lands on the values that define iRT: its line runs through them (measured: each within
    /// 3.2 iRT, median 1.4).
    /// </summary>
    [Test]
    public void OnTheIrtScaleTheKitLandsOnTheValuesThatDefineIrt()
    {
        using var onIrt = ChronologerRetentionTimePredictor.CreatePtmOnIrtScale(SequenceConversionHandlingMode.ReturnNull);
        var (predicted, defined, slope, intercept) = OnStandards(onIrt, BiognosysKit);
        var errors = predicted.Zip(defined, (p, d) => Math.Abs(p - d)).ToArray();

        Assert.That(slope, Is.EqualTo(1).Within(0.01), "the line through the kit");
        Assert.That(intercept, Is.EqualTo(0).Within(0.5), "the line through the kit, iRT");
        Assert.That(Median(errors), Is.LessThan(2), "median |error|, iRT");
        Assert.That(errors.Max(), Is.LessThan(4.5), "largest |error|, iRT");
    }

    /// <summary>
    /// On the kit's scale, standards the line was not fitted on land on their own values too: measured, median |error| 2.3
    /// iRT and median error -0.6 on these 28 (2.5 and +0.8 on all 226 of the iRT-C18 standards Skyline lists).
    /// </summary>
    [Test]
    public void OnTheIrtScaleStandardsTheKitNeverSawLandOnTheirValues()
    {
        using var onIrt = ChronologerRetentionTimePredictor.CreatePtmOnIrtScale(SequenceConversionHandlingMode.ReturnNull);
        var (predicted, defined, slope, _) = OnStandards(onIrt, OtherIrtStandards);

        Assert.That(Median(predicted.Zip(defined, (p, d) => Math.Abs(p - d))), Is.LessThan(4), "median |error|, iRT");
        Assert.That(Median(predicted.Zip(defined, (p, d) => p - d)), Is.EqualTo(0).Within(2), "median error, iRT");
        Assert.That(slope, Is.EqualTo(1).Within(0.05), "predicted against defined iRT");
    }

    [Test]
    public void OnTheIrtScaleItIsTheModelThroughItsShippedLineAndSaysSo()
    {
        var peptides = BiognosysKit.Concat(OtherIrtStandards).Select(k => (IRetentionPredictable)new SequenceOnly(k.Sequence,
            System.Text.RegularExpressions.Regex.Replace(k.Sequence, @"\[[^\]]*\]", ""))).ToList();
        using var ptm = ChronologerRetentionTimePredictor.CreatePtm(SequenceConversionHandlingMode.ReturnNull);
        using var onIrt = ChronologerRetentionTimePredictor.CreatePtmOnIrtScale(SequenceConversionHandlingMode.ReturnNull);

        var acn = ptm.PredictRetentionTimeEquivalents(peptides).Select(r => r.PredictedValue!.Value).ToArray();
        var irt = onIrt.PredictRetentionTimeEquivalents(peptides).Select(r => r.PredictedValue!.Value).ToArray();
        // A straight line: every point on the line through the first two
        double slope = (irt[1] - irt[0]) / (acn[1] - acn[0]);
        Assert.That(acn.Zip(irt, (a, i) => i - (irt[0] + slope * (a - acn[0]))), Has.All.EqualTo(0).Within(1e-6));
        Assert.That(slope, Is.GreaterThan(0));
        Assert.That(onIrt.PredictorName, Does.Contain("iRT").And.Contain("Biognosys"));
        Assert.That(onIrt.Provenance, Does.Contain("Chronologer_PTM_20261212_TorchSharp.dat").And.Contain("Biognosys"));
    }
}