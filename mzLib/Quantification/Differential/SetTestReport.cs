using System;
using System.Collections.Generic;
using System.Globalization;
using System.IO;
using System.Linq;
using System.Text;

namespace Quantification.Differential;

/// <summary>
/// The text that goes with every set-level result (QuantProject <c>DEF-DIFF-SET-FILES</c>): the method step by step as these
/// results used it, where it differs from the published ones, its references, and what was and was not tested.
/// </summary>
public static class SetTestReport
{
    /// <summary>The file's name.</summary>
    public const string FileName = "SetTestReport.md";

    /// <summary>Writes <see cref="FileName"/> into <paramref name="directory"/>, creating it, and returns the file's path.</summary>
    /// <inheritdoc cref="ToMarkdown"/>
    public static string Write(string directory, IReadOnlyList<SetPoolingResult> results)
    {
        ArgumentException.ThrowIfNullOrWhiteSpace(directory);
        string markdown = ToMarkdown(results);
        Directory.CreateDirectory(directory);
        string path = Path.Combine(directory, FileName);
        File.WriteAllBytes(path, new UTF8Encoding(false).GetBytes(markdown));
        return path;
    }

    /// <summary>The report's markdown: <c>\n</c> line ends, invariant numbers, no timestamps.</summary>
    /// <param name="results">One freeze's results, one entry per quantification basis (<see cref="SetPooling.Run"/>).</param>
    /// <exception cref="ArgumentException">No result, results of several freezes, or a basis twice.</exception>
    public static string ToMarkdown(IReadOnlyList<SetPoolingResult> results)
    {
        ArgumentNullException.ThrowIfNull(results);
        if (results.Select(r => (r.Freeze, r.TestsSha256)).Distinct().Count() != 1)
            throw new ArgumentException("The report needs the results of exactly one freeze.", nameof(results));
        if (results.Select(r => r.Basis).Distinct().Count() != results.Count)
            throw new ArgumentException("A quantification basis is there twice.", nameof(results));
        if (results.SelectMany(r => r.Parts).FirstOrDefault(p => p.Part.Measure != SetTestFreeze.ProteinMeasure)?.Part is { } share)
            throw new ArgumentException($"{share.HypothesisId} is a {share.Measure} part; the report and the tables describe protein sets only.", nameof(results));

        var md = new StringBuilder("# Set-level test report\n\n");
        md.Append($"Hypotheses frozen as `{results[0].Freeze}` (`tests.tsv`, sha256 `{results[0].TestsSha256}`). Generated from the results; nothing here is written by hand.\n\n");
        Methods(md, results);
        Tested(md, results);
        return md.ToString();
    }

    private static void Methods(StringBuilder md, IReadOnlyList<SetPoolingResult> results)
    {
        var parts = results.SelectMany(r => r.Parts).ToList();
        var outcomes = parts.SelectMany(p => p.Datasets).Select(d => d.Outcome).Where(o => o.Test is not null).ToList();
        var predictions = outcomes.Select(o => o.Part.Prediction).ToHashSet();
        bool sets = outcomes.Any(o => o.Test!.Estimate.ModelUsed == SetModel.SetSummary), singles = outcomes.Any(o => o.Test!.Estimate.ModelUsed == SetModel.Stat1Row);
        bool pooled = parts.Any(p => p.Pooled is not null), maturation = results.Any(r => r.MaturationFamilySize > 0);
        var references = new List<string>();
        string Cite(string reference)
        {
            if (!references.Contains(reference)) references.Add(reference);
            return $"[{Int(references.IndexOf(reference) + 1)}]";
        }

        if (sets)
            md.Append("A set of proteins was tested by its **average log2 abundance in each sample** (Guo et al., 2005; Lee et al., 2008), from protein values made by the **MSstats method** ")
                .Append("(Choi et al., 2014). Section 1 gives every step, where it differs from the published methods, and the references.\n\n");
        md.Append("## 1. Methods\n\nThe calculations are mzLib's own; no R package was run.\n\n");
        var steps = new List<string>
        {
            "**Members.** Each gene a hypothesis names was matched to a protein group of the search, without looking at its change. Section 2 counts the members that could not be tested. " +
            $"A set needs at least {Int(SetTest.MinimumTestedMembers)} protein groups.",
        };
        if (sets)
        {
            steps.Add($"**Protein values.** As in MSstats {Cite(StatisticalReportWriter.MSstats)}, Tukey's median polish {Cite(StatisticalReportWriter.Tukey)} summarized a protein's peptides (in DIA, precursors) to one " +
                $"log2 value per sample. It used those unique to one protein group with a value in at least {Int(DifferentialAnalysis.UsableMinimumSamples)} of the comparison's samples, normalized as in the dataset's " +
                $"differential analysis (its `{StatisticalReportWriter.ReportFileName}`).");
            steps.Add($"**One value per set and sample.** The set's protein values were averaged in each sample {Cite(Guo)}. Where no protein lacks a value, this is the plain average. Where one does, the averages are the sample " +
                "terms of a least-squares fit of protein and sample, so that a sample is not high or low because of which proteins were seen in it. No value was imputed or down-weighted.");
            steps.Add($"**Test.** The samples' set values were compared between the groups {Cite(Lee)}, by least squares on the comparison's design. The degrees of freedom are the samples less the design's columns. The replicate is " +
                $"the sample, not the protein {Cite(Goeman)}, so proteins that rise and fall together are not counted as separate evidence. No variance was shared between sets.");
        }
        if (singles)
            steps.Add($"**Hypotheses of one protein.** These take that protein's row of the dataset's differential analysis, whose method is in its `{StatisticalReportWriter.ReportFileName}`.");
        var tests = new List<string>();
        if (predictions.Overlaps(new[] { SetPrediction.Up, SetPrediction.Down })) tests.Add("`up` and `down` are one-sided tests against no change");
        if (predictions.Contains(SetPrediction.Unchanged)) tests.Add($"`unchanged` is two one-sided tests {Cite(Schuirmann)} that the change is within the margin");
        if (predictions.Overlaps(new[] { SetPrediction.NotUp, SetPrediction.NotDown })) tests.Add("`not_up` and `not_down` are one-sided tests that the change stops short of the margin");
        if (predictions.Overlaps(new[] { SetPrediction.AttenuatedUp, SetPrediction.AttenuatedDown }))
            tests.Add($"`attenuated_up` and `attenuated_down` are two one-sided tests {Cite(Schuirmann)} that the change lies between none and a fraction of the mRNA's");
        string margins = string.Join(", ", outcomes.Select(o => o.Test!.Margin).OfType<double>().Distinct().Order().Select(Num));
        string fractions = string.Join(", ", outcomes.Select(o => o.Test!.Attenuation).OfType<double>().Distinct().Order().Select(Num));
        if (tests.Count > 0)
            steps.Add($"**Predictions.** {string.Join("; ", tests)}." + (margins.Length > 0 ? $" Margin (log2): {margins}." : "") + (fractions.Length > 0 ? $" Fraction: {fractions}." : "") +
                " Intervals are 90%, to match one-sided tests at 0.05. A prediction is `contradicted` when its interval lies wholly where the prediction says it cannot, which is not adjusted for multiple testing; " +
                "`supported` when its adjusted p-value is at most 0.05, unless a member seen on one side only, or in few samples, could overturn it; and otherwise not informative.");
        if (pooled)
            steps.Add($"**Several datasets.** A hypothesis's independent datasets were pooled by random effects {Cite(DerSimonianLaird)}, with Hartung and Knapp's standard error, kept from falling below the usual one " +
                $"{Cite(KnappHartung)}, {Cite(Roever)}, and one degree of freedom fewer than datasets. The p-value for support in at least {Int(SetPooling.SupportedInAtLeast)} datasets is Benjamini and Heller's {Cite(BenjaminiHeller)}.");
        steps.Add($"**Multiple testing.** Benjamini-Hochberg {Cite(StatisticalReportWriter.BenjaminiHochberg)} at 0.05, over the hypotheses tested on one quantification basis" +
            (maturation ? ", with comparisons of juvenile and adult animals in a family of their own" : "") +
            (pooled ? $". Within a supported hypothesis, its datasets are adjusted as Benjamini and Bogomolov do {Cite(BenjaminiBogomolov)}." : "."));
        for (int i = 0; i < steps.Count; i++) md.Append($"{Int(i + 1)}. {steps[i]}\n");
        if (sets)
            md.Append("\nWhere this differs from the published set values:\n\n| | published | here |\n|---|---|---|\n")
                .Append("| used to | classify samples | test a prediction |\n")
                .Append($"| what is averaged | sets {Cite(Guo)}, or genes within a set {Cite(Lee)}, chosen because they change in the same data | sets and proteins named beforehand |\n")
                .Append($"| scale | as measured {Cite(Guo)}; z-scores, so that every gene varies alike {Cite(Lee)} | log2, so that the effect is an average of the proteins' changes |\n")
                .Append("| missing values | not described | least squares, as above |\n");
        md.Append("\nReferences:\n\n");
        for (int i = 0; i < references.Count; i++) md.Append($"{Int(i + 1)}. {references[i]}\n");
    }

    private static void Tested(StringBuilder md, IReadOnlyList<SetPoolingResult> results)
    {
        md.Append("\n## 2. What was tested\n\n| basis | | supported | contradicted | not informative | not testable | not run |\n|---|---|---|---|---|---|---|\n");
        foreach (var r in results)
        {
            void Row(string what, IEnumerable<string> verdicts)
            {
                var count = verdicts.ToLookup(v => v, StringComparer.Ordinal);
                md.Append($"| `{r.Basis.ToMachineName()}` | {what} | ").Append(string.Join(" | ", new[] { SetVerdictName.Supported, SetVerdictName.Contradicted,
                    SetVerdictName.NotInformative, SetVerdictName.NotTestable, SetVerdictName.NotRun }.Select(v => Int(count[v].Count())))).Append(" |\n");
            }
            Row("a hypothesis in one dataset", r.Parts.SelectMany(p => p.Datasets).Select(d => d.Verdict));
            if (r.Parts.Any(p => p.Pooled is not null)) Row("a hypothesis over its datasets", r.Parts.Select(p => p.Pooled).OfType<SetPooledResult>().Select(p => p.Verdict));
        }
        Counts("Why a hypothesis was not tested in a dataset", "reason", r => r.Parts.SelectMany(p => p.Datasets).Select(d => d.Outcome.Untested is null ? null : d.Outcome.UntestedReason));
        Counts("The members, in each hypothesis and dataset", "state", r => r.Parts.SelectMany(p => p.Datasets).SelectMany(d => d.Outcome.Members).Select(m => m.State));

        void Counts(string title, string column, Func<SetPoolingResult, IEnumerable<string?>> words)
        {
            var rows = results.SelectMany(r => words(r).OfType<string>().GroupBy(w => w).OrderBy(g => g.Key, StringComparer.Ordinal).Select(g => $"| `{r.Basis.ToMachineName()}` | `{g.Key}` | {Int(g.Count())} |\n")).ToList();
            if (rows.Count > 0) md.Append($"\n{title}:\n\n| basis | {column} | |\n|---|---|---|\n").Append(string.Concat(rows));
        }
    }

    private static string Int(int value) => value.ToString("N0", CultureInfo.InvariantCulture);

    private static string Num(double value) => value.ToString("0.###", CultureInfo.InvariantCulture);

    private const string Guo = "Guo, Z.; Zhang, T.; Li, X.; Wang, Q.; Xu, J.; Yu, H.; Zhu, J.; Wang, H.; Wang, C.; Topol, E. J.; Wang, Q.; Rao, S. Towards precise classification of cancers based on " +
        "robust gene functional expression profiles. *BMC Bioinformatics* **2005**, 6, 58. https://doi.org/10.1186/1471-2105-6-58";
    private const string Lee = "Lee, E.; Chuang, H.-Y.; Kim, J.-W.; Ideker, T.; Lee, D. Inferring Pathway Activity toward Precise Disease Classification. *PLoS Comput. Biol.* **2008**, 4 (11), e1000217. " +
        "https://doi.org/10.1371/journal.pcbi.1000217";
    private const string Goeman = "Goeman, J. J.; B\u00fchlmann, P. Analyzing gene expression data in terms of gene sets: methodological issues. *Bioinformatics* **2007**, 23 (8), 980-987. " +
        "https://doi.org/10.1093/bioinformatics/btm051";
    private const string Schuirmann = "Schuirmann, D. J. A comparison of the Two One-Sided Tests Procedure and the Power Approach for assessing the equivalence of average bioavailability. " +
        "*J. Pharmacokinet. Biopharm.* **1987**, 15 (6), 657-680. https://doi.org/10.1007/BF01068419";
    private const string DerSimonianLaird = "DerSimonian, R.; Laird, N. Meta-analysis in clinical trials. *Control. Clin. Trials* **1986**, 7 (3), 177-188. https://doi.org/10.1016/0197-2456(86)90046-2";
    private const string KnappHartung = "Knapp, G.; Hartung, J. Improved tests for a random effects meta-regression with a single covariate. *Stat. Med.* **2003**, 22 (17), 2693-2710. https://doi.org/10.1002/sim.1482";
    private const string Roever = "R\u00f6ver, C.; Knapp, G.; Friede, T. Hartung-Knapp-Sidik-Jonkman approach and its modification for random-effects meta-analysis with few studies. " +
        "*BMC Med. Res. Methodol.* **2015**, 15, 99. https://doi.org/10.1186/s12874-015-0091-1";
    private const string BenjaminiHeller = "Benjamini, Y.; Heller, R. Screening for Partial Conjunction Hypotheses. *Biometrics* **2008**, 64 (4), 1215-1222. https://doi.org/10.1111/j.1541-0420.2007.00984.x";
    private const string BenjaminiBogomolov = "Benjamini, Y.; Bogomolov, M. Selective inference on multiple families of hypotheses. *J. R. Stat. Soc. B* **2014**, 76 (1), 297-318. https://doi.org/10.1111/rssb.12028";
}
