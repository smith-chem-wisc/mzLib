using System;
using System.Collections.Generic;
using System.IO;
using System.Linq;
using System.Text;
using System.Text.Json;
using Omics.BioPolymerGroup;

namespace Quantification.Differential;

/// <summary>One STAT1 analysis the set tests read: a dataset on one quantification basis.</summary>
/// <param name="Dataset">The dataset, as the freeze names it.</param>
/// <param name="Basis">The quantification basis.</param>
/// <param name="AnalysisId">The analysis's id (<see cref="DifferentialMetadata.AnalysisId"/>).</param>
/// <param name="Databases">The search's protein databases, which named the members' genes.</param>
public sealed record SetAnalysisInput(string Dataset, QuantBasis Basis, string AnalysisId, IReadOnlyList<DifferentialInput> Databases);

/// <summary>What the results cannot say of themselves (<c>DEF-DIFF-SET-FILES</c>): the software and the analyses read.</summary>
public sealed record SetResultMetadata
{
    /// <summary>The definition every row follows.</summary>
    public const string Version = "DEF-DIFF-SET v2";

    /// <summary>The calling program and mzLib.</summary>
    public IReadOnlyList<DifferentialSoftware> Software { get; init; } = Array.Empty<DifferentialSoftware>();
    /// <summary>Every STAT1 analysis read; a dataset searched in parts has several.</summary>
    public IReadOnlyList<SetAnalysisInput> Analyses { get; init; } = Array.Empty<SetAnalysisInput>();
    /// <summary>Which of each column's two names the tables' header rows use.</summary>
    public DifferentialHeaderStyle HeaderStyle { get; init; }
}

/// <summary>
/// Writes one freeze's set-level results (QuantProject <c>DEF-DIFF-SET-FILES</c>): <c>SetResults.tsv</c>, a row per
/// hypothesis part, dataset contrast and basis, and one per pooled part; <c>SetMembers.tsv</c>, a row per member of each
/// contrast; <c>SetResults.metadata.json</c>; and <c>SetTestReport.md</c>, the text that goes with them, always.
/// </summary>
/// <remarks>
/// The file rules are <see cref="DifferentialResultWriter"/>'s: UTF-8 without a byte-order mark, <c>\n</c> line ends, numbers
/// at round-trip precision, and an empty cell for anything missing, so a <c>0</c> is always a value. Rows are by basis,
/// then in the freeze's order, whatever order the results come in. The share columns (<c>DEF-DIFF-SHARE-FILES</c>) and the
/// background columns (<c>DEF-DIFF-SET-BACKGROUND</c>) are not written: nothing computes them yet.
/// </remarks>
public static class SetResultWriter
{
    /// <summary>The results table's file name.</summary>
    public const string ResultsFileName = "SetResults.tsv";
    /// <summary>The member table's file name.</summary>
    public const string MembersFileName = "SetMembers.tsv";
    /// <summary>The metadata file's name.</summary>
    public const string MetadataFileName = "SetResults.metadata.json";
    /// <summary><c>level</c> of a row of one dataset contrast.</summary>
    public const string DatasetLevel = "dataset";
    /// <summary><c>level</c> of a pooled row.</summary>
    public const string PooledLevel = "pooled";
    /// <summary><c>independence</c> of a contrast that may pool, and of every pooled row.</summary>
    public const string Independent = "independent";

    private const string DefinitionId = "QuantProject:" + SetResultMetadata.Version;

    private sealed record Column<T>(string Machine, string Human, Func<T, string?> Value);

    /// <summary>A row of the results table: a dataset contrast, or the part's pooled row when <paramref name="Dataset"/> is null.</summary>
    private sealed record Result(SetPoolingResult Run, SetPartResult PartResult, SetDatasetResult? Dataset)
    {
        public SetHypothesisPart Part => PartResult.Part;
        public SetContrastOutcome? Outcome => Dataset?.Outcome;
        public SetPooledResult? Pooled => Dataset is null ? PartResult.Pooled : null;
        public SetVerdict? Test => Dataset is null ? PartResult.Pooled!.Test : Dataset.Outcome.Test;
        public string Verdict => Dataset?.Verdict ?? PartResult.Pooled!.Verdict;
        public string? Family => Dataset is null ? PartResult.Pooled!.Family : Dataset.Family;
    }

    /// <summary>A row of the member table. <paramref name="Found"/> is null when the contrast was not run, so no member was looked up.</summary>
    private sealed record Member(Result Result, string Name, SetMemberResult? Found)
    {
        public IEnumerable<SetTestRow> Rows => Result.Outcome!.Contrast.Rows.Where(r => r.Member == Name);
    }

    private static readonly Column<Result>[] ResultColumns =
    {
        new("definition_id", "Definition ID", _ => DefinitionId),
        new("tests_sha256", "Tests SHA-256", r => r.Run.TestsSha256),
        new("freeze", "Freeze", r => r.Run.Freeze),
        new("hypothesis_id", "Hypothesis", r => r.Part.HypothesisId),
        new("kind", "Kind", r => r.Part.Kind),
        new("prediction", "Prediction", r => SetTestFreeze.PredictionName(r.Part.Prediction)),
        new("level", "Level", r => r.Dataset is null ? PooledLevel : DatasetLevel),
        new("dataset", "Dataset", r => r.Outcome?.Contrast.Dataset),
        new("stratum", "Stratum", r => r.Outcome?.Setup.Stratum),
        new("contrast_label", "Contrast", r => Label(r)),
        new("numerator", "Numerator", r => r.Outcome is { } o ? $"{o.Contrast.Factor}={o.Contrast.TestLevel}" : null),
        new("denominator", "Denominator", r => r.Outcome is { } o ? $"{o.Contrast.Factor}={o.Contrast.ReferenceLevel}" : null),
        new("contexts", "Contexts", r => r.Outcome?.Contrast.ContextsText),
        new("contrast_kind", "Contrast Kind", r => r.Dataset?.ContrastKind ?? SetPoolingName.Aging),
        new("independence", "Independence", r => r.Outcome?.Contrast.Independence switch
        {
            SetIndependence.Reproduction => SetPoolingName.Reproduction,
            SetIndependence.NotPooled => SetPoolingName.NotPooled,
            _ => Independent,
        }),
        new("post_hoc", "Post Hoc", r => YesNo(r.Outcome?.Contrast.PostHoc ?? false)),
        new("quant_basis", "Quantification Basis", r => r.Run.Basis.ToMachineName()),

        new("set_log2_effect", "Set Log2 Effect", r => Number(r.Test?.Estimate.Log2Effect)),
        new("se", "Standard Error", r => Number(r.Test?.Estimate.StandardError)),
        new("df", "Degrees of Freedom", r => Number(r.Test?.Estimate.Df)),
        new("df_method", "DF Method", r => r.Test?.Estimate.DfMethod),
        new("ci90_low", "90% CI Lower", r => Number(r.Test?.Ci90Low)),
        new("ci90_high", "90% CI Upper", r => Number(r.Test?.Ci90High)),
        new("margin_log2", "Margin (Log2)", r => Number(r.Test?.Margin)),
        new("attenuation_fraction", "Attenuation Fraction", r => Number(r.Test?.Attenuation)),
        new("mrna_log2_mean", "mRNA Log2 Mean", r => Number(r.Test?.MrnaMean)),
        new("bound", "Tested Bound", r => r.Test?.Bound),
        new("p_value", "P-Value", r => Number(r.Test?.PValue)),
        new("p_adjusted", "Adjusted P-Value", r => Number(r.Dataset is { } d ? d.PAdjusted : r.Pooled!.PAdjusted)),
        new("in_family", "In Family", r => r.Family is null ? "false" : "true"),
        new("family", "Family", r => r.Family),
        new("family_size", "Family Size", r => Integer(r.Dataset is { } d ? d.FamilySize : r.Pooled!.FamilySize)),
        new("bb_level", "Benjamini-Bogomolov Level", r => Number(r.Dataset?.BogomolovLevel)),
        new("smallest_margin_passed", "Smallest Margin Passed", r => Number(r.Test?.SmallestMarginPassed)),
        new("verdict", "Verdict", r => r.Verdict),
        new("verdict_detail", "Verdict Detail", r => r.Dataset?.VerdictDetail ?? r.Pooled!.VerdictDetail),

        new("n_members", "Members", r => Integer(r.Outcome?.Contrast.Members.Count ?? r.Part.Members.Count)),
        new("n_tested", "Members Tested", r => Count(r, m => m.InEstimate)),
        new("n_seen_numerator_only", "Seen In Numerator Only", r => Count(r, m => m.State == SetMemberStateFromRow.SeenNumeratorOnly)),
        new("n_seen_denominator_only", "Seen In Denominator Only", r => Count(r, m => m.State == SetMemberStateFromRow.SeenDenominatorOnly)),
        new("n_one_side_agree", "One-Side Agreeing", r => OneSide(r, o => o.OneSideAgree, p => p.OneSideAgree)),
        new("n_one_side_disagree", "One-Side Disagreeing", r => OneSide(r, o => o.OneSideDisagree, p => p.OneSideDisagree)),
        new("n_too_few", "Members With Too Few Values", r => Count(r, m => m.State == SetMemberStateFromRow.TooFew)),
        new("n_incomplete", "Members Incomplete", r => Count(r, m => m.State == SetMemberStateFromRow.Incomplete)),
        new("n_shared_group", "Members In A Shared Group", r => Count(r, m => m.State == SetMemberState.SharedGroup)),
        new("n_no_group", "Members With No Group", r => Count(r, m => m.State == SetMemberState.NoGroup)),
        new("n_not_in_rowset", "Members Not In The Row Set", r => Count(r, m => m.State.StartsWith(SetMemberState.NotInRowSetPrefix, StringComparison.Ordinal))),
        new("n_unmapped", "Members Unmapped", r => Count(r, m => m.State == SetMemberState.Unmapped)),

        new("n_datasets_pooled", "Datasets Pooled", r => Integer(r.Pooled?.Datasets.Count)),
        new("tau2", "Between-Dataset Variance", r => Number(r.Pooled?.Test is null ? null : r.Pooled.Tau2)),
        new("n_datasets_agree", "Datasets Agreeing", r => Integer(r.Pooled?.DatasetsAgree)),
        new("p_supported_in_2", "P (Supported In At Least 2)", r => Number(r.Pooled?.PSupportedInTwo)),

        new("model_used", "Model Used", r => r.Test?.Estimate.ModelUsed),
        // A pooled estimate is made from effects, so it has no peptides of its own: empty, not the record's 0.
        new("n_peptides", "Peptides", r => Integer(r.Outcome?.Test?.Estimate.Peptides)),
        new("n_observations", "Protein-Sample Values", r => Integer(r.Outcome?.Test?.Estimate.Observations)),
        new("normalization", "Normalization", r => FromRows(r, s => s.Normalization)),
        new("method_version", "Method Version", r => FromRows(r, s => s.MethodVersion)),
    };

    private static readonly Column<Member>[] MemberColumns =
        new[] { "definition_id", "tests_sha256", "hypothesis_id", "prediction" }.Select(FromResult)
        .Append(new Column<Member>("member", "Member", m => m.Name))
        .Concat(new[] { "dataset", "stratum", "contrast_label", "contexts", "contrast_kind", "quant_basis" }.Select(FromResult))
        .Concat(new Column<Member>[]
        {
            new("post_hoc", "Post Hoc", m => YesNo(m.Rows.Any(r => r.PostHoc))),
            new("member_accessions_used", "Member Accessions", m => Joined(m.Found?.Assignment.MemberAccessionsUsed)),
            new("member_state", "Member State", m => m.Found?.State),
            new("protein_group", "Protein Group", m => m.Found?.Assignment.ProteinGroup),
            new("group_genes", "Group Genes", m => Joined(m.Found?.Assignment.GroupGenes)),
            new("other_groups", "Other Groups", m => Joined(m.Found?.Assignment.OtherGroups)),
            new("in_set_estimate", "In Set Estimate", m => m.Found is { } f ? (f.InEstimate && m.Result.Test is not null ? "true" : "false") : null),
            new("stat1_log2_effect", "STAT1 Log2 Effect", m => Number(m.Found?.Stat1Row?.Log2Effect)),
            new("stat1_se", "STAT1 Standard Error", m => Number(m.Found?.Stat1Row?.StandardError)),
            new("stat1_df", "STAT1 Degrees of Freedom", m => Number(m.Found?.Stat1Row?.Df)),
            new("stat1_status", "STAT1 Status", m => m.Found?.Stat1Row?.Status),
            new("n_samples_numerator", "Numerator Samples With Value", m => Integer(m.Found?.Stat1Row?.NSamplesNumerator)),
            new("n_samples_denominator", "Denominator Samples With Value", m => Integer(m.Found?.Stat1Row?.NSamplesDenominator)),
            new("n_samples_total", "Samples In Contrast", m => Integer(m.Found?.Stat1Row?.NSamplesTotal)),
            new("mrna_log2", "mRNA Log2", m => Number(m.Rows.Average(r => r.MrnaLog2))),
        }).ToArray();

    /// <summary>
    /// Writes the four files into <paramref name="directory"/>, creating it, and returns the results table's path. All four are
    /// built and checked before any is written, and they replace earlier ones together or not at all.
    /// </summary>
    /// <param name="directory">Where to write.</param>
    /// <param name="results">One freeze's results, one entry per quantification basis (<see cref="SetPooling.Run"/>).</param>
    /// <param name="metadata">The software and the STAT1 analyses read.</param>
    /// <exception cref="ArgumentException">No result, results of several freezes, or a basis twice; or a dataset whose analysis
    /// <paramref name="metadata"/> does not list, lists twice, or lists under another id than its members' STAT1 rows have.</exception>
    public static string Write(string directory, IReadOnlyList<SetPoolingResult> results, SetResultMetadata metadata)
    {
        ArgumentException.ThrowIfNullOrWhiteSpace(directory);
        var contents = ToFiles(results, metadata);
        Directory.CreateDirectory(directory);
        string stamp = Guid.NewGuid().ToString("N");
        var files = contents.Select(f => Path.Combine(directory, f.Name)).Select(p => (Source: $"{p}.{stamp}.tmp", Destination: p)).ToArray();
        try
        {
            for (int i = 0; i < files.Length; i++) File.WriteAllBytes(files[i].Source, contents[i].Content);
            DifferentialResultWriter.Replace(files, stamp);
        }
        finally
        {
            foreach (var (source, _) in files) File.Delete(source);
        }
        return files[0].Destination;
    }

    /// <summary>The four files' names and bytes, the results table first.</summary>
    private static (string Name, byte[] Content)[] ToFiles(IReadOnlyList<SetPoolingResult> results, SetResultMetadata metadata)
    {
        ArgumentNullException.ThrowIfNull(results);
        ArgumentNullException.ThrowIfNull(metadata);
        var runs = results.OrderBy(r => r.Basis).ToList();
        string report = SetTestReport.ToMarkdown(runs); // refuses no result, several freezes, and a basis twice
        CheckAnalyses(runs, metadata.Analyses);
        var rows = runs.SelectMany(run => run.Parts.SelectMany(p => p.Datasets.Select(d => new Result(run, p, d))
            .Concat(p.Pooled is null ? Array.Empty<Result>() : new[] { new Result(run, p, null) }))).ToList();
        var members = rows.Where(r => r.Dataset is not null).SelectMany(r => r.Outcome!.Contrast.Members
            .Select(name => new Member(r, name, r.Outcome.Members.FirstOrDefault(m => m.Assignment.Member == name)))).ToList();

        int cleaned = 0;
        byte[] Table<T>(IReadOnlyList<Column<T>> columns, IEnumerable<T> items)
        {
            var schema = columns.Select(c => new TsvColumn<T>(metadata.HeaderStyle == DifferentialHeaderStyle.Machine ? c.Machine : c.Human, item =>
            {
                string? value = c.Value(item), text = DifferentialResultWriter.CleanText(value);
                if (text != value) cleaned++;
                return text!;
            })).ToList();
            var lines = new[] { TsvWriter.HeaderLine(schema) }.Concat(items.Select(item => TsvWriter.RowLine(schema, item)));
            return Encoding.UTF8.GetBytes(string.Concat(lines.Select(l => l + "\n")));
        }
        var tables = new[] { (ResultsFileName, Table(ResultColumns, rows)), (MembersFileName, Table(MemberColumns, members)) };
        return tables.Append((MetadataFileName, Metadata(runs, metadata, rows, members, cleaned)))
            .Append((SetTestReport.FileName, Encoding.UTF8.GetBytes(report))).ToArray();
    }

    /// <summary>Every dataset with a result has its analysis listed once, under the id its members' STAT1 rows carry.</summary>
    private static void CheckAnalyses(IReadOnlyList<SetPoolingResult> runs, IReadOnlyList<SetAnalysisInput> analyses)
    {
        var twice = analyses.GroupBy(a => (a.Dataset, a.Basis, a.AnalysisId)).FirstOrDefault(g => g.Count() > 1);
        if (twice is not null)
            throw new ArgumentException($"The analysis '{twice.Key.AnalysisId}' of {twice.Key.Dataset} is listed twice.", nameof(analyses));
        foreach (var run in runs)
            foreach (var outcome in run.Parts.SelectMany(p => p.Datasets).Select(d => d.Outcome))
            {
                string at = $"{outcome.Contrast.Dataset} on {run.Basis.ToMachineName()}";
                var ids = analyses.Where(a => a.Dataset == outcome.Contrast.Dataset && a.Basis == run.Basis).Select(a => a.AnalysisId).ToList();
                if (ids.Count == 0)
                    throw new ArgumentException($"The metadata lists no STAT1 analysis for {at}.", nameof(analyses));
                if (outcome.Members.Select(m => m.Stat1Row?.AnalysisId).OfType<string>().FirstOrDefault(id => !ids.Contains(id)) is { } other)
                    throw new ArgumentException($"A member's STAT1 row for {at} is of analysis '{other}', which the metadata does not list.", nameof(analyses));
            }
    }

    private static byte[] Metadata(IReadOnlyList<SetPoolingResult> runs, SetResultMetadata metadata, IReadOnlyList<Result> rows,
        IReadOnlyList<Member> members, int cleaned)
    {
        using var stream = new MemoryStream();
        using (var w = new Utf8JsonWriter(stream, new JsonWriterOptions { Indented = true, NewLine = "\n" }))
        {
            void Objects<T>(string name, IEnumerable<T> items, Action<T> write)
            {
                w.WriteStartArray(name);
                foreach (var item in items)
                {
                    w.WriteStartObject();
                    write(item);
                    w.WriteEndObject();
                }
                w.WriteEndArray();
            }
            void Counts(string name, IEnumerable<string?> words)
            {
                w.WriteStartObject(name);
                foreach (var g in words.OfType<string>().GroupBy(x => x).OrderBy(g => g.Key, StringComparer.Ordinal)) w.WriteNumber(g.Key, g.Count());
                w.WriteEndObject();
            }
            void Columns<T>(string name, IEnumerable<Column<T>> columns) => Objects(name, columns, c =>
            {
                w.WriteString("machine", c.Machine);
                w.WriteString("human", c.Human);
            });

            w.WriteStartObject();
            w.WriteString("definition_version", SetResultMetadata.Version);
            w.WriteString("freeze", runs[0].Freeze);
            w.WriteString("tests_sha256", runs[0].TestsSha256);
            Objects("software", metadata.Software, s =>
            {
                w.WriteString("name", s.Name);
                w.WriteString("version", s.Version);
            });
            Objects("analyses", metadata.Analyses.OrderBy(a => a.Dataset, StringComparer.Ordinal).ThenBy(a => a.Basis).ThenBy(a => a.AnalysisId, StringComparer.Ordinal), a =>
            {
                w.WriteString("dataset", a.Dataset);
                w.WriteString("quant_basis", a.Basis.ToMachineName());
                w.WriteString("analysis_id", a.AnalysisId);
                DifferentialMetadataWriter.WriteInputs(w, a.Databases);
            });
            w.WriteStartObject("settings");
            w.WriteString("header_style", metadata.HeaderStyle == DifferentialHeaderStyle.Machine ? "machine" : "human");
            w.WriteNumber("alpha", SetVerdict.Alpha);
            w.WriteNumber("default_margin_log2", SetVerdict.DefaultMargin);
            w.WriteNumber("default_attenuation_fraction", SetVerdict.DefaultAttenuation);
            w.WriteNumber("complete_minimum_samples_per_side", SetMemberStateFromRow.CompleteMinimumSamples);
            w.WriteNumber("complete_minimum_share_per_side", SetMemberStateFromRow.CompleteMinimumShare);
            w.WriteNumber("minimum_tested_members", SetTest.MinimumTestedMembers);
            w.WriteString("maturation_note_prefix", SetTestFreeze.MaturationPrefix);
            w.WriteEndObject();
            Objects("families", runs.SelectMany(r => new[]
            {
                (Run: r, Name: SetPoolingName.Aging, Size: r.AgingFamilySize), (Run: r, Name: SetPoolingName.Maturation, Size: r.MaturationFamilySize),
            }), f =>
            {
                w.WriteString("quant_basis", f.Run.Basis.ToMachineName());
                w.WriteString("family", f.Name);
                w.WriteNumber("size", f.Size);
                w.WriteNumber("supported", rows.Count(r => r.Run == f.Run && r.Family == f.Name && r.Verdict == SetVerdictName.Supported));
                if (f.Name == SetPoolingName.Aging && double.IsFinite(f.Run.BogomolovLevel)) w.WriteNumber("bb_level", f.Run.BogomolovLevel);
            });
            w.WriteStartObject("row_count");
            w.WriteNumber("results", rows.Count);
            Counts("dataset_by_verdict", rows.Where(r => r.Dataset is not null).Select(r => r.Verdict));
            Counts("pooled_by_verdict", rows.Where(r => r.Dataset is null).Select(r => r.Verdict));
            w.WriteNumber("members", members.Count);
            Counts("members_by_state", members.Select(m => m.Found?.State));
            w.WriteEndObject();
            Columns("result_columns", ResultColumns);
            Columns("member_columns", MemberColumns);
            w.WriteNumber("cleaned_text_cells", cleaned);
            w.WriteEndObject();
        }
        stream.WriteByte((byte)'\n');
        return stream.ToArray();
    }

    /// <summary>A results column repeated in the member table, for the contrast the member is in.</summary>
    private static Column<Member> FromResult(string machine)
    {
        var column = ResultColumns.Single(c => c.Machine == machine);
        return new Column<Member>(column.Machine, column.Human, m => column.Value(m.Result));
    }

    /// <summary>The contrast, as STAT1 labels it; a pooled row's datasets may compare different levels, so each label once.</summary>
    private static string Label(Result r) =>
        string.Join(";", (r.Outcome is { } o ? new[] { o } : r.Pooled!.Datasets).Select(d => d.Contrast)
            .Select(c => AnalysisDesign.BetweenLabel(c.Factor, c.TestLevel, c.ReferenceLevel)).Distinct(StringComparer.Ordinal));

    /// <summary>How many of the contrast's members pass; empty on a pooled row, and where the contrast was not run, so no member was looked up.</summary>
    private static string? Count(Result r, Func<SetMemberResult, bool> passes) =>
        r.Outcome is { Members.Count: > 0 } o ? Integer(o.Members.Count(passes)) : null;

    /// <summary>The members seen on one side only, by the side predicted: for a tested <c>up</c> or <c>down</c>; empty elsewhere, where nothing counted them.</summary>
    private static string? OneSide(Result r, Func<SetContrastOutcome, int> dataset, Func<SetPooledResult, int> pooled) =>
        SetVerdict.IsNoChange(r.Part.Prediction) || r.Test is null ? null : Integer(r.Outcome is { } o ? dataset(o) : pooled(r.Pooled!));

    /// <summary>What the members' STAT1 rows say, each value once.</summary>
    private static string? FromRows(Result r, Func<DifferentialResult, string?> value) =>
        r.Outcome is { } o ? Joined(o.Members.Select(m => m.Stat1Row).OfType<DifferentialResult>().Select(value).OfType<string>().Distinct(StringComparer.Ordinal).ToList()) : null;

    private static string? Joined(IReadOnlyList<string>? values) => values is null ? null : string.Join(";", values);

    private static string YesNo(bool value) => value ? "yes" : "no";

    private static string? Number(double? value) => DifferentialColumns.Number(value);

    private static string? Integer(int? value) => DifferentialColumns.Integer(value);
}
