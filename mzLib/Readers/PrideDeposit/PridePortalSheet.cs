using System.Text;
using MzLibUtil;
using UsefulProteomicsDatabases;

namespace Readers
{
    /// <summary>
    /// The portal sheet: the text for each box of PRIDE's submission portal (www.ebi.ac.uk/pride/submissions), in the
    /// portal's order, so the user copies rather than composes. Written as Markdown.
    /// </summary>
    /// <remarks>
    /// The portal fills nothing from the files (trial 1, 2026-11-17: not from a <c>submission.px</c>, not from the
    /// SDRF). What it was seen to need is in here: choose the analysis software when it cannot detect it; in its
    /// "Please Select &lt;category&gt; Files" dialogs, untick a file it offers under a second category (the SDRF under
    /// Analysis and Spectral Library); one keyword per box, because a comma makes one keyword; and modifications and
    /// quantification entered through Browse, because its dropdowns list only presets (trial 3, 2026-11-18).
    /// </remarks>
    internal static class PridePortalSheet
    {
        // The portal's quantification methods, from PRIDE's vocabulary, by the start of an SDRF comment[label] value.
        private static readonly (string LabelStart, string Accession)[] QuantificationByLabel =
        {
            ("label free", "PRIDE:0000312"),
            ("TMT", "PRIDE:0000314"),
            ("SILAC", "PRIDE:0000315"),
        };

        public static string Write(PrideDepositInputs inputs, IReadOnlyList<PrideDepositFile> files,
            IReadOnlyList<PrideSubmissionFinding> findings, PrideSubmissionReport check, SdrfFacts? sdrf)
        {
            var s = new StringBuilder();
            s.AppendLine("# PRIDE portal sheet").AppendLine();
            s.AppendLine("The text for each box of PRIDE's submission portal, in its order. Copy each block into its box.");
            s.AppendLine("This sheet is not part of the deposit: do not upload it.").AppendLine();

            WriteBeforeYouStart(s, findings, check);
            WriteUpload(s, files);
            WriteVerify(s, sdrf);
            WriteDialogs(s, check);
            WriteDatasetDetails(s, inputs, sdrf);
            WriteAdditionalDetails(s, sdrf);
            s.AppendLine("## Lab head").AppendLine();
            s.AppendLine("Your own details. They stay in the portal; nothing in the deposit records them.").AppendLine();
            s.AppendLine("## Finish").AppendLine();
            s.AppendLine("Press **Start Files Transfer**. Finish within 14 days of opening the ticket: after that, a full upload server may");
            s.AppendLine("delete the folder.");
            return s.ToString().Replace("\r\n", "\n");
        }

        private static void WriteBeforeYouStart(StringBuilder s, IReadOnlyList<PrideSubmissionFinding> findings, PrideSubmissionReport check)
        {
            var problems = findings.Concat(check.Findings).Where(f => f.Severity != PrideCheckSeverity.Info).ToList();
            s.AppendLine("## Before you start").AppendLine();
            s.Append("PRIDE's rules ").Append(check.RulesVersion).Append(" (its '").Append(check.ProfileId).Append("' profile) ");
            if (problems.Count == 0)
            {
                s.AppendLine("find nothing to fix.").AppendLine();
                return;
            }
            s.AppendLine("and the packager found:").AppendLine();
            foreach (var f in problems.OrderByDescending(f => f.Severity))
                s.Append("- **").Append(f.Severity).Append("**: ").AppendLine(f.Message);
            s.AppendLine();
            if (problems.Any(f => f.Severity == PrideCheckSeverity.Error))
                s.AppendLine("An error means PRIDE would not accept the deposit as it is: fix it and build the package again.").AppendLine();
        }

        private static void WriteUpload(StringBuilder s, IReadOnlyList<PrideDepositFile> files)
        {
            s.AppendLine("## Upload").AppendLine();
            s.AppendLine("Start a submission (type **MS Proteomics**, upload medium **FTP**). PRIDE emails the FTP account, password and");
            s.AppendLine("folder; upload these files, all of them and nothing else, into that folder:").AppendLine();
            s.AppendLine("| file | category | bytes |").AppendLine("|---|---|---:|");
            foreach (var f in files)
                s.Append("| `").Append(f.Name).Append("` | ").Append(f.Category).Append(" | ").Append(f.Length.ToString("N0")).AppendLine(" |");
            s.AppendLine().AppendLine("Then press **I have finished uploading files**.").AppendLine();
        }

        private static void WriteVerify(StringBuilder s, SdrfFacts? sdrf)
        {
            s.AppendLine("## Verify files").AppendLine();
            string software = sdrf?.Software ?? "your analysis software";
            s.Append("When it says \"Unable to detect analysis software!\", choose **").Append(software).AppendLine("**.").AppendLine();
        }

        private static void WriteDialogs(StringBuilder s, PrideSubmissionReport check)
        {
            s.AppendLine("## The \"Please Select <category> Files\" dialogs").AppendLine();
            s.AppendLine("The portal files the archive's members too, by name. Accept what it ticks; untick only what is named here.").AppendLine();
            s.AppendLine("| dialog | ticked | leave unticked |").AppendLine("|---|---|---|");
            foreach (PrideFileCategory category in Enum.GetValues(typeof(PrideFileCategory)))
            {
                var ticked = check.Files.Where(f => f.Category == category).Select(f => f.Name).ToList();
                var untick = check.Files.Where(f => f.Category != category && f.OfferedUnder.Contains(category)).Select(f => f.Name).ToList();
                if (ticked.Count == 0 && untick.Count == 0) continue;
                s.Append("| ").Append(DialogName(category)).Append(" | ").Append(Names(ticked)).Append(" | ")
                    .Append(untick.Count == 0 ? "" : "**" + Names(untick) + "**").AppendLine(" |");
            }
            s.AppendLine();
        }

        private static string DialogName(PrideFileCategory category) => category switch
        {
            PrideFileCategory.SpectralLibrary => "Spectral Library",
            PrideFileCategory.Fasta => "Fasta Database",
            _ => category.ToString(),
        };

        private static string Names(List<string> names)
        {
            if (names.Count == 0) return "none";
            var distinct = names.GroupBy(n => n, StringComparer.Ordinal).Select(g => g.Count() > 1 ? $"`{g.Key}` (x{g.Count()})" : $"`{g.Key}`").ToList();
            return distinct.Count <= 8 ? string.Join(", ", distinct) : string.Join(", ", distinct.Take(8)) + $", and {distinct.Count - 8} more";
        }

        private static void WriteDatasetDetails(StringBuilder s, PrideDepositInputs inputs, SdrfFacts? sdrf)
        {
            s.AppendLine("## Dataset details").AppendLine();
            Box(s, "Title", "30 to 500 characters", inputs.Title, 30, 500);
            s.AppendLine("**Keywords**: one per box. A comma makes one keyword.").AppendLine();
            if (inputs.Keywords.Count == 0) s.AppendLine("_(none given: add your own)_").AppendLine();
            foreach (string keyword in inputs.Keywords) Block(s, keyword);
            Box(s, "Description", "50 to 5000 characters", inputs.Description, 50, 5000);
            Box(s, "Sample processing protocol", "50 to 5000 characters", inputs.SampleProcessingProtocol, 50, 5000);
            Box(s, "Data processing protocol", "50 to 5000 characters", LocalPaths.Strip(inputs.DataProcessingProtocol ?? "") is { Length: > 0 } p ? p : null, 50, 5000);

            var types = inputs.ExperimentTypes.Concat(sdrf?.AcquisitionMethods ?? Array.Empty<string>())
                .Distinct(StringComparer.OrdinalIgnoreCase).ToList();
            s.Append("**Experiment type**: ").Append(types.Count == 1 ? "one entry" : $"{types.Count} entries").AppendLine(".").AppendLine();
            if (types.Count == 0) s.AppendLine("_(none given: choose, e.g., Bottom-up proteomics)_").AppendLine();
            foreach (string type in types) Block(s, type);
        }

        private static void Box(StringBuilder s, string name, string limits, string? text, int min, int max)
        {
            s.Append("**").Append(name).Append("** (").Append(limits).AppendLine(")").AppendLine();
            if (string.IsNullOrWhiteSpace(text))
            {
                s.AppendLine("_(not given: write your own)_").AppendLine();
                return;
            }
            string trimmed = text.Trim();
            Block(s, trimmed);
            if (trimmed.Length < min || trimmed.Length > max)
                s.Append("_It is ").Append(trimmed.Length).Append(" characters: the portal takes ").Append(limits).AppendLine("._").AppendLine();
        }

        private static void Block(StringBuilder s, string text)
        {
            s.AppendLine("```").AppendLine(text.Replace("```", "'''")).AppendLine("```").AppendLine();
        }

        private static void WriteAdditionalDetails(StringBuilder s, SdrfFacts? sdrf)
        {
            s.AppendLine("## Additional details").AppendLine();
            if (sdrf == null)
            {
                s.AppendLine("The deposit has no SDRF, so this sheet cannot say what to choose. The portal requires species, tissue and");
                s.AppendLine("modifications.").AppendLine();
                return;
            }
            s.Append("From `").Append(sdrf.FileName).AppendLine("`. Type the start of each into its box, and choose the entry that matches.").AppendLine();
            s.AppendLine("| box | choose |").AppendLine("|---|---|");
            Row(s, "Species", sdrf.Organisms, "type the species' Latin name");
            Row(s, "Tissue", sdrf.OrganismParts, "choose the tissue, or **Not applicable** (for a cell line, say)");
            Row(s, "Cell type", sdrf.CellTypes, "optional");
            Row(s, "Disease", sdrf.Diseases, "optional");
            Row(s, "Instrument, if asked", sdrf.Instruments, "the instrument chosen when the ticket was opened");

            if (sdrf.Modifications.Count == 0)
                s.AppendLine("| Modification | the SDRF names none: choose **No PTMs** if none were searched |");
            else
                s.Append("| Modification | press **Browse**, then type each into the search box **inside the window it opens**: ")
                    .Append(string.Join("; ", sdrf.Modifications.Select(m => $"`{m.Name}`" + (string.IsNullOrEmpty(m.Accession) ? "" : $" ({m.Accession})"))))
                    .AppendLine(" |");

            var methods = sdrf.Labels.Select(Quantification).Distinct().ToList();
            s.Append("| Quantification method | ");
            if (methods.Count == 0) s.AppendLine("the SDRF names no label: leave empty if there was no quantification |");
            else s.Append("press **Browse**, then type ").Append(string.Join("; ", methods)).AppendLine(" |");
            s.AppendLine();
        }

        private static void Row(StringBuilder s, string box, IReadOnlyList<string> values, string otherwise)
        {
            var known = values.Where(v => !v.Equals("not available", StringComparison.OrdinalIgnoreCase)
                && !v.Equals("not applicable", StringComparison.OrdinalIgnoreCase)).ToList();
            s.Append("| ").Append(box).Append(" | ");
            if (known.Count > 0) s.Append(string.Join("; ", known.Select(v => $"`{v}`")));
            else if (values.Any(v => v.Equals("not applicable", StringComparison.OrdinalIgnoreCase))) s.Append("**Not applicable**");
            else s.Append("the SDRF does not say: ").Append(otherwise);
            s.AppendLine(" |");
        }

        private static string Quantification(string label)
        {
            foreach (var (start, accession) in QuantificationByLabel)
            {
                if (!label.StartsWith(start, StringComparison.OrdinalIgnoreCase)) continue;
                return ControlledVocabulary.Pride.TryGetByAccession(accession, out CvParam term)
                    ? $"`{term.Name}` ({accession})"
                    : $"`{start}`";
            }
            return $"`{label}` (the SDRF's label; find PRIDE's method for it)";
        }
    }
}
