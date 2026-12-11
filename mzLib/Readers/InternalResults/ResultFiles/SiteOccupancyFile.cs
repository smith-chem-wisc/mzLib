using CsvHelper;
using MzLibUtil;
using Omics;
using Omics.BioPolymerGroup;

namespace Readers
{
    /// <summary>
    /// The site-occupancy table: one row per modification, position, member and sample (<see cref="SiteOccupancyFromTsv"/>).
    /// MetaMorpheus writes a DDA search's as <c>AllSiteOccupancy.tsv</c> and a DIA search's as <c>AllDiaSiteOccupancy.tsv</c>;
    /// both are written and read through this class, so the columns cannot drift apart. A row whose state does not fit its
    /// numbers is refused when written and when read, with an <see cref="MzLibException"/> naming it.
    /// </summary>
    public class SiteOccupancyFile : ResultFile<SiteOccupancyFromTsv>, IResultFile
    {
        public override SupportedFileType FileType => SupportedFileType.SiteOccupancyTsv;
        public override Software Software { get; set; }

        public SiteOccupancyFile(string filePath) : base(filePath, Software.MetaMorpheus) { }

        /// <summary>A table to write.</summary>
        public SiteOccupancyFile(string filePath, List<SiteOccupancyFromTsv> results) : base(filePath, Software.MetaMorpheus)
        {
            Results = results;
        }

        /// <summary>Constructor used to initialize from the factory method</summary>
        public SiteOccupancyFile() : base() { }

        /// <summary>
        /// The DDA rows of protein-level groups, one per entry of their <c>CountOccupancy_</c> cells, read from the same
        /// <see cref="SampleGroupResult.ParentOccupancy"/> objects the cells are printed from, so the two cannot disagree.
        /// </summary>
        /// <remarks>
        /// <para>A count section is written once, as the protein-group table writes its count cell: for an isobaric run
        /// that is the file (every channel of it carries the same count occupancy), otherwise the sample group.
        /// <see cref="SiteOccupancyFromTsv.Sample"/> is the name that cell's column has in a protein-group table of the same
        /// <paramref name="groups"/> (<see cref="BioPolymerGroupTsvSchema.CountSectionLabels"/>), so pass the groups that
        /// table is written from. <see cref="SiteOccupancyFromTsv.Run"/> is the file's stem when the section is one file,
        /// and empty when it pools several.</para>
        /// <para>The state follows the two cells: a count numerator of 0 is <c>covered_zero</c>; else no intensity entry
        /// (no covering intensity) is <c>count_only</c>; else a modified intensity of 0 is <c>floor</c>; else
        /// <c>quantified</c>. Only a quantified row has an occupancy and a modified quantity.</para>
        /// <para>Digestion-product groups are skipped. Sample group results are populated where they are missing, as the
        /// protein-group schema does.</para>
        /// </remarks>
        public static SiteOccupancyFile FromSampleGroups(IEnumerable<BioPolymerGroup> groups)
        {
            var inFile = groups.ToList();
            var sampleByIdentity = BioPolymerGroupTsvSchema.CountSectionLabels(inFile); // and populates the results
            var rows = new List<SiteOccupancyFromTsv>();
            foreach (var group in inFile.Where(g => g.GroupType == BioPolymerGroupType.Parent))
            {
                foreach (var result in group.SampleGroupResults!.GroupBy(r => r.CountIdentity ?? r.Identity).Select(s => s.First()))
                {
                    var files = result.FilesInGroup.Values.Select(f => f.FullFilePathWithExtension).Distinct().ToList();
                    if (files.Count == 0 && result.LabelSourcePath is not null)
                        files.Add(result.LabelSourcePath); // no design: the sample group is the file
                    string run = files.Count == 1 ? Path.GetFileNameWithoutExtension(files[0]) : "";
                    string sample = sampleByIdentity[result.CountIdentity ?? result.Identity];

                    foreach (var member in group.ListOfBioPolymersOrderedByAccession)
                    {
                        if (!result.ParentOccupancy.TryGetValue(member.Accession, out var positions))
                            continue;
                        foreach (var site in positions.OrderBy(p => p.Key).SelectMany(p => p.Value))
                            rows.Add(DdaRow(group.BioPolymerGroupName, member, site, sample, run));
                    }
                }
            }
            return new SiteOccupancyFile { Software = Software.MetaMorpheus, Results = rows };
        }

        private static SiteOccupancyFromTsv DdaRow(string groupName, IBioPolymer member, SiteSpecificModificationOccupancy site,
            string sample, string run)
        {
            int position = site.OneIsNTerminusPositionInBioPolymer - 1; // the cell's pos{p}
            bool intensityEntry = site.TotalIntensity > 0; // the gate SampleGroupResult.FormatOccupancy applies
            var state = site.ModifiedCount == 0 ? SiteOccupancyState.CoveredZero
                : !intensityEntry ? SiteOccupancyState.CountOnly
                : site.ModifiedIntensity > 0 ? SiteOccupancyState.Quantified
                : SiteOccupancyState.Floor;
            bool quantified = state == SiteOccupancyState.Quantified;
            return new SiteOccupancyFromTsv
            {
                ProteinGroup = groupName,
                ProteinAccession = member.Accession,
                Position = position,
                Residue = position >= 1 && position <= member.Length ? member.BaseSequence[position - 1] : null,
                Modification = site.ModificationIdWithMotif,
                Sample = sample,
                Run = run,
                Grouping = run.Length > 0 ? SiteOccupancyGrouping.Run : SiteOccupancyGrouping.SampleGroup,
                State = state,
                Occupancy = quantified ? site.IntensityBasedStoichiometry : null,
                ModifiedQuantity = quantified ? site.ModifiedIntensity : null,
                CoveringQuantity = intensityEntry ? site.TotalIntensity : null,
                // Every covering intensity is the modified form's: nothing unmodified was quantified.
                Ceiling = quantified ? site.ModifiedIntensity >= site.TotalIntensity : null,
                ModifiedEvidence = site.ModifiedCount,
                CoveringEvidence = site.TotalCount,
                EvidenceUnit = SiteOccupancyEvidenceUnit.Psm,
            };
        }

        public override void LoadResults()
        {
            List<SiteOccupancyFromTsv> rows;
            try
            {
                using var csv = new CsvReader(new StreamReader(FilePath), SiteOccupancyFromTsv.CsvConfiguration);
                rows = csv.GetRecords<SiteOccupancyFromTsv>().ToList();
            }
            catch (CsvHelperException e)
            {
                throw new MzLibException($"{FilePath} is not a site-occupancy table: {e.Message}", e);
            }
            for (int i = 0; i < rows.Count; i++)
                if (Inconsistency(rows[i]) is string reason)
                    throw new MzLibException($"{FilePath}, line {i + 2}: {reason}");
            Results = rows;
        }

        public override void WriteResults(string outputPath)
        {
            if (!CanRead(outputPath))
                outputPath += FileType.GetFileExtension();

            // Refused before anything is written, so a bad row never leaves a file a reader would refuse.
            foreach (var row in Results)
                if (Inconsistency(row) is string reason)
                    throw new MzLibException(
                        $"Site {row.ProteinAccession} {row.Position} {row.Modification} in {row.Sample}: {reason}");

            using var writer = new StreamWriter(File.Create(outputPath));
            using var csv = new CsvWriter(writer, SiteOccupancyFromTsv.CsvConfiguration);
            csv.WriteHeader<SiteOccupancyFromTsv>();
            foreach (var result in Results)
            {
                csv.NextRecord();
                csv.WriteRecord(result);
            }
        }

        /// <summary>Why a row's state does not fit its numbers, or null when it does.</summary>
        internal static string? Inconsistency(SiteOccupancyFromTsv r)
        {
            var state = r.State;
            bool dia = r.EvidenceUnit == SiteOccupancyEvidenceUnit.Peptidoform;
            bool quantified = state == SiteOccupancyState.Quantified;
            bool belowFloor = state == SiteOccupancyState.BelowFloor;
            bool coveringQuantityRequired = quantified || belowFloor || state == SiteOccupancyState.Floor;
            (bool Holds, string Otherwise)[] rules =
            [
                (Enum.IsDefined(state) && Enum.IsDefined(r.Grouping) && Enum.IsDefined(r.EvidenceUnit),
                    "its State, Grouping or Evidence Unit is not one this format names"),
                (dia ? state is not (SiteOccupancyState.Floor or SiteOccupancyState.CountOnly or SiteOccupancyState.CoveredZero)
                     : state is not (SiteOccupancyState.BelowFloor or SiteOccupancyState.IdentifiedOnly or SiteOccupancyState.NotDetected),
                    $"State {state} is not a state of {r.EvidenceUnit} evidence"),
                (new[] { r.ProteinAccession, r.Modification, r.Sample }.All(text => !string.IsNullOrEmpty(text)),
                    "Protein Accession, Modification and Sample must not be blank"),
                (dia || !string.IsNullOrEmpty(r.ProteinGroup), "Protein Group may be blank on DIA rows only"),
                (r.Position >= 0 && (r.Position > 0 || r.Residue is null), "Position must be 0 or more, with no Residue at 0"),
                ((r.Grouping == SiteOccupancyGrouping.Run) == !string.IsNullOrEmpty(r.Run), "Run is given exactly when Grouping is run"),
                (r.CoveringEvidence >= 1 && r.ModifiedEvidence >= 0 && r.ModifiedEvidence <= r.CoveringEvidence,
                    "Modified Evidence must be from 0 to Covering Evidence, which must be at least 1"),
                ((r.ModifiedEvidence == 0) == (state is SiteOccupancyState.CoveredZero or SiteOccupancyState.NotDetected),
                    "Modified Evidence is 0 exactly on covered_zero and not_detected rows"),
                (quantified == r.Occupancy.HasValue, "Occupancy is given exactly on quantified rows"),
                (!r.Occupancy.HasValue || r.Occupancy > 0 && r.Occupancy <= 1, "Occupancy must be in (0, 1]"),
                (quantified == r.ModifiedQuantity.HasValue, "Modified Quantity is given exactly on quantified rows"),
                (quantified == r.Ceiling.HasValue, "Ceiling is given exactly on quantified rows"),
                (!coveringQuantityRequired || r.CoveringQuantity.HasValue, $"a {state} row needs a Covering Quantity"),
                (state != SiteOccupancyState.CountOnly || !r.CoveringQuantity.HasValue, "a count_only row has no Covering Quantity"),
                (belowFloor || !r.ModifiedFloor.HasValue && !r.OccupancyBound.HasValue,
                    "Modified Floor and Occupancy Bound are given on below_floor rows only"),
                (r.ModifiedFloor.HasValue == r.OccupancyBound.HasValue, "Occupancy Bound is given exactly when Modified Floor is"),
                (new[] { r.ModifiedQuantity, r.CoveringQuantity, r.ModifiedFloor }.All(q => q is null || double.IsFinite(q.Value) && q > 0),
                    "a quantity or floor, when given, is finite and above 0: a blank, never 0, is no value"),
                // From here the numbers a row needs are there and above 0; these ask whether they agree.
                (!quantified || r.ModifiedQuantity <= r.CoveringQuantity || Agree(r.ModifiedQuantity, r.CoveringQuantity),
                    "Modified Quantity must not exceed Covering Quantity"),
                (!quantified || Agree(r.Occupancy, r.ModifiedQuantity / r.CoveringQuantity),
                    "Occupancy must be Modified Quantity / Covering Quantity"),
                (!quantified || (r.Ceiling == true ? Agree(r.ModifiedQuantity, r.CoveringQuantity) : r.ModifiedQuantity < r.CoveringQuantity),
                    "Ceiling must say whether Modified Quantity is all of Covering Quantity"),
                (!r.OccupancyBound.HasValue || Agree(r.OccupancyBound, r.ModifiedFloor / (r.ModifiedFloor + r.CoveringQuantity)),
                    "Occupancy Bound must be Modified Floor / (Modified Floor + Covering Quantity)"),
                (dia == r.IsomerReported.HasValue, "Isomer Reported is given exactly on DIA rows"),
            ];
            return rules.FirstOrDefault(rule => !rule.Holds).Otherwise;
        }

        /// <summary>Equal but for rounding: a writer may add the same forms up in another order.</summary>
        private static bool Agree(double? a, double? b) => Math.Abs((a - b) ?? double.NaN) <= 1e-9 * b;
    }
}
