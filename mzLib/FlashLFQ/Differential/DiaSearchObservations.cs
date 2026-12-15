#nullable enable
using System;
using System.Collections.Generic;
using System.IO;
using System.Linq;
using MassSpectrometry;
using Omics.BioPolymer;
using Omics.BioPolymerGroup;
using Quantification.Differential;
using Readers;

namespace FlashLFQ
{
    /// <summary>
    /// A DIA search's <see cref="ObservationTable"/>, and what the caller must report about how it was read (QuantProject
    /// dia 092; QuantProject 189).
    /// </summary>
    /// <param name="Table">The table <see cref="DiaObservations.Build"/> made from the search's precursors.</param>
    /// <param name="KindsWritten">
    /// Whether the source wrote each quantity's kind (<c>DEF-DIA-KIND</c>). MetaMorpheus 1.1.16 does not, and DIA-NN never
    /// does; report "the file carried no kinds" when false.
    /// </param>
    /// <param name="NotLookedWithoutKind">
    /// The rows with no quantity read as <see cref="PrecursorQuantityKind.NotLooked"/> because the source wrote no kind:
    /// in MetaMorpheus's table a blank quantity with a blank <c>Quantity State</c>, in DIA-NN's report a
    /// <c>Precursor.Quantity</c> of 0 or none. Only target rows are counted, the rows that can enter the statistics: a decoy,
    /// entrapment or contaminant row is read the same way but not counted (QuantProject 191).
    /// </param>
    /// <param name="ContaminantsAssessed">
    /// Whether contaminants could be flagged. For MetaMorpheus it is the table's first line, which 1.1.16 writes as
    /// "assessed" whenever any <c>-d</c> path MetaMorpheus flags as a contaminant (one whose path contains "contaminant" or
    /// "crap"), a spectral library (<c>.msl</c>) included (dia 026). So it does not show that a contaminant protein database
    /// was searched: the caller must check that a flagged protein database was given. For DIA-NN it is whether the caller
    /// gave the contaminant accessions. When false, no precursor or group is a contaminant, and contaminants were not
    /// excluded.
    /// </param>
    /// <param name="GroupsCarryDecoyFlags">
    /// Whether the protein groups carry the producer's decoy flags. MetaMorpheus's group table does; DIA-NN's report does
    /// not, so none of its groups is a decoy.
    /// </param>
    public sealed record DiaSearchTable(ObservationTable Table, bool KindsWritten, int NotLookedWithoutKind,
        bool ContaminantsAssessed, bool GroupsCarryDecoyFlags);

    /// <summary>
    /// Builds the differential-statistics input from a DIA search's precursor table, from either engine: MetaMorpheus's
    /// <c>AllDiaPrecursors.tsv</c> (<see cref="DiaPrecursorFile"/>) with its <c>AllDiaProteinGroups.tsv</c>, or DIA-NN's main
    /// report (<see cref="DiaNnReportFile"/>, TSV or parquet). Each maps every row to a <see cref="DiaPrecursorRun"/> and
    /// ends in <see cref="DiaObservations.Build"/>, which applies the q-values and refuses what it refuses; nothing here
    /// repeats it (QuantProject dia 072, 092; QuantProject 183, 185, 189).
    /// </summary>
    /// <remarks>
    /// <para>
    /// <b>MetaMorpheus.</b> The run is the file name without its extension, as the experimental design names it. The kind is
    /// the row's <c>Quantity State</c> when written; a filled quantity with no state is a
    /// <see cref="PrecursorQuantityKind.Value"/>. In a file that writes no state (every 1.1.16 file) a blank quantity is
    /// <see cref="PrecursorQuantityKind.NotLooked"/>, and counted. A precursor's protein groups are the rows of the group table
    /// whose <c>Unique Peptides</c> or <c>Shared Peptides</c> list its base sequence (the table lists unmodified sequences),
    /// never the library accessions in its <c>Protein Accession</c>; a precursor in no group gets none. Its label sets its
    /// flags: <c>C</c> contaminant, <c>ET</c> entrapment, <c>D</c> decoy, <c>ED</c> decoy and entrapment. The MS1 columns are not
    /// read: the quantity is MS2 only (<c>DEF-DIA-PREC</c>).
    /// </para>
    /// <para>
    /// <b>DIA-NN.</b> The run is <c>Run</c>. DIA-NN writes no kind and no floor, so a <c>Precursor.Quantity</c> of 0 or none
    /// is <see cref="PrecursorQuantityKind.NotLooked"/>, and counted; any other quantity is a
    /// <see cref="PrecursorQuantityKind.Value"/>. The run and global q-values are <c>Q.Value</c> and <c>Global.Q.Value</c>.
    /// The group is <c>Protein.Group</c> with its <c>;</c> re-keyed to <c>|</c>, MetaMorpheus's separator, with
    /// <c>Global.PG.Q.Value</c> as its q-value and no genes (DIA-NN's are not paired with its accessions). DIA-NN gives no
    /// decoy or contaminant flag: no group or precursor is a decoy (the reader skips DIA-NN's decoy rows, and a decoy flag
    /// the reader sets is passed on for <c>Build</c> to drop), and a group or precursor is a contaminant only when the caller
    /// gives the contaminant accessions and every accession it names (<c>Protein.Group</c>, or the precursor's
    /// <c>Protein.Ids</c>) is one of them. Two files that become one run are refused only where the report names each
    /// row's file: a 2.x parquet report writes only <c>Run</c>, so there it cannot be seen. Within one DIA-NN analysis the
    /// run names are DIA-NN's own and unique, and a design run with no rows is still caught by <c>Build</c>.
    /// </para>
    /// <para>
    /// <b>Refusals</b> throw <see cref="ArgumentException"/>: two files that become one run name, a MetaMorpheus label other
    /// than <c>T</c>, <c>D</c>, <c>C</c>, <c>ET</c> or <c>ED</c>, a blank quantity with a blank state in a file that writes states,
    /// a missing or empty protein-group table, a group whose peptide list MetaMorpheus cut for Excel, and what
    /// <see cref="DiaObservations.Build"/> refuses.
    /// </para>
    /// </remarks>
    public static class DiaSearchObservations
    {
        /// <summary>The table from MetaMorpheus's DIA precursor table and its protein-group table.</summary>
        /// <param name="precursorTable">The search's <c>AllDiaPrecursors.tsv</c>.</param>
        /// <param name="runs">The experimental design's runs, each named as its file without the extension.</param>
        /// <param name="proteinGroupTable">The search's <c>AllDiaProteinGroups.tsv</c>.</param>
        /// <param name="qValueThreshold">The run and global q-value at or below which a precursor's run enters.</param>
        /// <remarks>
        /// Matching by base sequence is coarser than MetaMorpheus's protein inference. 1.1.16 infers groups with a peptide's
        /// modified forms counted as one peptide, so its group table lists base sequences. A modified precursor therefore
        /// joins every group that lists its base sequence, including a group holding only another form of it (the unmodified
        /// one, or another site of a modification from an XML database). The exact groups need the precursor table to carry
        /// each precursor's groups itself: a change to MetaMorpheus's writer and to the table's schema, not to this mapping.
        /// </remarks>
        /// <exception cref="ArgumentException">See the remarks on the class.</exception>
        public static DiaSearchTable FromMetaMorpheus(DiaPrecursorFile precursorTable, IEnumerable<ObservationRun> runs,
            ProteinGroupFromTsvFile proteinGroupTable, double qValueThreshold = DiaObservations.DefaultQValueThreshold)
        {
            var (precursors, kindsWritten, notLooked) = MetaMorpheusPrecursors(precursorTable, proteinGroupTable);
            return new DiaSearchTable(DiaObservations.Build(runs, precursors,
                    FlashLfqObservations.ReadProteinGroups(proteinGroupTable), qValueThreshold),
                kindsWritten, notLooked, precursorTable.ContaminantsAssessed, GroupsCarryDecoyFlags: true);
        }

        /// <summary>The table from DIA-NN's main report.</summary>
        /// <param name="report">The report, read by <see cref="DiaNnReportFile"/> or <see cref="DiaNnParquetReportFile"/>.</param>
        /// <param name="runs">The experimental design's runs, each named as the report's <c>Run</c>.</param>
        /// <param name="contaminantAccessions">
        /// The accessions of the search's contaminant database, as DIA-NN names them; null when none was searched, and then
        /// nothing is a contaminant.
        /// </param>
        /// <param name="qValueThreshold">The run and global q-value at or below which a precursor's run enters.</param>
        /// <exception cref="ArgumentException">See the remarks on the class.</exception>
        public static DiaSearchTable FromDiaNn(DiaNnReportFile report, IEnumerable<ObservationRun> runs,
            IReadOnlySet<string>? contaminantAccessions = null, double qValueThreshold = DiaObservations.DefaultQValueThreshold)
        {
            var (precursors, groups, notLooked) = DiaNnPrecursors(report, contaminantAccessions);
            return new DiaSearchTable(DiaObservations.Build(runs, precursors, groups, qValueThreshold), KindsWritten: false,
                notLooked, ContaminantsAssessed: contaminantAccessions is not null, GroupsCarryDecoyFlags: false);
        }

        /// <summary>Every row of MetaMorpheus's table as a <see cref="DiaPrecursorRun"/>, with the kinds it was read with.</summary>
        internal static (List<DiaPrecursorRun> Precursors, bool KindsWritten, int NotLookedWithoutKind) MetaMorpheusPrecursors(
            DiaPrecursorFile precursorTable, ProteinGroupFromTsvFile proteinGroupTable)
        {
            ArgumentNullException.ThrowIfNull(precursorTable);
            ArgumentNullException.ThrowIfNull(proteinGroupTable);
            if (proteinGroupTable.Results.Count == 0)
                throw new ArgumentException($"The protein-group table '{proteinGroupTable.FilePath}' " +
                    (File.Exists(proteinGroupTable.FilePath) ? "has no rows" : "does not exist") + ". MetaMorpheus 1.1.16 " +
                    "writes no AllDiaProteinGroups.tsv for a search with no protein database, or with no decoy protein " +
                    "evidence, and a DIA precursor's groups come only from that table.", nameof(proteinGroupTable));

            var groupsOf = new Dictionary<string, List<string>>(StringComparer.Ordinal);
            foreach (ProteinGroupFromTsv group in proteinGroupTable.Results)
            {
                // MetaMorpheus's CheckLengthOfOutput: with WriteExcelCompatibleTSVs on, a cell over 32,000 characters is this
                // text, which lists no sequence, so every precursor of the group would silently lose it. Compared after
                // trimming, as DecoyContaminantTargetLabel compares it.
                if (group.UniqueSequences?.Trim() == ModificationOccupancyCell.ExcelTruncationText
                    || group.SharedSequences?.Trim() == ModificationOccupancyCell.ExcelTruncationText)
                    throw new ArgumentException($"Protein group '{group.ProteinGroupName}' lists its peptides as " +
                        $"'{ModificationOccupancyCell.ExcelTruncationText}', which MetaMorpheus writes in place of a cell over " +
                        "32,000 characters when WriteExcelCompatibleTSVs is on, so its precursors cannot be given their groups. " +
                        "Search again with WriteExcelCompatibleTSVs off.", nameof(proteinGroupTable));

                foreach (string sequence in $"{group.UniqueSequences}|{group.SharedSequences}".Split('|', StringSplitOptions.RemoveEmptyEntries))
                    if (groupsOf.TryGetValue(sequence, out var names)) names.Add(group.ProteinGroupName);
                    else groupsOf[sequence] = new List<string> { group.ProteinGroupName };
            }

            List<DiaPrecursorFromTsv> rows = precursorTable.Results;
            bool kindsWritten = rows.Exists(r => r.QuantityState is not null);
            int notLooked = 0;
            var fileOf = new Dictionary<string, string>(StringComparer.Ordinal);
            var precursors = new List<DiaPrecursorRun>(rows.Count);
            foreach (DiaPrecursorFromTsv row in rows)
            {
                // One known label, never a joined one: a DIA precursor is one library entry.
                if (DecoyContaminantTargetLabel.Parents(row.Label).Count != 1)
                    throw new ArgumentException($"Precursor '{row.FullSequence}' at charge {row.PrecursorCharge} in '{row.FileName}' " +
                        $"has label '{row.Label}'; a DIA precursor is labelled T, D, C, ET or ED.", nameof(precursorTable));

                bool decoy = DecoyContaminantTargetLabel.IsDecoy(row.Label), entrapment = DecoyContaminantTargetLabel.IsEntrapment(row.Label),
                    contaminant = DecoyContaminantTargetLabel.IsContaminant(row.Label);
                PrecursorQuantityKind kind;
                if (row.QuantityState is { } written)
                    kind = written;
                else if (row.PrecursorQuantity is not null)
                    kind = PrecursorQuantityKind.Value;
                else if (kindsWritten)
                    throw new ArgumentException($"Precursor '{row.FullSequence}' at charge {row.PrecursorCharge} in '{row.FileName}' " +
                        "has a blank quantity and a blank Quantity State in a file that writes states on other rows.", nameof(precursorTable));
                else
                {
                    kind = PrecursorQuantityKind.NotLooked;
                    if (!decoy && !entrapment && !contaminant)
                        notLooked++;
                }

                precursors.Add(new DiaPrecursorRun(RunName(fileOf, Path.GetFileNameWithoutExtension(row.FileName), row.FileName),
                    row.FullSequence, row.BaseSequence, row.PrecursorCharge,
                    (IReadOnlyList<string>?)groupsOf.GetValueOrDefault(row.BaseSequence) ?? Array.Empty<string>(),
                    row.PrecursorQuantity ?? double.NaN, kind, row.QValuePrecursorRun, row.QValuePrecursorGlobal,
                    decoy, entrapment, contaminant));
            }
            return (precursors, kindsWritten, notLooked);
        }

        /// <summary>Every row of DIA-NN's report as a <see cref="DiaPrecursorRun"/>, and the groups they name.</summary>
        internal static (List<DiaPrecursorRun> Precursors, List<ProteinGroupInfo> ProteinGroups, int NotLookedWithoutKind) DiaNnPrecursors(
            DiaNnReportFile report, IReadOnlySet<string>? contaminantAccessions)
        {
            ArgumentNullException.ThrowIfNull(report);
            int notLooked = 0;
            var fileOf = new Dictionary<string, string>(StringComparer.Ordinal);
            var precursors = new List<DiaPrecursorRun>(report.Results.Count);
            var groups = new List<ProteinGroupInfo>();
            foreach (DiaNnPrecursor row in report.Results)
            {
                bool noQuantity = row.PrecursorQuantity == 0 || double.IsNaN(row.PrecursorQuantity);
                bool contaminant = AllIn(row.ProteinIds, contaminantAccessions);
                // Target rows only (QuantProject 191). No DIA-NN reader gives a decoy row today (DiaNnPrecursor.IsDecoy is
                // false), so only contaminants are left out; a reader that maps DIA-NN's Decoy column must leave those out too.
                if (noQuantity && !contaminant)
                    notLooked++;

                string group = (row.ProteinGroup ?? "").Replace(';', '|');
                if (group.Length > 0)
                    groups.Add(new ProteinGroupInfo(group, row.GlobalProteinGroupQValue, IsDecoy: false,
                        AllIn(row.ProteinGroup, contaminantAccessions)));

                precursors.Add(new DiaPrecursorRun(RunName(fileOf, row.FileName, row.SpectraFilePath ?? row.FileName),
                    row.FullSequence, row.BaseSequence, row.PrecursorCharge, group.Length > 0 ? new[] { group } : Array.Empty<string>(),
                    noQuantity ? double.NaN : row.PrecursorQuantity,
                    noQuantity ? PrecursorQuantityKind.NotLooked : PrecursorQuantityKind.Value, row.QValue, row.GlobalQValue,
                    IsDecoy: row.IsDecoy, IsContaminant: contaminant));
            }
            return (precursors, groups.Distinct().ToList(), notLooked);
        }

        /// <summary>
        /// The run's name, refusing two files that become one name (QuantProject dia 072, condition 3): <paramref name="file"/>
        /// is what the source wrote, and each name must come from one file.
        /// </summary>
        private static string RunName(Dictionary<string, string> fileOf, string run, string file)
        {
            if (fileOf.TryAdd(run, file) || string.Equals(fileOf[run], file, StringComparison.Ordinal))
                return run;
            throw new ArgumentException($"Files '{fileOf[run]}' and '{file}' both become run '{run}'; give each run a name of its own.");
        }

        /// <summary>Whether every <c>;</c>-joined accession is in <paramref name="set"/>; false with no set or no accession.</summary>
        private static bool AllIn(string? accessions, IReadOnlySet<string>? set) =>
            set is not null && !string.IsNullOrEmpty(accessions) && Array.TrueForAll(accessions.Split(';'), set.Contains);
    }
}
