using System;
using System.Collections.Generic;
using System.Diagnostics.CodeAnalysis;
using System.IO;
using System.Linq;
using System.Reflection;
using System.Text;
using MassSpectrometry;
using NUnit.Framework;
using Omics.BioPolymer;
using Omics.BioPolymerGroup;
using Quantification.Differential;
using Readers;
using DiaSearchObservations = FlashLFQ.DiaSearchObservations;
using DiaSearchTable = FlashLFQ.DiaSearchTable;

namespace Test.Quantification.Differential;

/// <summary>
/// DIA-Q8: MetaMorpheus's <c>AllDiaPrecursors.tsv</c> (with its <c>AllDiaProteinGroups.tsv</c>) and DIA-NN's report, each
/// mapped to <see cref="DiaPrecursorRun"/> and through <see cref="DiaObservations.Build"/> (QuantProject dia 072, 092;
/// QuantProject to PXReprise 183, 185, 189). Each test names the rule of dia's review it holds, R1 to R10.
/// </summary>
[TestFixture]
[ExcludeFromCodeCoverage]
public class DiaSearchObservationsTests
{
    private static readonly ObservationRun[] Runs = { new("run1", "s1"), new("run2", "s2") };

    private static readonly ProteinGroupFromTsv[] OneGroup = { Group("P1", "PEPTIDEK") };

    private static string ReferenceFile(string name) => Path.Combine(TestContext.CurrentContext.TestDirectory,
        "Quantification", "Differential", "ReferenceData", name);

    private static string ExternalFile(string name) => Path.Combine(TestContext.CurrentContext.TestDirectory,
        "FileReadingTests", "ExternalFileTypes", name);

    private string _outputDirectory = "";

    [SetUp]
    public void SetUp()
    {
        _outputDirectory = Path.Combine(Path.GetTempPath(), "DiaSearchObservationsTests_" + Guid.NewGuid().ToString("N"));
        Directory.CreateDirectory(_outputDirectory);
    }

    [TearDown]
    public void TearDown()
    {
        if (Directory.Exists(_outputDirectory))
            Directory.Delete(_outputDirectory, true);
    }

    /// <summary>One <c>AllDiaPrecursors.tsv</c> row, set as MetaMorpheus sets it; its library accessions name no group.</summary>
    private static DiaPrecursorFromTsv Row(string file = "run1.raw", string sequence = "PEPTIDEK", int charge = 2,
        double? quantity = 1000, PrecursorQuantityKind? state = null, string label = "T", double runQ = 0.001,
        double globalQ = 0.001, string? baseSequence = null) => new()
    {
        FileName = file, FullSequence = sequence, BaseSequence = baseSequence ?? sequence, PrecursorCharge = charge,
        ProteinAccession = "LIB1|LIB2", Label = label, QValuePrecursorRun = runQ, QValuePrecursorGlobal = globalQ,
        PrecursorQuantity = quantity, QuantityState = state,
    };

    private static ProteinGroupFromTsv Group(string name, string unique, string shared = "") => new()
    {
        ProteinGroupName = name, UniqueSequences = unique, SharedSequences = shared, DecoyContaminantTarget = "T",
        QValue = 0.001,
    };

    private static DiaPrecursorFile Precursors(params DiaPrecursorFromTsv[] rows) =>
        new() { Results = rows.ToList(), ContaminantsAssessed = true };

    private static ProteinGroupFromTsvFile Groups(params ProteinGroupFromTsv[] groups) => new() { Results = groups.ToList() };

    private static DiaSearchTable FromMetaMorpheus(params DiaPrecursorFromTsv[] rows) =>
        DiaSearchObservations.FromMetaMorpheus(Precursors(rows), Runs, Groups(OneGroup));

    private static DiaPrecursorRun Mapped(DiaPrecursorFromTsv row, params ProteinGroupFromTsv[] groups) =>
        DiaSearchObservations.MetaMorpheusPrecursors(Precursors(row), Groups(groups.Length == 0 ? OneGroup : groups))
            .Precursors.Single();

    /// <summary>One DIA-NN report row; its protein ids are its group's unless given.</summary>
    private static DiaNnPrecursor DiaNn(string run = "run1", string sequence = "PEPTIDEK", int charge = 2,
        double quantity = 1000, string group = "P1", string? ids = null, double q = 0.001, double globalQ = 0.001,
        double groupQ = 0.002, string? path = null) => new()
    {
        Run = run, SpectraFilePath = path ?? $"/data/{run}.raw", ModifiedSequence = sequence, BaseSequence = sequence,
        PrecursorCharge = charge, PrecursorQuantity = quantity, ProteinGroup = group, ProteinIds = ids ?? group, QValue = q,
        GlobalQValue = globalQ, GlobalProteinGroupQValue = groupQ,
    };

    private static DiaNnReportFile Report(params DiaNnPrecursor[] rows) => new() { Results = rows.ToList() };

    private static DiaSearchTable FromDiaNn(IReadOnlySet<string>? contaminants, params DiaNnPrecursor[] rows) =>
        DiaSearchObservations.FromDiaNn(Report(rows), Runs, contaminants);

    private static int Peptide(ObservationTable table, string sequence) =>
        Enumerable.Range(0, table.Peptides.Count).Single(p => table.Peptides[p].FullSequence == sequence);

    private static ObservationState State(ObservationTable table, string sequence, string sample) =>
        table.State(Peptide(table, sequence), table.Samples.ToList().IndexOf(sample));

    private static double Log2(ObservationTable table, string sequence, string sample) =>
        table.Log2Intensity(Peptide(table, sequence), table.Samples.ToList().IndexOf(sample));

    // ---- MetaMorpheus's AllDiaPrecursors.tsv ----

    /// <summary>
    /// R1 (QuantProject 092, 185): in a file with no kinds, as every 1.1.16 file is, a filled quantity is a Value and a
    /// blank one (a 0 is read as blank) is NotLooked. Those rows are counted, and the result says the file carried no kinds.
    /// </summary>
    [Test]
    public void InAFileWithoutKindsAFilledQuantityIsAValueAndABlankOneIsNotLookedAndCounted()
    {
        var result = FromMetaMorpheus(Row("run1.raw", quantity: 1000), Row("run2.raw", quantity: null),
            Row("run1.raw", sequence: "OTHERK", quantity: 0), Row("run2.raw", sequence: "OTHERK", quantity: 50));

        Assert.That(result.KindsWritten, Is.False);
        Assert.That(result.NotLookedWithoutKind, Is.EqualTo(2));
        Assert.That(Log2(result.Table, "PEPTIDEK", "s1"), Is.EqualTo(Math.Log2(1000)).Within(1e-12));
        Assert.That(State(result.Table, "PEPTIDEK", "s2"), Is.EqualTo(ObservationState.IdentifiedNotQuantified));
        Assert.That(State(result.Table, "OTHERK", "s1"), Is.EqualTo(ObservationState.IdentifiedNotQuantified), "a 0 is no value");
        Assert.That(State(result.Table, "OTHERK", "s2"), Is.EqualTo(ObservationState.Quantified));
        Assert.That(Mapped(Row(quantity: null)).Kind, Is.EqualTo(PrecursorQuantityKind.NotLooked));
    }

    /// <summary>
    /// R1 (QuantProject 191, note 1): the count is about rows that can enter the statistics, so only target rows are
    /// counted. A blank decoy, entrapment or contaminant row is still NotLooked, but not counted.
    /// </summary>
    [Test]
    public void OnlyTargetRowsAreCountedAsNotLookedWithoutAKind()
    {
        var rows = new[] { "T", "D", "C", "ET", "ED" }.Select(label => Row("run1.raw", quantity: null, label: label))
            .Append(Row("run2.raw", quantity: 50)).ToArray();

        var result = FromMetaMorpheus(rows);

        Assert.That(result.NotLookedWithoutKind, Is.EqualTo(1), "the target row only");
        Assert.That(DiaSearchObservations.MetaMorpheusPrecursors(Precursors(rows), Groups(OneGroup)).Precursors
            .Count(p => p.Kind == PrecursorQuantityKind.NotLooked), Is.EqualTo(5), "every blank row is still NotLooked");
    }

    /// <summary>R1 (092): a file whose states are filled on some rows is broken, not old, when another row has a blank quantity and a blank state.</summary>
    [Test]
    public void AFileWithKindsOnSomeRowsAndABlankQuantityWithoutOneIsRefused()
    {
        var ex = Assert.Throws<ArgumentException>(() =>
            FromMetaMorpheus(Row("run1.raw", state: PrecursorQuantityKind.Value), Row("run2.raw", quantity: null)));

        Assert.That(ex!.Message, Does.Contain("'PEPTIDEK'").And.Contain("'run2.raw'").And.Contain("Quantity State"));
        var filledWithoutState = FromMetaMorpheus(Row("run1.raw", state: PrecursorQuantityKind.Value), Row("run2.raw", quantity: 50));
        Assert.That(State(filledWithoutState.Table, "PEPTIDEK", "s2"), Is.EqualTo(ObservationState.Quantified),
            "a filled quantity with a blank state is a Value in any file");
        Assert.That(filledWithoutState.KindsWritten, Is.True);
    }

    /// <summary>R1 (092): a filled quantity whose state is a kind without a value is refused (by <see cref="DiaObservations.Build"/>, which the mapping does not repeat).</summary>
    [TestCase(PrecursorQuantityKind.BelowFloor)]
    [TestCase(PrecursorQuantityKind.NotLooked)]
    public void AFilledQuantityWhoseStateCarriesNoValueIsRefused(PrecursorQuantityKind state)
    {
        var ex = Assert.Throws<ArgumentException>(() => FromMetaMorpheus(Row(quantity: 5, state: state)));

        Assert.That(ex!.Message, Does.Contain("'PEPTIDEK'").And.Contain(state.ToString()));
    }

    /// <summary>
    /// R1, a table with kinds, as dia's DIA-Q6 writer will write it: written and read back through
    /// <see cref="DiaPrecursorFile"/>'s own setters. Each row's kind is its Quantity State, nothing is counted, and the result
    /// says the file carried kinds.
    /// </summary>
    [Test]
    public void ATableWithKindsWrittenThroughDiaPrecursorFileIsReadByItsStates()
    {
        string path = Path.Combine(_outputDirectory, "AllDiaPrecursors.tsv");
        var rows = new List<DiaPrecursorFromTsv>
        {
            Row("run1.raw", quantity: 1000, state: PrecursorQuantityKind.Value) with { QuantityFloor = 10 },
            Row("run2.raw", quantity: null, state: PrecursorQuantityKind.BelowFloor) with { QuantityFloor = 10 },
            Row("run1.raw", sequence: "OTHERK", quantity: null, state: PrecursorQuantityKind.NotLooked),
            Row("run2.raw", sequence: "OTHERK", quantity: 50, state: PrecursorQuantityKind.Value),
        };
        new DiaPrecursorFile(path, rows, contaminantsAssessed: true).WriteResults(path);
        var read = new DiaPrecursorFile(path);
        Assert.That(read.Results.Select(r => r.QuantityState), Is.EqualTo(rows.Select(r => r.QuantityState)),
            "the fixture writes and reads back every kind");

        var result = DiaSearchObservations.FromMetaMorpheus(read, Runs, Groups(OneGroup));

        Assert.That(result.KindsWritten, Is.True);
        Assert.That(result.NotLookedWithoutKind, Is.Zero);
        Assert.That(DiaSearchObservations.MetaMorpheusPrecursors(read, Groups(OneGroup)).Precursors.Select(p => p.Kind),
            Is.EqualTo(rows.Select(r => r.QuantityState)));
        Assert.That(Log2(result.Table, "PEPTIDEK", "s1"), Is.EqualTo(Math.Log2(1000)).Within(1e-12));
        Assert.That(State(result.Table, "PEPTIDEK", "s2"), Is.EqualTo(ObservationState.IdentifiedNotQuantified));
        Assert.That(State(result.Table, "OTHERK", "s1"), Is.EqualTo(ObservationState.IdentifiedNotQuantified));
        Assert.That(Log2(result.Table, "OTHERK", "s2"), Is.EqualTo(Math.Log2(50)).Within(1e-12));
    }

    /// <summary>R2 (072, condition 3): 1.1.16 writes the file name with its extension; the run is the name without it, and two files that become one name are refused.</summary>
    [Test]
    public void ARunIsItsFileNameWithoutTheExtensionAndTwoFilesThatBecomeOneAreRefused()
    {
        Assert.That(Mapped(Row("run1.raw")).FileName, Is.EqualTo("run1"));
        var table = FromMetaMorpheus(Row("run1.raw"), Row("run2.mzML")).Table;
        Assert.That(new[] { "s1", "s2" }.Select(s => State(table, "PEPTIDEK", s)), Is.All.EqualTo(ObservationState.Quantified));

        var ex = Assert.Throws<ArgumentException>(() => FromMetaMorpheus(Row("run1.raw"), Row("run1.mzML", sequence: "OTHERK")));

        Assert.That(ex!.Message, Does.Contain("'run1.raw'").And.Contain("'run1.mzML'").And.Contain("'run1'"));
    }

    /// <summary>
    /// R3 (072, condition 2; 183): a precursor's groups are the groups whose Unique or Shared Peptides list its base
    /// sequence (the DIA group table lists unmodified sequences), never the library accessions in its Protein Accession.
    /// A precursor in no group gets none.
    /// </summary>
    [Test]
    public void APrecursorsGroupsAreTheGroupsListingItsBaseSequenceNeverItsLibraryAccessions()
    {
        var groups = new[] { Group("P1", "PEPTIDEK"), Group("P2|P3", "OTHERK", shared: "PEPTIDEK"), Group("P4", "UNRELATEDK") };
        var modified = Row(sequence: "PEPT[Common Biological:Phosphorylation on T]IDEK", baseSequence: "PEPTIDEK");

        Assert.That(Mapped(modified, groups).ProteinGroups, Is.EquivalentTo(new[] { "P1", "P2|P3" }));
        Assert.That(Mapped(Row(sequence: "NOGROUPK"), groups).ProteinGroups, Is.Empty, "in no group, it gets none");
        var noShared = Group("P1", "PEPTIDEK");
        noShared.SharedSequences = null;
        var noUnique = Group("P5", "", shared: "PEPTIDEK");
        noUnique.UniqueSequences = null;
        var withoutColumns = new[] { noShared, noUnique };
        Assert.That(Mapped(Row(), withoutColumns).ProteinGroups, Is.EquivalentTo(new[] { "P1", "P5" }),
            "a group table without a Unique or Shared Peptides column reads as listing none there");
        var table = DiaSearchObservations.FromMetaMorpheus(Precursors(modified), Runs, Groups(groups)).Table;
        Assert.That(table.Peptides.Single().ProteinGroups, Is.EqualTo(new[] { "P1", "P2|P3" }));
    }

    /// <summary>
    /// R3 (dia 026): 1.1.16 writes no <c>AllDiaProteinGroups.tsv</c> for a search with no protein database, or with no
    /// decoy protein evidence. A table that is missing, or has a header and no rows, is refused, saying which and why,
    /// never read as no groups.
    /// </summary>
    [Test]
    public void AMissingOrEmptyProteinGroupTableIsRefusedNamingWhy()
    {
        var missing = new ProteinGroupFromTsvFile(Path.Combine(_outputDirectory, "AllDiaProteinGroups.tsv"));
        string headerOnlyPath = Path.Combine(_outputDirectory, "HeaderOnly_AllDiaProteinGroups.tsv");
        File.WriteAllText(headerOnlyPath, "Protein Accession\tUnique Peptides\tShared Peptides\tProtein Decoy/Contaminant/Target\tProtein QValue\r\n");

        foreach (var (groupTable, which) in new[] { (missing, "does not exist"), (new ProteinGroupFromTsvFile(headerOnlyPath), "has no rows") })
        {
            var ex = Assert.Throws<ArgumentException>(() => DiaSearchObservations.FromMetaMorpheus(Precursors(Row()), Runs, groupTable));
            Assert.That(ex!.Message, Does.Contain(which).And.Contain("no protein database").And.Contain("decoy protein"));
        }
    }

    /// <summary>
    /// R3: with WriteExcelCompatibleTSVs on, MetaMorpheus writes <see cref="ModificationOccupancyCell.ExcelTruncationText"/>
    /// in place of a Unique or Shared Peptides cell over 32,000 characters (titin's, likely). That cell lists no sequence,
    /// so every precursor of the group would silently lose it: it is refused, naming the group and the setting. The cell is
    /// compared after trimming, as <see cref="DecoyContaminantTargetLabel"/> compares the same text (dia 028).
    /// </summary>
    [TestCase(true, "")]
    [TestCase(false, "")]
    [TestCase(true, " ")]
    [TestCase(false, " \t")]
    public void AGroupWhosePeptidesMetaMorpheusCutForExcelIsRefused(bool inUniquePeptides, string padding)
    {
        string cut = padding + ModificationOccupancyCell.ExcelTruncationText + padding;
        var titin = inUniquePeptides ? Group("Q8WZ42", cut) : Group("Q8WZ42", "TITINK", shared: cut);

        var ex = Assert.Throws<ArgumentException>(() =>
            DiaSearchObservations.FromMetaMorpheus(Precursors(Row()), Runs, Groups(Group("P1", "PEPTIDEK"), titin)));

        Assert.That(ex!.Message, Does.Contain("'Q8WZ42'").And.Contain("WriteExcelCompatibleTSVs")
            .And.Contain(ModificationOccupancyCell.ExcelTruncationText));
    }

    /// <summary>R4: what each label sets.</summary>
    private static readonly Dictionary<string, (bool Decoy, bool Contaminant, bool Entrapment)> LabelFlags = new()
    {
        ["T"] = (false, false, false),
        ["C"] = (false, true, false),
        ["ET"] = (false, false, true),
        ["D"] = (true, false, false),
        ["ED"] = (true, false, true),
    };

    /// <summary>
    /// R4: each label sets its flags, and every label the writer's vocabulary (<see cref="DecoyContaminantTargetLabel"/>)
    /// defines is mapped, so this fails when it gains one (072, customary).
    /// </summary>
    [Test]
    public void EachLabelSetsItsFlagsAndEveryLabelTheWriterDefinesIsMapped()
    {
        var defined = typeof(DecoyContaminantTargetLabel).GetFields(BindingFlags.Public | BindingFlags.Static)
            .Where(f => f.IsLiteral && f.FieldType == typeof(string)).Select(f => (string)f.GetRawConstantValue()!);
        Assert.That(defined, Is.EquivalentTo(LabelFlags.Keys), "a label the writer defines that this test does not map");

        foreach (var (label, flags) in LabelFlags)
        {
            DiaPrecursorRun precursor = Mapped(Row(label: label));
            Assert.That((precursor.IsDecoy, precursor.IsContaminant, precursor.IsEntrapment), Is.EqualTo(flags), label);
        }
        Assert.That(FromMetaMorpheus(Row("run1.raw"), Row("run2.raw", label: "C")).Table.Peptides.Single().FullSequence,
            Is.EqualTo("PEPTIDEK"), "a flagged run never enters");
        var notAssessed = new DiaPrecursorFile { Results = new List<DiaPrecursorFromTsv> { Row() }, ContaminantsAssessed = false };
        Assert.That(DiaSearchObservations.FromMetaMorpheus(notAssessed, Runs, Groups(OneGroup)).ContaminantsAssessed, Is.False,
            "a table whose first line says contaminants were not assessed");
    }

    /// <summary>R4: a label outside T, D, C, ET and ED is refused, never read as a target.</summary>
    [TestCase("")]
    [TestCase("X")]
    [TestCase("T|ET")]
    public void ALabelOutsideTheListIsRefused(string label)
    {
        var ex = Assert.Throws<ArgumentException>(() => FromMetaMorpheus(Row(label: label)));

        Assert.That(ex!.Message, Does.Contain($"'{label}'").And.Contain("'PEPTIDEK'").And.Contain("'run1.raw'"));
    }

    /// <summary>R5: QValue_Precursor_Run is the run q-value and QValue_Precursor_Global the global one; full sequence, base sequence and charge are taken as written.</summary>
    [Test]
    public void QValuesSequencesAndChargeAreTakenAsWritten()
    {
        DiaPrecursorRun precursor = Mapped(Row(sequence: "PEPTM[Common Variable:Oxidation on M]IDEK",
            baseSequence: "PEPTMIDEK", charge: 3, runQ: 0.003, globalQ: 0.007));

        Assert.That((precursor.RunQValue, precursor.GlobalQValue), Is.EqualTo((0.003, 0.007)));
        Assert.That((precursor.FullSequence, precursor.BaseSequence, precursor.Charge),
            Is.EqualTo(("PEPTM[Common Variable:Oxidation on M]IDEK", "PEPTMIDEK", 3)));
    }

    /// <summary>R6: DEF-DIA-PREC is MS2 only; the MS1 columns are never read, so MS1 is never added, averaged or put in a blank quantity's place.</summary>
    [Test]
    public void TheMs1ColumnsAreNeverRead()
    {
        var result = FromMetaMorpheus(
            Row("run1.raw", quantity: 1000) with { Ms1Quantity = 9000, Ms1QuantityState = PrecursorQuantityKind.Value, Ms1QuantityFloor = 1 },
            Row("run2.raw", quantity: null) with { Ms1Quantity = 9000, Ms1QuantityState = PrecursorQuantityKind.Value });

        Assert.That(Log2(result.Table, "PEPTIDEK", "s1"), Is.EqualTo(Math.Log2(1000)).Within(1e-12));
        Assert.That(State(result.Table, "PEPTIDEK", "s2"), Is.EqualTo(ObservationState.IdentifiedNotQuantified));
        Assert.That((result.KindsWritten, result.NotLookedWithoutKind), Is.EqualTo((false, 1)), "an MS1 state is not a kind");
    }

    /// <summary>
    /// The real 1.1.16 cut (<c>ReferenceData/PROVENANCE_dia_search_cut.txt</c>): it maps and builds without a refusal, it
    /// carries no kinds, and R1's count is its rows with a blank quantity. It checks that it holds what it claims.
    /// </summary>
    [Test]
    public void ARealMetaMorpheusCutMapsAndBuildsWithoutARefusalAndCountsItsBlankQuantities()
    {
        string path = ReferenceFile("PXD050610_cut_AllDiaPrecursors.tsv");
        byte[] bytes = File.ReadAllBytes(path);
        Assert.That(Encoding.UTF8.GetString(bytes, 0, 26), Is.EqualTo("# contaminants: assessed\r\n"));
        Assert.That(bytes.Count(b => b == '\r'), Is.EqualTo(bytes.Count(b => b == '\n')), "every line ends CRLF, as written");
        var precursors = new DiaPrecursorFile(path);
        var groups = new ProteinGroupFromTsvFile(ReferenceFile("PXD050610_cut_AllDiaProteinGroups.tsv"));
        Assert.That(precursors.Results, Has.Count.EqualTo(316));
        Assert.That(groups.Results, Has.Count.EqualTo(18));
        int blank = precursors.Results.Count(r => r.PrecursorQuantity is null);
        Assert.That(blank, Is.EqualTo(4));
        Assert.That(precursors.Results.Count(r => r.Label == "C"), Is.EqualTo(2));
        Assert.That(precursors.Results.Select(r => r.QuantityState), Is.All.Null, "1.1.16 writes no kind");
        var runs = precursors.Results.Select(r => Path.GetFileNameWithoutExtension(r.FileName)).Distinct()
            .Select(f => new ObservationRun(f, f)).ToArray();
        Assert.That(runs, Has.Length.EqualTo(2));

        var result = DiaSearchObservations.FromMetaMorpheus(precursors, runs, groups);

        Assert.That(result.KindsWritten, Is.False);
        Assert.That(result.NotLookedWithoutKind, Is.EqualTo(precursors.Results.Count(r => r.PrecursorQuantity is null && r.Label == "T")),
            "its blank target rows");
        Assert.That((result.ContaminantsAssessed, result.GroupsCarryDecoyFlags), Is.EqualTo((true, true)));
        Assert.That(result.Table.Peptides.Any(p => p.ProteinGroups.Count > 1), "a precursor in more than one group");
        Assert.That(DiaSearchObservations.MetaMorpheusPrecursors(precursors, groups).Precursors
            .Count(p => p.ProteinGroups.Count == 0 && !p.IsContaminant), Is.EqualTo(6), "the six target rows in no group");
    }

    // ---- DIA-NN's report ----

    /// <summary>R7: a DIA-NN run is its Run column, and two files that become one run are refused, as in R2.</summary>
    [Test]
    public void ADiaNnRunIsItsRunColumnAndTwoFilesThatBecomeOneAreRefused()
    {
        var table = FromDiaNn(null, DiaNn("run1"), DiaNn("run2")).Table;
        Assert.That(new[] { "s1", "s2" }.Select(s => State(table, "PEPTIDEK", s)), Is.All.EqualTo(ObservationState.Quantified));

        var ex = Assert.Throws<ArgumentException>(() =>
            FromDiaNn(null, DiaNn("run1", path: "/a/run1.raw"), DiaNn("run1", sequence: "OTHERK", path: "/b/run1.mzML")));

        Assert.That(ex!.Message, Does.Contain("'/a/run1.raw'").And.Contain("'/b/run1.mzML'").And.Contain("'run1'"));
    }

    /// <summary>
    /// R8 (072, condition 2; 189): DIA-NN's <c>;</c>-joined groups are re-keyed with <c>|</c>, MetaMorpheus's separator,
    /// since <c>Build</c> refuses a <c>;</c>. A group's q-value is its Global.PG.Q.Value. DIA-NN gives no decoy flag, so no
    /// group is a decoy, and the result says so. A row with no group (here a null one, as a 2.x report without the column
    /// reads) gets none.
    /// </summary>
    [Test]
    public void DiaNnGroupsAreRekeyedAndCarryNoDecoyFlag()
    {
        var noGroup = DiaNn("run1", sequence: "NOGROUPK", group: "");
        noGroup.ProteinGroup = null!;
        var (precursors, groups, _) = DiaSearchObservations.DiaNnPrecursors(Report(DiaNn("run1", group: "P1;P2", groupQ: 0.004),
            DiaNn("run2", group: "P1;P2", groupQ: 0.004), noGroup), null);

        Assert.That(precursors.Select(p => p.ProteinGroups), Is.EqualTo(new[] { new[] { "P1|P2" }, new[] { "P1|P2" }, Array.Empty<string>() }));
        Assert.That(groups, Is.EqualTo(new[] { new ProteinGroupInfo("P1|P2", 0.004, IsDecoy: false, IsContaminant: false) }));
        Assert.That(groups.Single().Accessions, Is.EqualTo(new[] { "P1", "P2" }));
        var result = FromDiaNn(null, DiaNn("run1", group: "P1;P2"));
        Assert.That(result.GroupsCarryDecoyFlags, Is.False);
        Assert.That(result.Table.Peptides.Single().ProteinGroups, Is.EqualTo(new[] { "P1|P2" }));
    }

    /// <summary>
    /// R8 (189): contaminants come from the caller's contaminant accession set: a precursor (by its Protein.Ids) or a group
    /// whose accessions are all in it is a contaminant. Without the set none is, and the result says contaminants were not
    /// assessed.
    /// </summary>
    [Test]
    public void DiaNnContaminantsComeOnlyFromTheGivenAccessionSet()
    {
        var contaminants = new HashSet<string> { "K1", "K2" };
        var rows = new[]
        {
            DiaNn("run1", sequence: "KERATINK", group: "K1;K2"), DiaNn("run1", sequence: "MIXEDK", group: "K1;P1"),
            DiaNn("run1", sequence: "NOIDSK", group: "", ids: ""), DiaNn("run2"),
        };
        rows[3].ProteinIds = null!;

        var (precursors, groups, _) = DiaSearchObservations.DiaNnPrecursors(Report(rows), contaminants);
        Assert.That(precursors.Select(p => p.IsContaminant), Is.EqualTo(new[] { true, false, false, false }));
        Assert.That(groups.Select(g => (g.Name, g.IsContaminant)), Is.EqualTo(new[] { ("K1|K2", true), ("K1|P1", false), ("P1", false) }));
        var assessed = DiaSearchObservations.FromDiaNn(Report(rows), Runs, contaminants);
        Assert.That(assessed.ContaminantsAssessed, Is.True);
        Assert.That(assessed.Table.Peptides.Select(p => p.FullSequence), Does.Not.Contain("KERATINK"));

        var notAssessed = DiaSearchObservations.FromDiaNn(Report(rows), Runs);
        Assert.That(notAssessed.ContaminantsAssessed, Is.False);
        Assert.That(DiaSearchObservations.DiaNnPrecursors(Report(rows), null).Precursors.Select(p => p.IsContaminant), Is.All.False);
        Assert.That(notAssessed.Table.Peptides.Select(p => p.FullSequence), Does.Contain("KERATINK"));
    }

    /// <summary>
    /// R9 (QuantProject 189, DATA-DEFINITIONS v3.40): DIA-NN reports no floor and no kind, so a Precursor.Quantity of 0 or
    /// none (NaN) is NotLooked, counted, never BelowFloor or a Value, and the report is not refused.
    /// </summary>
    [TestCase(0.0)]
    [TestCase(double.NaN)]
    public void ADiaNnQuantityOfZeroOrNoneIsNotLookedAndCounted(double quantity)
    {
        var result = FromDiaNn(null, DiaNn("run1", quantity: 1000), DiaNn("run2", quantity: quantity));

        Assert.That((result.KindsWritten, result.NotLookedWithoutKind), Is.EqualTo((false, 1)));
        Assert.That(Log2(result.Table, "PEPTIDEK", "s1"), Is.EqualTo(Math.Log2(1000)).Within(1e-12));
        Assert.That(State(result.Table, "PEPTIDEK", "s2"), Is.EqualTo(ObservationState.IdentifiedNotQuantified));
        Assert.That(DiaSearchObservations.DiaNnPrecursors(Report(DiaNn(quantity: quantity)), null).Precursors.Single().Kind,
            Is.EqualTo(PrecursorQuantityKind.NotLooked));
    }

    /// <summary>R9 with QuantProject 191, note 1: a contaminant row with no quantity is NotLooked but not counted, as in R1.</summary>
    [Test]
    public void ADiaNnContaminantRowWithoutAQuantityIsNotCounted()
    {
        var contaminants = new HashSet<string> { "K1" };
        var rows = new[] { DiaNn("run1", quantity: 0), DiaNn("run1", sequence: "KERATINK", group: "K1", quantity: 0), DiaNn("run2") };

        var result = DiaSearchObservations.FromDiaNn(Report(rows), Runs, contaminants);

        Assert.That(result.NotLookedWithoutKind, Is.EqualTo(1), "the target row only");
        Assert.That(DiaSearchObservations.DiaNnPrecursors(Report(rows), contaminants).Precursors
            .Count(p => p.Kind == PrecursorQuantityKind.NotLooked), Is.EqualTo(2));
        Assert.That(DiaSearchObservations.FromDiaNn(Report(rows), Runs).NotLookedWithoutKind, Is.EqualTo(2),
            "without the contaminant set, both are targets");
    }

    /// <summary>R9 (189): any other quantity is a Value, finite and above 0, else refused (by <see cref="DiaObservations.Build"/>).</summary>
    [TestCase(-5.0)]
    [TestCase(double.PositiveInfinity)]
    public void AnyOtherDiaNnQuantityIsAValueAndABadOneIsRefused(double quantity)
    {
        var ex = Assert.Throws<ArgumentException>(() => FromDiaNn(null, DiaNn("run1", quantity: quantity)));

        Assert.That(ex!.Message, Does.Contain("'PEPTIDEK'").And.Contain("Value"));
    }

    /// <summary>R10 (189): Q.Value is the run q-value and Global.Q.Value the global one, and a row failing its run q-value is kept for <c>Build</c>, which marks it NotDetected.</summary>
    [Test]
    public void DiaNnsRunAndGlobalQValuesAreMappedAsNamed()
    {
        DiaPrecursorRun precursor = DiaSearchObservations.DiaNnPrecursors(Report(DiaNn(q: 0.003, globalQ: 0.007)), null).Precursors.Single();
        Assert.That((precursor.RunQValue, precursor.GlobalQValue), Is.EqualTo((0.003, 0.007)));

        var table = FromDiaNn(null, DiaNn("run1"), DiaNn("run2", q: 0.02)).Table;

        Assert.That(State(table, "PEPTIDEK", "s2"), Is.EqualTo(ObservationState.NotDetected));
    }

    /// <summary>
    /// 189: a DIA-NN report's decoys never reach the mapping; the 2.x reader skips them (the 2.3.2 report holds 532 targets
    /// and 27 decoys). Both real reports, 2.3.2's parquet and a 1.8/1.9 TSV, map and build without a refusal, and R9's count
    /// is their rows with a quantity of 0 or none.
    /// </summary>
    [Test]
    public void RealDiaNnReportsMapAndBuildWithoutARefusalAndNoDecoyReachesThem()
    {
        var parquet = new DiaNnParquetReportFile(ExternalFile("DiaNn2_report.parquet"));
        Assert.That(parquet.Results, Has.Count.EqualTo(532), "the reader skipped the 27 decoys");

        foreach (DiaNnReportFile report in new[] { parquet, new DiaNnReportFile(ExternalFile("DiaNn_LongFormat_report.tsv")) })
        {
            var runs = report.Results.Select(p => p.Run).Distinct().Select(r => new ObservationRun(r, r)).ToArray();

            var result = DiaSearchObservations.FromDiaNn(report, runs);

            Assert.That(result.NotLookedWithoutKind,
                Is.EqualTo(report.Results.Count(p => p.PrecursorQuantity == 0 || double.IsNaN(p.PrecursorQuantity))));
            Assert.That(result.Table.Peptides, Is.Not.Empty);
            Assert.That(DiaSearchObservations.DiaNnPrecursors(report, null).Precursors.Select(p => p.IsDecoy), Is.All.False);
        }
    }

    [Test]
    public void ANullSourceIsRefused()
    {
        Assert.Throws<ArgumentNullException>(() => DiaSearchObservations.FromMetaMorpheus(null!, Runs, Groups(OneGroup)));
        Assert.Throws<ArgumentNullException>(() => DiaSearchObservations.FromMetaMorpheus(Precursors(Row()), Runs, null!));
        Assert.Throws<ArgumentNullException>(() => DiaSearchObservations.FromDiaNn(null!, Runs));
    }
}
