using System;
using System.Diagnostics.CodeAnalysis;
using System.IO;
using System.Linq;
using System.Reflection;
using System.Threading.Tasks;
using CsvHelper.Configuration.Attributes;
using MzLibUtil;
using NUnit.Framework;
using Parquet;
using Parquet.Schema;
using Readers;

namespace Test.FileReadingTests.ExternalFileReading
{
    /// <summary>
    /// Spectronaut's Parquet export (Spectronaut 20.0 and later), read as the text report it mirrors.
    /// <para>
    /// Spectronaut20_precursor_Report.parquet holds 32 rows of row group 0 of MSV000099294's
    /// DirectDIA_Microglia_1cell_Report.parquet (Spectronaut 20.1, CC0): the first 25, the first rows with NaN
    /// PG.Quantity, and the first 5 of the second run. It is DERIVED: written again by pyarrow with the deposit's schema
    /// (names, types, nullability), in row groups of 20, because a Parquet file cannot be cut line by line.
    /// Spectronaut20_precursor_Report.tsv is the same rows' lines of the deposit's own _Report.tsv, byte for byte.
    /// All 5,000 rows of the deposit's row group 0 equal their TSV lines. See SPECTRONAUT_PROVENANCE.md.
    /// </para>
    /// </summary>
    [TestFixture]
    [ExcludeFromCodeCoverage]
    internal class TestSpectronautParquet
    {
        private static string Fixture(string name) =>
            Path.Combine(TestContext.CurrentContext.TestDirectory, "FileReadingTests", "ExternalFileTypes", name);

        private static readonly string Parquet = Fixture("Spectronaut20_precursor_Report.parquet");
        private static readonly string Tsv = Fixture("Spectronaut20_precursor_Report.tsv");

        private string _outputDirectory;

        [OneTimeSetUp]
        public void OneTimeSetUp()
        {
            _outputDirectory = Path.Combine(TestContext.CurrentContext.TestDirectory, "SpectronautParquetTests");
            Directory.CreateDirectory(_outputDirectory);
        }

        [OneTimeTearDown]
        public void OneTimeTearDown()
        {
            if (Directory.Exists(_outputDirectory))
            {
                Directory.Delete(_outputDirectory, true);
            }
        }

        [Test]
        public void TheParquetAndItsTsvTwinReadTheSame()
        {
            var fromParquet = new SpectronautPrecursorReportFile(Parquet).ToList();
            var fromTsv = new SpectronautPrecursorReportFile(Tsv).ToList();

            Assert.That(fromParquet, Has.Count.EqualTo(32));
            Assert.That(fromParquet, Has.Count.EqualTo(fromTsv.Count));
            var columns = typeof(SpectronautPrecursor).GetProperties(BindingFlags.Public | BindingFlags.Instance)
                .Where(property => property.GetCustomAttribute<NameAttribute>() != null).ToList();
            for (int i = 0; i < fromTsv.Count; i++)
            {
                foreach (var column in columns)
                {
                    Assert.That(column.GetValue(fromParquet[i]), Is.EqualTo(column.GetValue(fromTsv[i])), $"row {i}, {column.Name}");
                }
            }
        }

        [Test]
        public void TheParquetIsDetectedAsTheGrainItHolds()
        {
            Assert.That(Parquet.ParseFileType(), Is.EqualTo(SupportedFileType.SpectronautPrecursorReport));
            var read = FileReader.ReadResultFile(Parquet);
            Assert.That(read, Is.TypeOf<SpectronautPrecursorReportFile>());
        }

        [Test]
        public void TheFirstRowReadsAsSpectronautWroteIt()
        {
            var rows = new SpectronautPrecursorReportFile(Parquet).ToList();
            var first = rows[0];

            Assert.That(first.RunName, Is.EqualTo("nanoPOTS_microglia_ChipYK220104_1cell_B1"));
            Assert.That(first.ConditionText, Is.EqualTo("Not Defined"));
            Assert.That(first.Replicate, Is.EqualTo(1));
            Assert.That(first.ProteinAccessions, Is.EqualTo("A0A8I5KQE6;P08865"));
            Assert.That(first.PrecursorId, Is.EqualTo("_SDGIYIINLK_.2"));
            // no FG.Charge column in this export: the charge comes from the id's ".2"
            Assert.That(first.Charge, Is.Null);
            Assert.That(first.PrecursorCharge, Is.EqualTo(2));
            // no FG.Quantity either: the quantity is EG.TotalQuantity (Settings)
            Assert.That(first.Quantity, Is.EqualTo(1.9846961498260498));
            // a string column in the parquet, a double in the record
            Assert.That(first.QValue, Is.EqualTo(1.3984365014680747E-08));
            Assert.That(first.ProteinGroupQValue, Is.EqualTo(0));
            Assert.That(first.TotalQuantityText, Is.EqualTo("1.9846961498260498"));

            // the rows cross the fixture's row groups of 20 into the second run
            Assert.That(rows.Count(r => r.RunName == "nanoPOTS_microglia_ChipYK220104_1cell_B2"), Is.EqualTo(5));
            Assert.That(rows.Count(r => r.ProteinGroupQuantityText == "NaN"), Is.GreaterThanOrEqualTo(2));
        }

        [Test]
        public void TheTextNamesComeBackOnlyForColumnsARecordReads()
        {
            Assert.That(SpectronautParquet.ParquetName("EG.TotalQuantity (Settings)"), Is.EqualTo("EG_TotalQuantity_(Settings)"));
            Assert.That(SpectronautParquet.TextName("EG_TotalQuantity_(Settings)"), Is.EqualTo("EG.TotalQuantity (Settings)"));
            Assert.That(SpectronautParquet.TextName("PTM_SiteLocation"), Is.EqualTo("PTM.SiteLocation"));
            Assert.That(SpectronautParquet.TextName("Some_Custom_Column"), Is.EqualTo("Some_Custom_Column"));
            Assert.That(SpectronautParquet.ReadHeader(Parquet), Does.Contain("R.FileName").And.Contain("EG.PrecursorId"));
        }

        [TestCase(null, "")]
        [TestCase("plain", "plain")]
        [TestCase("a\tb", "\"a\tb\"")]
        [TestCase("say \"hi\"", "\"say \"\"hi\"\"\"")]
        [TestCase(true, "True")]
        [TestCase(false, "False")]
        [TestCase(double.NaN, "NaN")]
        [TestCase(0.0, "0")]
        [TestCase(1.3984365014680747E-08, "1.3984365014680747E-08")]
        [TestCase(2.5f, "2.5")]
        [TestCase(42, "42")]
        [TestCase(42L, "42")]
        public void CellsAreWrittenAsSpectronautsText(object value, string expected)
        {
            Assert.That(SpectronautParquet.Cell(value), Is.EqualTo(expected));
        }

        [Test]
        [SetCulture("de-DE")]
        public void CellsIgnoreTheCurrentCulture()
        {
            Assert.That(SpectronautParquet.Cell(1.5), Is.EqualTo("1.5"));
            Assert.That(SpectronautParquet.Cell(new DateTime(2026, 12, 22)), Does.StartWith("12/22/2026"));
            Assert.That(SpectronautParquet.Cell(new byte[] { 1 }), Is.EqualTo("System.Byte[]"));
        }

        [Test]
        public void TheTextReaderServesTheHeaderThenOneLinePerRow()
        {
            using var reader = SpectronautParquet.OpenAsText(Parquet);
            Assert.That(reader.Peek(), Is.EqualTo('R'));
            Assert.That(reader.Read(), Is.EqualTo('R'));
            string header = reader.ReadLine()!;
            Assert.That("R" + header, Does.StartWith("R.Condition\tR.FileName\tR.Replicate"));
            Assert.That(reader.ReadToEnd().Split('\n', StringSplitOptions.RemoveEmptyEntries), Has.Length.EqualTo(32));
            Assert.That(reader.Read(), Is.EqualTo(-1));
            Assert.That(reader.Peek(), Is.EqualTo(-1));
            Assert.That(reader.Read(new char[4], 0, 4), Is.EqualTo(0));
        }

        private async Task<string> WriteProteinGroupParquet(string name, int rows)
        {
            string path = Path.Combine(_outputDirectory, name);
            var schema = new ParquetSchema(
                new DataField<string>("R_FileName"), new DataField<string>("PG_ProteinGroups"), new DataField<double>("PG_Quantity"),
                new DataField<int>("R_Replicate"), new DataField<bool>("PG_IsSingleHit"), new DataField<string>("PG_ProteinDescriptions"),
                new DataField<string>("Some_Custom_Column"));
            await using var stream = File.Create(path);
            await using var writer = await ParquetWriter.CreateAsync(schema, stream);
            if (rows > 0)
            {
                using var rowGroup = writer.CreateRowGroup();
                await rowGroup.WriteAsync(schema.DataFields[0], new[] { "run1", "run2" });
                await rowGroup.WriteAsync(schema.DataFields[1], new[] { "P1;P2", "P3" });
                await rowGroup.WriteAsync<double>(schema.DataFields[2], new[] { 1000.5, double.NaN });
                await rowGroup.WriteAsync<int>(schema.DataFields[3], new[] { 1, 2 });
                await rowGroup.WriteAsync<bool>(schema.DataFields[4], new[] { true, false });
                await rowGroup.WriteAsync(schema.DataFields[5], new[] { "a \"quoted\"\tname", null });
                await rowGroup.WriteAsync(schema.DataFields[6], new[] { "x", "y" });
            }

            return path;
        }

        /// <summary>The protein-group grain reads from Parquet too: quoting, NaN, null and an unread column.</summary>
        [Test]
        public async Task AProteinGroupParquetReadsLikeItsText()
        {
            string path = await WriteProteinGroupParquet("pg_Report.parquet", 2);

            Assert.That(path.ParseFileType(), Is.EqualTo(SupportedFileType.SpectronautProteinGroupReport));
            var rows = new SpectronautProteinGroupReportFile(path).ToList();
            Assert.That(rows.Select(r => r.RunName), Is.EqualTo(new[] { "run1", "run2" }));
            Assert.That(rows[0].Members, Is.EqualTo(new[] { "P1", "P2" }));
            Assert.That(rows[0].Quantity, Is.EqualTo(1000.5));
            Assert.That(rows[1].Quantity, Is.Null);
            Assert.That(rows[1].QuantityState, Is.EqualTo(SpectronautValueState.NotMeasured));
            Assert.That(rows[1].Replicate, Is.EqualTo(2));
            Assert.That(rows[0].IsSingleHit, Is.True);
            Assert.That(rows[0].ProteinDescriptions, Is.EqualTo("a \"quoted\"\tname"));
            // a null string is an empty cell, as an empty cell of the text report reads
            Assert.That(rows[1].ProteinDescriptions, Is.Empty);

            var e = Assert.Throws<MzLibException>(() => new SpectronautPrecursorReportFile(path).LoadResults());
            Assert.That(e!.Message, Does.Contain("its header is that of a protein-group report"));
        }

        [Test]
        public async Task AParquetWithNoRowsReadsAsEmpty()
        {
            string path = await WriteProteinGroupParquet("empty_Report.parquet", 0);

            Assert.That(new SpectronautProteinGroupReportFile(path).ToList(), Is.Empty);
        }

        [Test]
        public void BytesThatAreNotParquetAreRefused()
        {
            string path = Path.Combine(_outputDirectory, "not_really.parquet");
            File.WriteAllText(path, "R.FileName\tPG.Quantity\n");

            Assert.That(Assert.Throws<MzLibException>(() => path.ParseFileType())!.Message, Is.EqualTo("Parquet file type not supported"));
            var load = Assert.Throws<MzLibException>(() => new SpectronautProteinGroupReportFile(path).LoadResults());
            Assert.That(load!.Message, Does.Contain("Could not read Spectronaut protein-group report").And.Contain(path));
            Assert.That(() => SpectronautParquet.OpenAsText(path), Throws.InstanceOf<Exception>());
            // the failed opens leave nothing holding the file
            Assert.DoesNotThrow(() => File.Delete(path));
        }

        [Test]
        public void AMissingParquetThrowsFileNotFound()
        {
            var e = Assert.Throws<FileNotFoundException>(() => new SpectronautPrecursorReportFile(Fixture("no_such_Report.parquet")).LoadResults());
            Assert.That(e!.FileName, Does.EndWith("no_such_Report.parquet"));
        }
    }
}
