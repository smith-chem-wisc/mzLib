using System.Globalization;
using System.Reflection;
using System.Text;
using CsvHelper.Configuration.Attributes;
using Parquet;
using Parquet.Schema;

namespace Readers
{
    /// <summary>
    /// A Spectronaut report exported as Parquet (Spectronaut 20.0 and later), read as the tab-separated report it
    /// mirrors, so every Spectronaut reader of a long report reads it with the same rules as the text.
    /// </summary>
    /// <remarks>
    /// <para>
    /// Spectronaut writes the text report's columns with every <c>.</c> and space replaced by <c>_</c>:
    /// <c>R.FileName</c> is <c>R_FileName</c>, <c>EG.TotalQuantity (Settings)</c> is
    /// <c>EG_TotalQuantity_(Settings)</c>. The reverse is ambiguous in general, so a name goes back only when it is the
    /// image of a column a Spectronaut record reads; any other column keeps its Parquet name, which no record reads.
    /// The Run Pivot report is therefore not read from Parquet: its run columns
    /// (<c>[1]_run_PG_Quantity</c>) lose the dots that separate the run's file name from the column.
    /// </para>
    /// <para>
    /// Cells are written as Spectronaut writes the text: numbers in invariant culture with round-trip precision
    /// (a missing double is <c>NaN</c>, as Spectronaut stores it), booleans as <c>True</c>/<c>False</c>, a null as an
    /// empty cell. Some numeric columns are strings in the Parquet (<c>EG_Qvalue</c>, <c>R_Fraction</c>), and read the
    /// same either way. In MSV000099294 all 5,000 rows of the first row group equal their lines in the deposit's own
    /// TSV.
    /// </para>
    /// <para>
    /// The file is read one row group at a time. Every Parquet.Net call runs on the thread pool, as in
    /// <see cref="DiaNnParquetReportFile"/>: Parquet.Net 6.1 resumes on the caller's SynchronizationContext, and a UI
    /// thread blocked on it would wait for itself.
    /// </para>
    /// </remarks>
    internal static class SpectronautParquet
    {
        /// <summary>Parquet name to text name, for every column a Spectronaut report record reads.</summary>
        private static readonly Dictionary<string, string> TextNames = BuildTextNames();

        internal static bool IsParquet(string filePath) => filePath.EndsWith(".parquet", StringComparison.OrdinalIgnoreCase);

        /// <summary>The name Spectronaut gives a text report column in a Parquet report.</summary>
        internal static string ParquetName(string textName) => textName.Replace('.', '_').Replace(' ', '_');

        /// <summary>The text report's name for a Parquet column, or the Parquet name when no record reads it.</summary>
        internal static string TextName(string parquetName) => TextNames.GetValueOrDefault(parquetName, parquetName);

        /// <summary>The columns of the Parquet report at <paramref name="filePath"/>, under their text names.</summary>
        /// <exception cref="IOException">The file is not a readable Parquet file, or cannot be opened.</exception>
        internal static string[] ReadHeader(string filePath)
        {
            using var stream = OpenRead(filePath);
            return Header(stream);
        }

        private static string[] Header(Stream stream) => OnThreadPool(async () =>
        {
            await using var reader = await ParquetReader.CreateAsync(stream, leaveStreamOpen: true);
            return reader.Schema.GetDataFields().Select(field => TextName(field.Name)).ToArray();
        });

        /// <summary>
        /// The columns of the file at <paramref name="filePath"/> under their text names, or null when it is not a
        /// readable Parquet file. Detection asks this of any .parquet, so a malformed one means "not Spectronaut's".
        /// </summary>
        /// <exception cref="IOException">The file cannot be opened, for example because another process holds it.</exception>
        /// <exception cref="UnauthorizedAccessException">The file may not be read.</exception>
        internal static string[]? TryReadHeader(string filePath)
        {
            // Opened outside the try, so a file that is busy or unreadable says so rather than "not supported"
            using var stream = OpenRead(filePath);
            try
            {
                return Header(stream);
            }
            catch (Exception e) when (e is not OutOfMemoryException)
            {
                return null;
            }
        }

        /// <summary>The report as tab-separated text: the header line, then one line per row, read lazily.</summary>
        internal static TextReader OpenAsText(string filePath) => new ParquetTextReader(filePath);

        private static FileStream OpenRead(string filePath) => new(filePath, FileMode.Open, FileAccess.Read, FileShare.Read);

        private static T OnThreadPool<T>(Func<Task<T>> read) => Task.Run(read).GetAwaiter().GetResult();

        private static Dictionary<string, string> BuildTextNames()
        {
            var names = new Dictionary<string, string>(StringComparer.Ordinal);
            foreach (var type in new[] { typeof(SpectronautProteinGroup), typeof(SpectronautPrecursor), typeof(SpectronautPtmSite) })
            {
                foreach (var property in type.GetProperties(BindingFlags.Public | BindingFlags.Instance))
                {
                    foreach (string name in property.GetCustomAttribute<NameAttribute>()?.Names ?? [])
                    {
                        names.TryAdd(ParquetName(name), name);
                    }
                }
            }

            return names;
        }

        /// <summary>A cell as Spectronaut's text report writes it; quoted, CSV-style, when it holds a tab, quote or line break.</summary>
        internal static string Cell(object? value) => value switch
        {
            null => "",
            string text => text.IndexOfAny(['\t', '"', '\r', '\n']) < 0 ? text : "\"" + text.Replace("\"", "\"\"") + "\"",
            bool flag => flag ? "True" : "False",
            // Numbers in round-trip precision: NaN is "NaN", as Spectronaut's text writes a missing value
            IFormattable formattable => formattable.ToString(null, CultureInfo.InvariantCulture),
            _ => Convert.ToString(value, CultureInfo.InvariantCulture) ?? "",
        };

        /// <summary>
        /// Serves the report as text, one row group at a time, so a multi-GB report is never held whole.
        /// </summary>
        private sealed class ParquetTextReader : TextReader
        {
            private readonly FileStream _stream;
            private readonly ParquetReader _reader;
            private readonly DataField[] _fields;
            private int _rowGroup = -1;
            private string _text;
            private int _position;

            public ParquetTextReader(string filePath)
            {
                _stream = OpenRead(filePath);
                try
                {
                    _reader = OnThreadPool(() => ParquetReader.CreateAsync(_stream, leaveStreamOpen: true));
                    _fields = _reader.Schema.GetDataFields();
                    _text = string.Join('\t', _fields.Select(field => Cell(TextName(field.Name)))) + "\n";
                }
                catch
                {
                    _stream.Dispose();
                    throw;
                }
            }

            public override int Peek() => Fill() ? _text[_position] : -1;

            public override int Read() => Fill() ? _text[_position++] : -1;

            public override int Read(char[] buffer, int index, int count)
            {
                if (!Fill())
                {
                    return 0;
                }

                int length = Math.Min(count, _text.Length - _position);
                _text.CopyTo(_position, buffer, index, length);
                _position += length;
                return length;
            }

            /// <summary>Makes sure some text is left to serve; false at the end of the last row group.</summary>
            private bool Fill()
            {
                while (_position >= _text.Length)
                {
                    if (++_rowGroup >= _reader.RowGroupCount)
                    {
                        return false;
                    }

                    _text = OnThreadPool(() => RowGroupText(_rowGroup));
                    _position = 0;
                }

                return true;
            }

            private async Task<string> RowGroupText(int rowGroup)
            {
                using ParquetRowGroupReader rowGroupReader = _reader.OpenRowGroupReader(rowGroup);
                int rowCount = checked((int)rowGroupReader.RowCount);
                var columns = new object?[_fields.Length][];
                for (int i = 0; i < _fields.Length; i++)
                {
                    columns[i] = await ReadColumn(rowGroupReader, _fields[i], rowCount);
                }

                var text = new StringBuilder();
                for (int row = 0; row < rowCount; row++)
                {
                    for (int i = 0; i < columns.Length; i++)
                    {
                        if (i > 0)
                        {
                            text.Append('\t');
                        }

                        text.Append(Cell(columns[i][row]));
                    }

                    text.Append('\n');
                }

                return text.ToString();
            }

            protected override void Dispose(bool disposing)
            {
                if (disposing)
                {
                    OnThreadPool(async () =>
                    {
                        await _reader.DisposeAsync();
                        return 0;
                    });
                    _stream.Dispose();
                }

                base.Dispose(disposing);
            }
        }

        private static readonly MethodInfo ReadStructColumnMethod =
            typeof(SpectronautParquet).GetMethod(nameof(ReadStructColumn), BindingFlags.NonPublic | BindingFlags.Static)!;

        /// <summary>
        /// One column of a row group as boxed values, null where the file holds a null. Parquet.Net reads are typed by the
        /// column's CLR type, so dispatch on it, as <see cref="DiaNnParquetReportFile"/> does.
        /// </summary>
        private static async Task<object?[]> ReadColumn(ParquetRowGroupReader rowGroupReader, DataField field, int rowCount)
        {
            Type clrType = Nullable.GetUnderlyingType(field.ClrType) ?? field.ClrType;
            // Parquet.Net 6 describes a string column as ReadOnlyMemory<char>; its string[] overload decodes it.
            if (clrType == typeof(string) || clrType == typeof(ReadOnlyMemory<char>))
            {
                var strings = new string?[rowCount];
                await rowGroupReader.ReadAsync(field, strings);
                return strings;
            }

            return await (Task<object?[]>)ReadStructColumnMethod.MakeGenericMethod(clrType).Invoke(null, [rowGroupReader, field, rowCount])!;
        }

        private static async Task<object?[]> ReadStructColumn<T>(ParquetRowGroupReader rowGroupReader, DataField field, int rowCount)
            where T : struct
        {
            if (field.IsNullable)
            {
                var nullable = new T?[rowCount];
                await rowGroupReader.ReadAsync(field, nullable.AsMemory());
                return nullable.Select(value => value.HasValue ? (object?)value.Value : null).ToArray();
            }

            var values = new T[rowCount];
            await rowGroupReader.ReadAsync(field, values.AsMemory());
            return values.Select(value => (object?)value).ToArray();
        }
    }
}
