using System.Text;
using System.Xml;

namespace Readers
{
    /// <summary>
    /// Copies an mzIdentML file node by node, changing only where it says its inputs are: each <c>SpectraData</c> and
    /// <c>SearchDatabase</c> location becomes the deposited file's name, and a <c>SpectraData</c> whose raw file is
    /// deposited as mzML says mzML format. Everything else is copied as read. It streams, so an mzID of any size takes
    /// little memory, and it collects the spectrum IDs each <c>SpectraData</c>'s results cite, to check against the
    /// deposited peak list.
    /// </summary>
    internal static class MzIdentMLRepointer
    {
        /// <summary>Where a spectra file is in the deposit, and whether it is a raw file deposited as mzML.</summary>
        internal sealed record SpectraTarget(string DepositedName, bool AsMzml);

        internal sealed class Outcome
        {
            /// <summary>The spectra file name an mzID points at that the deposit cannot carry, or null when it was copied.</summary>
            public string? LeftOutFor { get; set; }

            /// <summary>Each <c>SpectraData</c> id's file name, as the mzID gave it (folders dropped).</summary>
            public Dictionary<string, string> SpectraFileById { get; } = new(StringComparer.Ordinal);

            /// <summary>The spectrum IDs the results cite, by <c>SpectraData</c> id.</summary>
            public Dictionary<string, HashSet<string>> SpectrumIdsBySpectraData { get; } = new(StringComparer.Ordinal);
        }

        /// <summary>The mzML file format term, for a raw file deposited as mzML.</summary>
        private const string MzmlFormatAccession = "MS:1000584";
        private const string MzmlFormatName = "mzML format";

        /// <summary>
        /// Copies <paramref name="input"/> to <paramref name="output"/>. <paramref name="spectra"/> gives the deposited
        /// target of each spectra file name, or null when the deposit cannot carry it: the copy then stops, and
        /// <see cref="Outcome.LeftOutFor"/> names the file (the caller deletes the partial output).
        /// <paramref name="database"/> gives the deposited name of each database file name.
        /// </summary>
        public static Outcome Rewrite(string input, string output, Func<string, SpectraTarget?> spectra,
            Func<string, string> database, CancellationToken token)
        {
            var outcome = new Outcome();
            var readerSettings = new XmlReaderSettings
            {
                DtdProcessing = DtdProcessing.Prohibit, XmlResolver = null, IgnoreWhitespace = false, CloseInput = true,
            };
            var writerSettings = new XmlWriterSettings
            {
                Encoding = new UTF8Encoding(false), OmitXmlDeclaration = true, Indent = false,
                NewLineHandling = NewLineHandling.None, CloseOutput = true,
            };

            using var reader = XmlReader.Create(new FileStream(input, FileMode.Open, FileAccess.Read, FileShare.Read, 1 << 16), readerSettings);
            using var writer = XmlWriter.Create(new FileStream(output, FileMode.CreateNew, FileAccess.Write, FileShare.None, 1 << 16), writerSettings);
            var open = new Stack<string>();
            SpectraTarget? current = null;
            long nodes = 0;
            while (reader.Read())
            {
                if ((++nodes & 0xFFFF) == 0) token.ThrowIfCancellationRequested();
                switch (reader.NodeType)
                {
                    case XmlNodeType.XmlDeclaration:
                        writer.WriteProcessingInstruction(reader.Name, reader.Value);
                        break;
                    case XmlNodeType.Element:
                        string name = reader.LocalName;
                        bool empty = reader.IsEmptyElement;
                        Dictionary<string, string>? replace = null;
                        switch (name)
                        {
                            case "SpectraData":
                                string fileName = LocalPaths.FileNameOf(reader.GetAttribute("location") ?? "");
                                current = spectra(fileName);
                                if (current == null)
                                {
                                    outcome.LeftOutFor = fileName;
                                    return outcome;
                                }
                                outcome.SpectraFileById[reader.GetAttribute("id") ?? ""] = fileName;
                                replace = new() { ["location"] = current.DepositedName };
                                break;
                            case "SearchDatabase":
                                replace = new() { ["location"] = database(LocalPaths.FileNameOf(reader.GetAttribute("location") ?? "")) };
                                break;
                            case "SourceFile":
                                replace = new() { ["location"] = LocalPaths.FileNameOf(reader.GetAttribute("location") ?? "") };
                                break;
                            case "cvParam" when current is { AsMzml: true } && open.Count > 1 && open.Peek() == "FileFormat":
                                replace = new() { ["accession"] = MzmlFormatAccession, ["name"] = MzmlFormatName };
                                break;
                            case "SpectrumIdentificationResult":
                                string reference = reader.GetAttribute("spectraData_ref") ?? "";
                                if (!outcome.SpectrumIdsBySpectraData.TryGetValue(reference, out var ids))
                                    outcome.SpectrumIdsBySpectraData[reference] = ids = new HashSet<string>(StringComparer.Ordinal);
                                ids.Add(reader.GetAttribute("spectrumID") ?? "");
                                break;
                        }

                        writer.WriteStartElement(reader.Prefix, name, reader.NamespaceURI);
                        CopyAttributes(reader, writer, replace);
                        if (empty)
                        {
                            writer.WriteEndElement();
                            if (name == "SpectraData") current = null;
                        }
                        else
                        {
                            open.Push(name);
                        }
                        break;
                    case XmlNodeType.EndElement:
                        if (open.Pop() == "SpectraData") current = null;
                        writer.WriteFullEndElement();
                        break;
                    case XmlNodeType.Text:
                        writer.WriteString(reader.Value);
                        break;
                    case XmlNodeType.Whitespace:
                    case XmlNodeType.SignificantWhitespace:
                        writer.WriteWhitespace(reader.Value);
                        break;
                    case XmlNodeType.CDATA:
                        writer.WriteCData(reader.Value);
                        break;
                    case XmlNodeType.Comment:
                        writer.WriteComment(reader.Value);
                        break;
                    case XmlNodeType.ProcessingInstruction:
                        writer.WriteProcessingInstruction(reader.Name, reader.Value);
                        break;
                }
            }
            return outcome;
        }

        /// <summary>Copies the reader's attributes, replacing the value of each un-namespaced one named in <paramref name="replace"/>.</summary>
        private static void CopyAttributes(XmlReader reader, XmlWriter writer, Dictionary<string, string>? replace)
        {
            if (!reader.MoveToFirstAttribute()) return;
            do
            {
                string value = replace != null && reader.NamespaceURI.Length == 0 && replace.TryGetValue(reader.LocalName, out var v)
                    ? v
                    : reader.Value;
                writer.WriteAttributeString(reader.Prefix, reader.LocalName, reader.NamespaceURI, value);
            } while (reader.MoveToNextAttribute());
            reader.MoveToElement();
        }

        /// <summary>The <c>id</c> of every <c>spectrum</c> in an mzML (or indexed mzML), read without loading its peaks.</summary>
        public static HashSet<string> ReadMzmlSpectrumIds(string mzml, CancellationToken token)
        {
            var ids = new HashSet<string>(StringComparer.Ordinal);
            var settings = new XmlReaderSettings
            {
                DtdProcessing = DtdProcessing.Prohibit, XmlResolver = null, IgnoreWhitespace = true, CloseInput = true,
            };
            using var reader = XmlReader.Create(new FileStream(mzml, FileMode.Open, FileAccess.Read, FileShare.Read, 1 << 16), settings);
            while (reader.ReadToFollowing("spectrum", reader.NameTable.Add("http://psi.hupo.org/ms/mzml")))
            {
                token.ThrowIfCancellationRequested();
                ids.Add(reader.GetAttribute("id") ?? "");
            }
            return ids;
        }

        /// <summary>
        /// The native IDs of an MGF's spectra as mzLib names them since 1.0.600, <c>index=&lt;zero-based position&gt;</c>
        /// (PSI's MS:1000774), one per <c>BEGIN IONS</c> block.
        /// </summary>
        public static HashSet<string> ReadMgfSpectrumIds(string mgf, CancellationToken token)
        {
            var ids = new HashSet<string>(StringComparer.Ordinal);
            int index = 0;
            foreach (string line in File.ReadLines(mgf))
            {
                if (line.Trim().Equals("BEGIN IONS", StringComparison.OrdinalIgnoreCase))
                {
                    if ((index & 0x3FF) == 0) token.ThrowIfCancellationRequested();
                    ids.Add("index=" + index++);
                }
            }
            return ids;
        }
    }
}
