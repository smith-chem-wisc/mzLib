using Chemistry;
using MzLibUtil;
using Omics.BioPolymer;
using Omics.Modifications;
using Omics.SequenceConversion;
using Proteomics;
using System;
using System.Collections.Generic;
using System.IO;
using System.Linq;
using System.Text;
using System.Text.RegularExpressions;
using System.Threading.Tasks;
using System.Xml;
using Transcriptomics;

namespace UsefulProteomicsDatabases.Transcriptomics
{
    public enum RnaFastaHeaderType
    {
        Modomics,
        Ensembl,
        NcbiRefSeq,
        NcbiAssembly,
        MzLib,
        TRNAdb,
        Unknown,
    }

    public enum SequenceTransformationOnRead
    {
        None,
        ToUpper,
        ConvertAllTtoU,
        ConvertModomicsSequence
    }

    public static class RnaDbLoader
    {

        #region Header Detection and Property Regexes

        public static string[] RnaFastaExtensions = [".fasta", ".fna", ".fa"];

        /// <summary>
        /// Checks for XX_YYYY where x is a capital letter and y is a number. 
        /// </summary>
        private static readonly Regex _ncbiRefSeqHeaderRegex = new Regex(@"\b[A-Z]{2}_[0-9]{4}\b");
        private static readonly Regex SubstituteWhitespace = new Regex(@"\s+");
        private static readonly Regex _ncbiAssemblyHeaderRegex = new Regex(@"^>NM_\d+\.\d+ ", RegexOptions.Compiled);
        private static readonly Regex _ncbiRefSeqGeneHeaderRegex = new Regex(@"^>NC_\d+\.\d+:", RegexOptions.Compiled);
        private static readonly Regex _trnaDbHeaderRegex = new Regex(@"^>tdb[A-Z]+\d+", RegexOptions.Compiled);

        private static readonly ListPool<SequenceTransformationOnRead> transformPool = new(4);
        private static readonly HashSet<char> IupacAmbiguityOrPlaceholderCodes =
            ['B', 'D', 'H', 'K', 'M', 'N', 'R', 'S', 'V', 'W', 'X'];

        public static RnaFastaHeaderType DetectRnaFastaHeaderType(string line)
        {
            if (line.StartsWith(">id"))
                return RnaFastaHeaderType.Modomics;
            if (line.StartsWith(">mz"))
                return RnaFastaHeaderType.MzLib;
            if (line.StartsWith(">ENST"))
                return RnaFastaHeaderType.Ensembl;
            if (_trnaDbHeaderRegex.IsMatch(line))
                return RnaFastaHeaderType.TRNAdb;
            if (_ncbiAssemblyHeaderRegex.IsMatch(line))
                return RnaFastaHeaderType.NcbiAssembly;
            if (_ncbiRefSeqGeneHeaderRegex.IsMatch(line))
                return RnaFastaHeaderType.NcbiRefSeq;

            return RnaFastaHeaderType.Unknown;
        }

        /// <summary>
        /// Dictionary that extract accession number, species, name, and additional dataField of modomics
        /// </summary>
        public static readonly Dictionary<string, FastaHeaderFieldRegex> ModomicsFieldRegexes =
            new Dictionary<string, FastaHeaderFieldRegex>()
            {
                { "Id", new FastaHeaderFieldRegex("Id", @"id:(?<id>.+?)\|", 0, 1) },
                { "Name", new FastaHeaderFieldRegex("Name", @"Name:(?<Name>.+?)\|", 0, 1) },
                { "SOterm", new FastaHeaderFieldRegex("SOterm", @"SOterm:(?<SOterm>.+?)\|", 0, 1) },
                { "Type", new FastaHeaderFieldRegex("Type", @"Type:(?<Type>.+?)\|", 0, 1) },
                { "Subtype", new FastaHeaderFieldRegex("Subtype", @"Subtype:(?<Subtype>.+?)\|", 0, 1) },
                { "Feature", new FastaHeaderFieldRegex("Feature", @"Feature:(?<Feature>.+?)\|", 0, 1) },
                { "Organism", new FastaHeaderFieldRegex("Organism", @"Species:(?<Species>.+?)$", 0, 1) },
                { "Cellular Localization", new FastaHeaderFieldRegex("CellularLocalization", @"Cellular_Localization:(?<Cellular_Localization>.+?)\|", 0, 1) },
            };

        public static readonly Dictionary<string, FastaHeaderFieldRegex> EnsemblFieldRegexes =
            new()
            {
                { "Accession", new FastaHeaderFieldRegex("Accession", @"^>(ENST\d+\.\d+)", 0, 1) },
                { "Name", new FastaHeaderFieldRegex("Name", @"scaffold:([^\s]+)", 0, 1) },
                { "Organism", new FastaHeaderFieldRegex("Organism", @"scaffold:([^\s:]+):([^\s:]+):", 0, 1) }, 
                { "Gene", new FastaHeaderFieldRegex("Gene", @"gene:(ENSG\d+\.\d+)", 0, 1) },
                { "GeneBiotype", new FastaHeaderFieldRegex("GeneBiotype", @"gene_biotype:([^\s]+)", 0, 1) },
                { "TranscriptBiotype", new FastaHeaderFieldRegex("TranscriptBiotype", @"transcript_biotype:([^\s]+)", 0, 1) },
                { "GeneSymbol", new FastaHeaderFieldRegex("GeneSymbol", @"gene_symbol:([^\s]+)", 0, 1) },
                { "Description", new FastaHeaderFieldRegex("Description", @"description:([^\[]+)", 0, 1) },
            };

        public static readonly Dictionary<string, FastaHeaderFieldRegex> NcbiAssemblyFieldRegexes =
            new()
            {
                { "Accession", new FastaHeaderFieldRegex("Accession", @"^>(NM_\d+\.\d+)", 0, 1) },
                { "Name", new FastaHeaderFieldRegex("Name", @"^>NM_\d+\.\d+ ([^(]+)", 0, 1) },
                // Gene: everything after "Homo sapiens" and before the first comma
                { "Gene", new FastaHeaderFieldRegex("Gene", @"^>NM_\d+\.\d+ ([A-Za-z]+ [A-Za-z]+) ([^,]+)", 0, 2) },
                {
                    "Organism", new FastaHeaderFieldRegex("Organism", @"^>NM_\d+\.\d+ (([A-Za-z]+ ){1}[A-Za-z]+)", 0, 1)
                },
            };

        public static readonly Dictionary<string, FastaHeaderFieldRegex> NcbiRefSeqGeneFieldRegexes =
            new()
            {
                { "Accession", new FastaHeaderFieldRegex("Accession", @"^>(NC_\d+\.\d+)", 0, 1) },
                { "Name", new FastaHeaderFieldRegex("Name", @"^\S+:\d+-\d+ ([^\[]+)", 0, 1) },
                { "Organism", new FastaHeaderFieldRegex("Organism", @"\[organism=([^\]]+)\]", 0, 1) },
                { "Gene", new FastaHeaderFieldRegex("Gene", @"\[GeneID=(\d+)\]", 0, 1) },
                { "Chromosome", new FastaHeaderFieldRegex("Chromosome", @"\[chromosome=([^\]]+)\]", 0, 1) },
            };

        public static readonly Dictionary<string, FastaHeaderFieldRegex> MzLibRegexes =
            new()
            {
                // >mz|{0}|{1} {2} OS={3} GN={4}
                //  0: Accession, 1: Name, 2: FullName, 3: Organism, 4: GeneName
                { "Accession", new FastaHeaderFieldRegex("Accession", @"^>mz\|([^|]+)\|", 0, 1) },
                { "Name", new FastaHeaderFieldRegex("Name", @"^>mz\|[^|]+\|([^\s]+)", 0, 1) },
                { "FullName", new FastaHeaderFieldRegex("FullName", @"^>mz\|[^|]+\|[^\s]+ ([^O]+) OS=", 0, 1) },
                { "Organism", new FastaHeaderFieldRegex("Organism", @"OS=([^ ]+)", 0, 1) },
                { "Gene", new FastaHeaderFieldRegex("Gene", @"GN=([^\s]*)", 0, 1) },
            };

        public static readonly Dictionary<string, FastaHeaderFieldRegex> TRNAdbFieldRegexes =
            new()
            {
                // Bare tRNAdb headers are just ">tdbR00000016" — a single tRNAdb accession that serves as both
                // the accession and the name. The header carries no organism, so Organism is always empty:
                // the pattern matches the zero-width start of the header and captures nothing.
                { "Accession", new FastaHeaderFieldRegex("Accession", @"^>(tdb[A-Z]+\d+)", 0, 1) },
                { "Name", new FastaHeaderFieldRegex("Name", @"^>(tdb[A-Z]+\d+)", 0, 1) },
                { "Organism", new FastaHeaderFieldRegex("Organism", @"(?<Organism>^)", 0, 1) },
            };

    #endregion

        /// <summary>
        /// Loads an RNA file from the specified location, optionally generating decoys and adding error tracking
        /// </summary>
        /// <param name="rnaDbLocation">The file path to the RNA FASTA database</param>
        /// <param name="generateTargets">Flag indicating whether to generate targets or not</param>
        /// <param name="decoyType">The type of decoy generation to apply</param>
        /// <param name="isContaminant">Indicates if the RNA sequence is a contaminant</param>
        /// <param name="errors">Outputs any errors encountered during the process</param>
        /// <param name="fivePrimeTerm">An optional 5' prime chemical modification term</param>
        /// <param name="threePrimeTerm">An optional 3' prime chemical modification term</param>
        /// <returns>A list of RNA sequences loaded from the FASTA database</returns>
        /// <exception cref="MzLibUtil.MzLibException">Thrown if the FASTA header format is unknown or other issues occur during loading.</exception>

        public static List<RNA> LoadRnaFasta(string rnaDbLocation, bool generateTargets, DecoyType decoyType,
            bool isContaminant, out List<string> errors, IHasChemicalFormula? fivePrimeTerm = null, IHasChemicalFormula? threePrimeTerm = null, 
            int maxThreads = 1, string decoyIdentifier = "DECOY", string entrapmentIdentifier = "Random", bool isEntrapment = false, List<SequenceTransformationOnRead>? sequenceTransformations = null)
        {
            RnaFastaHeaderType? headerType = null;
            sequenceTransformations ??= new List<SequenceTransformationOnRead>();
            errors = new List<string>();
            List<RNA> targets = new List<RNA>();
            List<RNA> decoys = new List<RNA>();
            string identifierHeader = null;

            string name = null;
            string organism = null;
            string identifier = null;

            using var database = DecompressedDatabase.For(rnaDbLocation, ".fasta");
            string newDbLocation = database.Location;

            using (var fastaFileStream = new FileStream(newDbLocation, FileMode.Open, FileAccess.Read, FileShare.Read))
            {
                StringBuilder sb = null;
                StreamReader fasta = new StreamReader(fastaFileStream);
                Dictionary<string, string> regexResults = new();
                Dictionary<string, FastaHeaderFieldRegex> regexes = null;

                while (true)
                {
                    string line = "";
                    line = fasta.ReadLine();
                    if (line == null) { break; }

                    if (line.StartsWith(">"))
                    {
                        if (headerType is null)
                        {
                            headerType = DetectRnaFastaHeaderType(line);

                            switch (headerType)
                            {
                                case RnaFastaHeaderType.Modomics:
                                    regexes = ModomicsFieldRegexes;
                                    identifierHeader = "SOterm";
                                    break;
                                case RnaFastaHeaderType.Ensembl:
                                    regexes = EnsemblFieldRegexes;
                                    identifierHeader = "Accession";
                                    sequenceTransformations.Add(SequenceTransformationOnRead.ConvertAllTtoU);
                                    break;
                                case RnaFastaHeaderType.NcbiAssembly:
                                    regexes = NcbiAssemblyFieldRegexes;
                                    identifierHeader = "Accession";
                                    sequenceTransformations.Add(SequenceTransformationOnRead.ConvertAllTtoU);
                                    break;
                                case RnaFastaHeaderType.NcbiRefSeq:
                                    regexes = NcbiRefSeqGeneFieldRegexes;
                                    identifierHeader = "Accession";
                                    sequenceTransformations.Add(SequenceTransformationOnRead.ConvertAllTtoU);
                                    break;
                                case RnaFastaHeaderType.MzLib:
                                    regexes = MzLibRegexes;
                                    identifierHeader = "Accession";
                                    break;
                                case RnaFastaHeaderType.TRNAdb:
                                    regexes = TRNAdbFieldRegexes;
                                    identifierHeader = "Accession";

                                    // TDB sequences sometimes carry a lowercase base for an unconserved residue.
                                    // A future implementation could encode those as sequence variants; for now we
                                    // just convert them to uppercase.
                                    sequenceTransformations.Add(SequenceTransformationOnRead.ToUpper);
                                    break;
                                default:
                                    throw new MzLibUtil.MzLibException("Unknown fasta header format: " + line);
                            }
                        }


                        regexResults = ParseRegexFields(line, regexes);
                        name = regexResults["Name"];
                        regexResults.Remove("Name");
                        organism = regexResults["Organism"];
                        regexResults.Remove("Organism");
                        identifier = regexResults[identifierHeader];
                        regexResults.Remove(identifierHeader);

                        sb = new StringBuilder();
                    }
                    else
                    {
                        sb?.Append(line.Trim());
                    }

                    if ((fasta.Peek() == '>' || fasta.Peek() == -1) /*&& accession != null*/ && sb != null)
                    {
                        Dictionary<string, string> additonalDatabaseFields =
                            regexResults.ToDictionary(x => x.Key, x => x.Value);

                        List<Tuple<string, string>> geneNames = null!;
                        if (regexResults.ContainsKey("Gene"))
                        {
                            string geneName = regexResults["Gene"];
                            regexResults.Remove("Gene");
                            if (!string.IsNullOrEmpty(geneName))
                            {
                                geneNames = new List<Tuple<string, string>> { new Tuple<string, string>(geneName, geneName) };
                            }
                        }

                        string rawSequence = sb.ToString();
                        var transformsForThisSequence = transformPool.Get();
                        transformsForThisSequence.AddRange(sequenceTransformations);

                            if (IsLowerCanonicalSequence(rawSequence))
                                transformsForThisSequence.Add(SequenceTransformationOnRead.ToUpper);
                            else if (IsModomicsRepresentation(rawSequence))
                                transformsForThisSequence.Add(SequenceTransformationOnRead.ConvertModomicsSequence);

                        try
                        {
                            var sequence = SanitizeAndTransform(rawSequence, transformsForThisSequence, out var fixedModifications);

                            bool isDecoy = identifier.StartsWith(decoyIdentifier);
                            bool rnaIsEntrapment = isEntrapment || ProteinDbLoader.IsEntrapmentAccession(identifier, entrapmentIdentifier);
                            if (rnaIsEntrapment && isContaminant)
                                throw new MzLibUtil.MzLibException($"RNA accession '{identifier}' cannot be both a contaminant and an entrapment sequence.",
                                    new ArgumentException("isContaminant and isEntrapment cannot both be true"));
                            // Prepend entrapment identifier if accession doesn't already contain it
                            if (rnaIsEntrapment && !ProteinDbLoader.IsEntrapmentAccession(identifier, entrapmentIdentifier))
                            {
                                if (isDecoy)
                                    identifier = decoyIdentifier + "_" + entrapmentIdentifier + "_" + identifier.Substring(decoyIdentifier.Length).TrimStart('_');
                                else
                                    identifier = entrapmentIdentifier + "_" + identifier;
                            }

                            RNA rna = new RNA(sequence, identifier,
                                null, fivePrimeTerminus: fivePrimeTerm, threePrimeTerminus: threePrimeTerm, name: name, organism: organism, databaseFilePath: rnaDbLocation, isContaminant: isContaminant, isDecoy: isDecoy, geneNames: geneNames, databaseAdditionalFields: additonalDatabaseFields, isEntrapment: rnaIsEntrapment, oneBasedFixedModifications: fixedModifications);
                            if (rna.Length == 0)
                                errors.Add("Line" + line + ", Rna length of 0: " + rna.Name + "was skipped from database: " + rnaDbLocation);
                            else if (rna.IsDecoy)
                                decoys.Add(rna);
                            else
                                targets.Add(rna);
                        }
                        // A letter the residue table does not know (e.g. tRNAdb's '_', meaning an unalignable
                        // residue at that slot) throws out of the RNA constructor. Skip just this record so the
                        // load degrades instead of failing the whole database, and surface it through `errors`.
                        catch (ArgumentException e)
                        {
                            errors.Add($"RNA accession '{identifier}' was skipped from database: {rnaDbLocation} ({e.Message})");
                        }
                        finally
                        {
                            transformPool.Return(transformsForThisSequence);
                        }

                        name = null;
                        organism = null;
                        identifier = null;
                        regexResults.Clear();
                    }

                    // no input left
                    if (fasta.Peek() == -1)
                    {
                        break;
                    }
                }
            }

            if (!targets.Any())
                errors.Add("No targets were loaded from database: " + rnaDbLocation);
            decoys.AddRange(RnaDecoyGenerator.GenerateDecoys(targets, decoyType, maxThreads, decoyIdentifier));
            var toReturn = generateTargets ? targets.Concat(decoys) : decoys;
            return Merge(toReturn).ToList();
        }


        private static Dictionary<string, string> ParseRegexFields(string line,
            Dictionary<string, FastaHeaderFieldRegex> regexes)
        {
            Dictionary<string, string> fields = new Dictionary<string, string>();

            foreach (var regex in regexes)
            {
                string match = regex.Value.ApplyRegex(line);
                fields.Add(regex.Key, match);
            }

            return fields;
        }

        [Obsolete("Not read by XML parsing, which resolves annotated modifications against tables built per load. Kept only for API compatibility.")]
        public static Dictionary<string, IList<Modification>> IdToPossibleMods = new Dictionary<string, IList<Modification>>();
        [Obsolete("Not read by XML parsing, which resolves annotated modifications against tables built per load. Kept only for API compatibility.")]
        public static Dictionary<string, Modification> IdWithMotifToMod = new Dictionary<string, Modification>();

        public static List<RNA> LoadRnaXML(string rnaDbLocation, bool generateTargets, DecoyType decoyType,
            bool isContaminant, IEnumerable<Modification> allKnownModifications,
            IEnumerable<string> modTypesToExclude, out Dictionary<string, Modification> unknownModifications,
            out List<string> errors, int maxHeterozygousVariants = 4, int minAlleleDepth = 1,
            int maxThreads = 1, IHasChemicalFormula? fivePrimeTerm = null, IHasChemicalFormula? threePrimeTerm = null,
            string decoyIdentifier = "DECOY", string entrapmentIdentifier = "Random", bool isEntrapment = false, 
            List<SequenceTransformationOnRead>? sequenceTransformations = null)
        {
            var prespecified = ProteinDbLoader.GetPtmListFromProteinXml(rnaDbLocation);
            allKnownModifications = allKnownModifications ?? new List<Modification>();
            modTypesToExclude = modTypesToExclude ?? new List<string>();
            sequenceTransformations ??= new List<SequenceTransformationOnRead>();

            var knownMods = new HashSet<Modification>(prespecified.Concat(allKnownModifications));
            var idToPossibleMods = ProteinDbLoader.GetModificationDict(knownMods);
            var idWithMotifToMod = ProteinDbLoader.GetModificationDictWithMotifs(knownMods);
#pragma warning disable CS0618 // legacy statics, still assigned for external readers
            if (knownMods.Count > 0)
            {
                IdToPossibleMods = idToPossibleMods;
                IdWithMotifToMod = idWithMotifToMod;
            }
#pragma warning restore CS0618
            List<RNA> targets = new List<RNA>();
            List<RNA> decoys = new List<RNA>();
            unknownModifications = new Dictionary<string, Modification>();
            errors = new List<string>();

            using var database = DecompressedDatabase.For(rnaDbLocation, ".xml");
            string newProteinDbLocation = database.Location;

            using (var uniprotXmlFileStream = new FileStream(newProteinDbLocation, FileMode.Open, FileAccess.Read, FileShare.Read))
            {
                Regex substituteWhitespace = new Regex(@"\s+");

                ProteinXmlEntry block = new ProteinXmlEntry(idWithMotifToMod, idToPossibleMods);

                using (XmlReader xml = XmlReader.Create(uniprotXmlFileStream))
                {
                    while (xml.Read())
                    {
                        if (xml.NodeType == XmlNodeType.Element)
                        {
                            block.ParseElement(xml.Name, xml);
                        }
                        if (xml.NodeType == XmlNodeType.EndElement || xml.IsEmptyElement)
                        {
                            var transformsForThisEntry = transformPool.Get();
                            transformsForThisEntry.AddRange(sequenceTransformations);

                            if (block.Sequence != null && IsLowerCanonicalSequence(block.Sequence))
                                transformsForThisEntry.Add(SequenceTransformationOnRead.ToUpper);
                            else if (block.Sequence != null && IsModomicsRepresentation(block.Sequence))
                                transformsForThisEntry.Add(SequenceTransformationOnRead.ConvertModomicsSequence);

                            try
                            {
                                RNA newProtein = block.ParseRnaEndElement(xml, modTypesToExclude, unknownModifications, isContaminant, rnaDbLocation, decoyIdentifier, entrapmentIdentifier, isEntrapment, transformsForThisEntry);
                                if (newProtein != null)
                                {
                                    if (newProtein.IsDecoy)
                                        decoys.Add(newProtein);
                                    else
                                        targets.Add(newProtein);
                                }
                            }
                            // A letter the residue table does not know throws out of the RNA constructor. Skip just
                            // this entry so the load degrades instead of failing the whole database, clear the entry
                            // state so the next entry parses cleanly, and surface the skip through `errors`.
                            catch (ArgumentException e)
                            {
                                errors.Add($"RNA accession '{block.Accession ?? "<none>"}' was skipped from database: {rnaDbLocation} ({e.Message})");
                                block.Clear();
                            }
                            finally
                            {
                                transformPool.Return(transformsForThisEntry);
                            }
                        }
                    }
                }
            }

            decoys.AddRange(RnaDecoyGenerator.GenerateDecoys(targets, decoyType, maxThreads, decoyIdentifier));
            IEnumerable<RNA> proteinsToExpand = generateTargets ? targets.Concat(decoys) : decoys;
            var toReturn = proteinsToExpand.SelectMany(p => p.GetVariantBioPolymers(maxHeterozygousVariants, minAlleleDepth));
            return Merge(toReturn).ToList();
        }

        /// <summary>
        /// Loads RNA from an XML database. Backwards-compatible overload that discards the per-record skip
        /// messages; use the overload with <c>out List&lt;string&gt; errors</c> to receive them.
        /// </summary>
        public static List<RNA> LoadRnaXML(string rnaDbLocation, bool generateTargets, DecoyType decoyType,
            bool isContaminant, IEnumerable<Modification> allKnownModifications,
            IEnumerable<string> modTypesToExclude, out Dictionary<string, Modification> unknownModifications,
            int maxHeterozygousVariants = 4, int minAlleleDepth = 1,
            int maxThreads = 1, IHasChemicalFormula? fivePrimeTerm = null, IHasChemicalFormula? threePrimeTerm = null,
            string decoyIdentifier = "DECOY", string entrapmentIdentifier = "Random", bool isEntrapment = false,
            List<SequenceTransformationOnRead>? sequenceTransformations = null)
        {
            return LoadRnaXML(rnaDbLocation, generateTargets, decoyType, isContaminant, allKnownModifications,
                modTypesToExclude, out unknownModifications, out _, maxHeterozygousVariants, minAlleleDepth,
                maxThreads, fivePrimeTerm, threePrimeTerm, decoyIdentifier, entrapmentIdentifier, isEntrapment,
                sequenceTransformations);
        }

        public static IEnumerable<RNA> Merge(IEnumerable<RNA> mergeThese)
        {
            Dictionary<Tuple<string, string, bool, bool, bool>, List<RNA>> rnaByAccessionAndDbOrigin = new();
            foreach (RNA p in mergeThese)
            {
                Tuple<string, string, bool, bool, bool> key = new Tuple<string, string, bool, bool, bool>(p.Accession, p.BaseSequence, p.IsContaminant, p.IsDecoy, p.IsEntrapment);
                if (!rnaByAccessionAndDbOrigin.TryGetValue(key, out List<RNA> bundled))
                {
                    rnaByAccessionAndDbOrigin.Add(key, new List<RNA> { p });
                }
                else
                {
                    bundled.Add(p);
                }
            }

            foreach (KeyValuePair<Tuple<string, string, bool, bool, bool>, List<RNA>> rnas in rnaByAccessionAndDbOrigin)
            {
                if (rnas.Value.Count == 1)
                {
                    yield return rnas.Value[0];
                    continue;
                }

                HashSet<string> additionalDatabaseFieldKeys = new();
                HashSet<IHasChemicalFormula> threePrimes = new(rnas.Value.Select(r => r.ThreePrimeTerminus));
                HashSet<IHasChemicalFormula> fivePrimes = new(rnas.Value.Select(r => r.FivePrimeTerminus));
                HashSet<string> names = new(rnas.Value.Select(r => r.Name));
                HashSet<string> fullnames = new(rnas.Value.Select(r => r.FullName));
                HashSet<Tuple<string, string>> genenames = new(rnas.Value.SelectMany(r => r.GeneNames));
                HashSet<TruncationProduct> truncations = new(rnas.Value.SelectMany(r => r.TruncationProducts));
                HashSet<SequenceVariation> variants = new(rnas.Value.SelectMany(r => r.SequenceVariations));
                Dictionary<int, HashSet<Modification>> modDict = new();

                foreach (var r in rnas.Value)
                {
                    if (r.AdditionalDatabaseFields != null)
                        foreach (var k in r.AdditionalDatabaseFields.Keys)
                            additionalDatabaseFieldKeys.Add(k);

                    foreach (var kv in r.OneBasedPossibleLocalizedModifications)
                    {
                        if (!modDict.TryGetValue(kv.Key, out var val))
                            modDict.Add(kv.Key, new HashSet<Modification>(kv.Value));
                        else
                            foreach (var mod in kv.Value)
                                val.Add(mod);
                    }
                }

                Dictionary<int, List<Modification>> modDict2 = modDict.ToDictionary(kv => kv.Key, kv => kv.Value.ToList());

                var firstNa = rnas.Value[0];

                // TODO: Handle applied variants. 
                yield return new RNA(
                    rnas.Key.Item2,
                    rnas.Key.Item1,
                    isContaminant: rnas.Key.Item3,
                    isDecoy: rnas.Key.Item4,
                    isEntrapment: rnas.Key.Item5,
                    oneBasedPossibleModifications: modDict2,
                    truncationProducts: truncations.ToList(),
                    name: names.FirstOrDefault(),
                    fullName: fullnames.FirstOrDefault(),
                    databaseAdditionalFields: additionalDatabaseFieldKeys.ToDictionary(k => k, k => firstNa.AdditionalDatabaseFields != null && firstNa.AdditionalDatabaseFields.ContainsKey(k) ? firstNa.AdditionalDatabaseFields[k] : ""),
                    sequenceVariations: variants.ToList(),
                    geneNames: genenames.ToList(),
                    organism: firstNa.Organism,
                    fivePrimeTerminus: fivePrimes.Count == 1 ? fivePrimes.First() : NucleicAcid.DefaultFivePrimeTerminus,
                    threePrimeTerminus: threePrimes.Count == 1 ? threePrimes.First() : NucleicAcid.DefaultThreePrimeTerminus
                );
            }
        }

        // TODO: Some oligo databases may have the reverse strand, this is currently not handled yet and this code assumes we are always reading in the strand to search against. 
        public static string SanitizeAndTransform(string rawSequence,
            IList<SequenceTransformationOnRead> sequenceTransformations,
            out Dictionary<int, Modification> oneBasedFixedModifications)
        {
            var cleanedSequence = SubstituteWhitespace.Replace(rawSequence, "");
            oneBasedFixedModifications = new Dictionary<int, Modification>();

            if (sequenceTransformations.Contains(SequenceTransformationOnRead.ConvertModomicsSequence))
            {
                CanonicalSequence canonical;
                try
                {
                    canonical = ModomicsSequenceParser.Instance.Parse(cleanedSequence)
                        ?? throw new ArgumentException("The MODOMICS sequence could not be converted.");
                }
                catch (SequenceConversionException e)
                {
                    throw new ArgumentException("The MODOMICS sequence could not be converted.", e);
                }
                cleanedSequence = canonical.BaseSequence;

                foreach (var modification in canonical.Modifications)
                {
                    if (modification.MzLibModification is null)
                        throw new ArgumentException($"MODOMICS modification '{modification.OriginalRepresentation}' was not resolved.");

                    int position = modification.PositionType switch
                    {
                        ModificationPositionType.NTerminus => 0,
                        ModificationPositionType.CTerminus => cleanedSequence.Length + 2,
                        ModificationPositionType.Residue when modification.ResidueIndex.HasValue => modification.ResidueIndex.Value + 1,
                        _ => throw new ArgumentException($"MODOMICS modification '{modification.OriginalRepresentation}' has no valid position."),
                    };
                    oneBasedFixedModifications[position] = modification.MzLibModification;
                }
            }

            if (sequenceTransformations.Count == 0)
                return cleanedSequence;

            // ToUpperInvariant, not ToUpper: residue letters are a fixed ASCII alphabet, and under
            // tr-TR/az-AZ a culture-sensitive ToUpper maps 'i' to 'İ' (U+0130), which no residue
            // table knows -- that would abort the read of any lowercase sequence containing inosine.
            if (sequenceTransformations.Contains(SequenceTransformationOnRead.ToUpper))
                cleanedSequence = cleanedSequence.ToUpperInvariant();

            if (sequenceTransformations.Contains(SequenceTransformationOnRead.ConvertAllTtoU))
                cleanedSequence = cleanedSequence.Replace('T', 'U');

            return cleanedSequence;
        }

        private static bool IsLowerCanonicalSequence(string sequence)
        {
            foreach (var character in sequence)
            {
                if (char.IsWhiteSpace(character))
                    continue;
                else if (!char.IsLower(character)
                    || !Nucleotide.AllKnownRnaResidues.ContainsKey(char.ToUpperInvariant(character)))
                    return false;
                else
                    continue;
            }

            return true;
        }

        private static bool IsModomicsRepresentation(string sequence)
        {
            var hasUnambiguousModomicsCode = false;
            foreach (var character in sequence)
            {
                if (char.IsWhiteSpace(character))
                    continue;
                // Is Canonical
                else if (Nucleotide.AllKnownRnaResidues.ContainsKey(character))
                    continue;
                // Is Modomics
                else if (Mods.ModomicsLoadReport.ModificationsByAbbreviation.ContainsKey(character.ToString()))
                {
                    if (!IupacAmbiguityOrPlaceholderCodes.Contains(character))
                        hasUnambiguousModomicsCode = true;
                    continue;
                }
                // Unknown character
                else
                    return false;
            }
            return hasUnambiguousModomicsCode;
        }
    }
}
