using Easy.Common.Extensions;
using Proteomics;
using Proteomics.AminoAcidPolymer;
using System;
using System.Collections.Generic;
using System.Diagnostics.CodeAnalysis;
using System.IO;
using System.IO.Compression;
using System.Linq;
using System.Text;
using System.Text.RegularExpressions;
using System.Xml;
using Chemistry;
using Omics.BioPolymer;
using Omics.Modifications;
using Transcriptomics;
using Omics.Modifications.IO;

namespace UsefulProteomicsDatabases
{
    // Append new members after Unknown so existing numeric values do not shift.
    public enum FastaHeaderType
    { UniProt, Ensembl, Gencode, Unknown, Ncbi }

    public static class ProteinDbLoader
    {
        // Captures the last pipe-delimited field, not everything between the first and last pipe.
        public static readonly FastaHeaderFieldRegex UniprotAccessionRegex = new FastaHeaderFieldRegex("accession", @"^>.*\|([^|]*)\|", 0, 1);
        public static readonly FastaHeaderFieldRegex UniprotFullNameRegex = new FastaHeaderFieldRegex("fullName", @"\s(.*?)\s(OS=|GN=|PE=|SV=|OX=)", 0, 1);
        public static readonly FastaHeaderFieldRegex UniprotNameRegex = new FastaHeaderFieldRegex("name", @"\|(?:.+)\|(.*?)(\s|$)", 0, 1);
        public static readonly FastaHeaderFieldRegex UniprotGeneNameRegex = new FastaHeaderFieldRegex("geneName", @"GN=(.*?)(\s|$)", 0, 1);
        public static readonly FastaHeaderFieldRegex UniprotOrganismRegex = new FastaHeaderFieldRegex("organism", @"OS=(.*?)\s(GN=|PE=|SV=|OX=)", 0, 1);

        /// <summary>
        /// The NCBI taxonomy id from a UniProt FASTA header ("OS=Homo sapiens OX=9606").
        ///
        /// OX= was already named in the regexes above, but only ever as a TERMINATOR for the
        /// preceding field -- nothing captured it, so the FASTA path threw the taxonomy id away
        /// while the XML path kept it. LoadProteinXML retains it because ProteinXmlEntry stores
        /// every dbReference generically, so an entry loaded from XML carries
        /// DatabaseReference("NCBI Taxonomy", "9606") and the same protein loaded from FASTA
        /// carried nothing. This closes that gap using the same representation.
        /// </summary>
        // Anchored on a word boundary: unanchored, a description containing a token that ends in
        // "OX=" followed by digits (".. SOX=5 .. OS=Homo sapiens OX=9606") matched the wrong number.
        // A taxonomy id is a join key, where a silently wrong value is worse than a missing one.
        public static readonly FastaHeaderFieldRegex UniprotOrganismIdRegex =
            new FastaHeaderFieldRegex("organismId", @"(?:^|\s)OX=(\d+)", 0, 1);

        /// <summary>
        /// The dbReference type UniProt uses for the NCBI taxonomy identifier, in both its XML and
        /// (via <see cref="UniprotOrganismIdRegex"/>) its FASTA headers. Declared once so consumers
        /// do not each repeat the string.
        /// </summary>
        public const string NcbiTaxonomyDatabaseReferenceType = Protein.NcbiTaxonomyDatabaseReferenceType;

        /// <summary>
        /// Marks a protein as entrapment. A protein is treated as entrapment when its accession
        /// contains this anywhere, and it is prepended when a caller flags entrapment without it.
        /// </summary>
        public const string DefaultEntrapmentIdentifier = "Random";

        /// <summary>
        /// Starts the message a loader adds to its errors when it replaced characters that are not recognized
        /// residues, so a caller can pick that message out.
        /// </summary>
        public const string UnrecognizedResidueWarningPrefix = "Warning: Unrecognized residues:";

        /// <summary>
        /// The dbReference type UniProt uses for Gene Ontology annotations. Re-exported here for the
        /// same reason as the taxonomy type: a caller that already references the loader should not
        /// have to reach into Proteomics for the string. Read the terms themselves from
        /// <see cref="Protein.GoTerms"/>, which filters and deduplicates them.
        /// </summary>
        public const string GeneOntologyDatabaseReferenceType = Protein.GeneOntologyDatabaseReferenceType;

        /// <summary>
        /// The dbReference type UniProt uses for Ensembl transcript/gene links. Re-exported for the same
        /// reason as the taxonomy and GO types. Read the genes from <see cref="Protein.EnsemblGeneIds"/>.
        /// </summary>
        public const string EnsemblDatabaseReferenceType = Protein.EnsemblDatabaseReferenceType;

        /// <summary>
        /// The dbReference type UniProt uses for Reactome pathways. Re-exported for the same reason as the taxonomy, GO
        /// and Ensembl types. Read the pathways from <see cref="Protein.ReactomePathways"/>.
        /// </summary>
        public const string ReactomeDatabaseReferenceType = Protein.ReactomeDatabaseReferenceType;

        /// <summary>
        /// The dbReference type UniProt uses for KEGG GENES ids. Re-exported for the same reason. Read the ids from
        /// <see cref="Protein.KeggGeneIds"/>.
        /// </summary>
        public const string KeggDatabaseReferenceType = Protein.KeggDatabaseReferenceType;

        /// <summary>
        /// The dbReference type UniProt uses for NCBI Gene ids. Re-exported for the same reason. Read the ids from
        /// <see cref="Protein.NcbiGeneIds"/>.
        /// </summary>
        public const string NcbiGeneDatabaseReferenceType = Protein.NcbiGeneDatabaseReferenceType;

        /// <summary>
        /// Whether an accession is entrapment by the rule the loaders apply when no whole-database flag is
        /// given: it contains <paramref name="entrapmentIdentifier"/> anywhere, ignoring case. A caller holding
        /// only accessions -- a stored results file, which MetaMorpheus writes T/D/C without an entrapment
        /// mark -- gets the same answer the search did. A decoy of an entrapment protein (DECOY_Random_X) is
        /// entrapment too, so test decoy status separately. A database loaded with isEntrapment = true marks
        /// proteins this cannot see: use <see cref="Protein.IsEntrapment"/> when the protein is at hand.
        /// </summary>
        /// <returns>False for a null or empty accession.</returns>
        /// <exception cref="ArgumentException">The identifier is null or empty, which would make every accession entrapment.</exception>
        public static bool IsEntrapmentAccession(string accession, string entrapmentIdentifier = DefaultEntrapmentIdentifier)
        {
            if (string.IsNullOrEmpty(entrapmentIdentifier))
            {
                throw new ArgumentException("An empty entrapment identifier would match every accession.", nameof(entrapmentIdentifier));
            }
            return !string.IsNullOrEmpty(accession)
                && accession.IndexOf(entrapmentIdentifier, StringComparison.OrdinalIgnoreCase) >= 0;
        }

        public static readonly FastaHeaderFieldRegex EnsemblAccessionRegex = new FastaHeaderFieldRegex("accession", @"([A-Z0-9_.]+)", 0, 1);
        public static readonly FastaHeaderFieldRegex EnsemblFullNameRegex = new FastaHeaderFieldRegex("fullName", @"(pep:.*)", 0, 1);
        public static readonly FastaHeaderFieldRegex EnsemblGeneNameRegex = new FastaHeaderFieldRegex("geneName", @"gene:([^ ]+)", 0, 1);

        public static readonly FastaHeaderFieldRegex GencodeAccessionRegex = new FastaHeaderFieldRegex("accession", @">(.*?)\|", 0, 1);
        public static readonly FastaHeaderFieldRegex GencodeFullNameRegex = new FastaHeaderFieldRegex("fullName", @">(?:.*?)\|(?:.*?)\|(?:.*?)\|(?:.*?)\|(?:.*?)\|(.*?)\|", 0, 1);
        public static readonly FastaHeaderFieldRegex GencodeGeneNameRegex = new FastaHeaderFieldRegex("geneName", @">(?:.*?)\|(?:.*?)\|(?:.*?)\|(?:.*?)\|(?:.*?)\|(?:.*?)\|(.*?)\|", 0, 1);

        // NCBI protein deflines: ">NP_414542.1 desc [organism]", ">ref|NP_414542.1| desc [organism]" and the
        // pre-2016 ">gi|16127995|ref|NP_414542.1| desc [organism]".
        public static readonly FastaHeaderFieldRegex NcbiAccessionRegex = new FastaHeaderFieldRegex("accession", @"^>(?:gi\|\d+\|)?(?:[a-z]{2,3}\|)?([^\s|]+)", 0, 1);
        public static readonly FastaHeaderFieldRegex NcbiFullNameRegex = new FastaHeaderFieldRegex("fullName", @"^>\S+\s+(.*?)(?:\s*\[[^\[\]]*\])?\s*$", 0, 1);
        public static readonly FastaHeaderFieldRegex NcbiOrganismRegex = new FastaHeaderFieldRegex("organism", @"\[([^\[\]]+)\]\s*$", 0, 1);

        // RefSeq (NP_414542.1) or GenBank (AAA24672.1, MBA1234567.1) protein accession, versioned.
        private static readonly Regex NcbiHeaderDetectionRegex = new Regex(@"^>(?:[a-z]{3}\|)?(?:[A-Z]{2}_\d+|[A-Z]{3}\d{5}(?:\d{2})?)\.\d+(?:\||\s|$)");

        public static readonly FastaHeaderFieldRegexBundle UniprotFieldRegexes = new FastaHeaderFieldRegexBundle(
            UniprotAccessionRegex, UniprotFullNameRegex, UniprotNameRegex, UniprotGeneNameRegex, UniprotOrganismRegex, UniprotOrganismIdRegex);
        public static readonly FastaHeaderFieldRegexBundle EnsemblFieldRegexes = new FastaHeaderFieldRegexBundle(
            EnsemblAccessionRegex, EnsemblFullNameRegex, null, EnsemblGeneNameRegex, null, null);
        public static readonly FastaHeaderFieldRegexBundle GencodeFieldRegexes = new FastaHeaderFieldRegexBundle(
            GencodeAccessionRegex, GencodeFullNameRegex, null, GencodeGeneNameRegex, null, null);
        public static readonly FastaHeaderFieldRegexBundle NcbiFieldRegexes = new FastaHeaderFieldRegexBundle(
            NcbiAccessionRegex, NcbiFullNameRegex, null, null, NcbiOrganismRegex, null);

        /// <summary>
        /// The regexes <see cref="LoadProteinFasta"/> applies when it detects <paramref name="headerType"/>.
        /// </summary>
        /// <exception cref="ArgumentOutOfRangeException"><see cref="FastaHeaderType.Unknown"/> or an undefined value.</exception>
        public static FastaHeaderFieldRegexBundle GetFieldRegexes(FastaHeaderType headerType) => headerType switch
        {
            FastaHeaderType.UniProt => UniprotFieldRegexes,
            FastaHeaderType.Ensembl => EnsemblFieldRegexes,
            FastaHeaderType.Gencode => GencodeFieldRegexes,
            FastaHeaderType.Ncbi => NcbiFieldRegexes,
            _ => throw new ArgumentOutOfRangeException(nameof(headerType), headerType, "No field regexes for this FASTA header type."),
        };

        public static Dictionary<string, IList<Modification>> IdToPossibleMods = new Dictionary<string, IList<Modification>>();
        public static Dictionary<string, Modification> IdWithMotifToMod = new Dictionary<string, Modification>();

        private static Regex UnicodeRegex = new Regex(@"[^\u0000-\u007F]+");

        /// <summary>
        /// Stores the last database file path.
        /// </summary>
        private static string last_database_location;

        /// <summary>
        /// Stores the modification list read during LoadProteinXML
        /// </summary>
        private static List<Modification> protein_xml_modlist_general = new List<Modification>();

        /// <summary>
        /// Load a mzLibProteinDb or UniProt XML file. Protein modifications may be specified before the protein entries (mzLibProteinDb format).
        /// If so, this modification list can be acquired with GetPtmListFromProteinXml after using this method.
        /// They may also be read in separately from a ptmlist text file, and then input as allKnownModifications.
        /// If protein modifications are specified both in the mzLibProteinDb XML file and in allKnownModifications, they are collapsed into a HashSet of Modifications before generating Protein entries.
        /// </summary>
        public static List<Protein> LoadProteinXML(string proteinDbLocation, bool generateTargets, DecoyType decoyType, IEnumerable<Modification> allKnownModifications,
            bool isContaminant, IEnumerable<string> modTypesToExclude, out Dictionary<string, Modification> unknownModifications, int maxThreads = -1,
            int maxHeterozygousVariants = 4, int minAlleleDepth = 1, bool addTruncations = false, string decoyIdentifier = "DECOY",
            string entrapmentIdentifier = DefaultEntrapmentIdentifier, bool isEntrapment = false)
        {
            return LoadProteinXML(proteinDbLocation, generateTargets, decoyType, allKnownModifications, isContaminant, modTypesToExclude,
                out unknownModifications, out _, maxThreads, maxHeterozygousVariants, minAlleleDepth, addTruncations, decoyIdentifier,
                entrapmentIdentifier, isEntrapment);
        }

        /// <inheritdoc cref="LoadProteinXML(string, bool, DecoyType, IEnumerable{Modification}, bool, IEnumerable{string}, out Dictionary{string, Modification}, int, int, int, bool, string, string, bool)"/>
        /// <param name="errors">Warnings about the database that did not stop it loading, such as replaced residues.</param>
        [SuppressMessage("Microsoft.Usage", "CA2202:Do not dispose objects multiple times")]
        public static List<Protein> LoadProteinXML(string proteinDbLocation, bool generateTargets, DecoyType decoyType, IEnumerable<Modification> allKnownModifications,
            bool isContaminant, IEnumerable<string> modTypesToExclude, out Dictionary<string, Modification> unknownModifications, out List<string> errors,
            int maxThreads = -1, int maxHeterozygousVariants = 4, int minAlleleDepth = 1, bool addTruncations = false, string decoyIdentifier = "DECOY",
            string entrapmentIdentifier = DefaultEntrapmentIdentifier, bool isEntrapment = false)
        {
            errors = new List<string>();
            List<Modification> prespecified = GetPtmListFromProteinXml(proteinDbLocation);
            allKnownModifications = allKnownModifications ?? new List<Modification>();
            modTypesToExclude = modTypesToExclude ?? new List<string>();

            //Dictionary<string, IList<Modification>> modsDictionary = new Dictionary<string, IList<Modification>>();
            if (prespecified.Count > 0 || allKnownModifications.Count() > 0)
            {
                //modsDictionary = GetModificationDict(new HashSet<Modification>(prespecified.Concat(allKnownModifications)));
                IdToPossibleMods = GetModificationDict(new HashSet<Modification>(prespecified.Concat(allKnownModifications)));
                IdWithMotifToMod = GetModificationDictWithMotifs(new HashSet<Modification>(prespecified.Concat(allKnownModifications)));
            }
            List<Protein> targets = new List<Protein>();
            List<Protein> decoys = new List<Protein>();
            unknownModifications = new Dictionary<string, Modification>();
            var unrecognizedResidues = new UnrecognizedResidueTally('X');

            using var database = DecompressedDatabase.For(proteinDbLocation, ".xml");
            string newProteinDbLocation = database.Location;

            using (var uniprotXmlFileStream = new FileStream(newProteinDbLocation, FileMode.Open, FileAccess.Read, FileShare.Read))
            {
                Regex substituteWhitespace = new Regex(@"\s+");

                ProteinXmlEntry block = new ProteinXmlEntry { UnrecognizedResidues = unrecognizedResidues };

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
                            Protein newProtein = block.ParseEndElement(xml, modTypesToExclude, unknownModifications, isContaminant, proteinDbLocation, decoyIdentifier, entrapmentIdentifier, isEntrapment);
                            if (newProtein != null)
                            {
                                //If we have read any modifications that are nucleotide substitutions, convert them to sequence variants here:
                                newProtein.ConvertNucleotideSubstitutionModificationsToSequenceVariants();

                                if (addTruncations)
                                {
                                    newProtein.AddTruncations();
                                }

                                if (newProtein.IsDecoy)
                                {
                                    decoys.Add(newProtein);
                                }
                                else
                                {
                                    targets.Add(newProtein);
                                }
                            }
                        }

                    }
                }
            }

            // Expand the targets first, then mirror each expanded entry, so that every generated decoy is the
            // reversal of exactly one target sequence: same length, same residue composition, one for one.
            //
            // Reversing the variations and expanding the decoy separately does not give that. Reversal maps a
            // variation at [b,e] onto [L-e+2, L-b+2], which turns variations sharing an end into variations
            // sharing a begin, and overlapping variations compose differently under the two geometries. The
            // decoy half then gained and lost entries that mirrored no target - on a U2OS Spritz database, 385
            // decoys mirrored nothing (one of them 2 residues long) and 114 targets had no decoy at all.
            //
            // Mirroring an already-expanded target keeps the variant character of the null, which is the point
            // of building decoys through the same pipeline: the reversal of a variant protein still contains
            // that variant's junction, so variant peptides still have decoys to be scored against.
            if (unrecognizedResidues.ToWarning(proteinDbLocation) is string unrecognizedResidueWarning)
            {
                errors.Add(unrecognizedResidueWarning);
            }

            var expandedTargets = targets
                .SelectMany(p => p.GetVariantBioPolymers(maxHeterozygousVariants, minAlleleDepth))
                .ToList();

            // Decoys read from the file itself are expanded as they always were; only generated decoys mirror.
            var expandedFileDecoys = decoys
                .SelectMany(p => p.GetVariantBioPolymers(maxHeterozygousVariants, minAlleleDepth));

            IEnumerable<Protein> toReturn = (generateTargets ? expandedTargets : Enumerable.Empty<Protein>())
                .Concat(expandedFileDecoys)
                .Concat(DecoyProteinGenerator.GenerateDecoys(expandedTargets, decoyType, maxThreads, decoyIdentifier));

            return Merge(toReturn).ToList();
        }

        /// <summary>
        /// Get the modification entries specified in a mzLibProteinDb XML file (.xml or .xml.gz).
        /// </summary>
        [SuppressMessage("Microsoft.Usage", "CA2202:Do not dispose objects multiple times")]
        public static List<Modification> GetPtmListFromProteinXml(string proteinDbLocation)
        {
            if (proteinDbLocation.Equals(last_database_location))
            {
                return protein_xml_modlist_general;
            }
            else
            {
                last_database_location = proteinDbLocation;
                StringBuilder storedKnownModificationsBuilder = new StringBuilder();
                using (var stream = new FileStream(proteinDbLocation, FileMode.Open, FileAccess.Read, FileShare.Read))
                {
                    Regex startingWhitespace = new Regex(@"/^\s+/gm");
                    Stream uniprotXmlFileStream = proteinDbLocation.EndsWith(".gz") ?
                        (Stream)(new GZipStream(stream, CompressionMode.Decompress)) :
                        stream;

                    using (XmlReader xml = XmlReader.Create(uniprotXmlFileStream))
                    {
                        while (xml.Read())
                        {
                            if (xml.NodeType == XmlNodeType.Element)
                            {
                                if (xml.Name == "modification")
                                {
                                    string modification = startingWhitespace.Replace(xml.ReadElementString(), "");
                                    storedKnownModificationsBuilder.AppendLine(modification);
                                }
                                else if (xml.Name == "entry")
                                {
                                    //if we are up to entry fields in the protein database, then there no more prespecified modifications to read and we
                                    //can begin processing all the lines we have read.
                                    //This block of code does not process information in any of the entries.
                                    protein_xml_modlist_general = storedKnownModificationsBuilder.Length <= 0 ?
                                        new List<Modification>() :
                                        ModificationLoader.ReadModsFromString(storedKnownModificationsBuilder.ToString(), out var errors).ToList();
                                    break;
                                }
                            }
                        }
                    }
                    return protein_xml_modlist_general;
                }
            }
        }

        /// <summary>
        /// Load a protein fasta database, using regular expressions to get various aspects of the headers. The first regex capture group is used as each field.
        /// </summary>
        public static List<Protein> LoadProteinFasta(string proteinDbLocation, bool generateTargets, DecoyType decoyType, bool isContaminant, out List<string> errors,
            FastaHeaderFieldRegex accessionRegex = null, FastaHeaderFieldRegex fullNameRegex = null, FastaHeaderFieldRegex nameRegex = null,
            FastaHeaderFieldRegex geneNameRegex = null, FastaHeaderFieldRegex organismRegex = null, int maxThreads = -1, bool addTruncations = false, string decoyIdentifier = "DECOY",
            string entrapmentIdentifier = DefaultEntrapmentIdentifier, bool isEntrapment = false, FastaHeaderFieldRegex organismIdRegex = null)
        {
            FastaHeaderType? HeaderType = null;
            HashSet<string> unique_accessions = new HashSet<string>();
            int unique_identifier = 2; //for isoforms. the first will be "accession", the next will be "accession_2"
            string accession = null;
            string name = null;
            string fullName = null;
            string organism = null;
            string organismId = null;
            List<Tuple<string, string>> geneName = new List<Tuple<string, string>>();
            errors = new List<string>();
            var unrecognizedResidues = new UnrecognizedResidueTally('X');
            Regex substituteWhitespace = new Regex(@"\s+");
            int headerCount = 0;
            int headersWithoutAccession = 0;

            List<Protein> targets = new List<Protein>();
            List<Protein> decoys = new List<Protein>();

            using var database = DecompressedDatabase.For(proteinDbLocation, ".fasta");
            string newProteinDbLocation = database.Location;

            using (var fastaFileStream = new FileStream(newProteinDbLocation, FileMode.Open, FileAccess.Read, FileShare.Read))
            {
                StringBuilder sb = null;
                StreamReader fasta = new StreamReader(fastaFileStream);

                while (true)
                {
                    string line = "";
                    line = fasta.ReadLine();
                    if (line == null) { break; }

                    if (line.StartsWith(">"))
                    {
                        // determine the header type if necessary (this figures out how to parse the different fields in the fasta headers)
                        if (HeaderType == null && accessionRegex == null)
                        {
                            HeaderType = DetectFastaHeaderFormat(line);

                            if (HeaderType == FastaHeaderType.Unknown)
                            {
                                throw new MzLibUtil.MzLibException("Unknown fasta header format: " + line);
                            }

                            // A field the preset leaves null keeps the caller's regex; organismId never overrides the caller's.
                            var preset = GetFieldRegexes(HeaderType.Value);
                            accessionRegex = preset.Accession;
                            fullNameRegex = preset.FullName ?? fullNameRegex;
                            nameRegex = preset.Name ?? nameRegex;
                            geneNameRegex = preset.GeneName ?? geneNameRegex;
                            organismRegex = preset.Organism ?? organismRegex;
                            organismIdRegex ??= preset.OrganismId;
                        }

                        headerCount++;

                        accession = ApplyRegex(accessionRegex, line);
                        fullName = ApplyRegex(fullNameRegex, line);
                        name = ApplyRegex(nameRegex, line);
                        organism = ApplyRegex(organismRegex, line);
                        organismId = ApplyRegex(organismIdRegex, line);
                        string geneNameString = ApplyRegex(geneNameRegex, line);
                        if (geneNameString != null)
                        {
                            geneName.Add(new Tuple<string, string>("primary", geneNameString));
                        }

                        if (accession == null || accession == "")
                        {
                            headersWithoutAccession++;
                            accession = line.Substring(1).TrimEnd();
                        }

                        sb = new StringBuilder();
                    }
                    else if (sb != null)
                    {
                        sb.Append(line.Trim());
                    }

                    if ((fasta.Peek() == '>' || fasta.Peek() == -1) && accession != null && sb != null)
                    {
                        string sequence = substituteWhitespace.Replace(sb.ToString(), "");

                        // sanitize the sequence to replace unexpected characters with X (unknown amino acid)
                        // sometimes strange characters get added by RNA sequencing software, etc.
                        sequence = unrecognizedResidues.Sanitize(sequence, accession);

                        if (unique_accessions.Contains(accession)) //this will happen for isoforms
                        {
                            string originalAccession = accession; //save the original
                            accession += "_" + unique_identifier.ToString(); //add a number onto it
                            while (unique_accessions.Contains(accession)) //if that number was already added
                            {
                                unique_identifier++; //keep increasing it
                                accession = originalAccession + "_" + unique_identifier.ToString(); //try the new number
                            }
                            unique_identifier = 2; //reset
                        }
                        unique_accessions.Add(accession);
                        // Auto-detect entrapment if the accession contains the entrapment identifier anywhere
                        bool proteinIsEntrapment = isEntrapment || IsEntrapmentAccession(accession, entrapmentIdentifier);
                        if (proteinIsEntrapment && isContaminant)
                            throw new MzLibUtil.MzLibException($"Protein accession '{accession}' cannot be both a contaminant and an entrapment protein.",
                                new ArgumentException("isContaminant and isEntrapment cannot both be true"));
                        // Prepend entrapment identifier if the caller flagged this as entrapment but accession doesn't already contain it
                        if (proteinIsEntrapment && !IsEntrapmentAccession(accession, entrapmentIdentifier))
                        {
                            bool startsWithDecoy = accession.StartsWith(decoyIdentifier, StringComparison.OrdinalIgnoreCase);
                            if (startsWithDecoy)
                                accession = decoyIdentifier + "_" + entrapmentIdentifier + "_" + accession.Substring(decoyIdentifier.Length).TrimStart('_');
                            else
                                accession = entrapmentIdentifier + "_" + accession;
                        }
                        // Same shape the XML loader produces, so a protein means the same thing
                        // whichever format it came from.
                        List<DatabaseReference> databaseReferences = organismId is null
                            ? null
                            : new List<DatabaseReference>
                            {
                                new DatabaseReference(NcbiTaxonomyDatabaseReferenceType, organismId,
                                    new List<Tuple<string, string>>())
                            };

                        Protein protein = new Protein(sequence, accession, organism, geneName, name: name, fullName: fullName,
                            isContaminant: isContaminant, isDecoy: accession.StartsWith(decoyIdentifier), isEntrapment: proteinIsEntrapment,
                            databaseReferences: databaseReferences,
                            databaseFilePath: proteinDbLocation, addTruncations: addTruncations);
                        if (protein.Length == 0)
                        {
                            errors.Add("Line" + line + ", Protein Length of 0: " + protein.Name + " was skipped from database: " + proteinDbLocation);
                        }
                        else if (protein.IsDecoy)
                        {
                            decoys.Add(protein);
                        }
                        else
                        {
                            targets.Add(protein);
                        }

                        accession = null;
                        name = null;
                        fullName = null;
                        organism = null;
                        geneName = new List<Tuple<string, string>>();
                    }

                    // no input left
                    if (fasta.Peek() == -1)
                    {
                        break;
                    }
                }
            }

            if (headersWithoutAccession > 0)
            {
                errors.Add($"Warning: {headersWithoutAccession} of {headerCount} FASTA headers did not match the accession regex, so the whole header line was used as the accession: {proteinDbLocation}");
            }
            if (unrecognizedResidues.ToWarning(proteinDbLocation) is string unrecognizedResidueWarning)
            {
                errors.Add(unrecognizedResidueWarning);
            }
            if (!targets.Any())
            {
                errors.Add("Error: No proteins could be read from the database: " + proteinDbLocation);
            }
            decoys.AddRange(DecoyProteinGenerator.GenerateDecoys(targets, decoyType, maxThreads, decoyIdentifier));
            var toReturn = generateTargets ? targets.Concat(decoys) : decoys;
            return Merge(toReturn).ToList();
        }

        /// <summary>
        /// Merge proteins that have the same accession, sequence, and contaminant designation.
        /// </summary>
        public static IEnumerable<Protein> Merge(IEnumerable<Protein> mergeThese)
        {
            Dictionary<Tuple<string, string, bool, bool, bool>, List<Protein>> proteinsByAccessionSequenceContaminant = new Dictionary<Tuple<string, string, bool, bool, bool>, List<Protein>>();
            foreach (Protein p in mergeThese)
            {
                Tuple<string, string, bool, bool, bool> key = new Tuple<string, string, bool, bool, bool>(p.Accession, p.BaseSequence, p.IsContaminant, p.IsDecoy, p.IsEntrapment);
                if (!proteinsByAccessionSequenceContaminant.TryGetValue(key, out List<Protein> bundled))
                {
                    proteinsByAccessionSequenceContaminant.Add(key, new List<Protein> { p });
                }
                else
                {
                    bundled.Add(p);
                }
            }

            foreach (KeyValuePair<Tuple<string, string, bool, bool, bool>, List<Protein>> proteins in proteinsByAccessionSequenceContaminant)
            {
                if (proteins.Value.Count == 1)
                {
                    yield return proteins.Value[0];
                    continue;
                }

                HashSet<string> datasets = new HashSet<string>(proteins.Value.Select(p => p.UniProtEntryAttributes.Dataset));
                HashSet<string> createds = new HashSet<string>(proteins.Value.Select(p => p.UniProtEntryAttributes.Created));
                HashSet<string> modifieds = new HashSet<string>(proteins.Value.Select(p => p.UniProtEntryAttributes.Modified));
                HashSet<string> versions = new HashSet<string>(proteins.Value.Select(p => p.UniProtEntryAttributes.Version));
                HashSet<string> xmlnses = new HashSet<string>(proteins.Value.Select(p => p.UniProtEntryAttributes.Xmlns));
                HashSet<string> names = new HashSet<string>(proteins.Value.Select(p => p.Name));
                HashSet<string> fullnames = new HashSet<string>(proteins.Value.Select(p => p.FullName));
                HashSet<string> descriptions = new HashSet<string>(proteins.Value.Select(p => p.FullDescription));
                HashSet<Tuple<string, string>> genenames = new HashSet<Tuple<string, string>>(proteins.Value.SelectMany(p => p.GeneNames));
                HashSet<TruncationProduct> proteolysis = new HashSet<TruncationProduct>(proteins.Value.SelectMany(p => p.TruncationProducts));
                HashSet<SequenceVariation> variants = new HashSet<SequenceVariation>(proteins.Value.SelectMany(p => p.SequenceVariations));
                HashSet<DatabaseReference> references = new HashSet<DatabaseReference>(proteins.Value.SelectMany(p => p.DatabaseReferences));
                HashSet<DisulfideBond> bonds = new HashSet<DisulfideBond>(proteins.Value.SelectMany(p => p.DisulfideBonds));
                HashSet<SpliceSite> splices = new HashSet<SpliceSite>(proteins.Value.SelectMany(p => p.SpliceSites));

                Dictionary<int, HashSet<Modification>> mod_dict = new Dictionary<int, HashSet<Modification>>();
                foreach (KeyValuePair<int, List<Modification>> nice in proteins.Value.SelectMany(p => p.OneBasedPossibleLocalizedModifications).ToList())
                {
                    if (!mod_dict.TryGetValue(nice.Key, out HashSet<Modification> val))
                    {
                        mod_dict.Add(nice.Key, new HashSet<Modification>(nice.Value));
                    }
                    else
                    {
                        foreach (Modification mod in nice.Value)
                        {
                            val.Add(mod);
                        }
                    }
                }
                Dictionary<int, List<Modification>> mod_dict2 = mod_dict.ToDictionary(kv => kv.Key, kv => kv.Value.ToList());

                // TODO: Handle applied variants. 
                yield return new Protein(

                    proteins.Key.Item2,
                    proteins.Key.Item1,
                    isContaminant: proteins.Key.Item3,
                    isDecoy: proteins.Key.Item4,
                    isEntrapment: proteins.Key.Item5,
                    geneNames: genenames.ToList(),
                    oneBasedModifications: mod_dict2,
                    proteolysisProducts: proteolysis.ToList(),
                    name: names.FirstOrDefault(),
                    fullName: fullnames.FirstOrDefault(),
                    databaseReferences: references.ToList(),
                    disulfideBonds: bonds.ToList(),
                    sequenceVariations: variants.ToList(),
                    spliceSites: splices.ToList(),
                    uniProtEntryAttributes: new UniProtEntryAttributes(
                        datasets.FirstOrDefault(),
                        createds.FirstOrDefault(),
                        modifieds.FirstOrDefault(),
                        versions.FirstOrDefault(),
                        xmlnses.FirstOrDefault()),
                    // the merged entries share accession and sequence; keep their sequence attributes (incl. the displayed isoform)
                    uniProtSequenceAttributes: MergedSequenceAttributes(proteins.Value)
                    );
            }
        }

        /// <summary>
        /// The first entry's sequence attributes, with the displayed isoform the entries agree on: a known isoform wins
        /// over an unknown one, and two known isoforms that differ leave it unknown, whatever the input order.
        /// </summary>
        private static UniProtSequenceAttributes MergedSequenceAttributes(List<Protein> proteins)
        {
            var first = proteins[0].UniProtSequenceAttributes;
            var known = proteins.Select(p => p.UniProtSequenceAttributes.DisplayedIsoformId).Where(id => id != null).Distinct().ToList();
            string displayedIsoformId = known.Count == 1 ? known[0] : null;
            if (first.DisplayedIsoformId == displayedIsoformId)
            {
                return first;
            }
            return new UniProtSequenceAttributes(first.Length, first.Mass, first.Checksum, first.EntryModified,
                first.SequenceVersion, first.IsPrecursor, first.Fragment, displayedIsoformId);
        }

        internal static string ApplyRegex(FastaHeaderFieldRegex regex, string line)
        {
            string result = null;
            if (regex != null)
            {
                var matches = regex.Regex.Matches(line);
                if (matches.Count > regex.Match && matches[regex.Match].Groups.Count > regex.Group)
                {
                    result = matches[regex.Match].Groups[regex.Group].Value;
                }
            }
            return result;
        }

        internal static Dictionary<string, IList<Modification>> GetModificationDict(IEnumerable<Modification> mods)
        {
            var mod_dict = new Dictionary<string, IList<Modification>>();

            foreach (Modification mod in mods.Where(m => m.ValidModification))
            {
                string modIdWithoutMotif = mod.OriginalId.Split(new[] { " on " }, StringSplitOptions.None).First();
                if (mod_dict.TryGetValue(modIdWithoutMotif, out IList<Modification> val))
                {
                    val.Add(mod);
                }
                else
                {
                    mod_dict.Add(modIdWithoutMotif, new List<Modification> { mod });
                }
            }

            return mod_dict;
        }

        internal static Dictionary<string, Modification> GetModificationDictWithMotifs(IEnumerable<Modification> mods)
        {
            var mod_dict = new Dictionary<string, Modification>();

            foreach (Modification mod in mods.Where(m => m.ValidModification))
            {
                if (!mod_dict.ContainsKey(mod.IdWithMotif))
                {
                    mod_dict.Add(mod.IdWithMotif, mod);
                }
            }

            return mod_dict;
        }

        public static string SanitizeAminoAcidSequence(string originalSequence, char replacementCharacter)
        {
            return SanitizeAminoAcidSequence(originalSequence, replacementCharacter, null);
        }

        /// <summary>
        /// Replaces every character that is not a recognized residue with <paramref name="replacementCharacter"/>.
        /// A run of non-ASCII characters becomes a single replacement.
        /// </summary>
        /// <param name="replacements">If not null, receives each replaced character, or non-ASCII run, and how many
        /// times it was replaced. Occurrences of <paramref name="replacementCharacter"/> itself are not counted.</param>
        public static string SanitizeAminoAcidSequence(string originalSequence, char replacementCharacter, IDictionary<string, int> replacements)
        {
            string replacement = replacementCharacter.ToString();
            string cleaned = replacements == null
                ? UnicodeRegex.Replace(originalSequence, replacement)
                : UnicodeRegex.Replace(originalSequence, match =>
                {
                    Increment(replacements, match.Value);
                    return replacement;
                });

            char[] chars = null;
            for (int r = 0; r < cleaned.Length; r++)
            {
                char c = cleaned[r];
                if (c == replacementCharacter || Residue.TryGetResidue(c, out _))
                {
                    continue;
                }
                chars ??= cleaned.ToCharArray();
                chars[r] = replacementCharacter;
                if (replacements != null)
                {
                    Increment(replacements, c.ToString());
                }
            }

            return chars == null ? cleaned : new string(chars);

            static void Increment(IDictionary<string, int> counts, string key)
            {
                counts[key] = counts.TryGetValue(key, out int n) ? n + 1 : 1;
            }
        }

        public static FastaHeaderType DetectFastaHeaderFormat(string line)
        {
            if (!line.StartsWith(">"))
            {
                return FastaHeaderType.Unknown;
            }

            // check for uniprot header format
            // uniprot will look like ">sp|ACCESSION ....."
            // i.e., ">", followed by a two-letter lowercase code, then "|"
            if (line.Length >= 4 && char.IsLower(line[1]) && char.IsLower(line[2]) && line[3] == '|')
            {
                return FastaHeaderType.UniProt;
            }

            // check for ensembl header format
            // ensembl will have fields specified by a field name and then a colon, then a field value
            if (line.Contains("gene_symbol:", StringComparison.InvariantCultureIgnoreCase)
                || line.Contains("gene:", StringComparison.InvariantCultureIgnoreCase)
                || line.Contains("Acc:", StringComparison.InvariantCultureIgnoreCase)
                || line.Contains("description:", StringComparison.InvariantCultureIgnoreCase))
            {
                return FastaHeaderType.Ensembl;
            }

            // check for gencode header format
            // gencode will have 8 fields, each separated by "|".
            // missing fields are still present but have a "-" character as a placeholder.
            if (line.Count(p => p == '|') == 7)
            {
                return FastaHeaderType.Gencode;
            }

            // Tried last, so a header an earlier check claims keeps its format (">gi|" and ">gb|" are UniProt above).
            if (NcbiHeaderDetectionRegex.IsMatch(line))
            {
                return FastaHeaderType.Ncbi;
            }

            return FastaHeaderType.Unknown;
        }
    }
}