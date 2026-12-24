using Proteomics;
using UsefulProteomicsDatabases.EntrapmentGeneration;

namespace UsefulProteomicsDatabases.Annotation
{
    /// <summary>
    /// Whether an entrapment entry's database references are its own. GO, Reactome and KEGG annotation share this rule.
    /// </summary>
    internal static class EntrapmentOwnership
    {
        /// <summary>
        /// An entrapment protein that cannot be shown to own its references: entrapment by the loader's accession rule or
        /// the database's mark, and not a foreign-proteome entry (<see cref="EntrapmentAccession.TryParseForeign"/>). A
        /// shuffled partner's references were copied from its target, so they say nothing true of its sequence.
        /// </summary>
        /// <remarks>
        /// A foreign entry is recognised only by the exact form the generator gives it under
        /// <paramref name="entrapmentIdentifier"/>. The foreign marker alone is not enough, because a shuffled partner can
        /// hold it: Trap_X_foreign_1_f0 is the partner of target X_foreign_1. The default identifier marks entrapment
        /// whichever identifier is given, so giving another never hands a Random_ partner its target's references.
        /// The identifier has to be the database's own: give Trap for a database written under Trap_foreign, and its partner
        /// Trap_foreign_P10000_f0 has the form of a foreign entry.
        /// </remarks>
        internal static bool OwnsNoReferences(Protein protein, string entrapmentIdentifier) =>
            (ProteinDbLoader.IsEntrapmentAccession(protein.Accession, entrapmentIdentifier)
             || ProteinDbLoader.IsEntrapmentAccession(protein.Accession)
             || protein.IsEntrapment)
            && !EntrapmentAccession.TryParseForeign(protein.Accession, out _, entrapmentIdentifier);
    }
}
