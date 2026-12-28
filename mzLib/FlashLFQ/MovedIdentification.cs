#nullable enable 
using System;
using System.Collections.Generic;
using MassSpectrometry;

namespace FlashLFQ
{
    /// <summary>
    /// A peuso-identification object that stores the information of a peptide identification, use for peak tracking
    /// The only difference is that it has a time shift from alignment
    /// </summary>
    internal class MovedIdentification : Identification, IEquatable<Identification>
    {
        /// <summary>
        /// The time shift from alignment
        /// ex. if the time shift is 0.5, the identification is 0.5 minutes later than the original identification
        /// </summary>
        public readonly double TimeShift;

        /// <summary>
        /// A copy of <paramref name="id"/>, moved by <paramref name="timeShift"/> minutes. Everything else is carried over:
        /// match-between-runs chooses its donors by the copy's q-value and score.
        /// </summary>
        public MovedIdentification(Identification id, double timeShift)
            : base(id.FileInfo, id.BaseSequence, id.ModifiedSequence, id.MonoisotopicMass, id.Ms2RetentionTimeInMinutes + timeShift,
                id.PrecursorChargeState, new List<ProteinGroup>(id.ProteinGroups), id.OptionalChemicalFormula, id.UseForProteinQuant,
                id.PsmScore, id.QValue, id.IsDecoy, id.DigestionAgentName)
        {
            PeakfindingMass = id.PeakfindingMass;
            TimeShift = timeShift;
        }

        /// <summary>
        /// Check moved identification is equal to the original identification
        /// Equalities are based on the base sequence, modified sequence, and use for protein quant
        /// </summary>
        /// <param name="id"></param>
        /// <returns></returns>
        public bool Equals(Identification? id)
        {
            if (id is null) return false;
            if (ReferenceEquals(this, id)) return true;
            if (BaseSequence != id.BaseSequence || 
                ModifiedSequence != id.ModifiedSequence || 
                UseForProteinQuant != id.UseForProteinQuant)
            {
                return false;
            }
            return true;
        }
    }
}
