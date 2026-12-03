#nullable enable
using System;
namespace TopDownSimulator.Model;

/// <summary>
/// Parameter vector θ_p for a single proteoform in the forward model
/// I(s, b) = Σ_p A_p · g_p(t_s) · Σ_z f_p(z) · φ(b; M_p, z, σ_m) + ε.
/// </summary>
/// <param name="CoalescenceWidthFactor">This proteoform's factor on the coalescence width scale
/// (<see cref="ChargeStateCoalescence"/>): its merged charge states are rendered with σ multiplied by it. Real merged peaks
/// vary by protein, not by mass (0.45-0.83x the envelope ⊕ instrument width on the Pierce standards at R 17,500 and on an
/// Exploris 240 at 15,000). 1 renders exactly as without it.</param>
public sealed record ProteoformModel(
    double MonoisotopicMass,
    double Abundance,
    EmgProfile RtProfile,
    IChargeStateDistribution ChargeDistribution,
    string? Identifier = null,
    double CoalescenceWidthFactor = 1)
{
    private readonly double _coalescenceWidthFactor = CheckWidthFactor(CoalescenceWidthFactor);

    public double CoalescenceWidthFactor { get => _coalescenceWidthFactor; init => _coalescenceWidthFactor = CheckWidthFactor(value); }

    private static double CheckWidthFactor(double factor) => factor > 0 && double.IsFinite(factor)
        ? factor
        : throw new ArgumentOutOfRangeException(nameof(CoalescenceWidthFactor), factor, "The coalescence width factor must be finite and positive.");
}
