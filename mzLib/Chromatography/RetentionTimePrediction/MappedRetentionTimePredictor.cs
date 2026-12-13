using System.Globalization;
using Chromatography.RetentionTimeCalibration;
using MzLibUtil;

namespace Chromatography.RetentionTimePrediction;

/// <summary>
/// Another predictor's values read through a fixed monotone map, for example Chronologer's % acetonitrile onto a
/// library's iRT scale, so a library built with it stays on the scale its search constants assume.
/// </summary>
/// <remarks>
/// <para>
/// The map is an <see cref="IrtCalibrationModel"/>: strictly increasing, piecewise linear, and continued beyond its rows
/// by its end slopes, never clamped (a clamp would tie predictions, which calibration reads as a flat stretch).
/// </para>
/// <para>
/// This is a decorator rather than a subclass because <c>RetentionTimePredictor.PredictRetentionTimeEquivalent</c> is not
/// virtual. It owns the predictor it wraps only when told to (<c>ownsInner</c>): one built by
/// <see cref="RetentionTimePredictorFactory"/> does, one wrapped around a shared predictor does not.
/// </para>
/// </remarks>
public sealed class MappedRetentionTimePredictor : IRetentionTimePredictor
{
    private readonly IRetentionTimePredictor _inner;
    private readonly IrtCalibrationModel _map;
    private readonly bool _ownsInner;
    private bool _disposed;

    /// <param name="inner">The predictor whose values are mapped.</param>
    /// <param name="map">The monotone map from its values to the target scale.</param>
    /// <param name="predictorName">The name, which should say the values are mapped and onto what.</param>
    /// <param name="provenance">Where the map came from: what it was fitted against, and for which model.</param>
    /// <param name="ownsInner">Whether disposing this predictor disposes <paramref name="inner"/>.</param>
    /// <exception cref="ArgumentNullException">An argument is null.</exception>
    public MappedRetentionTimePredictor(IRetentionTimePredictor inner, IrtCalibrationModel map, string predictorName, string provenance,
        bool ownsInner = false)
    {
        ArgumentNullException.ThrowIfNull(inner);
        ArgumentNullException.ThrowIfNull(map);
        ArgumentNullException.ThrowIfNull(predictorName);
        ArgumentNullException.ThrowIfNull(provenance);
        _inner = inner;
        _map = map;
        PredictorName = predictorName;
        Provenance = provenance;
        _ownsInner = ownsInner;
    }

    public string PredictorName { get; }

    /// <summary>Where the map came from: what it was fitted against, and for which model.</summary>
    public string Provenance { get; }

    public SeparationType SeparationType => _inner.SeparationType;

    public double? PredictRetentionTimeEquivalent(IRetentionPredictable peptide, out RetentionTimeFailureReason? failureReason) =>
        Map(_inner.PredictRetentionTimeEquivalent(peptide, out failureReason));

    public IReadOnlyList<(double? PredictedValue, IRetentionPredictable Peptide, RetentionTimeFailureReason? FailureReason)> PredictRetentionTimeEquivalents(
        IEnumerable<IRetentionPredictable> peptides, int maxThreads = 1) =>
        _inner.PredictRetentionTimeEquivalents(peptides, maxThreads).Select(r => (Map(r.PredictedValue), r.Peptide, r.FailureReason)).ToList();

    public string? GetFormattedSequence(IRetentionPredictable peptide, out RetentionTimeFailureReason? failureReason) =>
        _inner.GetFormattedSequence(peptide, out failureReason);

    public void Dispose()
    {
        if (_disposed)
            return;
        _disposed = true;
        if (_ownsInner)
            _inner.Dispose();
    }

    private double? Map(double? value) => value is double v && double.IsFinite(v) ? _map.ToIrt(new RtMinutes(v)).Value : value;

    /// <summary>
    /// A map table: lines starting with # are its provenance; then a header line; then one row per knot, the source value
    /// and the target value, tab-separated, both strictly increasing. Beyond the rows the map continues by the first and
    /// last segments' slopes.
    /// </summary>
    /// <exception cref="FormatException">A row does not parse, there are fewer than two rows, or the rows do not rise.</exception>
    internal static IrtCalibrationModel ParseMapTable(string text, out string provenance)
    {
        ArgumentNullException.ThrowIfNull(text);
        var lines = text.Split('\n').Select(l => l.TrimEnd('\r')).Where(l => l.Length > 0).ToList();
        provenance = string.Join(" ", lines.Where(l => l.StartsWith('#')).Select(l => l.TrimStart('#').Trim()));
        var rows = lines.Where(l => !l.StartsWith('#')).Skip(1).Select(l =>
        {
            var f = l.Split('\t');
            if (f.Length != 2 || !double.TryParse(f[0], NumberStyles.Float, CultureInfo.InvariantCulture, out double x)
                || !double.TryParse(f[1], NumberStyles.Float, CultureInfo.InvariantCulture, out double y))
                throw new FormatException($"Not a map row (source, target): '{l}'.");
            return (X: x, Y: y);
        }).ToList();
        if (rows.Count < 2)
            throw new FormatException("A map needs at least two rows.");
        for (int i = 1; i < rows.Count; i++)
            if (!(rows[i].X > rows[i - 1].X) || !(rows[i].Y > rows[i - 1].Y))
                throw new FormatException($"A map must rise strictly: row {i + 1} does not.");
        double slopeBefore = (rows[1].Y - rows[0].Y) / (rows[1].X - rows[0].X);
        double slopeAfter = (rows[^1].Y - rows[^2].Y) / (rows[^1].X - rows[^2].X);
        return new IrtCalibrationModel(IrtCalibrationKind.Lowess, rows.Select(r => r.X).ToArray(), rows.Select(r => r.Y).ToArray(), slopeBefore, slopeAfter);
    }
}