using System;
using System.Collections.Concurrent;
using System.Collections.Generic;
using System.ComponentModel;
using System.Linq;
using System.Reflection;
using System.Threading;
using System.Threading.Tasks;
using NUnit.Framework;
using Omics.Modifications;
using Omics.SequenceConversion;
using PredictionClients.Koina.AbstractClasses;
using Proteomics;
using Proteomics.ProteolyticDigestion;
using Readers.ProForma;

namespace Test.KoinaTests
{
    [TestFixture]
    public class KoinaValidatedSequenceRoundTripTests
    {
        private const string Residues = "ACDEFGHIKLMNPQRSTVWY";
        private const double MassTolerance = 0.01;

        private static readonly Lazy<List<(PeptideWithSetModifications Peptide, double ModificationMass)>> Digests = new(() =>
            Mods.AllProteinModsList
                .Where(m => m.MonoisotopicMass.HasValue && m.Target != null && m.Target.ToString().Length == 1
                    && (Residues.Contains(m.Target.ToString()) || m.Target.ToString() == "X"))
                .SelectMany(m =>
                {
                    var target = m.Target.ToString() == "X" ? "A" : m.Target.ToString();
                    var protein = m.LocationRestriction switch
                    {
                        "N-terminal." => $"{target}GLSDEFK",
                        "C-terminal." => $"GLSDEF{target}",
                        "Peptide C-terminal." => $"GLSDEF{target}AGLSDEFK",
                        _ => $"GLS{target}DEFK"
                    };
                    return new Protein(protein, "P")
                        .Digest(new DigestionParams("trypsin", maxMissedCleavages: 1, minPeptideLength: 1, maxModsForPeptides: 1),
                            new List<Modification>(), new List<Modification> { m })
                        .Where(p => p.AllModsOneIsNterminus.Count == 1)
                        .Select(p => (p, m.MonoisotopicMass!.Value));
                })
                .DistinctBy(d => d.p.FullSequence)
                .ToList());

        [Test]
        public void ValidatedFullSequence_RoundTripsToTheDigestedPeptide_FullSequence() =>
            AssertRoundTrips(p => p.FullSequence, null, minimumAccepted: 1000, asWritten: true);

        [Test]
        public void ValidatedFullSequence_RoundTripsToTheDigestedPeptide_ProForma() =>
            AssertRoundTrips(p => p.ToProFormaString(), ProFormaSequenceParser.Instance, minimumAccepted: 1000, validatedAsWritten: true);

        [Test]
        public void ValidatedFullSequence_RoundTripsToTheDigestedPeptide_MassShifts() =>
            AssertRoundTrips(p => p.FullSequenceWithMassShifts, MassShiftSequenceParser.Instance, minimumAccepted: 1000);

        [Test]
        public void ValidatedFullSequence_AfterRemovingIncompatibleModifications_RoundTrips_FullSequence() =>
            AssertRoundTrips(p => p.FullSequence, null, minimumAccepted: 1000, asWritten: true,
                mode: SequenceConversionHandlingMode.RemoveIncompatibleElements);

        [Test]
        public void ValidatedFullSequence_AfterRemovingIncompatibleModifications_RoundTrips_ProForma() =>
            AssertRoundTrips(p => p.ToProFormaString(), ProFormaSequenceParser.Instance, minimumAccepted: 1000, validatedAsWritten: true,
                mode: SequenceConversionHandlingMode.RemoveIncompatibleElements);

        [Test]
        public void ValidatedFullSequence_AfterRemovingIncompatibleModifications_RoundTrips_MassShifts() =>
            AssertRoundTrips(p => p.FullSequenceWithMassShifts, MassShiftSequenceParser.Instance, minimumAccepted: 1000,
                mode: SequenceConversionHandlingMode.RemoveIncompatibleElements);

        private static IEnumerable<(object Model, Func<double, bool> CouldAccept)> ModelsByPolicy(SequenceConversionHandlingMode mode)
        {
            var unimodMasses = Mods.UnimodModifications
                .Where(m => m.MonoisotopicMass.HasValue && m.DatabaseReference != null)
                .SelectMany(m => m.DatabaseReference
                    .Where(reference => reference.Key.Equals("Unimod", StringComparison.OrdinalIgnoreCase))
                    .SelectMany(reference => reference.Value)
                    .Select(id => (Ok: int.TryParse(id, out var unimodId), Id: unimodId, Mass: m.MonoisotopicMass!.Value)))
                .Where(entry => entry.Ok)
                .GroupBy(entry => entry.Id)
                .ToDictionary(g => g.Key, g => g.First().Mass);

            var models = typeof(FragmentIntensityModel).Assembly.GetTypes()
                .Where(t => !t.IsAbstract && typeof(FragmentIntensityModel).IsAssignableFrom(t))
                .OrderBy(t => t.FullName)
                .Select(t =>
                {
                    var ctor = t.GetConstructors().First(c => c.GetParameters().All(p => p.HasDefaultValue));
                    return ctor.Invoke(ctor.GetParameters()
                        .Select(p => p.ParameterType == typeof(SequenceConversionHandlingMode) ? mode : p.DefaultValue).ToArray());
                });

            foreach (var group in models.GroupBy(PolicyKey))
            {
                var model = group.First();
                var acceptsAll = (bool)model.GetType().GetProperty("AcceptsAllUnimodModifications")!.GetValue(model)!;
                var allowedIds = (IReadOnlySet<int>)model.GetType().GetProperty("AllowedUnimodIds")!.GetValue(model)!;
                if (!acceptsAll && allowedIds.Count == 0)
                    continue;
                var allowed = allowedIds.Where(unimodMasses.ContainsKey).Select(id => unimodMasses[id]).ToList();
                Assert.That(acceptsAll || allowed.Count > 0, Is.True, $"no UNIMOD masses found for {model.GetType().Name}'s allowed ids");
                yield return (model, acceptsAll ? _ => true : mass => allowed.Any(a => Math.Abs(a - mass) <= 2 * MassTolerance));
            }
        }

        private static string PolicyKey(object model)
        {
            var type = model.GetType();
            var acceptsAll = (bool)type.GetProperty("AcceptsAllUnimodModifications")!.GetValue(model)!;
            var allowed = (IReadOnlySet<int>)type.GetProperty("AllowedUnimodIds")!.GetValue(model)!;
            var required = (IReadOnlySet<int>?)type.GetProperty("RequiredNTerminalUnimodIds")!.GetValue(model);
            return $"{(acceptsAll ? "all" : string.Join(",", allowed.Order()))}|{(required == null ? "-" : string.Join(",", required.Order()))}";
        }

        private static void AssertRoundTrips(Func<PeptideWithSetModifications, string> write, ISequenceParser? parser, int minimumAccepted,
            bool asWritten = false, bool validatedAsWritten = false,
            SequenceConversionHandlingMode mode = SequenceConversionHandlingMode.ReturnNull)
        {
            var removes = mode == SequenceConversionHandlingMode.RemoveIncompatibleElements;
            var failures = new ConcurrentBag<string>();
            int accepted = 0, removed = 0;
            var work = ModelsByPolicy(mode)
                .SelectMany(policy => Digests.Value.Where(d => removes || policy.CouldAccept(d.ModificationMass))
                    .Select(d => (policy.Model, d.Peptide, d.ModificationMass)))
                .ToList();

            Parallel.ForEach(work, item =>
            {
                var (model, peptide, modificationMass) = item;
                var name = model.GetType().Name;
                var sequence = write(peptide);
                var validated = Clean(model, sequence, parser, out var payload);
                if (validated == null || payload == null)
                    return;
                Interlocked.Increment(ref accepted);
                var kept = !removes || payload.Contains('[');
                if (!kept)
                    Interlocked.Increment(ref removed);
                var expected = kept ? sequence : peptide.BaseSequence;
                if ((asWritten || validatedAsWritten || !kept) && validated != expected)
                    failures.Add($"{name}: {sequence} validated as {validated}");

                var again = Clean(model, validated, parser, out var payloadAgain);
                if (again == null || payloadAgain != payload)
                {
                    failures.Add($"{name}: {sequence} -> {validated} sends {payload}, re-cleaned sends {payloadAgain ?? "nothing"}");
                    return;
                }

                var mass = peptide.MonoisotopicMass - (kept ? 0 : modificationMass);
                var positions = kept ? peptide.AllModsOneIsNterminus.Keys.Order().ToList() : new List<int>();
                foreach (var (source, text) in kept ? new[] { ("validated", validated), ("input", sequence) } : new[] { ("validated", validated) })
                {
                    var built = Build(model, text, parser);
                    if (built.Peptide == null)
                        failures.Add($"{name}: {sequence} -> {validated} sends {payload}, but its {source} sequence builds no peptide: {built.Warning}");
                    else if (Math.Abs(built.Peptide.MonoisotopicMass - mass) > MassTolerance)
                        failures.Add($"{name}: {sequence} ({source}) built with mass off by {built.Peptide.MonoisotopicMass - mass:F4}");
                    else if (!built.Peptide.AllModsOneIsNterminus.Keys.Order().SequenceEqual(positions))
                        failures.Add($"{name}: {sequence} ({source}) built with modifications at {string.Join(",", built.Peptide.AllModsOneIsNterminus.Keys.Order())} " +
                            $"instead of {string.Join(",", positions)}");
                    else if (asWritten && built.Peptide.FullSequence != expected)
                        failures.Add($"{name}: {sequence} ({source}) labeled {built.Peptide.FullSequence}");
                }
            });

            TestContext.Out.WriteLine($"{Digests.Value.Count} digested peptides, {work.Count} checks, {accepted} accepted, {removed} with the modification removed, {failures.Count} failures");
            foreach (var line in failures.Order().Take(500))
                TestContext.Out.WriteLine(line);
            Assert.That(accepted, Is.GreaterThanOrEqualTo(minimumAccepted), "the corpus should exercise the models");
            if (removes)
                Assert.That(removed, Is.GreaterThanOrEqualTo(1000), "the corpus should exercise removal");
            Assert.That(failures, Is.Empty);
        }

        private static (PeptideWithSetModifications? Peptide, string? Warning) Build(object model, string sequence, ISequenceParser? parser)
        {
            var args = new object?[] { sequence, parser, null };
            var peptide = (PeptideWithSetModifications?)typeof(FragmentIntensityModel)
                .GetMethod("TryBuildPeptide", BindingFlags.NonPublic | BindingFlags.Instance)!.Invoke(model, args);
            return (peptide, ((WarningException?)args[2])?.Message);
        }

        private static string? Clean(object model, string sequence, ISequenceParser? parser, out string? payload)
        {
            var type = model.GetType();
            var tryClean = type.GetMethod("TryCleanSequence", BindingFlags.NonPublic | BindingFlags.Instance)!;
            var args = new object?[] { sequence, parser, null, null };
            var validated = (string?)tryClean.Invoke(model, args);
            payload = (string?)args[2];
            return validated;
        }
    }
}
