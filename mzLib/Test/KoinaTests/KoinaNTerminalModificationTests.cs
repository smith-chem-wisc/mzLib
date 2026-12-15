using System;
using System.Collections.Generic;
using System.ComponentModel;
using System.Diagnostics.CodeAnalysis;
using System.Reflection;
using NUnit.Framework;
using Omics.SequenceConversion;
using PredictionClients.Koina.SupportedModels.CCSModels;
using PredictionClients.Koina.SupportedModels.FragmentIntensityModels;
using PredictionClients.Koina.SupportedModels.RetentionTimeModels;

namespace Test.KoinaTests
{
    /// <summary>
    /// Koina reads an N-terminal modification only with a dash after it. The models that take any modification and write
    /// none must refuse it, as they refused MetaMorpheus's names before #1645, not send it to be misread.
    /// </summary>
    [TestFixture]
    [ExcludeFromCodeCoverage]
    public class KoinaNTerminalModificationTests
    {
        private static IEnumerable<TestCaseData> ModelsWithoutADash(SequenceConversionHandlingMode mode)
        {
            yield return new TestCaseData(new AlphaPeptDeepRTGeneric(mode)).SetArgDisplayNames("AlphaPeptDeepRT");
            yield return new TestCaseData(new DeeplcHelaHf(mode)).SetArgDisplayNames("DeepLC");
            yield return new TestCaseData(new AlphaPeptDeepCCSGeneric(mode)).SetArgDisplayNames("AlphaPeptDeepCCS");
            yield return new TestCaseData(new IM2Deep(mode)).SetArgDisplayNames("IM2Deep");
            yield return new TestCaseData(new AlphaPeptDeepMs2Generic(mode)).SetArgDisplayNames("AlphaPeptDeepMs2");
            yield return new TestCaseData(new Ms2PipHCD2021(mode)).SetArgDisplayNames("Ms2PipHCD2021");
            yield return new TestCaseData(new Ms2PipImmunoHCD(mode)).SetArgDisplayNames("Ms2PipImmunoHCD");
            yield return new TestCaseData(new Ms2PipTTOF5600(mode)).SetArgDisplayNames("Ms2PipTTOF5600");
            yield return new TestCaseData(new Ms2PipTimsTOF2023(mode)).SetArgDisplayNames("Ms2PipTimsTOF2023");
            yield return new TestCaseData(new Ms2PipTimsTOF2024(mode)).SetArgDisplayNames("Ms2PipTimsTOF2024");
        }

        private static IEnumerable<TestCaseData> ModelsWithADash()
        {
            yield return new TestCaseData(new Ms2PipCIDTMT()).SetArgDisplayNames("Ms2PipCIDTMT");
            yield return new TestCaseData(new Ms2PipITRAQPhospho()).SetArgDisplayNames("Ms2PipITRAQPhospho");
            yield return new TestCaseData(new Prosit2025Intensity40PTM()).SetArgDisplayNames("Prosit2025Intensity40PTM");
            yield return new TestCaseData(new Prosit2025iRT40PTM()).SetArgDisplayNames("Prosit2025iRT40PTM");
        }

        private static string? Clean(object model, string sequence, out string? apiSequence, out string? warning)
        {
            var arguments = new object?[] { sequence, null, null, null };
            var result = model.GetType().GetMethod("TryCleanSequence", BindingFlags.Instance | BindingFlags.NonPublic)!.Invoke(model, arguments);
            apiSequence = (string?)arguments[2];
            warning = ((WarningException?)arguments[3])?.Message;
            return (string?)result;
        }

        [TestCaseSource(nameof(ModelsWithoutADash), new object[] { SequenceConversionHandlingMode.ReturnNull })]
        public void AnNTerminalModificationIsRefusedByName(object model)
        {
            foreach (string acetyl in new[] { "[Common Biological:Acetylation on X]", "[Unimod:Acetyl on X]" })
            {
                Assert.That(Clean(model, acetyl + "AEPTIDEK", out var apiSequence, out var warning), Is.Null, acetyl);
                Assert.That(apiSequence, Is.Null, acetyl);
                Assert.That(warning, Does.Contain("Acetyl"), acetyl);
            }
        }

        [TestCaseSource(nameof(ModelsWithoutADash), new object[] { SequenceConversionHandlingMode.RemoveIncompatibleElements })]
        public void AnNTerminalModificationIsRemovedWithAWarningWhenAsked(object model)
        {
            Assert.That(Clean(model, "[Common Biological:Acetylation on X]AEPTIDEK", out var apiSequence, out var warning), Is.EqualTo("AEPTIDEK"));
            Assert.That(apiSequence, Is.EqualTo("AEPTIDEK"));
            Assert.That(warning, Does.Contain("Acetylation"));
        }

        [TestCaseSource(nameof(ModelsWithoutADash), new object[] { SequenceConversionHandlingMode.ReturnNull })]
        public void AModificationOnAResidueIsStillTakenByItsMetaMorpheusName(object model)
        {
            Assert.That(Clean(model, "PEPS[Common Biological:Phosphorylation on S]TIDEK", out var apiSequence, out _), Is.Not.Null);
            Assert.That(apiSequence, Is.EqualTo("PEPS[UNIMOD:21]TIDEK"));
        }

        [TestCaseSource(nameof(ModelsWithADash))]
        public void AModelThatWritesTheDashStillTakesAnNTerminalLabel(object model)
        {
            Assert.That(Clean(model, "[Unimod:TMT6plex on X]AEPTIDEK", out var apiSequence, out _), Is.Not.Null);
            Assert.That(apiSequence, Is.EqualTo("[UNIMOD:737]-AEPTIDEK"));
        }
    }
}
