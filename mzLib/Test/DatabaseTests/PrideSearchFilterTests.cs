using NUnit.Framework;
using System;
using System.Collections.Generic;
using System.Diagnostics.CodeAnalysis;
using System.Linq;
using System.Net;
using System.Net.Http;
using System.Text;
using System.Threading;
using System.Threading.Tasks;
using MzLibUtil;
using UsefulProteomicsDatabases;

namespace Test.DatabaseTests;

/// <summary>
/// The validated filter of <see cref="PrideArchiveClient.SearchProjectsAsync(string, PrideSearchFilter, int, CancellationToken)"/>
/// and <see cref="PrideArchiveClient.GetProjectFacetsAsync"/>, offline.
/// </summary>
[TestFixture]
[ExcludeFromCodeCoverage]
public class PrideSearchFilterTests
{
    /// <summary>
    /// PRIDE's archive-wide facets, captured from <c>facet/projects?facetPageSize=100</c> on 2026-12-22. Trimmed, not
    /// edited: each field keeps a few of its labels. It shows what the parser must survive: the numeric ranges
    /// (<c>qcMs2Spectra</c> and two more), a blank label, and labels that differ only in case.
    /// </summary>
    private const string FacetsJson = """
        {"qcMs2Spectra":{"min":0,"max":5256179,"count":10555},
         "softwares":{"TOPP software":115,"MS-GF+":258},
         "qcMs1Spectra":{"min":0,"max":340400,"count":10555},
         "keywords":{"":703,"Heart":215},
         "experimentTypes":{"Metaproteomics":65,"SomaScan affinity proteomics":2},
         "projectTags":{"Replicated":19,"replicated":21},
         "diseases":{"Prostate carcinoma":43,"Parkinson's disease":182},
         "submissionDate":{"2012":165,"2023":4914},
         "allCountries":{},
         "updatedDate":{"2012":138,"2023":4921},
         "qcRunDuration":{"min":0,"max":720,"count":10555},
         "submissionType":{"COMPLETE":7225,"PRIDE":524,"PARTIAL":35687},
         "instruments":{"Orbitrap Eclipse":1347,"ultraflex":147},
         "qcAcquisitionMethods":{"Data-dependent acquisition":9406,"Data-independent acquisition":667,"Not determined":656},
         "otherOmicsLinks":{"ArrayExpress":508,"MetaboLights":232},
         "qcMs2Resolutions":{"High resolution":7828,"Low resolution":3212,"Not determined":62},
         "quantificationMethods":{"Stable isotope ratio":17,"Mascot score":4},
         "organisms":{"Mus musculus (mouse)":7413,"Xenopus laevis (african clawed frog)":144},
         "organismsPart":{"Heart":831,"Cerebellum":54},
         "qcAvailable":{"Run QC available":10555},
         "publicationDate":{"2012":182,"2023":4625},
         "experimentalFactors":{},
         "additionalAttributes":{}}
        """;

    /// <summary>Records the requests as they go on the wire, and answers facets and searches separately.</summary>
    private sealed class PrideStub : HttpMessageHandler
    {
        public List<string> Facets { get; } = new();
        public List<string> Searches { get; } = new();
        public Func<string, string> FacetAnswer { get; init; } = _ => FacetsJson;
        public Func<string, string[]> SearchAnswer { get; init; } = _ => new[] { "PXD000001" };
        public HttpStatusCode FacetStatus { get; init; } = HttpStatusCode.OK;

        protected override Task<HttpResponseMessage> SendAsync(HttpRequestMessage request, CancellationToken cancellationToken)
        {
            string uri = request.RequestUri.AbsoluteUri;
            if (uri.Contains("/facet/projects?"))
            {
                Facets.Add(uri);
                return Task.FromResult(new HttpResponseMessage(FacetStatus) { Content = new StringContent(FacetAnswer(uri), Encoding.UTF8, "application/json") });
            }
            Searches.Add(uri);
            string[] accessions = SearchAnswer(uri);
            var response = new HttpResponseMessage(HttpStatusCode.OK)
            {
                Content = new StringContent("[" + string.Join(",", accessions.Select(a => $$"""{"accession":"{{a}}"}""")) + "]", Encoding.UTF8, "application/json")
            };
            response.Headers.TryAddWithoutValidation("total_records", accessions.Length.ToString());
            return Task.FromResult(response);
        }
    }

    private static PrideArchiveClient ClientFor(PrideStub stub) => new(new HttpClient(stub)) { MaxRetries = 0 };

    private static string Labels(string field, params string[] labels) =>
        "{\"" + field + "\":{" + string.Join(",", labels.Select(l => $"\"{l}\":3")) + "}}";

    // ---- what is sent ---------------------------------------------------------

    [Test]
    public async Task Search_KeywordAndConditions_ChecksEachThenSendsOneFilter()
    {
        var stub = new PrideStub();
        using var client = ClientFor(stub);
        var filter = new PrideSearchFilter()
            .Where(PrideSearchField.Organism, "Mus musculus (mouse)")
            .Where(PrideSearchField.Instrument, "Orbitrap Eclipse");

        List<PrideProjectSearchResult> hits = await client.SearchProjectsAsync("liver", filter);

        const string root = PrideArchiveClient.DefaultBaseAddress;
        Assert.That(hits.Select(h => h.Accession), Is.EqualTo(new[] { "PXD000001" }));
        Assert.That(stub.Facets, Is.EqualTo(new[]
        {
            root + "facet/projects?filter=organisms==Mus%20musculus%20%28mouse%29&facetPageSize=100",
            root + "facet/projects?filter=instruments==Orbitrap%20Eclipse&facetPageSize=100",
        }));
        Assert.That(stub.Searches, Is.EqualTo(new[]
        {
            root + "search/projects?keyword=liver&filter=organisms==Mus%20musculus%20%28mouse%29,instruments==Orbitrap%20Eclipse&pageSize=100&page=0",
        }));
    }

    [TestCase(null)]
    [TestCase("")]
    [TestCase("  ")]
    public async Task Search_FilterWithoutKeyword_SendsNoKeyword(string keyword)
    {
        var stub = new PrideStub();
        using var client = ClientFor(stub);

        await client.SearchProjectsAsync(keyword, new PrideSearchFilter().Where(PrideSearchField.Instrument, "Orbitrap Eclipse"));

        Assert.That(stub.Searches.Single(), Does.EndWith("search/projects?filter=instruments==Orbitrap%20Eclipse&pageSize=100&page=0"));
    }

    [Test]
    public void Search_NeitherKeywordNorCondition_ThrowsWithoutARequest()
    {
        var stub = new PrideStub();
        using var client = ClientFor(stub);

        Assert.ThrowsAsync<ArgumentException>(() => client.SearchProjectsAsync(null, filter: null));
        Assert.ThrowsAsync<ArgumentException>(() => client.SearchProjectsAsync(" ", new PrideSearchFilter()));
        Assert.That(stub.Facets.Count + stub.Searches.Count, Is.Zero);
    }

    [Test]
    public async Task Search_EmptyFilter_IsAKeywordSearch()
    {
        var stub = new PrideStub();
        using var client = ClientFor(stub);

        await client.SearchProjectsAsync("liver", new PrideSearchFilter());

        Assert.That(stub.Facets, Is.Empty);
        Assert.That(stub.Searches.Single(), Does.EndWith("search/projects?keyword=liver&pageSize=100&page=0"));
    }

    [Test]
    public void Search_BadPageSizeOrKeyword_ThrowsBeforeTheFilterIsChecked()
    {
        var stub = new PrideStub();
        using var client = ClientFor(stub);
        var filter = new PrideSearchFilter().Where(PrideSearchField.Instrument, "Orbitrap Eclipse");

        Assert.ThrowsAsync<ArgumentOutOfRangeException>(() => client.SearchProjectsAsync("liver", filter, 0));
        Assert.ThrowsAsync<ArgumentException>(() => client.SearchProjectsAsync(new string('a', PrideArchiveClient.MaxKeywordLength + 1), filter));
        Assert.That(stub.Facets, Is.Empty);
    }

    // ---- the check against PRIDE ----------------------------------------------

    [Test]
    public void Search_ValuePrideDoesNotHave_ThrowsNamingItAndNeverSearches()
    {
        // PRIDE answers a filter on such a value with an empty facet and, in a search, with nothing: 200 both times.
        var stub = new PrideStub { FacetAnswer = _ => """{"instruments":{}}""" };
        using var client = ClientFor(stub);

        var e = Assert.ThrowsAsync<ArgumentException>(() => client.SearchProjectsAsync("liver",
            new PrideSearchFilter().Where(PrideSearchField.Instrument, "Orbitrap Eclipsed")));

        Assert.That(e.Message, Does.Contain("Instrument 'Orbitrap Eclipsed'"));
        Assert.That(stub.Searches, Is.Empty);
    }

    [Test]
    public void Search_OnlyOtherLabelsMatched_IsNotTakenForTheValue()
    {
        var stub = new PrideStub { FacetAnswer = _ => Labels("instruments", "Orbitrap Eclipse", "Q Exactive") };
        using var client = ClientFor(stub);

        Assert.ThrowsAsync<ArgumentException>(() => client.SearchProjectsAsync(null,
            new PrideSearchFilter().Where(PrideSearchField.Instrument, "Orbitrap")));
    }

    [Test]
    public async Task Search_SameConditionAgain_IsCheckedOncePerClientInAnyCase()
    {
        var stub = new PrideStub();
        using var client = ClientFor(stub);

        await client.SearchProjectsAsync("liver", new PrideSearchFilter().Where(PrideSearchField.Instrument, "orbitrap eclipse"));
        await client.SearchProjectsAsync("heart", new PrideSearchFilter().Where(PrideSearchField.Instrument, "Orbitrap Eclipse"));
        await client.SearchProjectsAsync("heart", new PrideSearchFilter().Where(PrideSearchField.OrganismPart, "Heart"));
        await client.SearchProjectsAsync("heart", new PrideSearchFilter().Where(PrideSearchField.Keyword, "Heart"));

        Assert.That(stub.Facets, Has.Count.EqualTo(3), "one check per field and value");
        Assert.That(stub.Searches, Has.Count.EqualTo(4));
    }

    [Test]
    public void Search_RefusedValue_IsAskedAboutAgain()
    {
        var stub = new PrideStub { FacetAnswer = _ => """{"instruments":{}}""" };
        using var client = ClientFor(stub);
        var filter = new PrideSearchFilter().Where(PrideSearchField.Instrument, "nonsense");

        Assert.ThrowsAsync<ArgumentException>(() => client.SearchProjectsAsync(null, filter));
        Assert.ThrowsAsync<ArgumentException>(() => client.SearchProjectsAsync(null, filter));
        Assert.That(stub.Facets, Has.Count.EqualTo(2));
    }

    [Test]
    public void Search_CheckFails_IsAnOutageNotABadValue()
    {
        var stub = new PrideStub { FacetStatus = HttpStatusCode.ServiceUnavailable };
        using var client = ClientFor(stub);

        var e = Assert.ThrowsAsync<HttpRequestException>(() => client.SearchProjectsAsync("liver",
            new PrideSearchFilter().Where(PrideSearchField.Instrument, "Orbitrap Eclipse")));

        Assert.That(e.Message, Does.Contain("failed with status 503"));
        Assert.That(stub.Searches, Is.Empty);
    }

    [Test]
    public void Search_FacetGoneFromPride_IsABrokenContract()
    {
        // PRIDE ignores a filter on a field it does not know and returns every project, so this must not pass.
        var stub = new PrideStub { FacetAnswer = _ => """{"organisms":{"Homo sapiens (human)":20720}}""" };
        using var client = ClientFor(stub);

        Assert.ThrowsAsync<MzLibException>(() => client.SearchProjectsAsync("liver",
            new PrideSearchFilter().Where(PrideSearchField.Instrument, "Orbitrap Eclipse")));
        Assert.That(stub.Searches, Is.Empty);
    }

    [Test]
    public async Task Search_ValueCutOffAFullList_IsAccepted()
    {
        string[] others = Enumerable.Range(0, 100).Select(i => $"Organism {i}").ToArray();
        var stub = new PrideStub { FacetAnswer = _ => Labels("organisms", others) };
        using var client = ClientFor(stub);

        await client.SearchProjectsAsync(null, new PrideSearchFilter().Where(PrideSearchField.Organism, "Rare organism"));

        Assert.That(stub.Searches, Has.Count.EqualTo(1));
        foreach (string value in new[] { "Rare organism+", "Organism*" })
        {
            var e = Assert.ThrowsAsync<ArgumentException>(() => client.SearchProjectsAsync(null,
                new PrideSearchFilter().Where(PrideSearchField.Organism, value)));
            Assert.That(e.Message, Does.Contain("cannot confirm"), "with a wildcard, something else may be what matched");
        }
    }

    // ---- characters PRIDE does not take literally -------------------------------

    [TestCase(PrideSearchField.Software, "MS-GF+", "softwares==MS-GF%3F")]
    [TestCase(PrideSearchField.ProjectTag, "Covid-19, sars-cov-2", "projectTags==Covid-19%3F%20sars-cov-2")]
    [TestCase(PrideSearchField.Keyword, "a==b", "keywords==a%3F%3Fb")]
    [TestCase(PrideSearchField.Disease, "Nt=normal;ac=pato:0000461", "diseases==Nt%3Dnormal%3Bac%3Dpato%3A0000461")]
    [TestCase(PrideSearchField.Keyword, "A&B", "keywords==A%26B")]
    public async Task Search_SpecialCharacters_AreSentInAFormPrideMatches(PrideSearchField field, string value, string clause)
    {
        var stub = new PrideStub { FacetAnswer = _ => Labels(clause.Split("==")[0], value) };
        using var client = ClientFor(stub);

        await client.SearchProjectsAsync(null, new PrideSearchFilter().Where(field, value));

        Assert.That(stub.Facets.Single(), Does.Contain($"?filter={clause}&"));
        Assert.That(stub.Searches.Single(), Does.Contain($"?filter={clause}&"));
    }

    [Test]
    public void Search_WildcardWouldAlsoMatchAnotherLabel_Throws()
    {
        var stub = new PrideStub { FacetAnswer = _ => Labels("instruments", "TripleTOF 5600+", "TripleTOF 5600x", "Q Exactive") };
        using var client = ClientFor(stub);

        var e = Assert.ThrowsAsync<ArgumentException>(() => client.SearchProjectsAsync(null,
            new PrideSearchFilter().Where(PrideSearchField.Instrument, "TripleTOF 5600+")));

        Assert.That(e.Message, Does.Contain("'TripleTOF 5600x'"));
        Assert.That(stub.Searches, Is.Empty);
    }

    [Test]
    public async Task Search_LongerLabelBesideAWildcardValue_IsNotAmbiguous()
    {
        // one project can carry both, and the wildcard matches whole labels only
        var stub = new PrideStub { FacetAnswer = _ => Labels("instruments", "TripleTOF 5600+", "TripleTOF 5600 system") };
        using var client = ClientFor(stub);

        await client.SearchProjectsAsync(null, new PrideSearchFilter().Where(PrideSearchField.Instrument, "TripleTOF 5600+"));

        Assert.That(stub.Searches, Has.Count.EqualTo(1));
    }

    [TestCase("Orbitrap*")]
    [TestCase("Orbitrap Eclips?")]
    public void Search_CallersOwnWildcard_IsNotAWildcard(string value)
    {
        // PRIDE would match these; the caller asked for a label that does not exist.
        var stub = new PrideStub();
        using var client = ClientFor(stub);

        Assert.ThrowsAsync<ArgumentException>(() => client.SearchProjectsAsync(null,
            new PrideSearchFilter().Where(PrideSearchField.Instrument, value)));
        Assert.That(stub.Searches, Is.Empty);
    }

    // ---- WhereAny ---------------------------------------------------------------

    [Test]
    public async Task Search_AnyOfSeveral_SearchesPerValueAndMergesOnAccession()
    {
        var stub = new PrideStub
        {
            SearchAnswer = uri => uri.Contains("COMPLETE") ? new[] { "PXD000001", "PXD000002" } : new[] { "PXD000002", "PXD000003" }
        };
        using var client = ClientFor(stub);
        var filter = new PrideSearchFilter()
            .WhereAny(PrideSearchField.SubmissionType, "COMPLETE", "PRIDE", "complete")
            .Where(PrideSearchField.OrganismPart, "Heart");

        List<PrideProjectSearchResult> hits = await client.SearchProjectsAsync(null, filter);

        Assert.That(hits.Select(h => h.Accession), Is.EqualTo(new[] { "PXD000001", "PXD000002", "PXD000003" }));
        Assert.That(stub.Searches.Select(u => u.Split('?')[1]), Is.EqualTo(new[]
        {
            "filter=organismsPart==Heart,submissionType==COMPLETE&pageSize=100&page=0",
            "filter=organismsPart==Heart,submissionType==PRIDE&pageSize=100&page=0",
        }));
    }

    [Test]
    public void Search_OneOfSeveralIsUnknown_ThrowsBeforeAnySearch()
    {
        var stub = new PrideStub();
        using var client = ClientFor(stub);

        var e = Assert.ThrowsAsync<ArgumentException>(() => client.SearchProjectsAsync(null,
            new PrideSearchFilter().WhereAny(PrideSearchField.SubmissionType, "COMPLETE", "FINISHED")));

        Assert.That(e.Message, Does.Contain("'FINISHED'"));
        Assert.That(stub.Searches, Is.Empty);
    }

    // ---- building a filter --------------------------------------------------------

    [Test]
    public void Filter_BadConditions_Throw()
    {
        var filter = new PrideSearchFilter();
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentException>(() => filter.Where(PrideSearchField.Organism, null));
            Assert.Throws<ArgumentException>(() => filter.Where(PrideSearchField.Organism, " "));
            Assert.Throws<ArgumentException>(() => filter.Where(PrideSearchField.Organism, new string('a', PrideArchiveClient.MaxKeywordLength + 1)));
            Assert.Throws<ArgumentOutOfRangeException>(() => filter.Where((PrideSearchField)999, "x"));
            Assert.Throws<ArgumentException>(() => filter.WhereAny(PrideSearchField.Organism));
            Assert.Throws<ArgumentException>(() => filter.WhereAny(PrideSearchField.Organism, null));
            Assert.Throws<ArgumentException>(() => filter.WhereAny(PrideSearchField.Organism, "a", ""));
            Assert.Throws<ArgumentException>(() => filter.WhereAny(PrideSearchField.Organism, "a").WhereAny(PrideSearchField.Instrument, "b"));
        });
    }

    [Test]
    public async Task Filter_AddingACondition_LeavesTheOriginalAlone()
    {
        var stub = new PrideStub();
        using var client = ClientFor(stub);
        var mouse = new PrideSearchFilter().Where(PrideSearchField.Organism, " Mus musculus (mouse) ");
        _ = mouse.Where(PrideSearchField.Instrument, "Orbitrap Eclipse").WhereAny(PrideSearchField.OrganismPart, "Heart");

        await client.SearchProjectsAsync(null, mouse);

        Assert.That(stub.Searches.Single(), Does.Contain("?filter=organisms==Mus%20musculus%20%28mouse%29&"));
    }

    // ---- facets -------------------------------------------------------------------

    [Test]
    public async Task Facets_RealWireShape_GivesEveryFieldsLabels()
    {
        var stub = new PrideStub();
        using var client = ClientFor(stub);

        var facets = await client.GetProjectFacetsAsync();

        Assert.That(stub.Facets.Single(), Does.EndWith("facet/projects?facetPageSize=100"));
        Assert.That(facets.Keys, Is.EquivalentTo(Enum.GetValues<PrideSearchField>()), "every field, and no numeric range");
        Assert.That(facets.Values, Has.All.Not.Empty);
        Assert.Multiple(() =>
        {
            Assert.That(facets[PrideSearchField.Organism]["Mus musculus (mouse)"], Is.EqualTo(7413));
            Assert.That(facets[PrideSearchField.PublicationYear]["2023"], Is.EqualTo(4625));
            Assert.That(facets[PrideSearchField.SubmissionYear]["2023"], Is.EqualTo(4914));
            Assert.That(facets[PrideSearchField.Keyword].Keys, Is.EqualTo(new[] { "Heart" }), "a blank label is not a value");
            Assert.That(facets[PrideSearchField.ProjectTag], Has.Count.EqualTo(2), "labels differing in case are both kept");
        });
    }

    [Test]
    public async Task Facets_KeywordAndFilter_AreSent()
    {
        var stub = new PrideStub();
        using var client = ClientFor(stub);

        await client.GetProjectFacetsAsync("a&b", new PrideSearchFilter().WhereAny(PrideSearchField.OrganismPart, "Heart"));

        Assert.That(stub.Facets, Has.Count.EqualTo(2), "the check, then the facets");
        Assert.That(stub.Facets[1], Does.EndWith("facet/projects?keyword=a%26b&filter=organismsPart==Heart&facetPageSize=100"));
    }

    [Test]
    public void Facets_AnyOfSeveral_ThrowsWithoutARequest()
    {
        var stub = new PrideStub();
        using var client = ClientFor(stub);

        Assert.ThrowsAsync<ArgumentException>(() => client.GetProjectFacetsAsync(null,
            new PrideSearchFilter().WhereAny(PrideSearchField.SubmissionType, "COMPLETE", "PRIDE")));
        Assert.That(stub.Facets, Is.Empty);
    }

    [TestCase("")]
    [TestCase("<html>")]
    [TestCase("[]")]
    [TestCase("""{"organisms":["Homo sapiens (human)"]}""")]
    [TestCase("""{"organisms":{"Homo sapiens (human)":{"count":1}}}""")]
    public void Facets_AnotherForm_IsABrokenContract(string body)
    {
        using var client = ClientFor(new PrideStub { FacetAnswer = _ => body });

        Assert.ThrowsAsync<MzLibException>(() => client.GetProjectFacetsAsync());
    }

    [Test]
    public void Facets_Cancelled_Throws()
    {
        var stub = new PrideStub();
        using var client = ClientFor(stub);

        Assert.ThrowsAsync<OperationCanceledException>(() => client.GetProjectFacetsAsync(cancellationToken: new CancellationToken(true)));
        Assert.That(stub.Facets, Is.Empty);
    }
}

/// <summary>
/// Live canaries for the filter: PRIDE validates nothing itself, so only a live call shows that a field was renamed or
/// that its filter stopped filtering. A PRIDE outage skips them.
/// </summary>
[TestFixture]
[Category("ExternalService")]
[Category("Pride")]
[ExcludeFromCodeCoverage]
public class PrideSearchFilterLiveTests
{
    [Test]
    public Task Facets_Live_HaveEveryField() =>
        ExternalServiceTestHelper.RunAsync("PRIDE", async () =>
        {
            using var client = new PrideArchiveClient { MaxRetries = 0 };

            var facets = await client.GetProjectFacetsAsync();

            Assert.That(facets.Keys, Is.EquivalentTo(Enum.GetValues<PrideSearchField>()));
            Assert.That(facets.Values, Has.All.Not.Empty);
        });

    /// <summary>A narrow label holding a plus (11 projects on 2026-12-22), beside a far commoner one without it.</summary>
    [Test]
    public Task Search_LiveFilterOnly_ReturnsOnlyProjectsWithTheValue() =>
        ExternalServiceTestHelper.RunAsync("PRIDE", async () =>
        {
            using var client = new PrideArchiveClient { MaxRetries = 0 };

            List<PrideProjectSearchResult> hits = await client.SearchProjectsAsync(null,
                new PrideSearchFilter().Where(PrideSearchField.Instrument, "ZenoTOF 7600+"));

            Assert.That(hits, Is.Not.Empty);
            Assert.That(hits, Has.All.Matches<PrideProjectSearchResult>(h => h.Instruments.Contains("ZenoTOF 7600+", StringComparer.OrdinalIgnoreCase)));
        });

    [Test]
    public Task Search_LiveUnknownValue_Throws() =>
        ExternalServiceTestHelper.RunAsync("PRIDE", async () =>
        {
            using var client = new PrideArchiveClient { MaxRetries = 0 };
            var filter = new PrideSearchFilter().Where(PrideSearchField.Instrument, "No such instrument");

            ArgumentException refusal = null;
            try { await client.SearchProjectsAsync(null, filter); }
            catch (ArgumentException e) { refusal = e; }

            Assert.That(refusal?.Message, Does.Contain("No such instrument"));
        });
}
