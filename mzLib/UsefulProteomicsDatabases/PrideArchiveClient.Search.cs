using System;
using System.Collections.Concurrent;
using System.Collections.Generic;
using System.Linq;
using System.Net.Http;
using System.Threading;
using System.Threading.Tasks;
using MzLibUtil;
using Newtonsoft.Json;
using Newtonsoft.Json.Linq;

namespace UsefulProteomicsDatabases
{
    public sealed partial class PrideArchiveClient
    {
        /// <summary>The most labels PRIDE lists per facet field, whatever is asked for. It ignores <c>facetPage</c>, so there is no way to the rest.</summary>
        private const int MaxFacetLabels = 100;

        // Filter conditions PRIDE has confirmed, so that a client checks each once.
        private readonly ConcurrentDictionary<(PrideSearchField Field, string Value), bool> _confirmedConditions = new();

        /// <summary>
        /// Finds the PRIDE Archive projects that match a keyword, a filter, or both.
        /// </summary>
        /// <remarks>
        /// <para>
        /// PRIDE reports no mistake in a filter. A field it does not know returns every project, and a value that is not one
        /// of its labels returns nothing, or a few projects that carry a loose label ("Homo sapiens" is 44 projects,
        /// "Homo sapiens (human)" 20,720; 2026-12-22). So each value is checked first against PRIDE's facets, with one small
        /// request (about 25 KB) per condition, once per client, and one PRIDE does not have is an
        /// <see cref="ArgumentException"/> before any search is made. The check cannot tell that a loose label is not the one
        /// that was meant.
        /// </para>
        /// <para>
        /// With <see cref="PrideSearchFilter.WhereAny"/>, one search is run per value and a project found by several is
        /// returned once, where it was first found. Each is a separate read of an index that changes, as each page is.
        /// </para>
        /// <para>
        /// Everything <see cref="SearchProjectsAsync(string, int, CancellationToken)"/> says about the keyword, the size of an
        /// answer and paging holds here too.
        /// </para>
        /// </remarks>
        /// <param name="keyword">The free-text query, as in <see cref="SearchProjectsAsync(string, int, CancellationToken)"/>. May be null or blank when <paramref name="filter"/> has a condition.</param>
        /// <param name="filter">The conditions, or null for none.</param>
        /// <param name="pageSize">Hits requested per page. Every page is fetched regardless; leave it at the default.</param>
        /// <param name="cancellationToken">Cancels the (multi-request) search.</param>
        /// <returns>Every matching project, no accession repeated. Empty when nothing matches. Never null.</returns>
        /// <exception cref="ArgumentException">There is neither a keyword nor a condition; the keyword is longer than <see cref="MaxKeywordLength"/>; or PRIDE does not have a filter value, or cannot tell it from another label.</exception>
        /// <exception cref="ArgumentOutOfRangeException">The page size is not positive.</exception>
        /// <exception cref="HttpRequestException">The API returned a non-success status code or did not answer, after the retries for a transient failure.</exception>
        /// <exception cref="MzLibException">PRIDE's facets are not in the form it has always served, or it served a page identical to its predecessor while <c>total_records</c> reported more remained.</exception>
        /// <exception cref="OperationCanceledException">The operation was cancelled via <paramref name="cancellationToken"/>.</exception>
        public async Task<List<PrideProjectSearchResult>> SearchProjectsAsync(string keyword, PrideSearchFilter filter,
            int pageSize = 100, CancellationToken cancellationToken = default)
        {
            bool filtered = filter is { IsEmpty: false };
            CheckKeyword(keyword, required: !filtered);
            if (pageSize <= 0)
                throw new ArgumentOutOfRangeException(nameof(pageSize), "Page size must be positive.");

            string keywordQuery = string.IsNullOrWhiteSpace(keyword) ? null : $"keyword={Uri.EscapeDataString(keyword)}";
            if (!filtered)
                return await SearchPagesAsync(keywordQuery, pageSize, $"keyword '{keyword}'", cancellationToken).ConfigureAwait(false);

            await ConfirmAsync(filter, cancellationToken).ConfigureAwait(false);

            string subject = keywordQuery == null ? "the filter" : $"keyword '{keyword}' and the filter";
            var hits = new List<PrideProjectSearchResult>();
            foreach (string filterQuery in filter.Queries())
                hits.AddRange(await SearchPagesAsync(JoinQuery(keywordQuery, $"filter={filterQuery}"), pageSize, subject, cancellationToken).ConfigureAwait(false));
            return hits.DistinctBy(hit => hit.Accession, StringComparer.Ordinal).ToList();
        }

        /// <summary>
        /// Counts the projects that match a keyword and filter by each label of each <see cref="PrideSearchField"/>. The
        /// labels are the values a <see cref="PrideSearchFilter"/> takes.
        /// </summary>
        /// <remarks>
        /// PRIDE lists at most 100 labels per field, the most frequent ones, and offers no way to the rest. A field with
        /// exactly 100 is probably cut; narrow the keyword or filter to see further. A label not listed can still be
        /// filtered on. Two labels may differ only in case ("Replicated" and "replicated"); a filter matches both.
        /// </remarks>
        /// <param name="keyword">The free-text query, or null for every project.</param>
        /// <param name="filter">The conditions, or null for none. Checked as in a search.</param>
        /// <param name="cancellationToken">Cancels the request.</param>
        /// <returns>For each field PRIDE reports, its labels and the number of projects with each. A field with no labels is empty. Never null.</returns>
        /// <exception cref="ArgumentException">The keyword is longer than <see cref="MaxKeywordLength"/>; the filter accepts several values (<see cref="PrideSearchFilter.WhereAny"/>), whose counts overlap and cannot be added; or PRIDE does not have a filter value.</exception>
        /// <exception cref="HttpRequestException">The API returned a non-success status code or did not answer, after the retries for a transient failure.</exception>
        /// <exception cref="MzLibException">PRIDE's answer is not in the form it has always served.</exception>
        /// <exception cref="OperationCanceledException">The operation was cancelled via <paramref name="cancellationToken"/>.</exception>
        public async Task<IReadOnlyDictionary<PrideSearchField, IReadOnlyDictionary<string, int>>> GetProjectFacetsAsync(
            string keyword = null, PrideSearchFilter filter = null, CancellationToken cancellationToken = default)
        {
            CheckKeyword(keyword, required: false);
            if (filter is { NeedsSeveralSearches: true })
                throw new ArgumentException("Facets cannot be counted for a filter that accepts any of several values: a project with two of them would be counted twice. Ask once per value.", nameof(filter));

            string query = string.IsNullOrWhiteSpace(keyword) ? null : $"keyword={Uri.EscapeDataString(keyword)}";
            if (filter is { IsEmpty: false })
            {
                await ConfirmAsync(filter, cancellationToken).ConfigureAwait(false);
                query = JoinQuery(query, $"filter={filter.Queries().Single()}");
            }
            return await FetchFacetsAsync(query, cancellationToken).ConfigureAwait(false);
        }

        /// <summary>Throws unless PRIDE has every value of the filter. Each condition is asked about once per client.</summary>
        private async Task ConfirmAsync(PrideSearchFilter filter, CancellationToken cancellationToken)
        {
            foreach ((PrideSearchField field, string value) in filter.Conditions)
            {
                var condition = (field, value.ToUpperInvariant()); // PRIDE ignores case
                if (_confirmedConditions.ContainsKey(condition))
                    continue;

                // Filtering the facets by the one condition brings its label to the top of a list that is otherwise cut at
                // 100, so this finds labels the archive-wide list does not show.
                var facets = await FetchFacetsAsync($"filter={PrideSearchFilter.Clause(field, value)}", cancellationToken).ConfigureAwait(false);
                if (!facets.TryGetValue(field, out IReadOnlyDictionary<string, int> labels))
                    throw new MzLibException($"PRIDE's facets no longer have '{PrideSearchFilter.WireNames[field]}', so a filter on {field} cannot be checked.");

                bool found = labels.Keys.Any(label => string.Equals(label, value, StringComparison.OrdinalIgnoreCase));
                bool literal = PrideSearchFilter.AsSent(value) == value;

                // Projects can share a value and between them list more than 100 others as often (the organisms of one
                // metaproteome), so the value may be cut off. Sent literally, it is what matched them.
                bool cut = labels.Count >= MaxFacetLabels;
                if (!found && cut && !literal)
                    throw new ArgumentException($"PRIDE cannot confirm {field} '{value}': it holds a character PRIDE does not take literally, and the label is not among the {MaxFacetLabels} PRIDE lists.", nameof(filter));
                if (!found && !cut)
                    throw new ArgumentException($"PRIDE has no project with {field} '{value}'. Values are PRIDE's own labels; {nameof(GetProjectFacetsAsync)} lists them.", nameof(filter));

                string other = literal ? null : labels.Keys.FirstOrDefault(label =>
                    PrideSearchFilter.Matches(value, label) && !string.Equals(label, value, StringComparison.OrdinalIgnoreCase));
                if (other != null)
                    throw new ArgumentException($"PRIDE cannot filter on {field} '{value}' alone: its search would also match '{other}'.", nameof(filter));

                _confirmedConditions[condition] = true;
            }
        }

        private async Task<IReadOnlyDictionary<PrideSearchField, IReadOnlyDictionary<string, int>>> FetchFacetsAsync(string query, CancellationToken cancellationToken)
        {
            cancellationToken.ThrowIfCancellationRequested();
            string requestUri = $"facet/projects?{JoinQuery(query, $"facetPageSize={MaxFacetLabels}")}";
            using HttpResponseMessage response = await _engine.GetSuccessAsync(requestUri,
                r => $"PRIDE Archive request failed with status {(int)r.StatusCode} {r.ReasonPhrase} for '{requestUri}'.",
                cancellationToken).ConfigureAwait(false);
            string content = await response.Content.ReadAsStringAsync(cancellationToken).ConfigureAwait(false);

            JObject answer;
            try
            {
                answer = JToken.Parse(content) as JObject;
            }
            catch (JsonReaderException e)
            {
                throw new MzLibException("PRIDE's facets are not valid JSON.", e);
            }
            if (answer == null)
                throw new MzLibException("PRIDE's facets are not a JSON object.");

            var facets = new Dictionary<PrideSearchField, IReadOnlyDictionary<string, int>>();
            foreach ((PrideSearchField field, string wireName) in PrideSearchFilter.WireNames)
            {
                if (!answer.TryGetValue(wireName, out JToken token))
                    continue;
                if (token is not JObject counts || counts.Properties().Any(p => p.Value.Type != JTokenType.Integer))
                    throw new MzLibException($"PRIDE's facet '{wireName}' is not a list of labels and counts.");
                // PRIDE counts the projects with a blank keyword under "", which no filter can ask for
                facets[field] = counts.Properties().Where(p => p.Name.Trim().Length > 0).ToDictionary(p => p.Name, p => (int)p.Value, StringComparer.Ordinal);
            }
            return facets;
        }

        /// <summary>Every page of one search, each accession once.</summary>
        private async Task<List<PrideProjectSearchResult>> SearchPagesAsync(string query, int pageSize, string subject, CancellationToken cancellationToken)
        {
            List<PrideProjectSearchResult> hits = await GetAllPagesAsync<PrideProjectSearchResult>(
                page => $"search/projects?{query}&pageSize={pageSize}&page={page}",
                pageSize,
                subject,
                cancellationToken).ConfigureAwait(false);

            // PRIDE pages a LIVE index with no stable cursor, so the result set can change underneath a
            // multi-page fetch. Verified live 2026-08-21: a project left the "liver" set mid-session and
            // every record after it shifted up one position, which moves a record from page 1 into
            // page 0's range after page 0 was already read. Publication does the same in reverse, and
            // then a record is served on two consecutive pages.
            //
            // The shared pager cannot fix this, and deliberately does not try: it refuses to treat any
            // FIELD as a record's identity because the file manifest it was written for has no unique
            // key, so dropping "repeats" there would drop real files. That reasoning does not carry
            // over. A search hit HAS a real identity — its accession is the very thing a caller would
            // use to fetch the project — so two hits sharing one are the same project, not two projects
            // that happen to look alike. Deduping here is therefore sound where it would not be there.
            //
            // Only the duplicate half is fixable. A record can equally be skipped, when the window
            // slides the other way, and nothing short of a cursor the API does not offer would catch
            // that. It is stated in the returns docs rather than papered over.
            var seenAccessions = new HashSet<string>(StringComparer.Ordinal);
            return hits.Where(hit => seenAccessions.Add(hit.Accession)).ToList();
        }

        private static string JoinQuery(string first, string second) => first == null ? second : $"{first}&{second}";

        private static void CheckKeyword(string keyword, bool required)
        {
            if (string.IsNullOrWhiteSpace(keyword))
            {
                if (required)
                    throw new ArgumentException("A search keyword is required.", nameof(keyword));
                return;
            }
            if (keyword.Length > MaxKeywordLength)
                throw new ArgumentException(
                    $"A search keyword may be at most {MaxKeywordLength} characters, but this one is {keyword.Length}. " +
                    "PRIDE answers a very long keyword with HTTP 500, which is indistinguishable from the service " +
                    "being down.", nameof(keyword));
        }
    }
}
