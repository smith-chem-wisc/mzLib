using System.Collections.Generic;
using System.Globalization;
using System.IO;
using System.Linq;
using System.Net.Http;
using System.Net;
using System.Text.RegularExpressions;
using System.Threading.Tasks;
using System.Threading;
using System.Xml.Linq;
using System.Xml;
using System;
using MzLibUtil;
using Newtonsoft.Json.Linq;
using Newtonsoft.Json;

namespace UsefulProteomicsDatabases
{
    /// <summary>
    /// A paper as Europe PMC knows it: its identifiers and whether its full text and supplements can be fetched.
    /// Strings are never null.
    /// </summary>
    public sealed class EuropePmcArticle
    {
        /// <summary>The PubMed id, or empty.</summary>
        public string PubMedId { get; init; } = string.Empty;

        /// <summary>The PubMed Central id (<c>PMC6910996</c>), or empty when the paper is not in PMC.</summary>
        public string PmcId { get; init; } = string.Empty;

        /// <summary>The DOI, or empty.</summary>
        public string Doi { get; init; } = string.Empty;

        /// <summary>The title, or empty.</summary>
        public string Title { get; init; } = string.Empty;

        /// <summary>
        /// The abstract as Europe PMC gives it, or empty. Closed papers have one too. It can hold simple HTML tags
        /// (<c>&lt;i&gt;</c>, <c>&lt;sup&gt;</c>, <c>&lt;h4&gt;</c> for a heading); they are kept, because dropping them changes what a
        /// number says (10&lt;sup&gt;6&lt;/sup&gt;).
        /// </summary>
        public string Abstract { get; init; } = string.Empty;

        /// <summary>True when Europe PMC marks the paper open access.</summary>
        public bool IsOpenAccess { get; init; }

        /// <summary>
        /// True when the paper's full text can be fetched through the REST API -- it is open access and Europe PMC holds
        /// it -- so <see cref="EuropePmcClient.TryDownloadFullTextXmlAsync"/> and
        /// <see cref="EuropePmcClient.TryDownloadSupplementaryFilesAsync"/> may ask for it. A closed paper Europe PMC
        /// holds (<c>inEPMC=Y</c>, <c>isOpenAccess=N</c>) is false: its full text is answered with HTTP 500.
        /// </summary>
        public bool HasFullText { get; init; }
    }

    /// <summary>
    /// A client for the Europe PMC REST API (https://www.ebi.ac.uk/europepmc/webservices/rest/): resolves a PRIDE
    /// project's reference (PubMed id or DOI) to the paper, and downloads its full text (JATS XML) and supplementary
    /// files. Built for drafting SDRFs from publications (the sdrf project's design SAMPLE-EVIDENCE.md, E4); its
    /// caller is the drafting pipeline, outside mzLib, so it is public.
    /// </summary>
    /// <remarks>
    /// Follows <see cref="PrideArchiveClient"/>, retries included. An absence is a value: no such paper, no open full text, no
    /// supplements are <c>Found = false</c>. The service being unreachable, timing out, rate-limiting (408/429) or
    /// answering 5xx is an <see cref="HttpRequestException"/>, thrown once its retries are spent and which
    /// <see cref="ServiceFailure.IsTransient"/> recognizes; any other refusal (401/403/400) is an <see cref="MzLibException"/>, as in
    /// <see cref="ProteinDbRetriever"/>, so a changed contract fails instead of being taken for an outage. Messages name the
    /// paper and what was asked for, never the URL.
    /// <para>
    /// <b>Two Europe PMC habits it guards against.</b> A closed article's full text is answered with HTTP 500 -- an
    /// outage by every rule above -- even when Europe PMC marks it held (<c>inEPMC=Y</c>) and lists its PMCID, so full
    /// text is only requested when <see cref="EuropePmcArticle.HasFullText"/> says it is open and held. And a 200 can carry a
    /// message in place of the file: "there are none", or a failure of its own such as "Failed: HTTP error code: 429" (measured
    /// 2026-12-22). The two are told apart, a failure is retried, and an answer that is neither is an error, so a failure is
    /// never reported as a paper without supplements.
    /// </para>
    /// <para>
    /// A downloaded file already on disk is reused unless <c>overwrite</c> is true (the PRIDE client's cheap resume),
    /// which makes a folder of downloads a cache. A download is written beside its destination under a name of its own,
    /// checked (XML, or a zip) and moved into place, so a failed or rejected one is never left behind and two at once do not
    /// collide. Europe PMC sends no version tag, so one that breaks off starts again from its first byte.
    /// </para>
    /// </remarks>
    public sealed class EuropePmcClient : IDisposable
    {
        /// <summary>The base address of the Europe PMC REST API.</summary>
        public const string DefaultBaseAddress = "https://www.ebi.ac.uk/europepmc/webservices/rest/";

        private static readonly JsonSerializerSettings JsonSettings = new() { NullValueHandling = NullValueHandling.Ignore };

        private static readonly Regex PmcIdShape = new(@"\APMC[0-9]+\z", RegexOptions.CultureInvariant);
        private static readonly Regex DoiPrefix = new(@"\A(https?://(dx\.)?doi\.org/|doi:)\s*", RegexOptions.IgnoreCase | RegexOptions.CultureInvariant);
        private static readonly Regex FailedStatus = new(@"\AFailed: HTTP error code: (?<status>[0-9]{3})\b", RegexOptions.CultureInvariant);

        /// <summary>A message in place of a file is about 200 bytes; a file at least this long is not read as one.</summary>
        private const int MaxMessageBytes = 8192;

        /// <summary>
        /// Held while a finished download is moved into place: on Windows, two files moved to one name at the same moment make one
        /// of the moves fail with "access denied".
        /// </summary>
        private static readonly object MoveGate = new();

        private readonly HttpClient _httpClient;
        private readonly DownloadEngine _engine;
        private readonly bool _ownsHttpClient;
        private bool _disposed;

        /// <summary>How long a download waits for the NEXT bytes before abandoning the transfer (see <see cref="PrideArchiveClient.BodyStallTimeout"/>).</summary>
        public TimeSpan BodyStallTimeout { get => _engine.BodyStallTimeout; init => _engine.BodyStallTimeout = value; }

        /// <summary>How many times a transient failure is retried after the first attempt. Tests set 0.</summary>
        internal int MaxRetries { get => _engine.MaxRetries; init => _engine.MaxRetries = value; }

        /// <summary>Waits out a backoff. Tests replace it.</summary>
        internal Func<TimeSpan, CancellationToken, Task> RetryDelay { get => _engine.RetryDelay; init => _engine.RetryDelay = value; }

        /// <summary>Creates a client with its own <see cref="HttpClient"/>.</summary>
        public EuropePmcClient()
            : this(new HttpClient { BaseAddress = new Uri(DefaultBaseAddress), Timeout = TimeSpan.FromSeconds(100) }, ownsHttpClient: true)
        {
        }

        /// <summary>
        /// Creates a client over a supplied <see cref="HttpClient"/>; the caller keeps ownership. A client with no
        /// <see cref="HttpClient.BaseAddress"/> gets <see cref="DefaultBaseAddress"/>; one that has its own is used as it is, so a
        /// client set up for another service would send these requests there.
        /// </summary>
        public EuropePmcClient(HttpClient httpClient)
            : this(httpClient, ownsHttpClient: false)
        {
        }

        private EuropePmcClient(HttpClient httpClient, bool ownsHttpClient)
        {
            _httpClient = httpClient ?? throw new ArgumentNullException(nameof(httpClient));
            _ownsHttpClient = ownsHttpClient;
            if (_httpClient.BaseAddress == null)
                _httpClient.BaseAddress = new Uri(DefaultBaseAddress);
            _engine = new DownloadEngine(_httpClient, "Europe PMC");
        }

        /// <summary>Finds the paper a PRIDE project cites, by its PubMed id, then by its DOI if that finds nothing.</summary>
        /// <exception cref="ArgumentNullException"><paramref name="reference"/> is null.</exception>
        /// <exception cref="ArgumentException">The reference has neither a PubMed id nor a DOI.</exception>
        public Task<(bool Found, EuropePmcArticle Article)> TryFindArticleAsync(PrideReference reference, CancellationToken cancellationToken = default)
        {
            if (reference == null) throw new ArgumentNullException(nameof(reference));
            return TryFindArticleAsync(reference.PubmedId, reference.Doi, cancellationToken);
        }

        /// <summary>
        /// Finds a paper by PubMed id (a positive number), then by DOI when there is no PubMed id or it finds nothing.
        /// <c>Found</c> is false only when Europe PMC answered and has no such paper.
        /// </summary>
        /// <param name="pubMedId">The PubMed id, or 0 when there is none.</param>
        /// <param name="doi">The DOI, bare or as a link (<c>https://doi.org/10...</c>) or with <c>doi:</c>; may be empty.</param>
        /// <param name="cancellationToken">Cancels the search.</param>
        /// <exception cref="ArgumentException">Neither a PubMed id nor a DOI was given.</exception>
        /// <exception cref="HttpRequestException">Europe PMC was unreachable, timed out, rate-limited or answered 5xx.</exception>
        /// <exception cref="MzLibException">Europe PMC refused the request otherwise, or answered with something that is not a search result.</exception>
        public async Task<(bool Found, EuropePmcArticle Article)> TryFindArticleAsync(int pubMedId, string doi, CancellationToken cancellationToken = default)
        {
            string bareDoi = DoiPrefix.Replace(doi?.Trim() ?? string.Empty, string.Empty);
            if (pubMedId <= 0 && bareDoi.Length == 0)
                throw new ArgumentException("A PubMed id or a DOI is required.", nameof(doi));

            JObject hit = pubMedId > 0 ? await SearchAsync($"EXT_ID:{pubMedId} AND SRC:MED", cancellationToken).ConfigureAwait(false) : null;
            if (hit == null && bareDoi.Length > 0)
                hit = await SearchAsync($"DOI:\"{bareDoi}\"", cancellationToken).ConfigureAwait(false);
            if (hit == null) return (false, null);

            string pmcid = (string)hit["pmcid"] ?? string.Empty;
            bool openAccess = string.Equals((string)hit["isOpenAccess"], "Y", StringComparison.OrdinalIgnoreCase);
            bool inEpmc = string.Equals((string)hit["inEPMC"], "Y", StringComparison.OrdinalIgnoreCase);
            bool listed = hit["fullTextIdList"]?["fullTextId"] is JArray ids && ids.Any(i => string.Equals((string)i, pmcid, StringComparison.OrdinalIgnoreCase));
            return (true, new EuropePmcArticle
            {
                PubMedId = (string)hit["pmid"] ?? string.Empty,
                PmcId = pmcid,
                Doi = (string)hit["doi"] ?? string.Empty,
                Title = (string)hit["title"] ?? string.Empty,
                Abstract = (string)hit["abstractText"] ?? string.Empty,
                IsOpenAccess = openAccess,
                HasFullText = pmcid.Length > 0 && openAccess && (inEpmc || listed)
            });
        }

        /// <summary>The first hit that has a PMCID, which a download needs, else the first; null when there is none.</summary>
        private async Task<JObject> SearchAsync(string query, CancellationToken cancellationToken)
        {
            string requestUri = "search?format=json&resultType=core&query=" + Uri.EscapeDataString(query); // "core" adds the abstract
            string content = await RefusalsAreNotOutagesAsync(() => _engine.WithRetryAsync(async () =>
            {
                using HttpResponseMessage response = await _engine.GetAsync(requestUri, HttpCompletionOption.ResponseContentRead,
                    cancellationToken, "the search").ConfigureAwait(false);
                if (!response.IsSuccessStatusCode)
                    throw DownloadEngine.StatusFailure(response, $"Europe PMC search request failed with status {(int)response.StatusCode} {response.ReasonPhrase}.");
                return await response.Content.ReadAsStringAsync(cancellationToken).ConfigureAwait(false);
            }, _engine.HostOf(requestUri), cancellationToken)).ConfigureAwait(false);

            JObject json;
            try { json = JObject.Parse(content); }
            catch (JsonReaderException e) { throw new MzLibException("Europe PMC search answered with something that is not JSON.", e); }
            if (json["resultList"]?["result"] is not JArray results)
                throw new MzLibException("Europe PMC search answered without a result list.");
            List<JObject> hits = results.OfType<JObject>().ToList();
            return hits.FirstOrDefault(h => !string.IsNullOrEmpty((string)h["pmcid"])) ?? hits.FirstOrDefault();
        }

        /// <summary>
        /// Saves the paper's full text as <c>&lt;PMCID&gt;.xml</c> (JATS) in <paramref name="directory"/>. <c>Found</c> is
        /// false, and nothing is requested, when the article has no full text in Europe PMC.
        /// </summary>
        /// <exception cref="MzLibException">Europe PMC answered 200 with something that is not XML.</exception>
        public async Task<(bool Found, string Path)> TryDownloadFullTextXmlAsync(EuropePmcArticle article, string directory,
            bool overwrite = false, CancellationToken cancellationToken = default)
        {
            if (!Usable(article, directory)) return (false, null);
            string path = System.IO.Path.Combine(directory, article.PmcId + ".xml");
            if (!overwrite && File.Exists(path)) return (true, path);

            return await DownloadAsync($"{article.PmcId}/fullTextXML", $"{article.PmcId} full text", path, LooksLikeXml, cancellationToken).ConfigureAwait(false)
                ? (true, path)
                : (false, null);
        }

        /// <summary>
        /// Saves the paper's supplementary files as one zip, <c>&lt;PMCID&gt;_supplementary.zip</c>, in
        /// <paramref name="directory"/>. <c>Found</c> is false when the article has none in Europe PMC, and only then (see
        /// the class remarks). The answer can take a minute to begin.
        /// </summary>
        /// <exception cref="HttpRequestException">Europe PMC was unreachable, timed out, rate-limited, answered 5xx, or answered 200 with a message saying so.</exception>
        /// <exception cref="MzLibException">Europe PMC refused the request otherwise, or answered with neither a zip nor a message that there are none.</exception>
        public async Task<(bool Found, string Path)> TryDownloadSupplementaryFilesAsync(EuropePmcArticle article, string directory,
            bool overwrite = false, CancellationToken cancellationToken = default)
        {
            if (!Usable(article, directory)) return (false, null);
            string path = System.IO.Path.Combine(directory, article.PmcId + "_supplementary.zip");
            if (!overwrite && File.Exists(path)) return (true, path);

            return await DownloadAsync($"{article.PmcId}/supplementaryFiles?includeInlineImage=false", $"{article.PmcId} supplementary files",
                    path, LooksLikeZip, cancellationToken).ConfigureAwait(false)
                ? (true, path)
                : (false, null);
        }

        private static bool Usable(EuropePmcArticle article, string directory)
        {
            if (article == null) throw new ArgumentNullException(nameof(article));
            if (string.IsNullOrWhiteSpace(directory)) throw new ArgumentException("A destination directory is required.", nameof(directory));
            // A closed article's full text is answered with HTTP 500: never ask for it (see the remarks).
            if (!article.HasFullText || string.IsNullOrWhiteSpace(article.PmcId)) return false;
            if (!PmcIdShape.IsMatch(article.PmcId))
                throw new ArgumentException($"'{article.PmcId}' is not a PMC id.", nameof(article));
            return true;
        }

        /// <summary>
        /// Downloads to <paramref name="path"/>, by way of a temporary file. False when Europe PMC says there is no such file:
        /// a 404, or a 200 with a message that says so. Throws on everything else (see the class remarks).
        /// </summary>
        private async Task<bool> DownloadAsync(string requestUri, string described, string path, Func<byte[], bool> isExpected, CancellationToken cancellationToken)
        {
            cancellationToken.ThrowIfCancellationRequested();
            Directory.CreateDirectory(System.IO.Path.GetDirectoryName(path));
            string partial = $"{path}.{Guid.NewGuid():N}.partial";
            string validator = partial + PrideArchiveClient.ValidatorSuffix;
            string host = _engine.HostOf(requestUri);
            var transfer = new ResumableTransfer();
            try
            {
                bool found = await RefusalsAreNotOutagesAsync(() => _engine.WithRetryAsync(async () =>
                {
                    try
                    {
                        await _engine.DownloadOnceAsync(requestUri, described, partial, validator, transfer, cancellationToken).ConfigureAwait(false);
                    }
                    catch (HttpRequestException e) when (e.StatusCode == HttpStatusCode.NotFound)
                    {
                        return false;
                    }
                    return HoldsFile(partial, described, isExpected);
                }, host, cancellationToken)).ConfigureAwait(false);

                if (found)
                {
                    lock (MoveGate)
                        File.Move(partial, path, overwrite: true);
                }
                return found;
            }
            finally
            {
                DownloadEngine.DeleteQuietly(partial);
                DownloadEngine.DeleteQuietly(validator);
            }
        }

        /// <summary>
        /// Whether a 200 delivered the file (true) or a message that there is none (false). A message that reports a failure is
        /// thrown as that failure, so that the caller retries it; anything else is a broken contract.
        /// </summary>
        private static bool HoldsFile(string path, string described, Func<byte[], bool> isExpected)
        {
            byte[] start = new byte[MaxMessageBytes];
            int length;
            using (FileStream file = File.OpenRead(path))
                length = file.ReadAtLeast(start, start.Length, throwOnEndOfStream: false);
            Array.Resize(ref start, length);

            XElement message = length < MaxMessageBytes ? MessageIn(start) : null;
            if (message == null)
                return isExpected(start) ? true : throw new MzLibException($"Europe PMC answered the request for {described} with something else.");

            string text = message.Elements().FirstOrDefault(e => e.Name.LocalName == "errMsg")?.Value.Trim() ?? string.Empty;
            if ((text.Length == 0 && (message.Name.LocalName == "errorBean" || !message.HasElements)) || text.Contains("not open access", StringComparison.OrdinalIgnoreCase))
                return false;

            string failure = $"Europe PMC answered the request for {described} with the message \"{text}\".";
            Match status = FailedStatus.Match(text);
            if (status.Success)
                throw new HttpRequestException(failure, null, (HttpStatusCode)int.Parse(status.Groups["status"].Value, CultureInfo.InvariantCulture));
            throw new MzLibException(failure);
        }

        /// <summary>The message Europe PMC sends in place of a file (<c>errorBean</c>, or an empty <c>fullTextXMLBean</c>), or null.</summary>
        private static XElement MessageIn(byte[] body)
        {
            if (!LooksLikeXml(body))
                return null;
            try
            {
                using var stream = new MemoryStream(body);
                using var reader = XmlReader.Create(stream); // refuses a DTD, which an article can have and a message does not
                XElement root = XElement.Load(reader);
                return root.Name.LocalName is "errorBean" or "fullTextXMLBean" ? root : null;
            }
            catch (XmlException)
            {
                return null; // an HTML page, an article with a DTD, or the start of one: not a message
            }
        }

        /// <summary>
        /// Runs a request and turns a status that no later try would change into an <see cref="MzLibException"/> (see the class remarks).
        /// </summary>
        private async Task<T> RefusalsAreNotOutagesAsync<T>(Func<Task<T>> request)
        {
            try
            {
                return await request().ConfigureAwait(false);
            }
            catch (HttpRequestException e) when (e.StatusCode != null && !ServiceFailure.IsTransient(e))
            {
                throw new MzLibException(e.Message, e);
            }
        }

        private static bool LooksLikeZip(byte[] body) => body.Length >= 4 && body[0] == (byte)'P' && body[1] == (byte)'K';

        private static bool LooksLikeXml(byte[] body)
        {
            int i = body.Length >= 3 && body[0] == 0xEF && body[1] == 0xBB && body[2] == 0xBF ? 3 : 0;
            while (i < body.Length && char.IsWhiteSpace((char)body[i])) i++;
            return i < body.Length && body[i] == (byte)'<';
        }

        /// <inheritdoc/>
        public void Dispose()
        {
            if (_disposed) return;
            if (_ownsHttpClient) _httpClient.Dispose();
            _disposed = true;
        }
    }
}
