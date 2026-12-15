# Vendored ontology snapshots

These files are pinned third-party controlled vocabularies, embedded into
`UsefulProteomicsDatabases.dll` and read by `ControlledVocabulary`.

They are deliberately **pinned**, not downloaded: resolving a term against a moving target means
the same experiment annotated a year apart gets different accessions, and a corpus built that way
silently stops joining to itself. Refreshing one is a reviewable change to this repository.

| File | Source | Version | Fetched |
|---|---|---|---|
| `psi-ms.obo` | https://raw.githubusercontent.com/HUPO-PSI/psi-ms-CV/master/psi-ms.obo | `data-version: 4.1.258` | 2026-08-07 |
| `pride_cv.obo` | https://raw.githubusercontent.com/PRIDE-Utilities/pride-ontology/master/pride_cv.obo | `data-version: releases/2026-06-19` | 2026-08-07 |

## Refreshing

```bash
curl -sL -o psi-ms.obo   https://raw.githubusercontent.com/HUPO-PSI/psi-ms-CV/master/psi-ms.obo
curl -sL -o pride_cv.obo https://raw.githubusercontent.com/PRIDE-Utilities/pride-ontology/master/pride_cv.obo
```

Then update the versions above and **run the tests**. `TestControlledVocabulary` pins specific
accession-to-name mappings on purpose: if a refresh changes what `Q Exactive` or `HCD` resolves to,
that must surface as a failing test and a deliberate decision, not as a silent shift in every file
written afterwards. `AgreesWithTheMzmlReadersOwnAccessionTable` additionally checks the snapshot
still agrees with `Readers.Mzml.DissociationDictionary`.

## Licence

Both are licensed **CC BY 4.0** (https://creativecommons.org/licenses/by/4.0/), which requires
attribution to be conveyed to downstream recipients. Because mzLib ships them inside a NuGet
package, that attribution lives in `THIRD-PARTY-NOTICES.md` at the repository root, which is
included in the package.

# Vendored taxonomy snapshot

`taxonomy_nodes.tsv.gz` and `proteome_taxa.tsv.gz` are a pinned snapshot of the taxonomy above UniProt's
reference proteomes, embedded into `UsefulProteomicsDatabases.dll` and read by `TaxonomyTree.LoadPinned()` and
`ProteomeTaxonMap.LoadPinned()`.

It is **not** the NCBI taxonomy ontology, which `ControlledVocabulary` deliberately leaves out at roughly 600 MB.
It holds only the organisms of the reference proteomes and the ancestors of each: enough to roll any of those
organisms up to its family, order or phylum, in under 2 MB. An organism it lacks is added with
`TaxonomyTree.WithOverlay`; a fuller tree is built with `UniProtTaxonomyClient`.

It is pinned for the same reason as the vocabularies above: so that the same search annotated a year apart places
an organism in the same family. NCBI and UniProt do move and rename taxa between releases.

| File | Source | Version | Fetched | Size | sha256 |
|---|---|---|---|---:|---|
| `taxonomy_nodes.tsv.gz` | https://rest.uniprot.org/proteomes/search?query=reference:true (each proteome's `taxonLineage`), organisms' own ranks from https://rest.uniprot.org/taxonomy/taxonIds | UniProt release `2026_04` | 2026-11-12 | 1,077,630 B | `1333560396a8855a0d340bf172c6096d2b5b393ac159b049bcd966cf9c91dc88` |
| `proteome_taxa.tsv.gz` | the same request | UniProt release `2026_04` | 2026-11-12 | 768,186 B | `9261aebfc8e5d674f91690e0e011198d529f009cda63be563e77e7f8feec17a6` |

Contents: 37,623 reference proteomes and 68,941 taxa under two roots, `cellular organisms` and `Viruses`. The
source, release and query are also in each file's own `#!` header lines.

22 of the 37,623 proteomes are listed by UniProt under a taxon it names by number only, with no name and no
lineage (taxa NCBI has since merged or withdrawn; UP000031433 is one). Each is in `proteome_taxa.tsv.gz` with
that number, and that taxon is deliberately absent from `taxonomy_nodes.tsv.gz`: asking the tree about it answers
"not in the tree" rather than a made-up place.

## Refreshing

Both files are written by mzLib's own client, so a refresh is a few lines against the build being released:

```csharp
using var client = new UniProtTaxonomyClient();
UniProtTaxonomySnapshot snapshot = await client.FetchAsync(UniProtTaxonomyClient.ReferenceProteomesQuery);
TaxonomySnapshotTsv.WriteNodes("taxonomy_nodes.tsv.gz", snapshot.Tree);
TaxonomySnapshotTsv.WriteProteomes("proteome_taxa.tsv.gz", snapshot.Proteomes);
```

It makes about 270 requests and takes a little over two minutes. Refresh both files together, from one run: the
proteome table names taxa that must be in the node table of the same release.

Then update the table above and **run the tests**. `TestPinnedTaxonomy` pins the lineages of human, mouse, yeast,
E. coli K12 and SARS-CoV-2 on purpose: if a refresh moves one of them to a different family, that must surface as a
failing test and a deliberate decision, not as a silent shift in every result grouped by taxon afterwards.

## Licence

UniProt data is licensed **CC BY 4.0** (https://www.uniprot.org/help/license). As for the vocabularies, the
attribution lives in `THIRD-PARTY-NOTICES.md` at the repository root.

# EBI's public Aspera key

`aspera_tokenauth_id_rsa` is the key EMBL-EBI publishes for **anonymous** Aspera downloads from its public
archives, PRIDE among them (EBI knowledge-base article KB0011565). It is embedded into
`UsefulProteomicsDatabases.dll` and written out, for the length of one download, by
`PrideArchiveClient.DownloadFileViaAsperaAsync`, because `ascp` reads its key from a file.

It is a private key in form only. EBI hands the same key to everyone, so it opens nothing that is not already
public, and it is **not a secret**: committing it leaks nothing, and a secret scanner that flags it is mistaken.
pridepy, EBI's own PRIDE client, redistributes it the same way.

| File | Source | Version | Fetched | Size | sha256 |
|---|---|---|---|---|---|
| `aspera_tokenauth_id_rsa` | https://raw.githubusercontent.com/PRIDE-Archive/pridepy/fbd30d43366c69a93a11600f09bb46fe33f96a93/pridepy/aspera/key/aspera_tokenauth_id_rsa | pridepy commit `fbd30d43` (2025-12-22, the key's last change) | 2026-11-16 | 1,679 B | `4f90eaab1230f9793d357ea7669ff9205edd30864a0bcf5ef3eb42a2720de1f1` |

The key is RSA. EBI's older DSA key (`asperaweb_id_dsa.openssh`, still bundled with Aspera Connect) and Connect's own
ascp 4.4.3 both fail to authenticate against EBI's server now; ascp 4.4.4 or newer with this key works on Windows and
Linux (checked 2026-10-11 and 2026-11-03).

## Refreshing

```bash
curl -fsSL -o aspera_tokenauth_id_rsa https://raw.githubusercontent.com/PRIDE-Archive/pridepy/master/pridepy/aspera/key/aspera_tokenauth_id_rsa
sha256sum aspera_tokenauth_id_rsa
```

Refresh only when EBI changes its key, which shows as every Aspera download failing with
`PrideAsperaFailure.LoginRefused`. That symptom alone is not proof: EBI refused this unchanged key for about three days
from 2026-10-30. Compare the SHA-256 with the row above before replacing anything.

## Licence

pridepy is licensed **Apache-2.0** (https://www.apache.org/licenses/LICENSE-2.0); its notice is in
`THIRD-PARTY-NOTICES.md` at the repository root.

# PRIDE's submission rules

`pride-submission-validation.json` is PRIDE's published rules for what a submission must hold (file categories, each
analysis tool's files by name, raw-format signatures, cross-file counts), embedded into `UsefulProteomicsDatabases.dll`
and read by `PrideSubmissionRules.Pinned`. `PrideSubmissionCheck` applies them to a folder before it is uploaded.

PRIDE publishes the rules as YAML. mzLib ships them as **JSON, converted when pinned**, so no consumer needs a YAML
library: it reads them with the Newtonsoft.Json it already uses. PRIDE's YAML is pinned beside the JSON,
`pride-submission-validation.yaml`, **not** embedded. The test project alone reads it: `PrideSubmissionRulesTests.
PinnedJsonIsTheConversionOfThePinnedYaml` converts it with YamlDotNet (a test-only reference) and fails unless the
embedded JSON is that conversion.

They are pinned for the same reason as the vocabularies: a deposit checked today is checked against the rules as they
stood when this snapshot was taken, and a change in PRIDE's rules surfaces as a reviewable refresh, not as a check that
silently starts to disagree with itself. PRIDE's portal applies its own copy and may move first; the check is a
pre-flight, not PRIDE's verdict.

| File | Source | Version | Fetched | Size | Hash |
|---|---|---|---|---:|---|
| `pride-submission-validation.yaml` | https://github.com/PRIDE-Archive/pride-resources/blob/cc87830f52b2b9b210b8d35ff99258dd8191d6e3/guidelines/pride-submission-validation.yaml | `version: "2.4.7"`, commit `cc87830f52b2b9b210b8d35ff99258dd8191d6e3` (2026-12-07) | 2026-12-13 | 94,422 B | git blob `65969f993bfe904be4494cda2799ac5038841cd8`, the same as PRIDE's |
| `pride-submission-validation.json` | converted from the YAML above by the test named above | the same | 2026-12-13 | 112,544 B | |

The git blob id is the check that survives line-ending conversion on checkout: `git hash-object` of the YAML gives it,
and so does PRIDE's tree at that commit.

## Refreshing

```bash
SHA=<the commit to pin>
gh api "repos/PRIDE-Archive/pride-resources/contents/guidelines/pride-submission-validation.yaml?ref=$SHA" \
  -H "Accept: application/vnd.github.raw" > pride-submission-validation.yaml
git hash-object pride-submission-validation.yaml
```

Then run `PinnedJsonIsTheConversionOfThePinnedYaml`. It fails, and writes the YAML's conversion to
`pride-submission-validation.expected.json` in the test's work directory; copy that over
`pride-submission-validation.json`, update the table above, and **run the tests**. `PrideSubmissionRulesTests` pins how
the generic profile files the trials' files (PRIDE's portal accepted them on 2026-11-17 and 11-18): a refresh that moves
one of them to another category must surface as a failing test and a deliberate decision.

## Licence

pride-resources is licensed **Apache-2.0** (https://www.apache.org/licenses/LICENSE-2.0); its notice is in
`THIRD-PARTY-NOTICES.md` at the repository root.
