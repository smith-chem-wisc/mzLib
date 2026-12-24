# MaxQuant test fixtures: provenance

These files are cut from public PRIDE deposits released under CC0 (the PRIDE project's `license` field, read
2026-12-22). Every line is the deposited bytes, CRLF included (`.gitattributes` marks them `-text`): the header and
a selection of whole data lines; nothing was edited. Each evidence fixture keeps the evidence rows its msms fixture
links to (msms `Evidence ID` = evidence `id`).

The files were cut by a script kept outside mzLib (`tools/cut_maxquant_fixtures.py` in the readers project) from
table heads read out of the deposits' zips by HTTP range requests (the first 3,000 or 300 lines of each table; no
zip was fetched whole). Rerunning it reproduces these bytes from those heads. The SHA-256 of each source is of the
saved head.

| Fixture | Rows | Bytes | SHA-256 | Source | Source SHA-256 | Selection |
|---|---|---|---|---|---|---|
| `MaxQuant2.1.0.0_PXD064681_msms.txt` | 17 | 44730 | `dc3c117f3f215ba9` | MaxQuant 2.1.0.0, PRIDE PXD064681 MaxQuant_output.zip/msms.txt.head3000lines | `8e793a4403bfd3b6` | The first 12 rows, the first 2 modified rows after them, and the first 3 decoys (Reverse +, empty Proteins). File order is kept. |
| `MaxQuant2.1.0.0_PXD064681_evidence.txt` | 18 | 14732 | `b3934d33a4863352` | MaxQuant 2.1.0.0, PRIDE PXD064681 MaxQuant_output.zip/evidence.txt.head3000lines | `1ff27cad18c8093c` | Every evidence row the msms fixture links to (its Evidence IDs), and the first with Potential contaminant +. File order is kept. |
| `MaxQuant2.6.5.0_PXD058611_msms.txt` | 11 | 19596 | `2bec6929fbaa4ca6` | MaxQuant 2.6.5.0, PRIDE PXD058611 txt.zip/txt/msms.txt.head3000lines | `9e3749fce6581c2e` | The first 8 rows, the first 2 with Contaminant +, and the first MULTI-SECPEP row (the other row of its spectrum is not in the 3,000-row head). File order is kept. |
| `MaxQuant2.6.5.0_PXD058611_evidence.txt` | 12 | 6730 | `1cb808ae1208edfe` | MaxQuant 2.6.5.0, PRIDE PXD058611 txt.zip/txt/evidence.txt.head3000lines | `56264eb25b3446c6` | Every evidence row the msms fixture links to, Every evidence row the msms fixture links to, plus the first 3 MULTI-MATCH rows and the first MULTI-MATCH-MSMS row (match between runs, no MS/MS IDs). File order is kept. |
| `MaxQuant1.5.1.2_PXD036532_msms.txt` | 10 | 12496 | `2fc25f8826ff48c0` | MaxQuant 1.5.1.2, PRIDE PXD036532 txt_Urea.zip/txt_Urea/msms.txt.head300lines | `00a7869a489ec594` | The first 6 rows and the first 4 with a two-letter modification token. File order is kept. |
| `MaxQuant1.5.1.2_PXD036532_evidence.txt` | 11 | 5080 | `bb71ad60bcc572cd` | MaxQuant 1.5.1.2, PRIDE PXD036532 txt_Urea.zip/txt_Urea/evidence.txt.head300lines | `293d0d7686b9f951` | Every evidence row the msms fixture links to, plus the first 2 MULTI-MATCH rows. File order is kept. |

Licence: PXD064681, PXD058611 and PXD036532 are released under CC0 1.0 (PRIDE Archive). Deposits submitted to
PRIDE before mid-2018 carry the EBI terms of use instead, so no older MaxQuant version is used here.

The tables hold no account names or local paths (checked by the cutting script); MaxQuant writes those only in
`parameters.txt` and `mqpar.xml`, which are not used here.
