# MaxQuant settings-file fixtures: provenance

Cut from public PRIDE deposits released under CC0 1.0 (the PRIDE project's `license` field, read 2026-12-22), by a
script kept outside mzLib (`tools/cut_maxquant_settings_fixtures.py` in the readers project), from whole files read
out of the deposits' zips by HTTP range requests. Whole lines, byte for byte (CRLF kept; `.gitattributes` marks them
`-text`), except where the Selection column says otherwise.

| Fixture | Bytes | SHA-256 | Source | Source SHA-256 | Selection |
|---|---|---|---|---|---|
| `MaxQuant2.1.0.0_PXD064681_summary.txt` | 3089 | `fae2c0c18b51e056` | MaxQuant 2.1.0.0, PRIDE PXD064681 MaxQuant_output.zip/summary.txt | `fae2c0c18b51e056` | The whole file. |
| `MaxQuant1.5.1.2_PXD036532_summary.txt` | 2373 | `eccf9528a197a1e3` | MaxQuant 1.5.1.2, PRIDE PXD036532 txt_Urea.zip/txt_Urea/summary.txt | `e638b24d1e3d24b9` | The first 3 raw-file rows, the 3 experiment rows they name (Raw file = the experiment, Experiment blank), and Total. File order is kept. |
| `MaxQuant2.1.0.0_PXD064681_parameters.txt` | 3825 | `3e25f6658e66300e` | MaxQuant 2.1.0.0, PRIDE PXD064681 MaxQuant_output.zip/parameters.txt | `1ac3b2cd3c3dfee1` | The whole file, with the User name and Machine name values replaced by "user" and "machine". |
| `MaxQuant2.1.0.0_PXD064681_mqpar.xml` | 33111 | `6bdb8ff1b96ded06` | MaxQuant 2.1.0.0, PRIDE PXD064681 MaxQuant_output.zip/mqpar.xml | `6bdb8ff1b96ded06` | The whole file. |

**Edited:** `MaxQuant2.1.0.0_PXD064681_parameters.txt` has its `User name` and `Machine name` values replaced with
`user` and `machine`, because mzLib is public. The file keeps its shape and every other value. The mqpar.xml paths are
the facility's (`D:\ProteomicsFacility\`) and name no person.

PXD014098's mqpar.xml (MaxQuant 1.5.3.8, CC0) was not used: its folder paths and raw file names name people. The older
mqpar.xml layout (fixed modifications at the top) and searches with several parameter groups are tested with synthetic
files instead.
