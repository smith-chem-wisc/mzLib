# Casanovo 5.2.2 test fixtures: provenance

These two files are Casanovo's own output, unedited. They test `CasanovoMzTabFile` against the mzTab that Casanovo
writes from version 5.2 on. Version 5.2 changed three things. The sequence column now holds the bare sequence. The
peptidoform moved to `opt_global_cv_MS:1003169_proforma_peptidoform_sequence`. The amino-acid scores moved from
`opt_ms_run[1]_aa_scores` to `opt_global_aa_scores`. `Casanovo_5.0.0.mztab` beside them is the older layout.

| Fixture | PSMs | Bytes | SHA-256 | Input spectra (mzLib test data) | Input SHA-256 |
|---|---|---|---|---|---|
| `Casanovo_5.2.2.mztab` | 5 | 5658 | `f59840c685ed0fa37d0685e603b75a7424f01d872178d94aedd1e13f2cbc49f8` | `Test/DataFiles/tester.mgf` (5 spectra) | `ed5985423abb5b9a5d3e6d2298a8b9325977af6299825938ac0862d704903a96` |
| `Casanovo_5.2.2_mzML.mztab` | 10 | 8272 | `750ccfc02b36a55302aebe1b3cd4ba52c5a47b01717e649412ec2dc6d4e4b267` | `Test/DataFiles/noPrecursorScans.mzML` (10 MS2, Thermo ids from `scan=20000`) | `060ebaaad55042a1274d82036097b8b79cf1394c01d8cc74f4d9ffc24b57427b` |

How they were made (2026-12-10):

- Casanovo 5.2.2 from PyPI (`pip install casanovo==5.2.2`), Python 3.12, CPU PyTorch, on Windows. Casanovo
  therefore wrote CRLF line endings, and `.gitattributes` marks the files `-text` so they keep them.
- The weights were `casanovo_orbitrap_v5-2-0.ckpt`, Casanovo's 5.2.0 orbitrap release weights, the ones 5.2.2 selects.
  They were passed with `--model` and default settings otherwise (random_seed 454).
- The command was `casanovo sequence -m casanovo_orbitrap_v5-2-0.ckpt -d <out> -o <stem> <input>`, with the input
  copied to `E:/casanovo52/`. That folder is the `ms_run[1]-location` in each file.
- The input spectra are mzLib's own test files, so the fixtures carry no third-party data.
