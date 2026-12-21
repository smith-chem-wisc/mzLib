# Third-party notices

mzLib is distributed under LGPL-3.0-or-later. It additionally **embeds and redistributes**
third-party data files and native libraries. Their licences are separate from mzLib's and are recorded
here because NuGet consumers receive the compiled assemblies rather than this repository.

---

## PSI-MS controlled vocabulary — `psi-ms.obo`

- **Publisher:** HUPO Proteomics Standards Initiative (PSI), Mass Spectrometry Working Group
- **Source:** https://github.com/HUPO-PSI/psi-ms-CV — https://purl.obolibrary.org/obo/ms.obo
- **Pinned version:** `data-version: 4.1.258`
- **Licence:** Creative Commons Attribution 4.0 International (CC BY 4.0),
  https://creativecommons.org/licenses/by/4.0/
- **Embedded in:** `UsefulProteomicsDatabases.dll`
  (`UsefulProteomicsDatabases/Resources/psi-ms.obo`)

## PRIDE controlled vocabulary — `pride_cv.obo`

- **Publisher:** EMBL-EBI PRIDE Team / PRIDE-Utilities
- **Source:** https://github.com/PRIDE-Utilities/pride-ontology
- **Pinned version:** `data-version: releases/2026-06-19`
- **Licence:** Creative Commons Attribution 4.0 International (CC BY 4.0),
  https://creativecommons.org/licenses/by/4.0/
- **Embedded in:** `UsefulProteomicsDatabases.dll`
  (`UsefulProteomicsDatabases/Resources/pride_cv.obo`)

## UniProt reference-proteome taxonomy — `taxonomy_nodes.tsv.gz`, `proteome_taxa.tsv.gz`

- **Publisher:** The UniProt Consortium (EMBL-EBI, SIB Swiss Institute of Bioinformatics, Protein
  Information Resource). The taxonomy it serves is the NCBI Taxonomy.
- **Source:** https://rest.uniprot.org/proteomes/search?query=reference:true and
  https://rest.uniprot.org/taxonomy
- **Pinned version:** UniProt release `2026_04`
- **Licence:** Creative Commons Attribution 4.0 International (CC BY 4.0),
  https://creativecommons.org/licenses/by/4.0/ — see https://www.uniprot.org/help/license
- **Changes:** reduced to each reference proteome's identifier, taxon, organism name, protein count and
  type, and to the identifier, parent, rank, names and hidden flag of each taxon in those proteomes'
  lineages; rewritten as tab-separated text.
- **Embedded in:** `UsefulProteomicsDatabases.dll`
  (`UsefulProteomicsDatabases/Resources/taxonomy_nodes.tsv.gz`,
  `UsefulProteomicsDatabases/Resources/proteome_taxa.tsv.gz`)

## PRIDE submission validation rules — `pride-submission-validation.json`

- **Publisher:** EMBL-EBI PRIDE Team / PRIDE-Archive
- **Source:** https://github.com/PRIDE-Archive/pride-resources (`guidelines/pride-submission-validation.yaml`)
- **Pinned version:** `version: "2.4.7"`, commit `cc87830f52b2b9b210b8d35ff99258dd8191d6e3` (2026-12-07)
- **Licence:** Apache License 2.0, https://www.apache.org/licenses/LICENSE-2.0
- **Changes:** converted from YAML to JSON (comments dropped, anchors expanded); the content is otherwise
  PRIDE's. The YAML itself is kept beside it in the repository and is not shipped.
- **Embedded in:** `UsefulProteomicsDatabases.dll`
  (`UsefulProteomicsDatabases/Resources/pride-submission-validation.json`)

---

# Redistributed native libraries

Provenance below is pinned by git blob hash against upstream history, not by filename, so each entry
names the exact upstream revision the shipped binary came from.

## UniDec / IsoDec — `isodeclib.dll`, `isogenmass.dll`

- **Publisher:** Marty Lab, University of Arizona — Michael T. Marty
- **Copyright:** 2016 University of Oxford; 2017-2025 Arizona Board of Regents on behalf of the
  University of Arizona
- **Source:** https://github.com/michaelmarty/UniDec
- **Pinned revision:** upstream commit
  [`3fec24bf`](https://github.com/michaelmarty/UniDec/commit/3fec24bf) (2024-11-15). Both binaries
  match that commit byte for byte: `isodeclib.dll` is blob `a89f4ad9648f…` and `isogenmass.dll` is blob
  `072d3f72d33e…`, each identical to `unidec/IsoDec/` at that revision. They came from upstream
  directly, not from a fork.
- **Licence:** BSD 3-Clause, plus a fourth clause requiring citation (quoted below)
- **Redistributed in:** the mzLib NuGet package, copied from `MassSpectrometry/` into consumers' output
  directories. Loaded by P/Invoke from
  `MassSpectrometry/Deconvolution/Algorithms/IsoDecAlgorithm.cs`, reached only when
  `DeconvolutionType` is `IsoDecDeconvolution`.
- **Added in:** mzLib #791, 2025-01-10

**The fourth clause binds anything that redistributes these binaries, mzLib and its consumers
included:**

> 4. Any publications that result from use of the software should cite Marty et al. Anal. Chem. 2015.
>    DOI: 10.1021/acs.analchem.5b00140. If UniDec is redistributed or incorporated into other
>    software, it must be clearly indicated to the end user that UniDec is being used, and the request
>    to cite Marty et al. Anal. Chem. 2015. DOI: 10.1021/acs.analchem.5b00140 must be passed on to the
>    end user.

So a consumer exposing IsoDec deconvolution must tell its own users UniDec is in use and pass the
citation request on. MetaMorpheus discharges this by writing the citation into
`AutoGeneratedManuscriptProse.txt` whenever a task ran with IsoDec selected.

Full licence text: https://github.com/michaelmarty/UniDec/blob/master/LICENSE

**Both binaries are stale, and updating them is a migration rather than a swap.** Upstream has revised
`isodeclib.dll` nine times since (through 2025-10-15), and **removed `isogenmass.dll` entirely** in
June 2025, consolidating that functionality into an `isogen` target whose exported names differ
(`isogenmass_nn`, declared in `isogendep.h`). A future update therefore needs the P/Invoke signatures
revisited, not just the files replaced.

## Bruker — `timsdata.dll`, `timsdata.lib`, `baf2sql_c.dll`, `baf2sql_c.lib`

- **Publisher:** Bruker Daltonics
- **Licence:** proprietary, distributed with Bruker's timsTOF/BAF SDKs. **The terms are not reproduced
  anywhere in this repository**, so what they permit has not been established here and no claim is made
  about it. This is the largest remaining gap in this file.
- **Redistributed in:** the mzLib NuGet package, from `Readers/`. Loaded by P/Invoke from
  `Readers/timsTOF/TimsTofFileReader.cs` (15 imports) and `Readers/Bruker/BrukerFileReader.cs`
  (9 imports).
- **Added in:** `baf2sql_c.*` in mzLib #702, 2023-05-16; `timsdata.*` in mzLib #812, 2025-01-19
- **Platforms:** Windows x86-64 only. Bruker publishes Windows and Linux x86-64 builds and no macOS
  build at all; see smith-chem-wisc/mzLib#1158.

**Action needed:** obtain the applicable Bruker SDK licence and record whether NuGet redistribution is
permitted and on what conditions. Until then this entry documents the gap rather than closing it.

## Microsoft Visual C++ 2012 runtime — `msvcp110.dll`, `msvcr110.dll`, `vcomp110.dll`

- **Publisher:** Microsoft
- **Why present:** dependencies of the Bruker libraries above, not used directly by mzLib. They
  arrived in the same commit as `baf2sql_c.dll` (mzLib #702, 2023-05-16).
- **Licence:** the Visual C++ 2012 redistributable terms, which are Microsoft's and are not reproduced
  here. Microsoft permits redistribution of the runtime's redistributable components under those terms;
  the specific version and conditions have not been verified for this file.

**Action needed:** confirm these are the redistributable components rather than the SDK-only copies, and
record the applicable terms. Shipping loose `msvc*110.dll` files beside an application is also worth
revisiting on its own merits — the supported route is the redistributable package.

## Intel compiler runtime — `libmmd.dll`, `svml_dispmd.dll`

- **Publisher:** Intel
- **Why present:** dependencies of `isodeclib.dll`, which is evidently built with the Intel C compiler.
  They arrived in the same commit as IsoDec itself (mzLib #791, 2025-01-10) and are used by nothing in
  mzLib directly.
- **Licence:** Intel's redistributable terms, which are **not reproduced in this repository**, so no
  claim is made about what they permit.
- **Origin not established:** UniDec bundles files of the same names under `unidec/bin/`, but the copies
  here are **not** byte-identical to UniDec's at the pinned revision `3fec24bf`, nor to its current ones.
  So unlike `isodeclib.dll` these cannot be traced to an upstream commit, and may have come from an
  Intel compiler or oneAPI installation directly.

**Action needed:** establish where these came from and under which Intel redistribution terms.

Worth noting for anyone revisiting this: they are an artifact of *how* IsoDec was compiled rather than
of what it needs. A GCC or Clang build of the same sources links only FFTW and the system math library
— confirmed by building IsoDec from source on macOS arm64, which produces no Intel runtime dependency
at all. Building the natives per platform, as smith-chem-wisc/mzLib#1158 discusses, would retire these
two files rather than needing macOS and Linux equivalents of them.

## Chronologer retention-time model — `Chronologer_20220601193755_TorchSharp.dat`

- **Publisher:** Searle Lab — https://github.com/searlelab/chronologer
- **Licence:** Apache-2.0
- **Citation:** "Deep learning from harmonized peptide libraries enables retention time prediction of
  diverse post translational modifications"
- **Embedded in:** `Chromatography.dll`
  (`Chromatography/RetentionTimePrediction/Chronologer/`), as pre-trained weights loaded through
  TorchSharp by `Chronologer.cs`
- **Note:** Apache-2.0 requires the licence be conveyed with redistribution and that modifications be
  stated. The weights are redistributed unmodified. Consumers exposing Chronologer predictions should
  surface the citation, as MetaMorpheus does for IsoDec.

## ChronologerPtm retention-time model — `Chronologer_PTM_20261212_TorchSharp.dat` and its tables

- **Publisher:** Smith Lab, University of Wisconsin–Madison, adapting Chronologer (Searle Lab, above).
- **Licence:** Apache-2.0, as Chronologer's weights.
- **Embedded in:** `Chromatography.dll` (`Chromatography/RetentionTimePrediction/Chronologer/`): the weights, their slot map
  (`Chronologer_PTM_20261212.slots.tsv`) and a % acetonitrile-to-iRT table (`Chronologer_PTM_20261212.biognosys_irt_map.tsv`), loaded
  by `ChronologerRetentionTimePredictor.CreatePtm` and `CreatePtmOnIrtScale`.
- **What was changed:** Chronologer's published weights (`Chronologer_20220601193755`) were fine-tuned with `ChronologerTrainer` on
  observed retention times from public ProteomeXchange deposits reanalysed by MetaMorpheus. The token embedding was widened from 55 to
  64 rows, for modifications the published alphabet lacks (the slot map); GG on K was retrained with two TMT-labelled forms added;
  methylation on K and R was retrained without ester-like calls; and slots for formylation on K and N-ethylmaleimide on C were added.
  The Chronologer authors have not reviewed or endorsed this adaptation.
- **Published:** with the training deposits, the licence and a statement of the changes. These weights are version 2.0,
  https://doi.org/10.5281/zenodo.25166734; every version of the record, one per set of weights, is at
  https://doi.org/10.5281/zenodo.25065418.
- **Citation:** Chronologer's, above: Wilburn, D. B. et al. Deep learning from harmonized peptide libraries enables retention time
  prediction of diverse post translational modifications. *bioRxiv* (2023), https://doi.org/10.1101/2023.05.30.542978.

## ChronologerPtm steepness model — `Chronologer_PTM_steepness_r4_20261207_TorchSharp.dat` and its tables

- **Publisher:** Smith Lab, University of Wisconsin–Madison, adapting Chronologer (Searle Lab, above) by way of
  ChronologerPtm (above).
- **Licence:** Apache-2.0, as Chronologer's weights.
- **Embedded in:** `Chromatography.dll` (`Chromatography/RetentionTimePrediction/Chronologer/`): the weights, the slot map they
  were trained with (`Chronologer_PTM_steepness_r4_20261207.slots.tsv`) and the table of the modification classes they are
  switched on for (`Chronologer_PTM_steepness_r4_20261207.applies.tsv`), loaded by `ChronologerSteepnessPredictor.CreatePtm`.
- **What was changed:** ChronologerPtm's backbone (round 4 of the iRT project's fine-tuning, the round before the weights
  above) with its one-value output layer replaced by a two-value one, trained with `ChronologerTrainer.FineTuneVectors` on how
  each peptide's retention residual changes from run to run across public ProteomeXchange deposits reanalysed by MetaMorpheus.
  It predicts no retention time: its two values are covariates for a run's calibration
  (`IrtCalibration.FitWithCovariates`), a peptide's sensitivity to the gradient's steepness. Its slot map is ChronologerPtm's
  of that round, so it is narrower than the one shipped with the weights above. The Chronologer authors have not reviewed or
  endorsed this adaptation.
- **Published:** with the training deposits, the licence and a statement of the changes, beside the ChronologerPtm weights:
  <!-- DOI PENDING: cut the Zenodo version carrying these weights before this PR opens, then put its version DOI here -->
  every version of the record, one per set of weights, is at https://doi.org/10.5281/zenodo.25065418.
- **Citation:** Chronologer's, above: Wilburn, D. B. et al. Deep learning from harmonized peptide libraries enables retention time
  prediction of diverse post translational modifications. *bioRxiv* (2023), https://doi.org/10.1101/2023.05.30.542978.

## Thermo Fisher CommonCore — `ThermoFisher.CommonCore.*.dll`

- **Publisher:** Thermo Fisher Scientific
- **Licence:** the RawFileReader licence, which **is** carried in this repository as
  `Readers/Thermo/ThermoRawFileReaderLicence.cs` and is surfaced to end users at runtime rather than
  only recorded here: MetaMorpheus prints it and requires agreement before reading any `.raw` file
  (MetaMorpheus #2725 adds a non-interactive way to agree). This is the one native dependency whose
  terms already reach the user.
- **Added in:** mzLib #446, 2019-06-10
- **Note:** these are managed assemblies rather than native code, and are architecture-neutral apart
  from `MassPrecisionEstimator`, which smith-chem-wisc/mzLib#1156 stops shipping.

---

## Pre-existing embedded data

Recorded here for completeness; these predate the notices file.

| File | Source | Embedded in |
|---|---|---|
| `unimod.xml` | Unimod, http://www.unimod.org/ | `Omics.dll` (`Omics/Resources/`) |
| `PsiModFormalCharges.tsv` | HUPO-PSI PSI-MOD, https://github.com/HUPO-PSI/psi-mod-CV; derived from PSI-MOD.obo 1.039.0 (the formal charges only; replaces the embedded `PSI-MOD.obo.xml`) | `Omics.dll` |
| `ptmlist.txt` | UniProt, https://www.uniprot.org/ | `Omics.dll` |

## Also reviewed, believed mzLib's own

`Digestion/rnases.tsv`, `ProteolyticDigestion/proteases.tsv`, `ProteolyticDigestion/protease_mods.txt`,
`Resources/Mods.txt`, `Resources/RnaMods.txt` and `Resources/TMT.txt` are embedded resources that appear
to be this project's own curation rather than redistributed third-party files, so they have no entry
above. `Mods.txt` and `TMT.txt` describe community-defined modifications, so it is worth confirming
whether their content derives from Unimod or PSI-MOD closely enough to warrant attribution.

Fetch procedures for the two vocabularies added alongside this file are in
`mzLib/UsefulProteomicsDatabases/Resources/PROVENANCE.md`.

---

# Ported models

## Prosit 2025 40PTM — `PredictionClients/LocalModels/` (`Prosit2026MetaMorpheusPTM`, `PrositNetwork`)

- **Publishers:** Wilhelm Lab, Technical University of Munich.
  - DLOmix: https://github.com/wilhelm-lab/dlomix.
  - The Prosit 2025 40PTM model: W. Gabriel, https://doi.org/10.5281/zenodo.17641485 (v1, `model.savedmodel.zip`, md5
    `d2ed71dc2396692ff6f526e88edc7f66`).
- **Code:** `PrositNetwork.cs` reproduces Prosit 2025 40PTM's network, as DLOmix defines it, from the published model's named
  weights. It is not copied from DLOmix, and it gives Koina's predictions to within 0.0001 on every ion. DLOmix's licence:

  > MIT License
  >
  > Copyright (c) 2021 Wilhelm-lab
  >
  > Permission is hereby granted, free of charge, to any person obtaining a copy of this software and associated documentation files
  > (the "Software"), to deal in the Software without restriction, including without limitation the rights to use, copy, modify,
  > merge, publish, distribute, sublicense, and/or sell copies of the Software, and to permit persons to whom the Software is
  > furnished to do so, subject to the following conditions:
  >
  > The above copyright notice and this permission notice shall be included in all copies or substantial portions of the Software.
  >
  > THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF
  > MERCHANTABILITY, FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE AUTHORS OR COPYRIGHT HOLDERS BE LIABLE
  > FOR ANY CLAIM, DAMAGES OR OTHER LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM, OUT OF OR IN
  > CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE SOFTWARE.

- **Weights:** not embedded in mzLib and not redistributed by it.
  - **What they are:** `Prosit2026MetaMorpheusPTM` loads weights adapted from Prosit 2025 40PTM's (CC BY 4.0,
    https://creativecommons.org/licenses/by/4.0/).
  - **What was changed:** the Smith Lab fine-tuned them on public spectra (unlabelled, TMT and TMTpro; HCD and CID) and extended them
    from 30 to 50 residues.
  - **Where they are:** published under CC BY 4.0 at https://doi.org/10.5281/zenodo.25064622.
  - The Prosit authors have not reviewed or endorsed this adaptation.
- **Citation:**
  - Gessulat, S. et al. Prosit: proteome-wide prediction of peptide tandem mass spectra by deep learning. *Nat Methods* 16, 509–518
    (2019), https://doi.org/10.1038/s41592-019-0426-7.
  - Gabriel, W. et al. Learning the Unseen: Data-Augmented Deep Learning for PTM Discovery with Prosit-PTM. *bioRxiv* (2025),
    https://doi.org/10.1101/2025.11.07.687302.
- **Note:** consumers exposing these predictions should surface the citation, as MetaMorpheus does for IsoDec.

---

# Redistributed keys

## EMBL-EBI public Aspera key — `aspera_tokenauth_id_rsa`

- **Publisher:** EMBL-EBI (the key for anonymous Aspera downloads from its public archives, KB0011565)
- **Source:** pridepy, https://github.com/PRIDE-Archive/pridepy (`pridepy/aspera/key/aspera_tokenauth_id_rsa`)
- **Pinned version:** pridepy commit `fbd30d43366c69a93a11600f09bb46fe33f96a93` (2025-12-22);
  SHA-256 `4f90eaab1230f9793d357ea7669ff9205edd30864a0bcf5ef3eb42a2720de1f1`
- **Licence:** pridepy is licensed under the Apache License 2.0, https://www.apache.org/licenses/LICENSE-2.0
- **Embedded in:** `UsefulProteomicsDatabases.dll`
  (`UsefulProteomicsDatabases/Resources/aspera_tokenauth_id_rsa`)
- **Note:** a public key in all but name; EBI gives it to everyone, and it grants nothing beyond public downloads.
