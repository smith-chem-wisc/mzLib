# mzLib 1.0.602 — corrected differential p-values, Thermo DIA isolation windows, a Chronologer for modified peptides, any mzTab 1.0 file, and checked PRIDE deposits
**Source:** `1.0.601..1.0.602` (`2e8c583d8..2b7de08ac`, 34 PRs)
**Contributors:** @acesnik, @Alexander-Sol, @pcruzparri, @trishorts

**Run differential results from 1.0.600 and 1.0.601 again.** `DifferentialAnalysis.Run` gave p-values that were too
small: on 42 public label-free datasets split so that nothing differs, 10.6% of proteins had p < 0.05, and 88% of
comparisons called at least one protein changed at 5% FDR. The method is replaced (#1648). Distrust every row with
`method_version` `diff-1.0` and a `model_used` that starts with `peptide_mixed_model`, and every `diff-1.0` row of a TMT
table or of a design with several samples from one individual. No new search is needed. MetaMorpheus's own fold changes
never came from this code.

**Move programs that read MetaMorpheus's protein tables to 1.0.602 before, or with, the MetaMorpheus that uses it.** The
occupancy cells now have one segment per accession (#1639), and mzLib 1.0.592 to 1.0.601 throws `FormatException` on some
of the new ones.

MetaMorpheus can take this release with a pin change alone: there is no new dependency or DLL, and 4,420 of its 4,423
tests pass, 3 are skipped and none fail; see **Downstream**.

Answers change for existing callers in these places:
- every differential row made from two or more peptides, precursors or ions, most other TMT rows, and the default
  `analysis_id` (#1648), and `DifferentialResults.tsv`, which gains three columns in its middle (#1632);
- DIA and targeted scans read from Thermo `.raw` files (#1637);
- occupancy cells in protein-group tables (#1639);
- Chronologer's predictions for N-terminal pyroglutamate and cyclized carbamidomethyl-Cys (#1641), which feed
  MetaMorpheus's PEP;
- neutral-loss ions read from a `.psmtsv`, and libraries made from them (#1644);
- Casanovo 5.2 mzTab files (#1661), and some mzIdentML scan numbers (#1660);
- which modifications the Koina models take (#1645, #1443, #1676);
- site-trait fits where no animal was run twice, and counted-run fits (#1629);
- digests with `RespectCleavageBlockingModifications` (trimethyllysine, #1647) or `RespectCleavagePromotingModifications`
  (O-glycans from `Mods.txt` and Unimod, #1666) on, and ETD searches with acetyl-K or trimethyl-K (#1669);
- Reactome and KEGG links on entrapment entries (#1670), and the set test, which nothing calls yet (#1657);
- smaller ones: a Q Exactive's instrument name (#1628), a PROXI spectrum's scan number (#1654), a drafted TMT SDRF's
  fractions (#1658), and a new warning in `LoadProteinFasta`'s `errors` (#1528).

## Breaking changes

- **The set test and the differential runner lost their robust-weighting and mixed-model members (#1648, #1657).**
  Source that names one of these stops compiling:

  | removed | PR | instead |
  |---|---|---|
  | `bool robust` on `SetModel.FitSet` and `SetTest.Run` | #1657 | drop the argument; nothing is down-weighted. A call that never passed it still compiles |
  | `SetEstimate.RandomTerms`, `SampleVariance`, `SampleMemberVariance`, `Robust`, `RobustFellBack`, `Weights` (6 properties, 12 accessors) | #1657 | no equivalent. `ResidualVariance` stays, now the variance of the samples' set values about the design; `SampleValues` is new |
  | `SetValueWeight` (type) | #1657 | none; no value carries a weight |
  | `SetModel.SetMixedModel` (`set_mixed_model`) | #1657 | `SetModel.SetSummary` (`set_summary`) |
  | `SetNotRunReason.NotConverged` (`not_converged`) | #1657 | `NotLinked` (`not_linked`), `NoSpread` (`no_spread`), or a `not_estimable:*` status |
  | `DifferentialConstants.MixedModel`, `MixedModelReduced` | #1648 | `ProteinSummary` (`protein_summary`), `ProteinSummaryReduced` (`protein_summary_reduced`) |
  | `DifferentialConstants.RobustRule`, `DifferentialDecisionRules.RobustFellBack` | #1648 | none; the runner no longer writes either |

  A binary built against 1.0.601 that uses the other members throws `MissingMethodException` or `TypeLoadException`, and
  so does one that calls `FitSet` or `SetTest.Run` at all. The removed constants were copied into it, so there it still
  runs, and silently matches no row of the new output.
- **Rebuild against this release if you call or construct any of these (#1629, #1648).** Each gained one last optional
  parameter, and no overload of the old shape was kept. The defaults give 1.0.601's numbers.
  - `LogitNormalMixedModel.Fit`: `bool groupTerm = true` (#1629);
  - `NestedMixedModel.ModerateContrasts` over parts: `bool moderate = true` (#1648);
  - `MixedModelModerationPart`: `IReadOnlyList<double>? PriorCovariate = null` (#1648);
  - `DiagnosticFit`: `IReadOnlyList<double>? Log2PeptideValues = null` (#1648).

  Source that calls or constructs them compiles unchanged. A binary built against 1.0.601 throws
  `MissingMethodException` until it is rebuilt. The last two are positional records, so source that deconstructs one
  into the old number of variables (3 and 9) does not compile.
- **Two public constants changed value, and a constant is copied into the code that uses it.**
  `DifferentialConstants.MethodVersion` goes from `diff-1.0` to `diff-1.2` (#1648; no release had a `diff-1.1`), and
  `ReactomeAccessionAnnotation.DefinitionVersion` from 1 to 2 (#1670). A program given the new DLLs without a rebuild
  labels new results with the old version.
- **`DifferentialSettings.Robust` now defaults to `false` and does nothing (#1648).** It defaulted to `true`. It still
  enters the `analysis_id`; see **Changed answers**.
- **Two public constants swapped values: `ChronologerSequenceFormatSchema.NTermPyroGlu` is now `(` and
  `NTermCyclizedCamCys` is `)` (#1641).** They were the other way round. A `const` is copied into the code that uses it,
  so a binary built against 1.0.601 keeps the old characters until it is rebuilt, and any stored Chronologer string that
  starts with `(` or `)` was written with the old meaning. MetaMorpheus, FlashLFQ, ProteaseGuru and PXReprise use
  neither constant.
- **New enum members, all appended; no existing value moved.** `SupportedFileType` gains `SiteOccupancyTsv` = 42 (#1639),
  `MzTab` = 43 and `MzTabGz` = 44 (#1660); `Software` gains `MzTab` = 21 (#1660); `FastaHeaderType` gains `Ncbi` = 4
  (#1528); `ReactomeMembershipStatus` gains `ShuffledEntrapment` (#1670); `PredictorType` gains `ChronologerPtm` and
  `ChronologerPtmIrt` (#1664). A `switch` that throws on an unknown value needs the new cases.
- **`ParseFileType` no longer throws on a non-Casanovo `.mztab` or `.mztab.gz` (#1660).** Code that took the exception to
  mean "unsupported" now gets a file type.
- **What does not break:** outside the differential statistics and the mixed models, no public member was removed,
  renamed or given a new signature. `mzLib.nuspec` is unchanged since 1.0.601: no new package dependency, no new DLL, and
  the same list of files. `DigestionParams` is unchanged. `SiteTraitEffect` keeps its constructor, and
  `DifferentialResult` gains properties only.

## Changed answers

- **Differential abundance p-values and standard errors were too small, and the method is replaced (#1648).**
  `DifferentialAnalysis.Run` shipped in 1.0.600 (#1591). In 1.0.600 and 1.0.601 it fitted every peptide value of a
  protein in one mixed model, and shared between proteins the spread of peptides *within* a sample, when the uncertainty
  of a comparison is mostly the spread *between* samples. Down-weighting outliers made it worse.
  - **How wrong,** on one condition's samples split into two random groups (42 public label-free datasets, 633
    comparisons, mzLib 1.0.600):

    | | should be | 1.0.600, 1.0.601 | 1.0.602 (37 of the datasets, 572 comparisons) |
    |---|---:|---:|---:|
    | proteins with p < 0.05 | 5% | 10.6% | 5.1% |
    | proteins with p < 0.01 | 1% | 5.1% | 1.1% |
    | comparisons calling at least one protein at 5% FDR | few | 88% | 9% |

    On comparable label-free data with changes added, 39% of the old calls at 5% FDR were false. On simulated TMT data 8
    to 10% were, against 3.3 to 4.4% now. Psap in PXD002467 (3 against 3 samples, 11 peptides) went from p = 5e-9 on
    180,516 degrees of freedom to p = 0.006 on 40.6; that comparison's 235 called proteins become none.
  - **Which rows.** Every row with two or more usable peptides (label-free), precursors (DIA) or ions (TMT, iTRAQ):
    `model_used` `peptide_mixed_model` or `peptide_mixed_model_reduced`. One-ion TMT rows move too, wherever a plex's
    samples had their median protein made equal, which is new. So does every row of a design with several samples from
    one individual.
  - **Which rows keep their numbers.** One-peptide rows (`moderated_t`) of a label-free or DIA table with one sample per
    individual: the 30 such rows in the R fixture have the same effect, SE, df and p as before. Their *adjusted* p can
    still change, because Benjamini–Hochberg runs over both kinds of row together.
  - **The method now** is MSstats's (MSstatsTMT's for isobaric data) with DEqMS's shared variances. Tukey's median
    polish gives one value per protein and sample, a linear model tests those values, and the variance shared between
    proteins follows how many peptide values stand behind each. Nothing is imputed or down-weighted. Against R on the
    test fixtures, effects agree to 1e-8 and SE, df and p to 1e-6.
  - **Some comparisons that had a number no longer have one.** `MinimumSamplesPerSide` now counts individuals, so three
    samples of one animal against three of another is `below_support:min_2_per_side`; 1.0.601 gave it a p-value, below
    0.05 for 37% or more of unchanged proteins in simulation. Repeated samples of one individual in one group are
    averaged. With an individual in both groups (a paired design), the individual is a random term and no variance is
    shared between proteins.
  - **What to do with stored or published results.** Run them again from the same quantified tables; no new search is
    needed, and no cutoff or factor corrects the old p-values. Effects move too (Psap: −1.14 to −1.29 log2), so do not
    mix rows of the two versions in one ranking, pool or plot. MetaMorpheus's own fold-change output never came from
    this code.
- **The same request now has a new `analysis_id`, and in one case it does not (#1648).** The settings feed the id, and
  the default `Robust` changed, so a caller on default settings gets new ids. A caller who set `Robust` explicitly, to
  `true` or `false`, gets the id it had in 1.0.601, over different numbers. **Key stored results on `analysis_id` and
  `method_version` together.**
- **The files `DifferentialAnalysisResult.Write` makes change (#1632, #1648).**
  - `DifferentialResults.tsv` has 60 columns, where it had 57. `n_covariate_values`, `covariate_min` and `covariate_max`
    are columns 45 to 47, after `n_samples_total`, and everything from `n_peptides` on moves three places right. A
    reader by name keeps working; one by position, or that checks the count, does not. mzLib has no reader of its own
    for this file. `definition_version` stays `DEF-DIFF v1`.
  - `model_used` is `protein_summary`, `protein_summary_reduced` or `moderated_t`. `n_observations` counts protein
    values: 6, not 30, for 5 peptides in 6 samples. `robust` is `false` and `robust_fell_back` is always empty.
    `mean_numerator` and `mean_denominator` are on the protein summary's scale. An isobaric table's `normalization`
    reads `global_channel_median_then_protein_median` where the proteins were evened, which needs 100 proteins
    (`NormalizationFloor`) with a value in every sample of a plex.
  - `DifferentialDecisions.tsv` gains the rules `separate_parts`, `repeats_averaged` and `not_moderated`, and no longer
    writes `robust_fell_back`.
  - `StatisticalReport.md` names the method at its top and lists its steps, its differences from MSstats and its
    references. The mean-variance figure of `protein_summary` rows, and its data file, use `log2_peptide_values` where
    they used `average_log2`.
- **A DIA or targeted scan read from a Thermo `.raw` keeps the isolation window the method set (#1637).** The reader
  moved every MSn scan's `IsolationMz`, and `IsolationRange` with it, onto the nearest peak of the scan's own spectrum
  within 0.1 m/z. For a data-dependent scan that peak is the selected ion. A DIA scan has none, so the peak was whatever
  fragment lay near the window's centre, and one window split into many. Now only data-dependent scans move.

  | run | MS2 scans | moved in 1.0.601 | windows in the method | distinct windows, 1.0.601 | now |
  |---|---:|---:|---:|---:|---:|
  | PXD022589, Q Exactive HF-X | 78,762 | 8,725 (11.1%) | 48 | 7,828 | 48 |
  | PXD050610, Orbitrap Eclipse | 37,460 | 12,646 (33.8%) | 20 | 9,254 | 20 |
  | PXD071205, Orbitrap Astral | 187,948 | 113,325 (60.3%) | 250 | 104,581 | 250 |

  - On PXD050610, MetaMorpheus 1.1.16's DIA search found 24–26% fewer precursors per run from `.raw` than from the same
    runs with their windows restored. On the other two runs, the new values equal msconvert's window targets on every
    scan (266,710 of 266,710).
  - **Targeted scans (PRM, tMS2) change too,** because their windows are also set by the method.
  - **`SelectedIonIntensity` is now null on DIA and targeted scans.** It was the intensity of the peak the window moved
    onto, usually a fragment. The mzML and MGF writers leave it out.
  - **An mzML written from a DIA `.raw` by an earlier mzLib keeps its moved windows.** Write it again from the `.raw`.
  - **What does not change:** data-dependent scans. `sliced_ethcd.raw` scan 6 still goes from 797.1675 in its filter to
    its peak at 797.1041.
- **Occupancy cells in a protein-group table have one segment per accession, and exact intensities (#1639).** In
  `CountOccupancy_<label>` and `IntensityOccupancy_<label>`, a group member with no modified site used to get no
  segment, so the segments could not be paired with `Protein Accession` by position. It now gets an empty one: where
  `A|B|C` had sites on A and C only, the cell was `a|c` and is `a||c`.
  - **How often it mattered:** of 56,914 cells that could be misaligned, in 218 tables from 211 public datasets
    (MetaMorpheus 1.1.9 to 1.1.16), 42 were, in 7 rows. If you paired segments with accessions by position, check groups
    whose segment count differs from their accession count.
  - The intensity pair is written in full (`14812165/16578923.03125`), where it had four significant digits
    (`1.481E+07/1.658E+07`). The fraction keeps four decimals. Both fractions are written with a decimal point in every
    culture; under de-DE they had a comma, which mzLib's parser refuses.
  - **New mzLib reads old tables; old mzLib does not read every new one.** `ModificationOccupancyCell.Parse` in 1.0.592
    to 1.0.601 throws `FormatException` on an empty leading or middle segment (`|c`, `a||c`), and reads `a|` as one
    member. This release reads both forms. `CanZipWith(accessions)` says whether a cell can be paired by position:
    always for a whole new cell, and for an old one only when every member had sites.
  - A cell mzLib cuts at 32,000 characters now always reads as cut. An old cell cut just after a `;` is now reported as
    cut and keeps its sites; its last member's sites were dropped without a word.
  - **What does not change:** counts, fractions, blank cells, column names, and every other column. Two PXD035446 files
    searched on MetaMorpheus master with both mzLibs gave 230 identical groups apart from these cells.
- **Chronologer encodes N-terminal pyroglutamate and cyclized carbamidomethyl-Cys as its published weights were trained
  (#1641).** The encoding follows Chronologer's own encoder: `(e` for pyroglutamate from E or Q, `)d` for the cyclized
  Cys. mzLib wrote `)E`, `)Q` and `)c`. Predictions, checked with the default settings:

  | peptide | 1.0.601 | 1.0.602 |
  |---|---|---|
  | `[Common Artifact:Water Loss on E]EPEPTIDEK` | `)EPEPTIDEK_`, 6.98 | `(ePEPTIDEK_`, 7.81 |
  | `[Common Artifact:Ammonia loss on C]C[Common Fixed:Carbamidomethyl on C]PEPTIDEK` | `)cPEPTIDEK_`, 6.71 | `)dPEPTIDEK_`, 8.86 |

  - **Against observed times** (PXD012307, 32 runs; unmodified spread 0.58 % acetonitrile), the bias goes from +1.39 to
    −0.26 for cyclized Cys (2,665 observations) and from +1.51 to +0.13 for pyroglutamate from Q (81). For pyroglutamate
    from E (1,464) it goes from −0.08 to −0.18, and the spread from 0.66 to 0.61.
  - **A cyclization's mass on a residue that cannot cyclize is no longer guessed to be pyroglutamate.** Neither is
    N-terminal propionamide, which a wrong UNIMOD id (24) had put there. `RemoveIncompatibleElements`, the default, now
    predicts the peptide without the modification; `ReturnNull` refuses it. Examples are
    `Less Common:Propionamidation on X` and `UniProt:Pyruvic acid (Ser) on S`.
  - **What does not change:** every other peptide. Of 3,341 catalogued modifications placed on a short peptide, 17
    encode differently, all N-terminal. Cached predictions for those peptides need recomputing.
- **A neutral-loss ion read from a `.psmtsv` has its own intensity, not its charge (#1644).** The reader took the third
  number in the string, and a loss adds a number of its own. The mass error was misread the same way, which moved the
  ion's theoretical mass by its charge in Da.

  | ion in the file | intensity, 1.0.601 | intensity, 1.0.602 | mass error, 1.0.601 | mass error, 1.0.602 |
  |---|---:|---:|---:|---:|
  | `(y3-97.98)+1:21290` (phosphate loss) | 1 | 21290 | 1 Da | −0.0006 Da |
  | `(M0-1337.45)+2:5557` (glycan loss) | 2 | 5557 | 2 Da | −0.0027 Da |

  - This reaches everything that reads `MatchedIons`, `ToLibrarySpectrum` included. **Rebuild any library made from a
    `.psmtsv` of phosphopeptides or glycopeptides.**
  - Oligo M ions written without a number (`M-5`, `M-P-5`, `M-A-5`) were read as intensity 1 and are also right now
    (checked on the test file `OsmWithCustomMIons.osmtsv`: 3 of its 77 ions).
  - **What does not change:** the files, which were always right, and every other ion without a loss.
- **Casanovo 5.2 mzTab files are read with their modifications, scores and scan numbers (#1661).** Casanovo 5.2 moved
  the peptidoform to a ProForma column, renamed the amino-acid score column, and names an mzML spectrum by its id.
  1.0.601 read such a file without an error and got all three wrong: every peptide came out unmodified,
  `AminoAcidScores` was null on every PSM, and `OneBasedScanNumber` was 0 for every PSM of an mzML input.
  - In the two 5.2.2 test files, 3 of 5 and 2 of 10 PSMs are modified; 1.0.601 read 0 and 0. The first PSM reads
    `[Common Artifact:Carbamyl on X]LYGPGLSPHR` where it read `LYGPGLSPHR`, and the mzML file's scans read 20000, 20001,
    ... where they read 0.
  - **`DeNovoMapper` mapped those modified peptides as unmodified.** Run any mapping of Casanovo 5.2 output again.
  - The new `CasanovoMzTabRecord.ProFormaSequence` holds the ProForma column, null in older files. `ModifiedSequence`
    is still the `sequence` column as written, which in 5.2 is the bare sequence. Written files keep the old score
    column name, `opt_ms_run[1]_aa_scores`.
  - **What does not change:** files from Casanovo 5.0 and 5.1.
- **The Koina models that take any Unimod modification now read MetaMorpheus's and UniProt's names (#1645).** These are
  the four Prosit 2025 22/40PTM models, AlphaPeptDeep, DeepLC, IM2Deep and ms2pip.
  `PEPS[Common Biological:Phosphorylation on S]TIDEK` was refused with a warning. It is now sent as
  `PEPS[UNIMOD:21]TIDEK` and predicted.
  - Of 158 modification names seen in a large set of public searches, Prosit 2025 takes 116, up from 13. Weighted by the
    peptides that carry them, that is 86.8%, up from 39.7%.
  - A library or score that skipped these peptides now includes them, so counts of refused inputs fall. Under
    `RemoveIncompatibleElements`, a peptide that was predicted bare is now predicted with its modification.
  - **Prosit 2025 handles all of it:** 307 more of mzLib's catalogued modifications are accepted, and one live call
    predicted every one. No modification that was accepted before gets a different id or is now refused.
  - **DeepLC, IM2Deep, AlphaPeptDeep and five ms2pip models refuse every N-terminal modification, by name (#1676).** They
    refused MetaMorpheus's and UniProt's names before, and now refuse `Unimod:` names too, which 1.0.601 sent and the
    models misread; see **Known issues**. Under `RemoveIncompatibleElements` it is removed, with a warning. The ms2pip TMT
    and iTRAQ models take an N-terminal label as before.
- **Eighteen Koina models hold back a modification on a residue they have no token for (#1443).** mzLib checked only the
  UNIMOD id, so oxidation on P went to a model that knows only `M[UNIMOD:35]`. Most models answered 400, and mzLib split
  the request to find the culprit. Chronologer, UniSpec and the three crosslink models answered with a wrong prediction:
  in `PEP?IDEK`, Koina's Chronologer gives oxidation on A exactly the value, 4.3308, that it gives other modifications
  it does not know.
  - Now `ReturnNull` gives a warning naming the modification, `RemoveIncompatibleElements` predicts without it, and
    `ThrowException` throws, all before anything is sent. `AllowedModificationTokens` lists what a model takes; null
    means any residue.
  - The models are Prosit 2019 and 2020 (intensity and iRT, TMT included), Prosit 2023 timsTOF, the Prosit cit, lac and
    ptm2 models, Altimeter, the crosslink models CMS2, CMS3 and NMS2, UniSpec, and Koina's Chronologer
    (`ChronologerRT`).
  - On a model that knows only oxidized M and carbamidomethyl C, 48 catalogued modifications are affected, all named
    `Unimod:` or `Less Common:`, such as `Less Common:Oxidation on F`. A crosslinker on a residue other than K
    is held back too.
  - **UniSpec gets no N-terminal modification at all until #1604;** see **Known issues**.
  - **What does not change:** `AllowedUnimodIds` on every model, and what every other model sends.
- **Site-trait fits answer where they refused, and stop calling false hits from too little scatter (#1629, #1655).**
  This is `SiteTraitEffects.Fit`.
  - **With any options:** a site none of whose replicates has two runs (one run per animal, the usual design once
    fractions are combined) was `TooFewGroups` with no effect. It is now fitted without the per-replicate term, by least
    squares when no run is counted. PXD044773 in its own design goes from 0 sites fitted to 171 (counted runs on). The
    q-values of a call's other sites can move, because more p-values are adjusted together.
  - **With `BoundCells = Sampling` (since 1.0.598):** a site with counted runs keeps its own run-to-run variance only
    when measured in at least 4 replicates, one of them twice; otherwise it borrows the call's median. Where no
    replicate has two runs, the variance is moderated over all sites, as limma does, and with fewer than 3 sites to
    learn from the status is `NoScatterToBorrow`. Run again any result made with `Sampling`.
  - **Why:** against made-up traits, where every hit is false, 1.0.601 gave 39 false hits at q ≤ 0.1 in 18 fits on three
    deposits with repeat runs, all in one deposit. This release gave 0.
  - The new `SiteTraitEffect.ReplicateTerm` says whether a site's fit had the per-replicate term, and whether an
    unfitted site's would have (#1655). Without the term, `ReplicateVariance` is NaN.
  - **What does not change:** with the default options, a site with a replicate in two runs keeps its effect, SE, df and
    p.
- **Trimethyllysine now blocks cleavage (#1647).** It needs `RespectCleavageBlockingModifications` on, which is off by
  default, and a protease that cuts after lysine. A peptide can then no longer end in a trimethyllysine at a cut, and an
  internal one is no longer counted as a missed cleavage.
  - **Example:** `AAGKVVLKEEF`, trypsin, one missed cleavage, trimethyl-K variable. `AAGK[trimethyl]` and
    `VVLK[trimethyl]` are gone. `AAGK[trimethyl]VVLK` is kept and reports 0 missed cleavages, where it reported 1.
    `AAGKVVLK[trimethyl]EEF` is new. With the flag off, the two releases give the same 11 peptidoforms.
  - **Why:** in 96 unlabelled public searches run without the flag, 1.5% of 137 peptidoforms carrying UniProt's
    trimethyllysine ended at it. Acetyllysine, already on the list, ended peptides in 5.6% of 5,034.
  - The rule matches the name, so it covers seven shipped entries: `Trimethylation on K` in `Mods.txt`,
    trimethyllysine and trimethyl-5-hydroxylysine in UniProt's list, and Trimethyl, Hydroxytrimethyl and two
    isotope-labelled Trimethyls in Unimod.
  - **What does not change:** mono- and dimethyllysine and the methylarginines still do not block.
- **An ETD search no longer looks for a 45.0204 loss from acetyl-K or trimethyl-K (#1669).** `Mods.txt` had carried it
  since 2018, from a table that cites no source for it. No lysine side-chain composition fits it; the nearest, CH3NO, is
  the loss of Q and N. On `PEPTKIDE` with acetyl-K, an ETD fragment list goes from 20 products to 13: the c, z• and
  precursor ions at −45.0204 are gone.
  - **What does not change:** HCD, CID and EThcD searches, and dimethyl-R's two ETD losses (45.0579 and 31.0422).
- **A glycan from Unimod or `Mods.txt` now counts as a glycan (#1666).** Its `FeatureType` was null and is now
  `CARBOHYD`, the key UniProt's list gives glycans. That covers 845 of the 2,842 Unimod entries, 614 of them on S or T,
  and the four HexNAc entries in `Mods.txt`.
  - **It changes a digest only with StcE, OpeRATOR, IMPa or SmE, alone or with trypsin, and
    `RespectCleavagePromotingModifications` on,** which is off by default. These proteases then need an O-glycan to cut,
    and 1.0.601 accepted UniProt's O-glycans but not these.
  - **Example:** StcE on `RPPITQSSLGG` with HexNAc variable on T gave only the uncut peptide, with and without the
    HexNAc. It now also gives `RPPIT[HexNAc]Q` and `SSLGG`. For IMPa, the same HexNAc just before a cut now also
    prevents it.
  - **What does not change:** `ModificationType`, so MetaMorpheus's categories and its task files; and every digest with
    the flag off.
- **A database written by G-PTM-D before this release keeps its own copy of both changes' modifications (#1669,
  #1666).** Such a database carries its modification entries at the top, and `LoadProteinXML` uses them ahead of
  `Mods.txt`. So acetyl-K from it still has the ETD loss, and HexNAc from it is still not a glycan to StcE. A database
  written by 1.0.601 and read by this release gave both entries as 1.0.601 had them. Write the database again to
  take the new ones.
- **A shuffled entrapment entry carries no Reactome pathway and no KEGG gene id (#1670),** the rule #1541 gave GO in
  1.0.598. If its database had copied the target's references onto it, 1.0.598 to 1.0.601 gave it the target's pathways
  and gene. It now has one row with the new status `shuffled_entrapment`, and its references no longer count toward its
  organism's species code.
  - **Rebuild stored Reactome membership files once.** The definition goes from v1 to v2: this release refuses a v1
    file, and 1.0.601 refuses a v2 one, each with `InvalidDataException`. The file format stays 1, and a database with
    no entrapment entries gives the same rows.
  - **Nothing marks an old KEGG gene-links file.** It has no definition version, so one made from a database with copied
    references still reads, wrong links included. Rebuild it with the membership file.
  - Databases from mzLib's entrapment generator since 1.0.597 copy no references, so only the status changes there.
  - See **Known issues** if your foreign-proteome entries use an identifier other than `Random`.
- **The set test is a new, simpler test (`DEF-DIFF-SET v2`, #1657).** With the robust weighting that 1.0.600 made its
  default (#1592), `SetModel.FitSet` and `SetTest.Run` gave p-values that were too small: where nothing differs, a
  one-sided p below 0.01 came up in up to 2.1% of sets. A set now has one value per sample, the average of its proteins'
  values, compared between the groups by least squares. The rate is 0.8 to 1.0% on 41 datasets and on 42 others.
  - It finds slightly fewer real changes: 61% of sets that move by 0.5 log2, against 65%.
  - Every set's effect, SE, df and p change, and so do the pooled rows made from them. A hypothesis of one protein takes
    that protein's differential row, so it changes with #1648.
  - No stored result should exist: nothing in mzLib, MetaMorpheus or PXReprise calls these tests.
- **An mzIdentML PSM named `spectrum=N` now has scan number N, and a Bruker `frame=F scan=S` has none (#1660).**
  `MzIdentMLRecord.OneBasedScanNumber` was -1 for the first and S for the second. `spectrum=N` is the spectrum's id in
  its file, as OpenMS writes it. The Bruker S counts within a frame and repeats in every frame, so it never identified a
  spectrum; it now gives -1. `scan=N` and `index=N` read as before. The mzTab and Casanovo readers share the rule,
  except that Casanovo's "no number" is 0.
- **Q Exactive `.raw` files now get their instrument name in mzML and SDRF (#1628).** These files name the model "Q
  Exactive HF Orbitrap", and PSI-MS calls it "Q Exactive HF". The lookup failed, so a calibrated or averaged mzML said
  only "instrument model", and an SDRF built from it said `not available`. A name that fails is now tried again without
  a trailing " Orbitrap", and accepted only if PSI-MS classes the result as an Orbitrap. Q Exactive, Plus, HF and HF-X
  now resolve (MS:1001911, MS:1002634, MS:1002523 and MS:1002877). They were 4,620 of the 10,067 RAW files in one
  reprocessing of 734 PRIDE deposits.
  - **What does not change:** every name that resolved before. An mzML already written without its instrument stays so.
- **A spectrum fetched from PRIDE's PROXI service has its scan number again (#1654).** PRIDE stopped sending the scan
  number around 2026-11-29, so `ToMsDataScan` called every spectrum scan 1. It now reads the number from the USI
  (`...:scan:17555:...` gives 17555, and `NativeId` `scan=17555`). Scan 1 is left only for a USI that names no scan
  number. PRIDE also stopped sending the polarity, which reads as `Unknown`.
- **`LoadProteinFasta` reports headers its accession regex does not match (#1528).** It already fell back to the whole
  header line as the accession, in silence. It still does, and `errors` now gains one entry per file: `Warning: 2 of 2
  FASTA headers did not match the accession regex, so the whole header line was used as the accession: <path>`.
- **`SdrfDrafter` writes a TMT run's fraction where the deposit's record states it (#1658).** If the record says
  "separated into 12 fractions" and a number in the file names counts 1 to 12, the fraction is that number, marked
  `inferred`. It was `not available`. `Plex1_F03.raw` gives 3, and `TMT1-bRPLC01-2` gives 1.
  - Of 1,148 cached PRIDE deposits, 13 drafts change and only in their fraction cells; 1,135 are byte-identical. Of the
    1,741 runs that gain a fraction, 1,326 agree with the curated SDRF, 33 differ (two deposits whose curated files look
    inconsistent), and 382 are not in it.
  - **A `likely` claim passed to `ApplyEvidence` no longer fills such a cell;** only a `certain` one replaces an
    `inferred` value.
  - **What does not change:** a run counter is never renumbered into fractions, and the plex and the technical replicate
    stay `not available`.

## New

- **`ChronologerPtm`, a Chronologer fine-tuned for modified peptides (#1664, #1668).** Ask for it with
  `RetentionTimePredictorFactory.Create(PredictorType.ChronologerPtm)` or
  `ChronologerRetentionTimePredictor.CreatePtm()`. Nothing selects it by default. Predictions are in % acetonitrile, as
  the published model's are.
  - **What it adds:** deamidation (N, Q), carbamylation (N-terminus, K, R), hydroxylation (P, K, N), ammonia loss (N),
    citrullination (R), TMTpro (N-terminus, K), formylation (K), N-ethylmaleimide (C), and the ubiquitin remnant on K
    carrying TMTpro or TMT. With the default settings the published model drops these and predicts the bare peptide: for
    `PEPTIDEN[Common Artifact:Deamidation on N]GR` it gives 4.55, the unmodified value, and `ChronologerPtm` 5.08
   .
  - **Training:** about 740,000 peptidoforms from 159 public deposits.
  - **Accuracy on deposits from other labs:** on unmodified peptides its error is 0.989 times the published model's
    unlabelled, and 0.974 with TMT. On modified classes the error is still larger than on unmodified peptides: 1.07
    times for oxidation, 1.14 for acetylation, and about 2.1 to 2.5 for methylation, phosphorylation and citrullination.
  - **Ubiquitin remnant (GG on K):** on labs it never saw, 0.84 to 0.93 times the unmodified error. On the one deposit
    set aside for a single test (PXD036865: TMTpro, RTS-SPS-MS3, FAIMS) it was 1.28 times, which missed the 1.10 the
    test asked. That test used the previous round of weights, whose GG these keep.
  - **What ships:** the weights (485 KB), their slot map and an iRT table, embedded in `Chromatography.dll`, so it works
    offline. They are Apache-2.0, as Chronologer's are, and also published at https://doi.org/10.5281/zenodo.25166734.
    `THIRD-PARTY-NOTICES.md` has the entry; cite Chronologer.
- **`ChronologerPtm` on iRT: `PredictorType.ChronologerPtmIrt`, or `CreatePtmOnIrtScale()` (#1664).** The scale is the
  one the Biognosys iRT kit defines, reached by a straight line through the kit's eleven peptides: iRT = 7.3247 × %
  acetonitrile − 45.77. On 226 other standards that line never saw, the median error is 2.44 iRT, and 90% are within
  5.83.
  - **Do not mix it with Prosit's times in one library.** Prosit 2025 puts the kit's 0 near 24 and its 100 near 137.
    Take all of a library's times from one model.
  - `MappedRetentionTimePredictor` is the wrapper behind it: any predictor read through an `IrtCalibrationModel`, with a
    `Provenance` that says where the map came from.
- **`Prosit2026MetaMorpheusPTM` predicts fragment intensities without Koina, for peptides up to 50 residues (#1663).**
  It is Prosit 2025 40PTM fine-tuned on public spectra of modified and labelled peptides, and is used as
  `Prosit2025Intensity40PTM` is:

  ```csharp
  var model = new Prosit2026MetaMorpheusPTM(@"C:\models\Prosit2026MetaMorpheusPTM.dat");
  var predictions = model.Predict([new("PEPTIDEK", 2, 30, null, "HCD")]);
  ```

  - **You must download the weights yourself:** 14.4 MB, CC BY 4.0, from https://doi.org/10.5281/zenodo.25064622. mzLib
    neither ships nor fetches them, and without the file the first prediction throws `FileNotFoundException`. After that
    it needs no network. The published file loads and predicts in this release.
  - **Accuracy:** median spectral angle on 37 HCD datasets held out until the model was frozen:

    | | Prosit 2025 40PTM | this model |
    |---|---:|---:|
    | unmodified, unlabelled (13 labs) | 0.810 | 0.811 |
    | unmodified, TMT (5 labs) | 0.818 | 0.841 |
    | unmodified, TMTpro (5 labs) | 0.745 | 0.851 |

    Of 27 modified classes with at least 500 spectra from at least 4 labs, 23 improve by more than labs differ, and none
    falls.
  - A prediction's `FragmentMZs` are null; `GenerateLibrarySpectraFromPredictions` works out its own. Charges 1 to 6,
    HCD or CID, b and y ions at charges 1 to 3.
  - **Cite Prosit** (Gessulat 2019, Gabriel 2025); `THIRD-PARTY-NOTICES.md` asks programs that show its predictions to
    say so.
- **`MzTabFile` reads the PSM table of any mzTab 1.0 file, `.mztab` or `.mztab.gz` (#1660).** PRIDE and MassIVE serve
  results in this format from many tools. The tests read files from OpenMS, MaxQuant, Proteome Discoverer, Mascot, and
  PRIDE's and MassIVE's converters.
  - `Results` holds one `MzTabPsm` per PSM: its run, native id, scan number, proteins, decoy status, scores, charge,
    m/z, and the peptidoform in mzLib's notation. Rows of one PSM are merged across the file. `EnumeratePsms` streams a
    file too large to load, and merges only adjacent rows. `Metadata` gives the runs, software, scores and declared
    modifications.
  - **Check `ModificationsResolved` before using `FullSequence`.** A PSM whose modifications do not all resolve is kept,
    with an empty `FullSequence` and the reason for each entry in `UnresolvedModifications`. In the test files, every
    OpenMS, MaxQuant, Proteome Discoverer and Mascot PSM resolves (217 of 217). Of those from PRIDE's converter 134 of
    212 do, because it writes PSI-MOD accessions, and of those from MassIVE's 30 of 41, because it writes whole-number
    masses.
  - It handles what producers do differently. MaxQuant leaves its fixed modifications out of the rows, so the reader
    adds them. Proteome Discoverer writes N-terminal modifications at residue 1, so the reader puts an N-terminal TMT
    back on the N-terminus.
  - **To find a PSM's spectrum, match on `NativeId`, not on the scan number.** `spectrum=2458` is an id, and mzLib
    numbers an mzML's spectra by position: in the OpenMS test run that spectrum is scan 303.
  - mzTab-M and files with no `mzTab-version` are refused, as before, now with the reason. Writing is not supported.
    Casanovo files still go to `CasanovoMzTabFile`.
- **`DiaSearchObservations` turns a DIA search's tables into the differential statistics' input (#1633),** in the
  `FlashLFQ` namespace. 1.0.601 had the builder but no mapping, so each caller wrote its own.
  - `FromMetaMorpheus(AllDiaPrecursors, runs, AllDiaProteinGroups)` and `FromDiaNn(report, runs, contaminantAccessions)`
    (TSV, or 2.x parquet) return a `DiaSearchTable`. Its `Table` goes into a request with `QuantStyle = "dia"`.
  - **Report its other four values beside the statistics:** whether the file wrote quantity kinds, how many blank target
    quantities were read as "not looked for", whether contaminants could be flagged, and whether groups carry decoy
    flags. MetaMorpheus 1.1.16 and DIA-NN write no kinds.
  - A blank or zero DIA-NN quantity is never a 0. DIA-NN precursors are contaminants only if you give the contaminant
    accessions. Two files that become one run name, an unknown label, a missing or empty group table, and a peptide list
    MetaMorpheus replaced with `Output too long for Excel` each throw `ArgumentException`: search with
    `WriteExcelCompatibleTSVs` off.
- **`PrideDepositPackage.Build` turns a finished search into the folder to upload to PRIDE (#1671).** Give it the raw
  files, peak lists, mzIDs, databases, SDRF and output folders. It writes exactly the files to upload, with
  `checksum.txt`, checks them against PRIDE's published rules, and returns the portal sheet: the text for each box of
  PRIDE's submission portal, in order.
  - In the tests, a search of `small.RAW` becomes `small.raw`, `small.mzML`, `small.mzid`, `yeast.fasta`,
    `experiment.sdrf.tsv`, `analysis_results.zip` and `checksum.txt`. This is the layout PRIDE's portal accepted in
    three training-mode submissions (2026-11-17 and 11-18).
  - A `.raw` that an mzID names also gets an mzML, because PRIDE cannot link identifications to spectra inside a vendor
    file. The mzID is pointed at the deposited files, and every spectrum it cites is checked against them. FASTA is
    deposited uncompressed.
  - Local folders are taken out of the mzML, the mzID's file locations and the sheet's data-processing text. Settings,
    logs and prose go into the archive unchanged, with a warning when one names a local folder, which would become
    public.
  - It builds in a temporary folder and moves the package into place only when complete. It never builds over an
    existing package.
  - **Read `Findings` and `Check`, not only `HasErrors`.** What is left out is a warning, not an exception.
- **`PrideSubmissionCheck.Check` checks any folder against PRIDE's rules (#1671),** without building one. It reports
  each file's category, missing files, raw-file signatures and checksums. `PrideSubmissionRules.Pinned` is PRIDE's rules
  2.4.7; a newer copy can be passed as JSON. The default profile is `generic`, the one PRIDE applies to MetaMorpheus.
  - **The rules ship inside `UsefulProteomicsDatabases.dll`:** one JSON file of 113 KB, converted from PRIDE's YAML
    (pride-resources `cc87830f5`, Apache-2.0; notice in the package's `THIRD-PARTY-NOTICES.md`). The package gains no
    dependency.
- **A site-occupancy table: one row per site per sample, one format for DDA and DIA (#1639).** `SiteOccupancyFile`
  writes and reads files whose names end in `SiteOccupancy.tsv` (19 columns, `SupportedFileType.SiteOccupancyTsv`).
  `FromSampleGroups(groups)` builds the DDA rows from the same objects the occupancy cells are printed from.
  - Each row has a state, and only `quantified` rows have an occupancy. A blank is no value and is never written as 0.
    The writer and the reader both refuse a row whose numbers disagree, with an `MzLibException` naming it.
  - `BioPolymerGroupTsvSchema.CountSectionLabels(groups)` gives the names the count columns have, also when two files in
    different folders share a name.
  - **Nothing writes the table yet.** MetaMorpheus is to write `AllSiteOccupancy.tsv` and `AllDiaSiteOccupancy.tsv` in
    later PRs, and mzLib has no DIA builder.
- **`TMT18-GG` and `TMT10-GG` on K in `Mods.txt` (#1662).** TMT or TMTpro added after digestion also labels the
  ubiquitin remnant, so the lysine carries both: +418.250073 with TMTpro, +343.205859 with TMT. mzLib holds one
  modification per residue, so each pair is one entry. In PXD036865, MetaMorpheus with the TMTpro entry finds 8,834 such
  PSMs among 10,580 at 1% FDR, and no bare GG.
  - **Use them with `RespectCleavageBlockingModifications` on.** They then behave as GG does: never on a peptide's last
    lysine unless it ends the protein, and an internal one costs no missed cleavage, so `AAGK[TMT18-GG]VVLK` is found at
    0 missed cleavages. With the flag off, the default, the same digest puts the entry only on the last lysine,
    where trypsin could not have cut.
  - They carry no Unimod number, because either half's would name the wrong modification.
- **NCBI protein FASTA files load, and the header presets are public (#1528).** `LoadProteinFasta` without regexes threw
  `Unknown fasta header format` on `>NP_414542.1 thr operon leader peptide [Escherichia coli ...]`. It now reads the
  accession, the name and the organism, from RefSeq and GenBank headers with a versioned accession, and after `>ref|`.
  `ProteinDbLoader.GetFieldRegexes(FastaHeaderType)` returns the regexes for each format.
  - **What does not change:** UniProt, Ensembl and Gencode files. `>gi|` and `>gb|` headers are still taken for UniProt:
    the accession reads, the name and organism stay empty. Pass `NcbiFieldRegexes`' members to read them. An accession
    with no version is still refused.
- **`SpectraFileInfo.SpectraDataPath` lets FlashLFQ quantify a file from other spectra than the ones searched (#1640).**
  Set it when the search ran on an averaged file and the un-averaged one quantifies better. FlashLFQ reads MS1 from that
  path; results, output names and file identity stay with the searched file. The two must share a retention-time axis.
  **What does not change:** it defaults to the searched file's path, so nothing differs unless you set it.
- **`IrtCalibration.FitWithCovariates` calibrates a run with properties of each peptide (#1646).** A model trained on
  long gradients misses a steeper one by an amount that differs from peptide to peptide, which no single curve can
  absorb. This fits one coefficient per property together with the curve, and with `drift: true` lets each change along
  the run. `IrtCalibrationModel.Expected` then places a peptide, observed or not yet seen.
  - On PXD022589's HF-X gradients, `ChronologerPtm`'s spread relative to Prosit 2025's went from 1.22 to 0.84 at 30
    minutes and from 1.15 to 0.95 at 60. It beat the plain calibration in 654 of 663 held-out DDA runs.
  - **You supply the properties.** Two of the three used there come from a model that is not in this release.
  - Below 200 anchors (`MinimumCovariateAnchors`) the coefficients are zero and the result is the plain fit.
  - **What does not change:** `IrtCalibration.Fit` and everything that calls it.
- **`ChronologerTrainer.FineTune` trains Chronologer further in C#, on your own peptides and times (#1664).** It starts
  from the published weights or from a file, is seeded, and can freeze parts of the model. `ChronologerUserSlots` gives
  tokens to modifications the alphabet lacks, up to 19, keyed by mass and residue, and is saved beside the weights.
  mzLib ships libtorch's CPU build; to train on a GPU the application references a CUDA build, and asking for `cuda`
  without one throws `InvalidOperationException`.
- **A slope row says what its covariate covered (#1632).** `n_covariate_values`, `covariate_min` and `covariate_max` are
  taken over the samples `n_samples_with_value` counts, in the covariate's stored unit, so a study can apply its own
  rule, such as at least 3 distinct ages. Refused slopes have them too; between-levels rows leave them empty.
- **`SetTestReport.Write(directory, results)` writes `SetTestReport.md` (#1657):** the set test's method step by step as
  that run used it, its references, and what was and was not tested. The share model (S4b) and the set test's results
  tables (S5) are still not in this release.
- **`ReactomeAccessionAnnotation` says what its species check dropped (#1667).** `DroppedForeignReferencesByOrganism`
  gives the count for each organism, and `AccessionsWithAllReferencesDropped` the entries left with none. Someone who
  builds membership per database file and joins the files later needs both. No row and no file changes.
- **`MzLibUtil.StableHash` is public (#1643):** a string hash (64-bit FNV-1a) that is the same in every process and on
  every machine, where `string.GetHashCode()` is not. It moved from `FlashLFQ`, where it was internal, so no outside
  source or binary can have used it. The values are the same, and FlashLFQ's match-between-runs decoy draws do not
  change. Code with its own `StableHash` and a `using MzLibUtil;` may need to qualify the name.

## Performance

- **`DifferentialAnalysis.Run` is about 20 times faster (#1648).** 2,000 simulated proteins (5 peptides, 3 against 3
  samples, label-free, no normalization) take 1.9 s, where 1.0.601 takes 37 s: the best of three runs on a 64-thread
  machine that was also doing other work. The numbers differ by design.
- **Site-trait fits with counted runs (#1629),** run depth on, 64 cores, timed before the PR's last two changes:

  | deposit, design | 1.0.601 | 1.0.602 |
  |---|---:|---:|
  | PXD044773, two runs per replicate | 127–137 s | 26.6 s |
  | PXD008934, two runs per replicate | about 35 min, on a shared machine | 965 s |
- **A set is tested in milliseconds (#1657);** the old test took a median of 19 s, and up to 36 minutes.
- **`Prosit2026MetaMorpheusPTM` predicted 20,000 random peptides of 8 to 29 residues in 20.9 s,** loading the weights
  included, on the CPU of a 64-thread workstation (one run).

## Fixes

- **One blank `Precursor.Quantity` no longer fails a whole DIA-NN TSV report (#1634).** `DiaNnReportFile` threw
  `TypeConverterException` on it. The cell now reads as NaN, "not reported", as the parquet reader already gave, and is
  written back blank. 0 stays 0, other text still throws, and no other column changes. A sum over `PrecursorQuantity`
  must now allow for NaN.
- **A site-trait row that was not fitted no longer claims a replicate term it would not have had (#1655).** The flag is
  new in this release, so no released version wrote the wrong value.
- `StatisticalReport.md` says "no variance prior" where a fit had none, and no longer says a trended prior follows
  average intensity (#1648).

## Docs and tests only

- **`MslLibrary.UpdateAndSave`'s documentation now says how a tie goes (#1635).** The library's spectrum is kept unless
  the incoming one has more matched fragment ions. The old text said this was the same rule as MetaMorpheus's `.msp`
  update, which compares with the PSM's score and gives a tie to the search. No code changed.
- **A test that `TMT18-GG` and `TMT10-GG` reach their own tokens in `ChronologerPtm`, and the weights' Zenodo version in
  the notices (#1668).** Without the two `Mods.txt` entries added by #1662, MetaMorpheus's mode would drop the remnant
  without an error.
- **New test files stay in the repository, not the package:** eight mzTab and mzML files (OpenMS, BSD-3-Clause; PRIDE and
  MassIVE, CC0; jmzTab and pyteomics, Apache-2.0) and two Casanovo 5.2.2 outputs made from mzLib's own spectra (#1660,
  #1661). YamlDotNet 18.1.1 is a reference of the test project only (#1671).

## Downstream

- **MetaMorpheus** (read at `609df503d`, on mzLib 1.0.601) needs no code or installer change. mzLib's `integration` job
  built it against mzLib master at `c1b027b5e`, everything here except #1676 (run 49639275096): 4,420 of 4,423 tests
  passed, 3 were skipped, none failed. MetaMorpheus uses none of the models #1676 changes. Its users see this after the
  bump:
  - **PEP and q-values can move in any standard search that identifies pyroglutamate or cyclized Cys (#1641).**
    Chronologer is the default predictor (`CommonParameters.cs:70`, `FdrAnalysisEngine.cs:19`) and feeds PEP's
    retention-time feature (`PEPAnalysisEngine.cs:1410` and `1637`), and G-PTM-D looks for both forms by default. **The
    effect on identifications has not been measured.**
  - **Protein-group tables change (#1639):** `CountOccupancy_` and `IntensityOccupancy_` gain empty segments and exact
    intensity pairs (`ProteinGroup.cs:436` and `:442`). The longer pairs mean more cells reach the 32,000 characters at
    which `WriteExcelCompatibleTSVs` replaces a cell.
  - **DIA from `.raw` (#1637):** the DIA deconvolution search groups scans whose window centres agree within 0.05 m/z
    (`DIAEngine.cs:34`, `:63`), so moved scans formed extra groups and no longer do. The DIA library search on master
    already allows 0.2 m/z (MetaMorpheus #3010). MetaMorpheus 1.1.16 has neither fix.
  - **A DIA library predicted from the protein database gains its modified peptides (#1645),** targets and decoys, where
    Prosit 2025 can place the modification (`DiaLibrarySearchTask.cs:515`).
  - **MetaDraw shows neutral-loss ions correctly (#1644),** in exported library spectra, copied ion tables, the
    fragment-intensity histogram and the fragment map. Libraries MetaMorpheus writes from a search were always right.
  - **Predicted spectral angles (off by default) and the Prosit iRT predictors hold back misplaced modifications
    (#1443),** such as oxidation on F. More than 10 of them, or 1% of the inputs if larger, used to fail the whole
    request.
  - **`Mods.txt` (#1662, #1666, #1669):** MetaMorpheus reads the file the package ships, and its installer replaces the
    user's copy by default. The two TMT-GG entries appear under "Trypsin Digested", which is not among G-PTM-D's
    defaults.
  - **Trimethyl-K (#1647):** with "Respect cleavage-blocking modifications" ticked, off by default, the search drops
    peptides ending in it, and G-PTM-D no longer places it there (`GptmdEngine.cs:490`).
  - **O-glycoproteases (#1666):** the task windows can set the cleavage-promoting flag since MetaMorpheus #2985, which
    merged on 2026-11-24; 1.0.601's notes called it open. With it on, a `Mods.txt` HexNAc now lets StcE and the others
    cut.
  - **Not called there yet:** the differential statistics, site-trait fits, `ChronologerPtm`, the local Prosit,
    `SpectraDataPath` (MetaMorpheus #3013, a draft, will set it) and `PrideDepositPackage`.
- **PXReprise and dataRepo** (read at `314cf4f`, on mzLib 1.0.601):
  - **Stored differential statistics are `diff-1.0` and need to be run again (#1648).** `DifferentialStage.cs:942` calls
    the runner with the default settings, so the ids change as well.
  - **Rebuild it; do not only swap the DLLs.** `DifferentialStage.cs:147` writes `DifferentialConstants.MethodVersion`,
    which was copied in when it was compiled.
  - **Bump it before it reads tables from a MetaMorpheus on 1.0.602 (#1639).** On 1.0.601, `Readers.cs:343` cannot parse
    the new cells with an empty leading or middle segment, and their sites go missing under the finding
    `occupancy_cells_unparsed`.
  - Site-trait results appear for deposits with one run per animal (#1629). Libraries built from a `.psmtsv` with
    neutral-loss ions need rebuilding (#1644).
- **ProteaseGuru** (read at `7fe62aa`, on 1.0.598): its Chronologer column moves for the two cyclized forms (#1641). Its
  library exporter predicts more modified peptides (#1645), and refuses those with an N-terminal modification by name on
  DeepLC, AlphaPeptDeep and the ms2pip models it offers (#1676). Its FASTA loading is unchanged.
- **FlashLFQ:** nothing changes until something sets `SpectraDataPath` (#1640).
- **pyMzLib, mzLibRust and mzLibR** see these changes when the bridge's mzLib pin moves. By reading, its source needs no
  change to compile; it was not built.
  - **The format counts they pin change.** All three still state those of 1.0.595 to 1.0.597.

    | | pinned in the bindings | 1.0.601 | 1.0.602 |
    |---|---:|---:|---:|
    | recognised formats (`SupportedFileType` members) | 39 | 42 | 45 |
    | with the quantifiable view | 5 | 5 | 5 |
    | with the spectral-match view | not pinned | 6 | 8 |
    | with no view | 19 | 22 | 23 |

  - `peptidoform.convert` to `Chronologer` writes the new characters (#1641). The occupancy reader will count members
    with no sites in `entity_index`, and the site-trait verb returns fits where it returned `TooFewGroups`.
  - The bridge leaves out libtorch's native files, so neither `ChronologerPtm` nor the local Prosit can run through it.

## Known issues

- **A foreign-proteome entrapment entry loses its own Reactome pathways and KEGG ids unless its identifier is `Random`
  (#1670).** An entry the loader marked under another identifier, such as `Trap_foreign_Q88888`, now reads
  `shuffled_entrapment`; 1.0.601 kept its references. Nothing warns of it. GO terms have had the same limit since
  1.0.598. #1675, open, adds an `entrapmentIdentifier` argument for Reactome and KEGG, not for GO. Until then, use
  `Random`.
- **DeepLC, IM2Deep, AlphaPeptDeep and most ms2pip models take no N-terminal modification (#1676).** Koina reads one only
  with a dash after it, and mzLib does not write the dash for these models yet. #1604, open, adds it for AlphaPeptDeep and
  ms2pip. **Distrust an older prediction made with a `Unimod:` N-terminal name:** 1.0.601 and earlier sent it, and for an
  acetylated `AEPTIDEK` DeepLC answered 4.695 against 2.537 unmodified, and AlphaPeptDeep's retention time gave the
  unmodified value, both without a warning. AlphaPeptDeep's MS2 model failed the whole call.
- **UniSpec takes no N-terminal modification (#1443).** Koina's UniSpec has no N-terminal position, and 1.0.601 sent
  such a modification into padding, where it barely changed the spectrum. #1604 will write it on the first residue.
- **The labelled ubiquitin remnants cannot be predicted by either Prosit (#1663).** `TMT18-GG` and `TMT10-GG` have no
  encoding there yet, so `Prosit2026MetaMorpheusPTM` refuses them, or drops them under `RemoveIncompatibleElements`.
  `ChronologerPtm` does predict their retention times.
- **`ChronologerPtm` reports its `PredictorName` as `Chronologer`,** the same as the published model, so record which
  one you built. The iRT version has its own name (#1664).
- **Three rare UniProt modifications are sent with the Unimod id of a different mass (#1645):** N,N-dimethylproline
  (529), N6,N6,N6-trimethyl-5-hydroxylysine (445) and N-linked (Lac) glycation of lysine (512). mzLib's catalog cites
  the wrong record. They were refused before. The two DiLeu-12plex labels already had this problem. #1444 (open) checks
  the mass.
- **mzTab (#1660):**
  - **A truncated `.gz` reads as a shorter file, with no error,** because .NET's `GZipStream` does not report it. Check
    a download's size or checksum first. A corrupt block does throw.
  - PSI-MOD accessions, substitutions and whole-number masses are not resolved. A mass that fits two modifications at
    the precision written is reported, not guessed: `+79.97` is phospho, `+79.96` fits phospho and sulfo.
  - In a Proteome Discoverer file, a lone acetyl at residue 1 of a peptide that starts with K is read as the side chain;
    the file cannot say which it is.
  - A MaxQuant file that declares a fixed modification at a protein terminus has every PSM marked unresolved.
  - A gzipped Casanovo file is refused: decompress it first.
  - `RetentionTime` is in the producer's unit. The format says seconds, and MaxQuant writes minutes.
- **The PRIDE deposit (#1671):**
  - **It does not upload.** Use any FTP client with the account PRIDE emails you.
  - The check is a pre-flight, not PRIDE's verdict: PRIDE applies its own copy of the rules. Checks mzLib does not
    implement are listed as `Info`.
  - Only Thermo `.raw` is converted to mzML. An mzID of a Bruker or other vendor's run is left out with a warning, and a
    `.d` folder must be zipped first.
  - A search of an XML database alone has no FASTA to deposit, which PRIDE's rules ask for; the result warns.
  - A MetaMorpheus deposit gets a warning for missing parameter files, because PRIDE's rules do not recognise `.toml`.
  - A `checksum.txt` of your own that lists only files such as one zip looks like an earlier package's, and those files
    are left out of the archive. The warning names them.
- **Casanovo's unnamed N-terminal shift `[+25.980265]-` resolves to Tween80, 263.24 Da, at the C-terminus (#1661, not
  new).** It is carbamylation with ammonia loss, in Casanovo's default vocabulary, from 5.0 on. `[Ammonia-loss]-` has
  the right mass but is named `Ammonia-loss on C` on any residue.
- **`MsDataScan.TransformMzs` throws on a scan with no `SelectedIonIntensity` (#1637),** which now includes every DIA
  and targeted scan from a `.raw`. Nothing in mzLib, MetaMorpheus or ProteaseGuru calls it outside a test.
- **The corrected differential method missed two of its preset limits by a little (#1648).** On 36 further label-free
  datasets with changes added, 6.0% of calls at 5% FDR were false (limit 5%); on one unbalanced paired design, 6.3% of
  unchanged proteins had p < 0.05 (limit 6%).
- **The human-readable header and the API docs still describe `n_observations` the old way (#1648).** The header reads
  `Peptide-Sample Values`, but the column counts protein values. `n_mbr_values` still counts peptide values, so it can
  be larger than `n_observations`.
- **`DifferentialSettings.Robust = true` is accepted and ignored (#1648),** and the metadata still records it as `true`.
- **Counted site-trait fits still call slightly too many sites measured in only 2 or 3 replicates (#1629):** p < 0.01 in
  1.8% of them on simulated repeat injections, against 1%.
- **`DiaSearchObservations` matches precursors to MetaMorpheus's groups by base sequence (#1633),** so a modified
  precursor joins every group that lists its sequence, also one that holds only another form of it.
  `ContaminantsAssessed` does not prove a contaminant protein database was searched: MetaMorpheus 1.1.16 writes
  "assessed" for any database or library path that contains "contaminant" or "crap". In a DIA-NN parquet report, two
  files that became one run cannot be seen.
- **Still open from 1.0.601's list** (code unchanged): one degenerate pool with standard errors near 1e-154 can stop
  `SetPooling.Run`; the set test's member rules and the normalization floor count a DIA table's precursors as peptides,
  so do not give the set test a DIA table; `QuantStyle = "dia"` is not refused on an isobaric table and does not enter
  the `analysis_id`. The set test also does not cover TMT tables, and refuses several samples of one individual.
- **Documentation only:** `ReactomeAccessionAnnotation`'s class summary still says membership definition v1 (#1670;
  #1675 corrects it).

**Full Changelog**: https://github.com/smith-chem-wisc/mzLib/compare/1.0.601...1.0.602
