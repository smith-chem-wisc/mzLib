# Set-level test report

Hypotheses frozen as `t` (`tests.tsv`, sha256 `2a9d4b49b69163c334042c81ed987cb0c97c41993a7d2d85599d754285d14866`). Generated from the results; nothing here is written by hand.

A set of proteins was tested by its **average log2 abundance in each sample** (Guo et al., 2005; Lee et al., 2008), from protein values made by the **MSstats method** (Choi et al., 2014). Section 1 gives every step, where it differs from the published methods, and the references.

## 1. Methods

The calculations are mzLib's own; no R package was run.

1. **Members.** Each gene a hypothesis names was matched to a protein group of the search, without looking at its change. Section 2 counts the members that could not be tested. A set needs at least 3 protein groups.
2. **Protein values.** As in MSstats [1], Tukey's median polish [2] summarized a protein's peptides (in DIA, precursors) to one log2 value per sample. It used those unique to one protein group with a value in at least 2 of the comparison's samples, normalized as in the dataset's differential analysis (its `StatisticalReport.md`).
3. **One value per set and sample.** The set's protein values were averaged in each sample [3]. Where no protein lacks a value, this is the plain average. Where one does, the averages are the sample terms of a least-squares fit of protein and sample, so that a sample is not high or low because of which proteins were seen in it. No value was imputed or down-weighted.
4. **Test.** The samples' set values were compared between the groups [4], by least squares on the comparison's design. The degrees of freedom are the samples less the design's columns. The replicate is the sample, not the protein [5], so proteins that rise and fall together are not counted as separate evidence. No variance was shared between sets.
5. **Hypotheses of one protein.** These take that protein's row of the dataset's differential analysis, whose method is in its `StatisticalReport.md`.
6. **Predictions.** `up` and `down` are one-sided tests against no change; `unchanged` is two one-sided tests [6] that the change is within the margin; `not_up` and `not_down` are one-sided tests that the change stops short of the margin; `attenuated_up` and `attenuated_down` are two one-sided tests [6] that the change lies between none and a fraction of the mRNA's. Margin (log2): 0.3, 0.5. Fraction: 0.5. Intervals are 90%, to match one-sided tests at 0.05. A prediction is `contradicted` when its interval lies wholly where the prediction says it cannot, which is not adjusted for multiple testing; `supported` when its adjusted p-value is at most 0.05, unless a member seen on one side only, or in few samples, could overturn it; and otherwise not informative.
7. **Several datasets.** A hypothesis's independent datasets were pooled by random effects [7], with Hartung and Knapp's standard error, kept from falling below the usual one [8], [9], and one degree of freedom fewer than datasets. The p-value for support in at least 2 datasets is Benjamini and Heller's [10].
8. **Multiple testing.** Benjamini-Hochberg [11] at 0.05, over the hypotheses tested on one quantification basis, with comparisons of juvenile and adult animals in a family of their own. Within a supported hypothesis, its datasets are adjusted as Benjamini and Bogomolov do [12].

Where this differs from the published set values:

| | published | here |
|---|---|---|
| used to | classify samples | test a prediction |
| what is averaged | sets [3], or genes within a set [4], chosen because they change in the same data | sets and proteins named beforehand |
| scale | as measured [3]; z-scores, so that every gene varies alike [4] | log2, so that the effect is an average of the proteins' changes |
| missing values | not described | least squares, as above |

References:

1. Choi, M.; Chang, C.-Y.; Clough, T.; Broudy, D.; Killeen, T.; MacLean, B.; Vitek, O. MSstats: an R package for statistical analysis of quantitative mass spectrometry-based proteomic experiments. *Bioinformatics* **2014**, 30 (17), 2524-2526. https://doi.org/10.1093/bioinformatics/btu305
2. Tukey, J. W. *Exploratory Data Analysis*; Addison-Wesley: Reading, MA, **1977**.
3. Guo, Z.; Zhang, T.; Li, X.; Wang, Q.; Xu, J.; Yu, H.; Zhu, J.; Wang, H.; Wang, C.; Topol, E. J.; Wang, Q.; Rao, S. Towards precise classification of cancers based on robust gene functional expression profiles. *BMC Bioinformatics* **2005**, 6, 58. https://doi.org/10.1186/1471-2105-6-58
4. Lee, E.; Chuang, H.-Y.; Kim, J.-W.; Ideker, T.; Lee, D. Inferring Pathway Activity toward Precise Disease Classification. *PLoS Comput. Biol.* **2008**, 4 (11), e1000217. https://doi.org/10.1371/journal.pcbi.1000217
5. Goeman, J. J.; Bühlmann, P. Analyzing gene expression data in terms of gene sets: methodological issues. *Bioinformatics* **2007**, 23 (8), 980-987. https://doi.org/10.1093/bioinformatics/btm051
6. Schuirmann, D. J. A comparison of the Two One-Sided Tests Procedure and the Power Approach for assessing the equivalence of average bioavailability. *J. Pharmacokinet. Biopharm.* **1987**, 15 (6), 657-680. https://doi.org/10.1007/BF01068419
7. DerSimonian, R.; Laird, N. Meta-analysis in clinical trials. *Control. Clin. Trials* **1986**, 7 (3), 177-188. https://doi.org/10.1016/0197-2456(86)90046-2
8. Knapp, G.; Hartung, J. Improved tests for a random effects meta-regression with a single covariate. *Stat. Med.* **2003**, 22 (17), 2693-2710. https://doi.org/10.1002/sim.1482
9. Röver, C.; Knapp, G.; Friede, T. Hartung-Knapp-Sidik-Jonkman approach and its modification for random-effects meta-analysis with few studies. *BMC Med. Res. Methodol.* **2015**, 15, 99. https://doi.org/10.1186/s12874-015-0091-1
10. Benjamini, Y.; Heller, R. Screening for Partial Conjunction Hypotheses. *Biometrics* **2008**, 64 (4), 1215-1222. https://doi.org/10.1111/j.1541-0420.2007.00984.x
11. Benjamini, Y.; Hochberg, Y. Controlling the False Discovery Rate: A Practical and Powerful Approach to Multiple Testing. *J. R. Stat. Soc. B* **1995**, 57 (1), 289-300. https://doi.org/10.1111/j.2517-6161.1995.tb02031.x
12. Benjamini, Y.; Bogomolov, M. Selective inference on multiple families of hypotheses. *J. R. Stat. Soc. B* **2014**, 76 (1), 297-318. https://doi.org/10.1111/rssb.12028

## 2. What was tested

| basis | | supported | contradicted | not informative | not testable | not run |
|---|---|---|---|---|---|---|
| `msms_only` | a hypothesis in one dataset | 7 | 0 | 0 | 0 | 1 |
| `msms_only` | a hypothesis over its datasets | 1 | 0 | 0 | 0 | 0 |
| `mbr_kept` | a hypothesis in one dataset | 7 | 0 | 0 | 0 | 1 |
| `mbr_kept` | a hypothesis over its datasets | 1 | 0 | 0 | 0 | 0 |

Why a hypothesis was not tested in a dataset:

| basis | reason | |
|---|---|---|
| `msms_only` | `not_linked` | 1 |
| `mbr_kept` | `not_linked` | 1 |

The members, in each hypothesis and dataset:

| basis | state | |
|---|---|---|
| `msms_only` | `tested` | 3 |
| `msms_only` | `too_few` | 1 |
| `mbr_kept` | `tested` | 3 |
| `mbr_kept` | `too_few` | 1 |
