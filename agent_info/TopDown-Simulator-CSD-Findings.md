# Top-Down Simulator: findings from the CSD project

**Written:** 2026-12-02, by the CSD (charge-state deconvolution) project, for Alex and his agents.
**Source:** CSD's benchmark built on this simulator's lineage (the `TopDownSimulator` branch, PR #1123, before
`TopDownSimClean`), measured against real Q Exactive runs. Every number was computed in C# (CsdBench, CsdSim). The
analysis lives in a private repo (`trishorts/csd-deconvolution`); ask Shortreed for access.
**Status key:** *measured* = real data says so; *PR* = offered as a pull request to `TopDownSimClean`; *open* = not
yet resolved.

## The real data used

| Data | Instrument | Resolving power (at m/z 200) | Use |
|---|---|---|---|
| Pierce Intact Protein Standard Mix, runs FD1–FD3 (MassIVE MSV000084001) | Q Exactive | 17,500 | Six proteins, 9–68 kDa. FD1 fitted, FD2 and FD3 held out |
| Cytochrome c and filgrastim, three runs each (same deposit) | Q Exactive | 70,000 | One protein each |

Read from Thermo's centroid stream through mzLib, and as profile where noted.

## 1. Merged charge states are narrower than envelope ⊕ instrument (*measured*, *PR* Alexander-Sol/mzLib#4)

**Real merged charge states are lobed** (see section 2), so their width has to be measured over the whole peak. Here
that is the first rise above half height to the last fall below it, not the tallest lobe. As a ratio to the averagine
envelope ⊕ instrument FWHM, median over merged charge states:

| Protein | Q Exactive 17.5k, FD1 / FD2 / FD3 | Exploris 240 15k, PXD059108 (3 runs) |
|---|---|---|
| Thioredoxin (11.9 kDa) | 0.78 / 0.67 / 0.63 | 0.83 / 0.82 / 0.81 |
| Protein G (21.4 kDa) | 0.76 / 0.70 / 0.69 | 0.66 / 0.67 / 0.66 |
| Carbonic anhydrase II (29.0 kDa) | 0.50 / 0.52 / 0.50 | 0.57 / 0.60 / 0.56 |
| Protein A/G (50.5 kDa) | 0.55 / 0.52 / 0.45 | 0.60 / 0.57 / 0.58 |

- **Narrower than the envelope, always.** A sum of isotopologue Gaussians cannot be narrower than the envelope, so at
  low R the forward model renders these too wide.
- **The PR:** `ChargeStateCoalescence`, an opt-in, data-calibrated width.
- **Correction and refit.** The first scale, 0.412, was fitted on tallest-lobe widths and is too narrow. Refit the
  same way, as the median ratio over every merged charge state of Pierce FD1, the whole-peak scale is **0.475**.
  Checks on other runs:
  - Q Exactive FD2 0.471, FD3 0.440;
  - Exploris 240 (PXD059108, 3 runs) 0.512–0.535;
  - the same median of tallest-lobe widths reproduces 0.412 on FD1.

  The per-protein medians above spread more widely (0.45–0.83), and mass does not explain the spread.
- **Does it matter downstream?** We re-rendered our 7.5k and 17.5k benchmark with the same seeds and ran one
  deconvolution engine on it.
  - **At 0.475**, results equal those at 0.412 in the ≤ 50 kDa cells, and every found 20–50 kDa species stays within
    1 Da.
  - **At 0.83** (the top of the per-protein range), precision rose by up to 6 points. Three 7.5k species exceeded
    1 Da: a proteoform and its +16 Da oxidised form, whose merged charge states then overlap.
  - So the **spread** of widths between proteoforms matters more than the global scale. A per-proteoform width drawn
    from the measured range would be the realistic option.
- **Mechanism:** not modelled.

## 2. Merged charge states are lobed and clipped, and their apex is a poor mass estimate (*measured*)

On profile data from both instruments (thioredoxin at z 8–10, for example):
- **Lobed.** Merged charge states show two or more maxima about 0.23–0.33 Th apart (about 1.2 instrument FWHM; 2–3 Da
  at these charges). Which lobe is tallest changes from scan to scan, and the instrument writes one centroid per
  lobe.
- **Clipped.** The wings drop to exactly zero, the high-mass tail especially: nothing is stored below threshold.
- **Where it sits.** As (m/z − average-mass m/z) × z, median over merged charge states:

  | Protein | apex (tallest lobe), Q Exactive / Exploris | whole-peak intensity-weighted mean, Q Exactive / Exploris |
  |---|---|---|
  | Thioredoxin | −1.32 / −0.89 / −0.33 and −1.52 / −1.53 / −1.41 Da | −0.70 / −0.46 / −0.43 and −0.67 / −0.64 / −0.66 Da |
  | Protein G | −1.38 / −2.14 / −1.38 and −0.51 / −1.37 / −1.57 Da | −0.57 / −1.06 / −0.85 and −0.42 / −0.60 / −0.54 Da |

- **Not truth, not calibration.** At R 120,000 (PXD059108, Q Exactive HF-X) the datasheet monoisotopic masses of
  thioredoxin, Protein G and IGF-I are confirmed within 5 ppm. Carbonic anhydrase is about +1 Da (deamidated). A
  1 Da shift at 12–21 kDa would take 50–80 ppm of miscalibration.
- **For a simulator.**
  - Envelope skew alone, the convolution of averagine with the line shape, puts the apex about 0.55 Da below the
    mean, and this forward model already does that.
  - Real peaks add lobes and clipping. A Gaussian line shape cannot produce lobes; a line shape with an
    absorption-mode part (enhanced FT) might, but that is a hypothesis, not verified.
  - Without them, simulated data will flatter any algorithm that reads a charge state at its tallest peak.

## 3. Centroid dynamic range: real scans stop about two decades down (*measured*)

Per MS1 scan, log10(strongest / weakest centroid):

| Run | Resolving power | Median (min–max) | Centroids below 10⁻³ of the scan's strongest |
|---|---|---|---|
| Pierce FD1 / FD2 / FD3 | 17,500 | 2.10 / 2.09 / 2.08 (1.38–3.18) | 0% |
| Cytochrome c 1 / filgrastim 1 | 70,000 | 2.44 / 2.43 (1.44–2.85) | 0% |

- **The floor is relative to each scan's strongest centroid.** Across a run the weakest centroid follows the strongest
  (slope of log min on log max: 0.78 at 17.5k, 1.3–1.4 at 70k).
- **It grows with resolving power,** consistent with S/N ∝ √(transient length): +0.30 decades predicted from 17.5k
  to 70k, +0.34 measured.
- **Without a floor, a simulation reaches 8.5–10 decades** (CSD's first benchmark): 16–52% of its centroids sit below
  10⁻³ of the scan's strongest, and 140k scans of 50–70 kDa proteins hold 25,000 centroids.
- **It changes benchmark results:**
  - Isotope tails 10⁻⁵–10⁻⁷ below an apex formed spurious isotope clusters, so a deconvolver reported a real species
    10 Da off.
  - Once a floor was added, precision per distinct mass at 2–5 kDa and 17.5k rose about 2× for IsoDec (44% to 83%)
    and about 4× for TopFD (6% to 23%).
- **Already in this branch:** your noise-conditioned per-scan floor probably handles this. The cheap check is the
  per-scan dynamic range of a simulated Jurkat scan against the real one. `CentroidSpectrumComparison`'s relative-
  intensity KS will also show it.

## 4. Pierce calibration of charge and noise (*measured*, 17,500)

- **Charge-state distribution:** Gaussian, with μ_z = a·M and σ_z = b·μ_z. Least squares through the origin over the six
  proteins gives a = 0.000929 per Da and b = 0.268. In a benchmark each species' μ_z was jittered by a factor in
  [0.8, 1.25].
- **Noise (non-truth centroids outside ±1.5 Th of every truth charge state):**
  - density 11–33 per 100 Th by species (median 18.4);
  - median intensity 1.5–32% of the strongest in-window centroid (median 5.3%);
  - log-SD 0.71.
- **Replicate variation is large:** Protein G's noise density goes from 18.4 to 13.0 per 100 Th between FD1 and FD3,
  and thioredoxin's width ratio from 0.64 to 0.53 between FD1 and FD2. Realism tolerances tighter than about ±25% on
  density and ±10% on width are tighter than the instrument's own repeatability.

## 5. Gotchas met while building benchmarks on the simulator

- **Number the scans 1..N.** mzLib's mzML reader indexes scans by number.
- **A species can render nothing, silently.** The EMG overflow at τ ≪ σ did it (*PR* Alexander-Sol/mzLib#3).
  Benchmarks should refuse a species with no signal in any scan.
- **Simulated profile data at low R was erratic for FLASHDeconv** (on the older lineage's profile path). CSD scores
  FLASHDeconv on centroids only, until profile realism is measured.
- **Monomer–dimer pairs are a sharp test, for decoys as well as deconvolution.** A species beside its exact dimer
  (M, 2M) shares every charge state of M with 2M's even charges. Off-lattice decoys that read 2M's odd charges then
  compete with the real 2M on equal evidence. Worth having in a benchmark; worth knowing it is adversarial.
