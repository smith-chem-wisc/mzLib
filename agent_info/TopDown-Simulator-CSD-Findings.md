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

Where isotopologues merge, real charge states are 0.38–0.64 times the FWHM of the averagine envelope combined with
the instrument width:

| Protein | FD1 / FD2 / FD3 |
|---|---|
| Thioredoxin (11.9 kDa) | 0.64 / 0.53 / 0.62 |
| Protein G (21.4 kDa) | 0.51 / 0.48 / 0.45 |
| Carbonic anhydrase II (29.0 kDa) | 0.41 / 0.39 / 0.38 |
| Protein A/G (50.5 kDa) | 0.44 / 0.46 / 0.42 |

A sum of isotopologue Gaussians cannot be narrower than the envelope, so at low R the forward model renders these
about twice as wide as the instrument shows them.
- **The PR:** `ChargeStateCoalescence`, an opt-in, data-calibrated width with one scale of 0.412 fitted on FD1.
- **Where that scale holds:** it fits carbonic anhydrase and Protein A/G; thioredoxin and Protein G are wider.
- **Mechanism:** not modelled.
- **Also seen:** some merged charge states carry a shoulder that centroids into 2–3 peaks.

## 2. Where a merged charge state's apex sits (*measured*, *open*)

- **Envelope skew.** Protein isotope envelopes are right-skewed, so the apex of the isotopologue sum sits below
  the envelope mean, the average mass. Modelled as averagine convolved with the Orbitrap line shape (FWHM
  (m/z)^1.5 / (R200·√200)), it is a steady 0.50–0.56 Da below in mass at 17,500, for 10–70 kDa. This forward model
  gets that part right already.
- **Real apexes sit lower still.** Measured on profile data, medians over merged charge states, (apex m/z −
  average-mass m/z) × z:

  | Protein | FD1 / FD2 / FD3 (Da) |
  |---|---|
  | Thioredoxin | −1.32 / −0.89 / −0.33 |
  | Protein G | −1.38 / −2.14 / −1.38 |
  | Carbonic anhydrase II | +0.17 / +0.20 / +0.34 |
  | Protein A/G | −1.31 / −0.48 / −1.86 |

  - The run-to-run spread (about 1 Da) points to m/z calibration.
  - Carbonic anhydrase's offset fits the datasheet's note that it may be partly deamidated.
- **Still to separate:** calibration, truth masses and peak physics. Until then, model only the skew.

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
