# MPIT Empirical — Physical Parameter Evidence Library, Active Falsification Audit & Outreach Drafts

- **Owner:** MPIT Empirical (computational-only; no purchasing, construction, or physical testing).
- **Machine-readable library:** `evidence_library.json` (validated via `validate_evidence_library.py`).
- **Frozen predecessor preserved untouched:** `research/prep-variability-benchmark` at commit `1e5719707e4e4baf4c5ff7338f9753ebfd460b48` (`gemini-prep-variability-1e57197.zip`).

---

## 1. Evidence Tier Discipline & Unsupported Parameters

`evidence_library.json` enforces strict separation between:
- **`published_measured_reference` / `published_metrology_standard`:** Primary measurements or metrological standards (FAO/WHO JECFA, Cornell, Frontiers in Microbiology, NIST SP 260-140, European Pharmacopoeia 10.0).
- **`published_metrology_analog`:** High-accuracy NIST/NBS datasets in different optical regimes (`SRM 935` narrowband UV solutions; `SRM 930` single solid glass filter).
- **`manufacturer_datasheet` / `manufacturer_reference_curve`:** Component specs and bulk internal transmittance tables (`Vishay BPW34`, `Kingbright WP710A10`, `Starna`/`Hellma` cuvettes, `SCHOTT BG40`/`OG515`).
- **`UNSUPPORTED_REQUIRES_MEASUREMENT`:** Parameters currently assumed in MPIT simulations without hardware evidence. Three critical parameters are explicitly flagged `null`:
  1. `det_mpit_readout_noise_unsupported` — actual BPW34 + TIA + ADC read-noise and `1/f` floor (Core assumes `3.0` counts Gaussian).
  2. `led_mpit_thermal_drift_unsupported` — actual intensity (`%/°C`) and wavelength (`nm/°C`) drift of Kingbright `WP710A10SEC/E` (AlGaInP) and `WP710A10LZGCK` (InGaN) under MPIT's `12.8 s` / `60 s` duty cycles.
  3. `prep_mpit_b2_benchtop_unsupported` — actual MPIT broad-LED `B2` $2\times 2$ session/prep/repeat covariance.

### Preserved Source Disagreements
- **Brilliant Blue FCF absorptivity (`628–630 nm`):** FAO/WHO JECFA & Cornell report $a = 164\text{ L/(g}\cdot\text{cm)}$ ($\varepsilon \approx 130{,}000\text{ M}^{-1}\text{cm}^{-1}$), whereas alternative studies cited by Smolecule report $48{,}000\text{ M}^{-1}\text{cm}^{-1}$ and peak shifts above $4.68\times 10^{-5}\text{ M}$ (`~37 mg/L`) due to self-aggregation, solvent polarity, or ionic strength (`> 0.5 M`).
- **Allura Red AC absorptivity (`504 nm`):** Frontiers in Microbiology cites $E^{1\%}_{1\text{cm}} = 540$ ($54.0\text{ L/(g}\cdot\text{cm)}$), while IO Rodeo / teaching references cite $\varepsilon = 25{,}900\text{ M}^{-1}\text{cm}^{-1}$ ($52.17\text{ L/(g}\cdot\text{cm)}$) — a `~3.5%` spread before commercial dye lot purity is even included.
- **Kingbright `WP710A10LZGCK` wavelength label:** Repo curve filename uses `515 nm` (peak), while distributor/datasheet specs list `525 nm` dominant wavelength (`±1 nm`) at `2 mA`.

---

## 2. Active Falsification Audit — Where Physical Evidence Challenges MPIT's Current Models

1. **Cuvette orientation and pharma-grade repeatability already exceed Core's `0.003` low-SD benchmark:**
   - Under European Pharmacopoeia 10.0, even a compliant `10 mm` cuvette rotated `180°` in its holder may differ by up to **`0.005 AU` = `0.01151` natural-log units** (`3.84×` Core's `0.003` low-SD benchmark and **larger than Core's `0.00829` nearest `B2` rejection-plane margin** in `0965766`).
   - Even a NIST SP 260-140 qualified laboratory scanning spectrophotometer has a photometric repeatability spec of `0.001–0.002 AU` (**`0.00230–0.00461` natural-log units**), straddling Core's `0.003` low-SD setting before any benchtop preparation error is added.
   - **Implication:** Core's `0.003` low-SD calibration target is **optimistic for benchtop cuvette swapping** unless a single fixed-orientation precision quartz cuvette (`±0.01 mm` Starna/Hellma, `0.000375` nat-log path effect on `B2`) or flow-through cell is enforced.
2. **DC LED self-heating challenges `12.8 s` / `60 s` sequential bookending:**
   - Vishay's `BPW34` datasheet explicitly warns that for DC optical measurements, *"the energizing time should be kept short (below 1 s) and of uniform duration, to minimize any fall-off in light output due to internal heating."*
   - Furthermore, AlGaInP red LEDs (`WP710A10SEC/E`) and InGaN green LEDs (`WP710A10LZGCK`) have physically asymmetric thermal droop and spectral shift. Assuming zero gain drift or symmetric equal-SD drift over `12.8 s` / `60 s` sequential exposures is physically risky.
3. **Existing optical instrumentation already solves open-beam drift more directly:**
   - Standard dual-beam / beamsplitter reference-photodiode ratioing (measuring a small split fraction of the LED output simultaneously with the sample detector) cancels LED thermal/current droop in real time without spending `20%` of the time budget on sequential open-beam bookends or amplifying drift through the two-band condition number $\kappa$.
   - **Recommendation for Core & Lite:** Before committing to sequential asymmetric bookends as the canonical hardware architecture, evaluate whether a simultaneous monitor photodiode eliminates the open-beam drift bottleneck outright at negligible hardware cost.
4. **Synthetic `A/B1/B2` benchmark representativeness:**
   - No inspected measured direct-transmission dataset uses two different `B` mixtures (Core's `timed_transmission/synthetic.py` geometry placing red-matched `B2` above `A` in green). Any single fixed `B` material forces `B1` and `B2` onto opposite sides of `A` on their unmatched bands. Both geometries should be tested before claiming generality.
5. **Predicted aqueous dye recipes are NOT experimentally validated:**
   - The `10 mm` Allura Red AC + Brilliant Blue FCF targets (`1e57197`) use peak-wavelength narrowband absorptivities; off-peak `25 nm` FWHM LED integration, green-tail dye overlap, and commercial dye purity remain unverified until measured.

---

## 3. Narrowly Targeted Scientific Outreach Drafts (FOR USER / COORDINATOR APPROVAL — DO NOT SEND AUTOMATICALLY)

### Draft A — Lake et al. (2021) Authors (`10.1007/s11368-021-03107-6` / `10.5281/zenodo.5713544`)
> **Subject:** Quick methodological question on cuvette path length & blank protocol — Lake et al. (2021) Zenodo UV–Vis soil spectra
>
> Dear Dr. Lake and co-authors,
>
> We are benchmarking two-band optical transmission unmixing models against your open Zenodo dataset (`10.5281/zenodo.5713544`, *J. Soils Sediments* 2021). To convert your recorded absorbance spectra accurately to per-path-length attenuation and model baseline drift, could you confirm three brief details not listed in the Zenodo spreadsheets: (1) the optical path length of the cuvette/cell used (e.g., 10 mm), (2) the spectrophotometer model and spectral bandpass, and (3) whether the 42 blank spectra were acquired before/after sample blocks or interleaved? We will cite your dataset and note any clarifications with full attribution.
>
> Thank you for making the raw spectra openly available.

### Draft B — IO Rodeo / Open Colorimeter & GOSH Optical Hardware Community
> **Subject:** Seeking open raw multi-session repeatability / LED drift logs (`510–525 nm` & `630 nm`) for optical metrology benchmark
>
> Hello Open Colorimeter / GOSH community,
>
> We are building an open, reproducible metrology benchmark for two-band LED–photodiode transmission measurements (`~510–525 nm` green and `~630 nm` red, Si PIN photodiode, `10 mm` cuvettes). Before designing any new benchtop tests, we are looking for existing raw, multi-session repeatability or LED warm-up/thermal-drift datasets (especially paired-wavelength readings of a fixed check filter or repeated dye dilutions with timestamps). If anyone has shareable raw logs or calibration notebooks (e.g., from Open Colorimeter testing), we would love to cite and analyze them — and share our open variance-components analysis script in return.

### Draft C — NIST Spectrophotometry SRM Program (SRM 930 / SRM 935 Archival Data Inquiry)
> **Subject:** Inquiry on machine-readable multi-session transmittance tables for SRM 930 / SRM 935
>
> Hello NIST Optical Spectrophotometry SRM Team,
>
> We are using published tables from NBS SP 260-54 (`SRM 935`, Table 2 & Table 3) and NIST SP 260-116 (`SRM 930`, Table 10c) as primary optical-metrology analogs to bound between-preparation and multi-session two-wavelength transmission covariance. Are there any publicly archived, machine-readable paired-wavelength replicate datasets (e.g., from SRM 930e or NIST TN 1715 transfer-spectrophotometer control charts) that preserve individual replicate/day pairings across visible wavelengths? Any pointer to public NIST datasets or guidance on Type A/Type B inter-wavelength correlation would be greatly appreciated.

---

## Reproduction
```bash
python3 research/empirical-evidence-library/validate_evidence_library.py
```
