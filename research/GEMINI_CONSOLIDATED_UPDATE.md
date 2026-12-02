# Gemini Consolidated MPIT Update Package

Single consolidated branch (`research/gemini-consolidated-update`, based on `origin/main` `3c63268`) bundling all unreviewed deliverables and downtime 2D engineering prep into one reviewable package.

## Contents

### 1. Locked-Threshold 60-Unit Spatial Rerun (`research/spatial-search-locked-threshold/`, prior head `a2c7e90`)
- **Report & code:** `LOCKED_THRESHOLD.md`, `run_locked_threshold_60unit.py`, `results/{frozen_thresholds.json, per_session_results.csv, locked_specimen_results.csv, locked_summary.json, locked_threshold_chart.png}`.
- **Setup:** Thresholds frozen ONCE on `DEV_SEED = 20261300` (`768` blanks + `768` wrong-material nulls, order stat `762/768` = `99.22nd` pct, zero holdout recalibration); evaluated on 3 fresh holdout sessions (`20261310, 20261320, 20261330`) × 5 signed shifts (`-1.5..+1.5`) × 2 drift levels (`0%, 4%`), including air-corrected full-time Band 1 (`band1_air`).
- **Key result:** `split_pin_and_air` clears **both** false-alarm bounds (`<= 5%` UCL) in **30/30** individual sessions (`2.0–4.5%` UCL) and clears all three bounds in **10/10** pooled cells (`85.6–87.5%`, LCL `80.3–82.4%`, FA UCL `0.7–2.0%`). Individual `n = 72` sessions at `4%` drift pass **0/15** (`61–64/72`, LCL `74.7–79.6%` vs `65/72` needed); `split_air_only` passes `1/15`; `band1_air` passes `0/15` (`59.3%` pooled at `4%` drift, trailing `Pin + Air` by `27–28 pp`).

### 2. Revised Preparation Variability Benchmark (`research/prep-variability-benchmark/`, prior head `8ce2558`)
- **Report & code:** `PREP_VARIABILITY.md`, `analyze_prep_variability.py`, `results/{specimen_table_sp260_54.csv, session_table_sp260_116_10c.csv, prep_variability_summary.json, prep_variability_chart.png}`.
- **Revisions applied:**
  1. Narrowed `B2` covariance claim: raw UV correlations (`r = +0.971..+0.998`) support shared concentration variation, while `3/5` mass-normalized CIs include zero; `r = 0` retained as a sensitivity case; projected `B2` SDs labeled as scenarios pending rig measurements.
  2. Glass-filter inference (`SP 260-116 Table 10c`, `546.1/635 nm` visible-band analog): `r = +0.891` kept strictly as a descriptive correlation of successive annual differences; naive i.i.d. Fisher-z CI omitted due to shared-year overlap.
  3. Repeatability chart fixed: `235 nm` repeat-scan (`0.000297`) and `Table 4` rescan floor (`0.00010`) each plotted once as single-wavelength references; multi-session fresh preparations + within-session repeat reads specified for estimating MPIT's `B2` covariance.
- **Direct-transmission `B1/B2` structure flag:** None of the inspected external NIST direct-transmission datasets uses two different `B` mixtures—all use multiple concentrations/thicknesses of **one fixed material/formulation**:
  - `NBS SP 260-54 (SRM 935)`: 5 concentrations (`20, 40, 60, 80, 100 mg/kg` nominal; `20.180–100.713 mg/kg` weighed) of one $\text{K}_2\text{Cr}_2\text{O}_7$ formulation in `10.00 mm` cuvettes.
  - `NBS SRM 931 (Burke 1972 Table 13)`: 3 scaled concentrations (`1:2:3`, `0.3/0.6/0.9` AU @ `512 nm`) of one $\text{Co/Ni/NO}_3$ composite mixture in `10.00 mm` cuvettes.
  - `NIST SP 260-116 (SRM 930)`: 3 thicknesses (`~1.0, 1.5, 2.0 mm`, `10/20/30% T`) of one Schott NG-4 neutral glass melt.
  - Repo `research/three_specimen/study.py`: 2 scaled amounts (`7.5:1`) of one fixed simulated `B` (`B1 = (0.0135, 0.0450)`, `B2 = (0.0018, 0.0060)` vs `A = (0.0135, 0.0060)`), putting `B2` strictly below `A` in green.

### 3. Downtime 2D Solver & Engineering Suite (`research/mpit-2d-downtime-suite/`)
- **Noisy-holdout quantitative thickness + `MB-Poly-FISTA`** (`run_noisy_thickness_benchmark.py`, `run_mb_poly_joint_test.py`, `results/{noisy_thickness_chart.png, noisy_thickness_summary.json, mb_poly_warm_summary.json, mb_poly_reg02_check.json}`):
  - On noisy `OG515 vs ND` holdouts (`n = 48`/density, 60-unit split ledger), `1-pt linear` has `32.1% / 19.3% / 9.0%` RMSE (`+26.7% / +16.8% / +6.6%` bias). `Mixed-2D LUT` drops RMSE to `17.4% / 10.5% / 7.2%` (`+3.6% / +2.2% / +0.4%` bias). Regularization-matched warm `MB-Poly-FISTA (reg=0.02)` achieves `16.4% / 10.3% / 9.2%` RMSE with lower noise SD (`16.0% / 9.3% / 6.5%`), and ties `1-pt linear` on broadband localization (`69/72` vs `70/72`, `p = 1.0`).
- **Exact single-session power table** (`mpit_2d_power_and_intake.py`, `results/power_and_intake_summary.json`): At `p = 87%` true localization (`4%` drift), `n = 72` has only `26.6%` single-session power for `LCL >= 80%` (`65/72`); `n = 160–240` raises power to `66.4–79.8%` (`79.2–90.6%` at `p = 88%`).
- **Standalone 2D rig intake & QC module** (`mpit_2d_intake/{mpit_2d_intake.py, test_mpit_2d_intake.py}`): `7/7` standard-library `unittest` tests passing (nonnegative shift seeds, saturation/NaN checks, `3.3%` outer air-bin clipping detector, drift-invariant M1 pin shift across all 5 signed shifts, air-ray drift cancellation, locked scorer).

## Quick Verification Commands
```bash
python3 -m unittest -v research/mpit-2d-downtime-suite/mpit_2d_intake/test_mpit_2d_intake.py
python3 research/prep-variability-benchmark/analyze_prep_variability.py
python3 research/mpit-2d-downtime-suite/mpit_2d_power_and_intake.py
```
