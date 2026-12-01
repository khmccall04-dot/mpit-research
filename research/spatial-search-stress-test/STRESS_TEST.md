# MPIT 2D Spatial-Search Crossover — Real-Imperfection Stress Test

Extends the frozen `v0.1.8` unknown-location spatial-search benchmark (`research/spatial-search/DECISION.md`, commit `55f87cd`) by injecting six real-world hardware imperfections one-by-one under **Common Random Numbers (CRN)** on the same 60-unit elapsed-time budget.

## Setup
- **Geometry & solver:** 24 detector bins, 60 uniform views (0–180 deg), 5 sub-rays/bin continuous disks, 1-pitch Gaussian smoothing, whole-field max peak, localization success `<= 2.0` pitches, NN-FISTA (40 iter, `reg=0.04`).
- **Borderline target/distractor:** 4-pitch Material-A target (`density = 0.37`) with an off-grid 4-pitch Material-B distractor (`density = 0.75`, separation `>= 5.25` pitches).
- **Calibration & holdout:** `200` calibration blanks + `200` calibration wrong-material nulls (99th-quantile threshold `max(blank, wrong_material)`), `120` holdout blanks + `120` holdout wrong-material nulls + `72` holdout positives.
- **CRN attribution:** Identical noise streams per arm across `C0`–`C6`, so Band 1 Only is bit-for-bit identical across `C0`, `C1`, `C2`, and `C6`.

## Results Summary

| Condition | Band 1 Only (95% Wilson CI) | 50/50 Split (95% Wilson CI) | Delta (50/50 - B1) | Holdout FA (B1 bl/B) | Holdout FA (50/50 bl/B) | 50/50 Threshold Driver |
| --- | ---: | ---: | ---: | ---: | ---: | --- |
| `C0_ideal_baseline` | 66.7% (55.2–76.5%) | 87.5% (77.9–93.3%) | **+20.8 pp** | 0.0% / 4.2% | 0.0% / 0.0% | `wrong_material` |
| `C1_misreg_0p5bin` | 66.7% (55.2–76.5%) | 77.8% (66.9–85.8%) | **+11.1 pp** | 0.0% / 4.2% | 0.0% / 1.7% | `wrong_material` |
| `C2_misreg_1p5bin` | 66.7% (55.2–76.5%) | 68.1% (56.6–77.7%) | **+1.4 pp** | 0.0% / 4.2% | 0.0% / 0.8% | `wrong_material` |
| `C3_blur_1p0bin` | 37.5% (27.2–49.0%) | 63.9% (52.4–74.0%) | **+26.4 pp** | 0.0% / 0.0% | 0.8% / 2.5% | `blank` |
| `C4_polychromatic_unfilt_LED` | 100.0% (94.9–100.0%) | 95.8% (88.5–98.6%) | **-4.2 pp** | 3.3% / 2.5% | 1.7% / 0.8% | `blank` |
| `C5_traversing_photodiode` | 0.0% (0.0–5.1%) | 0.0% (0.0–5.1%) | **+0.0 pp** | 1.7% / 0.0% | 0.0% / 0.0% | `blank` |
| `C6_interband_drift_4pct` | 66.7% (55.2–76.5%) | 62.5% (51.0–72.8%) | **-4.2 pp** | 0.0% / 4.2% | 0.8% / 5.0% | `wrong_material` |

## Engineering Takeaways for the Bench Build
1. **Traversing single photodiode (`C5`) collapses both arms (`0.0% / 0.0%`):** Splitting a 60-unit elapsed budget sequentially across 24 detector bins (`÷28.8` integration per bin) pushes both arms into the read-noise floor. A 2D bench build at this budget requires simultaneous multi-bin readout (linear photodiode array or camera), not a single traversing photodiode.
2. **Uncorrelated inter-band drift (`C6`, `±4%`) reverses the crossover (`-4.2 pp`):** Residual flat/source drift that differs between Band 1 and Band 2 leaks directly into two-band subtraction, dropping `50/50` from `87.5%` to `62.5%` (below Band 1's `66.7%`) and pushing `50/50` wrong-material false alarms to `5.0%`. This reinforces the `PILOT_LOCK.md` requirement for tight bookend open-beam drift control before claiming a split win.
3. **Inter-band spatial misregistration (`C1`–`C2`) steadily erodes the two-band margin:** Even `0.5` bin shift cuts the `50/50` lead nearly in half (`+20.8 pp -> +11.1 pp`, dropping `50/50` to `77.8%`), and `1.5` bins nearly wipes it out (`+1.4 pp`, `68.1%` vs `66.7%`). Co-registered optics or sub-pixel calibration between bands is mandatory.
4. **Symmetric optical PSF blur (`C3`, `sigma = 1.0 bin`) hurts absolute sensitivity but preserves the two-band advantage:** Both arms drop below the 80% floor (`37.5%` vs `63.9%`), yet `50/50` widens its relative lead (`+26.4 pp`) because symmetric blur does not break spectral unmixing.
5. **Unfiltered broadband LEDs with 1-pt linear calibration (`C4`):** Using digitized Kingbright `WP710A10LZGCK` (`515 nm / 34 nm`) + `WP710A10SEC/E` (`630 nm / 20 nm`) + Vishay `BPW34` on SCHOTT `OG515`/`BG40` reverses the sign (`-4.2 pp`, `100.0%` vs `95.8%`) because broad-band polychromatic nonlinearity penalizes 1-point linear two-band unmixing more than single-band detection. Narrowband filtering or nonlinear forward calibration is needed when moving to real LEDs.

## Reproduction
```bash
python3 research/spatial-search-stress-test/run_spatial_search_stress_test.py
```

![2D Spatial-Search Crossover Stress Test](results/spatial_search_stress_chart.png)
