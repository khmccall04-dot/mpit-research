# MPIT Spatial — Adaptive Acquisition Optimization Under `C2` Physics (Band-Split & View-Count Trade-Off)

- **Isolated Exploratory Branch:** `research/spatial-adaptive-acquisition-c2` (based on `origin/main` `90639aa6be3f01027cf3f09d58fa6506fa2c3d35`)
- **Preserved Frozen Receipts (Untouched):** `28df565`, `b9fe182`, `55ff603`, `6dbcfc5`, `df6aee9`, `3e3da41`.
- **Timing Ledger:** Exact `60.0 s` shared-cadence constants from `reference_exposure_study.py` (`frame_overhead = 0.02`, `band_switch = 0.05`, `blank_cycle = 0.05`, `angle_move = 0.05`, `flat_fraction = 0.20`, `open_rate = 500 cps`).
- **Physics Model:** `C2` finite-bin subray-wavelength intensity averaging (11 subrays) + `0.35`-bin PSF + elliptical background + dark-corrected unequal-dwell count rates (`physics_core.py`).
- **Reproduce:**
  ```bash
  python3 research/spatial-adaptive-acquisition-c2/run_adaptive_acquisition_c2.py
  python3 research/spatial-adaptive-acquisition-c2/verify_roc_auc_adaptive.py
  ```

---

## Investigation 1: Asymmetric Band-Split Allocation (`f_green = 0.20..0.80`, `V = 60`)

| `f_green` | Green / Red `ph/view` | Initial `n_cal=80` Loc (`c=0.25` / `0.35`, `wFA`) | **Threshold-Independent LROC-AUC (`n=120`, `c=0.25`)** | **Matched-FA TPR (@ `2.5%` FA)** | `Mixed-2D LUT` RMSE (`d=0.75` / `1.25`) |
| :--- | :--- | :--- | :--- | :--- | :--- |
| `0.20` | `68.4` / `273.7` | `16.7%` / `45.0%` (`4/60`) | — | — | `17.82%` / `20.87%` |
| `0.35` | `119.7` / `222.4` | `21.7%` / `75.0%` (`1/60`) | `0.6712` | `23.3%` | `18.78%` / `16.90%` |
| **`0.50`** | `171.1` / `171.1` | `23.3%` / `76.7%` (`0/60`) | **`0.7099`** | `36.7%` | `20.94%` / **`14.31%`** |
| `0.65` | `222.4` / `119.7` | `45.0%` / `85.0%` (`4/60`) | `0.7033` | `44.2%` | `19.11%` / `15.45%` |
| `0.80` | `273.7` / `68.4` | `16.7%` / `50.0%` (`1/60`) | — | — | `23.64%` / `22.67%` |

- **Finding (Honest Null Result):** The apparent `+21.7 pp` jump for `65/35` in the initial `n_cal = 80` locked-threshold sweep was largely quantile-cutoff jitter (reflected in its `4/60` vs. `0/60` wrong-material FA). On threshold-independent LROC-AUC (`n = 120` targets + `120` nulls), `50/50` (`0.7099`) and `65/35` (`0.7033`) are statistically flat, and `50/50` edges out `65/35` on high-density quantitative thickness (`14.31%` vs. `15.45%`). **Recommendation:** Keep the simpler **`50/50`** band split.

---

## Investigation 2: Angular View-Count vs. Per-View Integration Trade-Off (`V = 15..90`, `60.0 s` Ledger)

| Views (`V`) | Overhead (`s`) | Total Sample (`s`) | `ph / band-view` | **LROC-AUC (`n=120`, `c=0.30`)** | **Matched-FA TPR (@ `2.5%` FA)** | Raw Loc (`%`) | `Mixed-2D LUT` RMSE (`d=0.75`) | FISTA / LUT Time |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| `15` | `2.38` | `46.10` | `768.3` | `0.8985` | `63.3%` | `94.2%` | `21.18%` | `14.0` / `84.3 ms` |
| **`24`** | **`3.64`** | **`45.09`** | **`469.7`** | **`0.9240`** | **`77.5%`** | **`95.8%`** | **`15.39%`** | **`17.9` / `138.3 ms`** |
| `36` | `5.32` | `43.74` | `303.8` | `0.8769` | `66.7%` | `90.8%` | `18.18%` | `23.8` / `198.0 ms` |
| `60` *(default)* | `8.68` | `41.06` | `171.1` | `0.8308` | `48.3%` | `89.2%` | `16.27%` | `34.6` / `330.4 ms` |
| `90` | `12.88` | `37.70` | `104.7` | `0.7653` | `45.8%` | `83.3%` | `17.57%` | `49.9` / `483.9 ms` |

- **Major Discovery (Active Falsification of the `60`-View Default):** On a `24`-bin detector under Core's exact `60.0 s` mechanical/switching timing ledger, **`V = 24` views decisively outperforms our current `V = 60` default across every metric**:
  - **LROC-AUC:** `+0.0932` (`0.9240` vs. `0.8308`)
  - **Matched-specificity TPR (@ `2.5%` FA):** **`+29.2 pp`** (`77.5%` vs. `48.3%`)
  - **Quantitative `Mixed-2D LUT` RMSE:** `15.39%` vs. `16.27%` (`-0.88 pp`)
  - **Compute speed:** `2.0–2.4×` faster (`17.9 ms` vs. `34.6 ms` FISTA; `138 ms` vs. `330 ms` LUT)
- **Physical Mechanism:** `V = 60` and `V = 90` oversample angles relative to a `24`-bin detector while burning `8.68–12.88 s` on stage moves and band switches and starving each ray-view of photons (`171` / `105` vs. `470` photons/view at `V = 24`), amplifying low-count log-attenuation variance. **Recommendation:** Propose **`V = 24–30` views** (rather than `60`) for future `24`-bin 2D protocols, and re-check optimal `V` whenever detector bin count changes (scaling with $\sim 1.0–1.5 \times N_{\text{bins}}$).
