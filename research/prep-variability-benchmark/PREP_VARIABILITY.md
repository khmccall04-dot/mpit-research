# MPIT Independent Measurement Study — Between-Preparation Variability (Revised)

Revises `05cb418` to address all three audit points from Review:
1. **Narrowed `B2` covariance claim:** Raw UV correlations (`r = +0.971..+0.998`) support shared concentration variation. After mass normalization (`Mode B`), **3 of 5 confidence intervals (`40, 60, 100 mg/kg`) include zero**. Accordingly, `r = 0` is retained as a sensitivity case and all projected `B2` SDs are labeled as **scenarios pending physical rig measurements**.
2. **Revised glass-filter inference (`NIST SP 260-116 Table 10c`, `546.1/635 nm` visible-band analog):** `r = +0.891` is reported strictly as a **descriptive correlation of successive annual differences**; the naive i.i.d. Fisher-z CI is omitted because adjacent differences share a year (lag-1 dependence).
3. **Fixed repeatability chart & experimental design:** Single-wavelength repeatability references (`235 nm` Table 2 `0.000297` and Table 4 `0.00010`) are plotted once each as single-wavelength references. To estimate MPIT's `B2` covariance directly, use **fresh preparations across multiple sessions with repeat reads within each session**.

## 1. NBS SP 260-54 (`SRM 935`, `n = 6` Independent Preparations/Level, `257 nm` vs `313 nm`)

| Nominal Level | Conc CV | Mean `a_nat` (`257, 313`) | Mode A Raw SD (`257, 313`) | Raw `r` (95% CI) | Mode B Mass-Norm SD (`257, 313`) | Norm `r` (95% CI) | CI Includes 0? |
| ---: | ---: | --- | --- | ---: | --- | ---: | :---: |
| `20 mg/kg` | `0.51%` | `(0.6628, 0.2232)` | `(0.00315, 0.00108)` | `+0.993` (`+0.93..+1.00`) | `(0.00050, 0.00023)` | `+0.840` (`+0.09..+0.98`) | NO |
| `40 mg/kg` | `0.31%` | `(1.3306, 0.4474)` | `(0.00392, 0.00107)` | `+0.992` (`+0.93..+1.00`) | `(0.00042, 0.00031)` | `+0.402` (`-0.61..+0.92`) | YES |
| `60 mg/kg` | `0.14%` | `(1.9994, 0.6699)` | `(0.00266, 0.00081)` | `+0.971` (`+0.75..+1.00`) | `(0.00060, 0.00024)` | `+0.527` (`-0.50..+0.94`) | YES |
| `80 mg/kg` | `0.39%` | `(2.6836, 0.8957)` | `(0.01124, 0.00372)` | `+0.998` (`+0.98..+1.00`) | `(0.00129, 0.00032)` | `+0.861` (`+0.16..+0.98`) | NO |
| `100 mg/kg` | `0.25%` | `(3.3589, 1.1191)` | `(0.00873, 0.00300)` | `+0.993` (`+0.94..+1.00`) | `(0.00118, 0.00049)` | `+0.698` (`-0.26..+0.96`) | YES |

- **Single-wavelength repeat-scan reference (`Table 2`, 3 cycles @ `235 nm`):** Pooled SD = `0.000297` nat-log units.
- **Visible-band analog multi-session drift (`SP 260-116 Table 10c`, `546.1/635 nm`, `n = 19` annual sessions `1974–1992`):** Total SD = `0.00098` / `0.00107` (descriptive `r = +0.730`); successive-difference SD = `0.00063` / `0.00055` (descriptive `r = +0.891`; naive i.i.d. CI omitted due to shared-year overlap).

## 2. Projected `B2` Scenarios Pending Rig Measurements (Nominal `B2 = (0.37467, 0.17000)`)
- **Primary-metrology gravimetric scenario (`0.3–0.5%` CV, shared scaling):** `SD_1 ≈ 0.0011–0.0019`, `SD_2 ≈ 0.0005–0.0009`.
- **Benchtop volumetric scenario (`1.0–2.0%` CV, shared scaling):** `SD_1 ≈ 0.0037–0.0075`, `SD_2 ≈ 0.0017–0.0034`.
- **High-variation scenario (`4.0%` CV, matching Core's `0.015` Band-1 SD):** `SD_1 ≈ 0.0150`, `SD_2 ≈ 0.0068` under shared scaling.
- **Sensitivity case:** Retain `r = 0` (independent band errors) alongside positive-correlation and shared-scaling scenarios until measured directly, because mass-normalized residuals do not exclude `r = 0` in 3 of 5 concentration levels.
- **Missing measurement to resolve MPIT's `B2` covariance:** Measure **freshly prepared `B2` specimens across multiple independent sessions with repeat reads within each session** in MPIT's visible bands (`515–520 nm` and `630–635 nm`).

![Revised Preparation Variability Chart](results/prep_variability_chart.png)
