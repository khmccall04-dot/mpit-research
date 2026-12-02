# MPIT Independent Measurement Study — Between-Preparation Two-Band Transmission Variability & Inter-Band Covariance

Benchmarks Core's `B2` preparation-error scenarios (`MPIT_B2_audit_and_followup_0965766.md`, commit `0965766`: nominal `B2` natural-log attenuation `(0.37467, 0.17000)`, additive SDs `0.003` vs `0.015`, cross-band correlations `0, +0.9, +1`, and shared-thickness/concentration scaling) against published, raw, specimen-paired NIST transmission datasets.

## 1. Existing Project Datasets Audited & Excluded
- **`benchmarks/nbs_neutral_glass_440nm.json`** (Mavrodineanu 1972, Table 6): Single wavelength (`440 nm`), 3 thicknesses × 4 angles — not paired-band, no independent nominal replicates.
- **Goto UV-Vis dye archive** (`10.17632/jp2j9hz6v9.2`, referenced in `REFERENCES.md`): Metadata explicitly states *"Each series was obtained from a single independently prepared sample set and measured once; replicate series were not recorded."*
- **Shanghang Leaf Optical Properties Database** (`10.5281/zenodo.24183783`): 98 biological leaves across 27 species — natural biological variation, not nominally identical chemical/optical preparations.
- **Lake (2021) soil spectra** (`10.5281/zenodo.5713544`): Soil reflectance/transmission spectra, not independently prepared matched optical phantoms.

## 2. Primary Compatible Published Datasets & Methods
1. **NBS Special Publication 260-54 (`SRM 935`, Burke & Mavrodineanu, 1977)** — [PDF](https://www.govinfo.gov/content/pkg/GOVPUB-C13-124027dbc5d7ba8b8e7ef8f7b1184882/pdf/GOVPUB-C13-124027dbc5d7ba8b8e7ef8f7b1184882.pdf):
   - **Table 3 (pp. 20–21 / PDF pp. 34–35):** **30 independently prepared aqueous solutions** (`6` independent sets × `5` nominal concentrations: `20, 40, 60, 80, 100 mg/kg` $\text{K}_2\text{Cr}_2\text{O}_7$ in `0.001 N` $\text{HClO}_4$) measured in fixed, unmoved certified `10.00 mm` quartz cuvettes at `23.5 ± 0.2 °C` (`0.8–1.2 nm` bandpass, `f/10` convergent beam, air-bookended). Paired across 4 wavelengths (`235, 257, 313, 350 nm`); primary analysis pairs `257 nm` (max) vs `313 nm` (min) because their attenuation ratio (`2.97:1`) closely mirrors Core's `B2` ratio (`2.20:1`). *(Note: original p. 21 print header has a typo `322(1.2) nm` for the `235 nm` column.)*
   - **Table 2 (p. 16 / PDF p. 30):** Raw teletype printout of **3 consecutive repeat turntable cycles** (`50` DVM readings/point, air-bookended) on the same loaded cuvettes at `235 nm` -> isolates **within-preparation repeat-scan noise**.
   - **Unit conversion:** Decadic net absorbance $A = \varepsilon_a \cdot (c_{\text{mg/kg}} \times 10^{-3}) \cdot 1.000\text{ cm}$; natural-log attenuation $a_{\text{nat}} = \ln(10) \cdot A = 2.302585093 \cdot A$. All 30 transcribed rows verified against NBS's printed `Av.` and `S.D.` to `<= 0.001`.
2. **NIST Special Publication 260-116 (`SRM 930`, Mavrodineanu et al., 1994)** — [PDF](https://nvlpubs.nist.gov/nistpubs/Legacy/SP/nistspecialpublication260-116.pdf):
   - **Table 10c (p. 50 / PDF p. 74):** **19 independent annual sessions (`1974–1992`)** on the **same physical** SRM 930 Set 100 nominal `30% T` Schott NG glass filter across 5 visible wavelengths (`440, 465, 546.1, 590, 635 nm`) -> isolates **multi-session drift + repositioning** in MPIT's exact visible green/red bands (`546.1` vs `635 nm`) with zero new preparation. Contrasted against **Table 4 (p. 42)**: 6 within-session repeat scans (`RSD = 0.010%` -> `0.00010` natural-log SD).

## 3. Quantitative Results (Natural-Log Attenuation Units, Independent Preparation / Session as Unit)

### A. NBS SP 260-54 (`n = 6` Independent Preparations per Level, Pair = `257 nm` vs `313 nm`)

| Nominal Level | Conc CV | Mean `a_nat` (`257, 313`) | Mode A Raw Prep SD (`257, 313`) | Raw `r` (95% CI) | Obs vs Shared `SD2/SD1` | Mode B Mass-Norm SD (`257, 313`) | Norm `r` (95% CI) |
| ---: | ---: | --- | --- | ---: | ---: | --- | ---: |
| `20 mg/kg` | `0.51%` | `(0.6628, 0.2232)` | `(0.00315, 0.00108)` | **`+0.993`** (`+0.93..+1.00`) | `0.343` vs `0.337` | `(0.00050, 0.00023)` | `+0.840` (`+0.09..+0.98`) |
| `40 mg/kg` | `0.31%` | `(1.3306, 0.4474)` | `(0.00392, 0.00107)` | **`+0.992`** (`+0.93..+1.00`) | `0.274` vs `0.336` | `(0.00042, 0.00031)` | `+0.402` (`-0.61..+0.92`) |
| `60 mg/kg` | `0.14%` | `(1.9994, 0.6699)` | `(0.00266, 0.00081)` | **`+0.971`** (`+0.75..+1.00`) | `0.305` vs `0.335` | `(0.00060, 0.00024)` | `+0.527` (`-0.50..+0.94`) |
| `80 mg/kg` | `0.39%` | `(2.6836, 0.8957)` | `(0.01124, 0.00372)` | **`+0.998`** (`+0.98..+1.00`) | `0.331` vs `0.334` | `(0.00129, 0.00032)` | `+0.861` (`+0.16..+0.98`) |
| `100 mg/kg` | `0.25%` | `(3.3589, 1.1191)` | `(0.00873, 0.00300)` | **`+0.993`** (`+0.94..+1.00`) | `0.344` vs `0.333` | `(0.00118, 0.00049)` | `+0.698` (`-0.26..+0.96`) |

- **Within-preparation repeat-scan noise (`Table 2`, 3 cycles @ `235 nm`):** Pooled SD = **`0.000297`** natural-log units (range `0.000133`–`0.000479`), `1.4×–4.3×` smaller than mass-normalized between-preparation residual SD and `10×–38×` smaller than raw uncorrected preparation SD.

### B. Visible-Band Multi-Session Drift + Repositioning (`NIST SP 260-116 Table 10c`, `546.1 nm` vs `635 nm`, `n = 19` Annual Sessions)
- **Total multi-year SD (1974–1992):** `546.1 nm` = **`0.00098`** (`95% CI 0.00074–0.00145`), `635 nm` = **`0.00107`** (`95% CI 0.00081–0.00159`), cross-band **`r = +0.730`** (`95% CI +0.413..+0.889`).
- **Detrended session-to-session jump SD:** `546.1 nm` = **`0.00063`**, `635 nm` = **`0.00055`**, cross-band **`r = +0.891`** (`95% CI +0.727..+0.959`).
- **Within-session rescan floor (`Table 4`):** `0.00010` natural-log units.

## 4. Defensible Range for Core's `B2` Scenarios (`0.003` vs `0.015` & Shared-Thickness Model)
1. **Strong positive inter-band correlation is the physical norm:** Across all 5 levels of independently prepared liquid solutions, uncorrected preparation errors correlate at **`r = +0.971` to `+0.998`** with observed `SD2/SD1` matching the **shared-concentration/thickness scaling ratio** (`0.343` vs `0.337` at `20 mg/kg`). Even after removing gravimetric mass error completely (`Mode B`) or eliminating preparation altogether (`SP 260-116` multi-session drift), cross-band correlation stays strongly positive (**`r = +0.40` to `+0.89`**). Core's `r = 0` independent-band error model is an **unphysical worst-case stress bound**, not a realistic physical covariance.
2. **Benchmarking Core's `0.003` and `0.015` SD on `B2` `(0.37467, 0.17000)`:**
   - **Primary-metrology gravimetric floor (`0.3–0.5%` CV):** `SD_1 ≈ 0.0011–0.0019`, `SD_2 ≈ 0.0005–0.0009` (below Core's `0.003` low-SD setting).
   - **Realistic benchtop volumetric / cuvette prep (`1.0–2.0%` CV):** `SD_1 ≈ 0.0037–0.0075`, `SD_2 ≈ 0.0017–0.0034`, `r ≈ +0.90 to +0.99` (straddling Core's `0.003` low-SD setting and roughly half of `0.015`).
   - **Core's `0.015` high-SD setting on `B2`:** Corresponds to **`4.0%` relative preparation CV** (`SD_2 ≈ 0.0068` under shared scaling)—plausible only for rough uncalibrated manual dilution or unpolished glass thickness tolerances, and still strongly correlated (`r >= +0.90`), not independent.
3. **Can session drift be separated from preparation variability?** Partially here (`SP 260-54` Table 3's 6 sets were measured across separate runs, so `Mode B` residual SD `0.0004–0.0013` mixes non-mass prep noise with session drift; `SP 260-116` Table 10c bounds pure multi-session drift at `~0.0006–0.0010`).
4. **The ONE missing measurement that resolves `B2` covariance on MPIT:** A single-session visible-band (`515–520 nm` & `630–635 nm`) measurement of **`n >= 10` independently prepared nominal `B2` specimens** (freshly diluted/pipetted or separately cut, interleaved with bookend open-beam references and `3` repeat scans per specimen inside one stabilized session) to directly measure benchtop preparation CV and separate between-preparation covariance from session drift and repeat-scan noise.

## Reproduction
```bash
python3 research/prep-variability-benchmark/analyze_prep_variability.py
```

![Between-Preparation Variability Benchmark](results/prep_variability_chart.png)
