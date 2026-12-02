# MPIT Independent Measurement Study — Published Optical-Metrology Analogs, Dataset Geometry Audit & Multi-Session `B2` Plan

Uses published, raw, specimen-paired NIST/NBS transmission datasets as **optical-metrology analogs** to contextualize Core's `B2` preparation-error scenarios (`MPIT_B2_audit_and_followup_0965766.md`, commit `0965766`: nominal `B2` natural-log attenuation `(0.37467, 0.17000)`, additive SDs `0.003` vs `0.015`, cross-band correlations `0, +0.9, +1`, and shared-thickness/concentration scaling). Because these datasets come from primary-metrology narrowband UV aqueous solutions and a single visible-band neutral-density glass filter rather than MPIT's broad-LED (`25 nm` FWHM) visible-band benchtop `B2` materials, they serve as **analogs for variance regimes and shared-scaling behavior**, not direct estimates of MPIT's physical `B2` covariance.

## 1. Existing Project Datasets Audited & Excluded
- **`benchmarks/nbs_neutral_glass_440nm.json`** (Mavrodineanu 1972, Table 6): Single wavelength (`440 nm`), 3 nominal thicknesses (`1.0, 1.5, 2.0 mm`) × 4 angles of one fixed neutral glass — not paired-band, no independent nominal replicates.
- **Goto UV–Vis dye archive** (`10.17632/jp2j9hz6v9.2`, [Mendeley Data](https://data.mendeley.com/datasets/jp2j9hz6v9), referenced in `REFERENCES.md`): Verified as a **pH-titration** archive (`250–800 nm` at `1 nm` steps) of six individual pH indicator dyes (methyl orange, methyl red, bromophenol blue, thymol blue, malachite green, Congo Red), one physical equimolar methyl red–bromophenol blue mixture swept across pH (`20160114MR-BPB-pH.xlsx`), and one simulated numerical linear combination (`20150824MO-MR-simulation.xlsx`). Metadata explicitly states *"Each series was obtained from a single independently prepared sample set and measured once; replicate series were not recorded."* Retired for concentration-matched `A/B1/B2` and prep-variability benchmarking.
- **Shanghang Leaf Optical Properties Database** (`10.5281/zenodo.24183783`): 98 biological leaves across 27 species — natural biological variation, not nominally identical chemical/optical preparations.
- **Lake et al. (2021) soil spectra** (`10.5281/zenodo.5713544`): Soil-suspension transmission/absorbance spectra (see Section 5 for its `A/B1/B2` geometry role), not independently prepared matched optical phantoms for prep-variability estimation.

## 2. Published Analog Datasets & Methods
1. **NBS Special Publication 260-54 (`SRM 935`, Burke & Mavrodineanu, 1977)** — [PDF](https://www.govinfo.gov/content/pkg/GOVPUB-C13-124027dbc5d7ba8b8e7ef8f7b1184882/pdf/GOVPUB-C13-124027dbc5d7ba8b8e7ef8f7b1184882.pdf):
   - **Table 3 (pp. 20–21 / PDF pp. 34–35):** **30 independently prepared aqueous solutions** (`6` independent sets × `5` nominal concentrations: `20, 40, 60, 80, 100 mg/kg` $\text{K}_2\text{Cr}_2\text{O}_7$ in `0.001 N` $\text{HClO}_4$) measured in fixed, unmoved certified `10.00 mm` quartz cuvettes at `23.5 ± 0.2 °C` (`0.8–1.2 nm` bandpass, `f/10` convergent beam, air-bookended). Paired across 4 UV wavelengths (`235, 257, 313, 350 nm`); primary analog pair is `257 nm` (max) vs `313 nm` (min) because their attenuation ratio (`2.97:1`) is comparable in asymmetry to Core's `B2` ratio (`2.20:1`). *(Note: original p. 21 print header has a typo `322(1.2) nm` for the `235 nm` column.)*
   - **Table 2 (p. 16 / PDF p. 30):** Raw teletype printout of **3 consecutive repeat turntable cycles** (`50` DVM readings/point, air-bookended) on the same loaded cuvettes at a **single wavelength (`235 nm`)** -> single-wavelength reference for within-preparation repeat-scan noise.
   - **Unit conversion:** Decadic net absorbance $A = \varepsilon_a \cdot (c_{\text{mg/kg}} \times 10^{-3}) \cdot 1.000\text{ cm}$; natural-log attenuation $a_{\text{nat}} = \ln(10) \cdot A = 2.302585093 \cdot A$. All 30 transcribed rows verified against NBS's printed `Av.` and `S.D.` to `<= 0.001`.
2. **NIST Special Publication 260-116 (`SRM 930`, Mavrodineanu et al., 1994)** — [PDF](https://nvlpubs.nist.gov/nistpubs/Legacy/SP/nistspecialpublication260-116.pdf):
   - **Table 10c (p. 50 / PDF p. 74):** **19 annual sessions (`1974–1992`)** on the **same physical** SRM 930 Set 100 nominal `30% T` Schott NG glass filter across 5 visible wavelengths (`440, 465, 546.1, 590, 635 nm`) -> visible-band analog isolating **multi-session drift + repositioning** (`546.1` vs `635 nm`) with zero new preparation. Contrasted against **Table 4 (p. 42)**: 6 within-session repeat scans across 7 filters (pooled `RSD = 0.010%` -> `0.00010` natural-log SD).

## 3. Quantitative Results (Natural-Log Attenuation Units, Independent Preparation / Session as Unit)

### A. UV Solution Analog — NBS SP 260-54 (`n = 6` Independent Preparations per Level, Pair = `257 nm` vs `313 nm`)

| Nominal Level | Conc CV | Mean `a_nat` (`257, 313`) | Mode A Raw Prep SD (`257, 313`) | Raw `r` (95% CI) | Obs vs Shared `SD2/SD1` | Mode B Mass-Norm SD (`257, 313`) | Norm `r` (95% CI) |
| ---: | ---: | --- | --- | ---: | ---: | --- | ---: |
| `20 mg/kg` | `0.51%` | `(0.6628, 0.2232)` | `(0.00315, 0.00108)` | **`+0.993`** (`+0.93..+1.00`) | `0.343` vs `0.337` | `(0.00050, 0.00023)` | `+0.840` (`+0.09..+0.98`) |
| `40 mg/kg` | `0.31%` | `(1.3306, 0.4474)` | `(0.00392, 0.00107)` | **`+0.992`** (`+0.93..+1.00`) | `0.274` vs `0.336` | `(0.00042, 0.00031)` | `+0.402` (`-0.61..+0.92`) |
| `60 mg/kg` | `0.14%` | `(1.9994, 0.6699)` | `(0.00266, 0.00081)` | **`+0.971`** (`+0.75..+1.00`) | `0.305` vs `0.335` | `(0.00060, 0.00024)` | `+0.527` (`-0.50..+0.94`) |
| `80 mg/kg` | `0.39%` | `(2.6836, 0.8957)` | `(0.01124, 0.00372)` | **`+0.998`** (`+0.98..+1.00`) | `0.331` vs `0.334` | `(0.00129, 0.00032)` | `+0.861` (`+0.16..+0.98`) |
| `100 mg/kg` | `0.25%` | `(3.3589, 1.1191)` | `(0.00873, 0.00300)` | **`+0.993`** (`+0.94..+1.00`) | `0.344` vs `0.333` | `(0.00118, 0.00049)` | `+0.698` (`-0.26..+0.96`) |

- **Within-preparation single-wavelength repeat-scan reference (`Table 2`, 3 cycles @ `235 nm` only):** Pooled SD = **`0.000297`** natural-log units (range `0.000133`–`0.000479`), `1.4×–4.3×` smaller than Mode B mass-normalized residual SD and `10×–38×` smaller than Mode A raw preparation SD. Shown once in the chart as a single-wavelength reference rather than paired-band bars.

### B. Visible Glass-Filter Multi-Session Analog — NIST SP 260-116 Table 10c (`546.1 nm` vs `635 nm`, `n = 19` Annual Sessions)
- **Total multi-year SD (1974–1992):** `546.1 nm` = **`0.00098`** (`95% CI 0.00074–0.00145`), `635 nm` = **`0.00107`** (`95% CI 0.00081–0.00159`), cross-band **`r = +0.730`** (`i.i.d. 95% CI +0.413..+0.889`; longitudinal drift may widen true uncertainty).
- **Year-to-year first-difference jump SD (descriptive, `n = 18` overlapping differences):** `546.1 nm` = **`0.00063`**, `635 nm` = **`0.00055`**, cross-band **`r = +0.891`**. *No i.i.d. Fisher-z confidence interval is reported because adjacent year-to-year differences share endpoints and are serially dependent.*
- **Within-session rescan floor (`Table 4`, pooled across 7 filters):** `0.00010` natural-log units.

## 4. Analog Interpretation for Core's `B2` Scenarios (`0.003` vs `0.015` & Shared-Thickness Model)
1. **Shared concentration scaling is supported in raw UV preps, but mass-normalized residual correlation is inconclusive — retain `r = 0` as a sensitivity case:**
   - In Mode A (raw uncorrected UV solutions), all five levels show `r = +0.971` to `+0.998` (all 95% CIs strictly positive) and observed `SD2/SD1` ratios (`0.274`–`0.344`) closely matching shared concentration scaling (`0.333`–`0.337`). This supports the shared-thickness/concentration mechanism whenever scalar concentration or path-length errors dominate.
   - Once gravimetric mass variation is removed (Mode B), point estimates for `(257 nm, 313 nm)` remain positive (`+0.402` to `+0.861`), **but three of five 95% confidence intervals include zero** (`40`, `60`, and `100 mg/kg`; and the secondary `(235 nm, 350 nm)` Mode B correlation is `-0.710` at `100 mg/kg`). With `n = 6` per level and narrowband UV/glass analogs standing in for broad-LED visible MPIT specimens, residual non-mass inter-band correlation is not established as strongly positive.
   - **Implication for Core's follow-up:** Keep the positively correlated (`+0.9`, `+1`) and physically scaled shared-thickness scenarios as primary analog-motivated models, and **retain `r = 0` as a sensitivity case** to guard against band-specific benchtop preparation or spectral-shape errors.
2. **Contextualizing Core's `0.003` and `0.015` SD on `B2` `(0.37467, 0.17000)`:**
   - **Primary-metrology gravimetric analog (`0.3–0.5%` CV):** `SD_1 ≈ 0.0011–0.0019`, `SD_2 ≈ 0.0005–0.0009` (below Core's `0.003` low-SD setting).
   - **Benchtop volumetric / cuvette analog (`1.0–2.0%` CV):** `SD_1 ≈ 0.0037–0.0075`, `SD_2 ≈ 0.0017–0.0034` under shared scaling (straddling Core's `0.003` setting and roughly half of `0.015`).
   - **Core's `0.015` high-SD setting on `B2`:** Corresponds to **`4.0%` relative preparation CV** (`SD_2 ≈ 0.0068` under shared scaling)—a severe benchtop-variability stress regime rather than primary metrology.
3. **Session drift vs. preparation variability in these analogs:** `SP 260-54` Table 3's 6 sets were measured across separate runs, so Mode B residual SD (`0.0004–0.0013`) mixes non-mass prep noise with session drift; `SP 260-116` Table 10c bounds pure multi-session drift on a stable glass filter at `~0.0006–0.0010` natural-log units.

## 5. Direct-Transmission Dataset Geometry Audit (Fixed `B` vs. Two `B` Mixtures)
None of the inspected **measured** direct-transmission datasets uses two different `B` mixtures; only Core's synthetic `timed_transmission/synthetic.py` does. This distinction directly changes which side of `A` the red-matched `B2` falls on in green:

| Dataset | Type | `B` Material Structure | Reported Concentrations / Amounts | Reported Path Length |
| --- | --- | --- | --- | --- |
| **NBS SP 260-54 (`SRM 935`)** | Measured (UV) | One fixed solute ($\text{K}_2\text{Cr}_2\text{O}_7$); no `A/B1/B2` confuser set | `20, 40, 60, 80, 100 mg/kg` (6 preps/level) | `10.00 mm` (`1.000 cm`) |
| **NIST SP 260-116 T10c / Mavrodineanu 1972 T6** | Measured (visible) | One fixed neutral glass (Schott NG); no `A/B1/B2` confuser set | Single nominal `30% T` filter (T10c); 3 thicknesses (T6, `440 nm`) | T10c: not reported; T6: `1.0, 1.5, 2.0 mm` |
| **Lake et al. (2021)** (`issue1-external-evidence`) | Measured (UV–Vis) | **Two concentrations of one fixed `B` soil** (`Soil_4`, `63–125 µm`) at `205/500 nm` | `A (Soil_1) = 600 mg/L`, `B1 (Soil_4) = 600 mg/L`, `B2 (Soil_4) = 800 mg/L` | Not recorded in repo summary files |
| **Goto (2026)** (`10.17632/jp2j9hz6v9.2`) | Measured (UV–Vis, retired) | pH-titration indicator series (1 equimolar MR–BPB pH series, no replicates) | Raw concentration/path files not inspected | Not inspected |
| **Core `timed_transmission/synthetic.py`** (`0965766`) | Synthetic (`510/630 nm`) | **Two different `B` mixtures** -> red-matched `B2` sits **above** `A` in green (`0.37467 > 0.14000`) | `A = (1, 1)`, `B1 = (2/3, 3)`, `B2 = (3, 11/15)` | `10 mm` |
| **Core `three_specimen/study.py`** | Synthetic | **Two amounts of one fixed `B` material** (`7.5:1`) -> red-matched `B2` sits **below** `A` in green (`0.0018 < 0.0135`) | `A = (0.0135, 0.0060)`, `B1 = (0.0135, 0.0450)`, `B2 = (0.0018, 0.0060)` | Not specified |

- **Physical benchtop geometry note (digitized `510 nm` filtered / `630 nm` Kingbright LED + `BPW34` curves):** Broadband natural-log attenuations per mm are `BG40 = (0.0192, 0.5545)` and `OG515 = (0.3683, 0.0047)`. Any single fixed `B` material places `B1` and `B2` on **opposite sides** of `A` on their unmatched bands (e.g., `A = BG40 1 mm` vs. flat `ND` glass puts `B2` above `A` in green at `0.5545` vs. `0.0192`, and `B1` below `A` in red at `0.0192` vs. `0.5545`). Putting both `B1` above `A` in red and `B2` above `A` in green requires two different `B` mixtures; with `OG515 + BG40` glass that would require sub-mm stacks (`0.30–0.36 mm`), motivating aqueous two-dye mixtures in `10 mm` cuvettes below.

## 6. Multi-Session MPIT `B2` Measurement Plan, Aqueous Two-Dye Recipe & Intake Tooling
To replace published analogs with direct MPIT `B2` variance and covariance estimates (separating session shifts, between-preparation error, and within-session repeat reads):
- **Design:** Run **`S = 6` to `8` independent sessions** (separate days or full power-cycle/re-alignment runs). Within each session, prepare **`P = 3` fresh, independently prepared nominal `B2` specimens** from scratch (`18–24` independent `B2` preps total, `12–16` within-session prep degrees of freedom) plus **1 fixed stable check filter** carried across all sessions to anchor pure session-to-session instrument drift.
- **Within-session paired-band repeat reads:** Measure each loaded `B2` specimen and the check filter for **`R = 3` repeat paired-band cycles** in randomized order, using MPIT's native broad-LED visible bands, fixed exposure schedule, and asymmetric open-beam/blank bookends.
- **Aqueous two-dye starting recipe (`10.00 mm` cuvette, peak-band linear approximation):**
  - Green absorber (`510 nm`): **Allura Red AC** (FD&C Red #40; $\lambda_{\max} = 504\text{ nm}$, MW `496.42 g/mol`, $\varepsilon = 25{,}900\text{ M}^{-1}\text{cm}^{-1}$, stable pH `3–8`).
  - Red absorber (`630 nm`): **Brilliant Blue FCF** (FD&C Blue #1; $\lambda_{\max} = 629\text{–}630\text{ nm}$, $a = 164\text{ L/(g}\cdot\text{cm)}$, stable pH `4.0–7.0`, linear well below `~37 mg/L`).
  - Starting targets: `A (0.140, 0.170)` ≈ `1.17 mg/L Red #40 + 0.450 mg/L Blue #1`; `B1 (0.140, 0.463)` ≈ `1.17 mg/L Red #40 + 1.227 mg/L Blue #1`; `B2 (0.375, 0.170)` ≈ `3.12 mg/L Red #40 + 0.450 mg/L Blue #1` (verify 1-point broadband LED calibration on each stock before launching the multi-session pilot).
- **Ready-to-run intake template & analyzer:** Log raw bookend readings and mass/thickness metadata into `b2_pilot_template.csv` and run `ingest_b2_pilot.py` to fit $a_{s,p,r} = \mu + u_s + v_{s,p} + \varepsilon_{s,p,r}$ (with `--estimator interpolated|pooled`, `--before-weight`, Mode B mass normalization, check-filter anchor, and whole-session bootstrap 95% CIs).

## Reproduction & Verification
```bash
python3 research/prep-variability-benchmark/analyze_prep_variability.py
python3 research/prep-variability-benchmark/ingest_b2_pilot.py --self-test
python3 -m unittest research/prep-variability-benchmark/test_prep_variability.py
```

![Between-Preparation Variability Benchmark](results/prep_variability_chart.png)
