# MPIT Empirical v2 — Audited Evidence Ledger, Lite v1 Point Screen & Source-and-Estimand Audit

**Decision question:** *Which measured data can identify between-preparation variation and cross-band covariance for the intended MPIT direct-transmission comparison?*

- **Software-only restriction maintained.** No purchasing, construction, physical testing, or outreach.
- **Frozen predecessor preserved untouched:** `research/prep-variability-benchmark` at `1e5719707e4e4baf4c5ff7338f9753ebfd460b48`.
- **Inaccessible files explicitly identified:** Neither `output/timed-direct-transmission/bench` nor `output/review-handoffs/2026-12-02/Review_tonight_v1.md` exists in the GitHub `origin` repository (checked all branches including `origin/main`, `origin/research/coordinator`, and `origin/research/timed-transmission-pilot`) or in this workspace's uploaded files. All audit corrections below are anchored directly to the prompt specification, the uploaded `BUILD.md` / recipe memos, and the primary source PDFs/datasheets opened in this workspace.

---

## 1. Evidence Ledger & Validator Corrections (`evidence_library.json` v2.0.0)
- **Strict quantity taxonomy (`quantity_class`):** Every record is classified into `measured_distribution`, `component_specification`, `regulatory_or_metrology_tolerance`, `model_sensitivity`, `rejected_candidate`, or `unsupported_quantity`.
- **Tamper-proof validator (`validate_evidence_library.py` + `test_evidence_library_v2.py`):** Rejects (a) any deleted required ID, (b) any duplicate ID, and (c) any non-null `value` on `det_mpit_readout_noise_unsupported`, `led_mpit_thermal_drift_unsupported`, or `prep_mpit_b2_benchtop_unsupported` **unconditionally, even if `evidence_tier` or `quantity_class` is altered**.
- **NIST SP 260-116 glass-filter series (`cal_nist_sp260_116_srm930`) cleanly separated (no unsupported independence-based CIs):**
  - **Annual levels (`n = 19`, 1974–1992):** `SD(546.1, 635 nm) = (0.000981, 0.001074)`, `cov = 7.70e-7`, descriptive `r = +0.7301`.
  - **Raw year-to-year changes (`n = 18` overlapping):** `SD = (0.000894, 0.000776)`, `cov = 6.19e-7`, descriptive `r = +0.8913`.
  - **Year-to-year changes / `sqrt(2)` (`n = 18` overlapping):** `SD = (0.000632, 0.000549)`, `cov = 3.09e-7`, descriptive `r = +0.8913`.
- **Primary-source verification fixes:**
  - **LED peak vs. dominant & thermal definitions:** `WP710A10LZGCK` (`IF = 2 mA`, `515 nm` peak / `525 nm` dominant `±1 nm`, `35 nm` FWHM); `WP710A10SEC/E` (`IF = 20 mA`, `630 nm` peak / `621 nm` dominant, `20 nm` FWHM); `WP7113ID` (Spec `DSAF0012 Rev V.14A`, `IF = 10 mA`, `627 nm` peak / `617 nm` dominant `±1 nm`, `45 nm` FWHM, `TCλpeak = 0.12 nm/°C`, `TCλdom = 0.06 nm/°C`, `TCV = -1.9 mV/°C`, `Rth_JA = 560 °C/W`). Vishay's `< 1 s` DC energizing caution in `bpw34.pdf` is correctly scoped to IR emitter radiant-power testing, while installed MPIT LED drift remains `null`.
  - **Cell material & path tolerance:** Starna/Hellma `±0.01 mm` (`±0.10%`) and EP 10.0 (`±0.5%`, `< 0.005 AU = 0.01151 a_nat` 180° rotation) apply to **quartz/optical glass** cells — NOT to Lite v1's disposable visible-grade **polystyrene** cells (`BUILD.md`).
  - **Dye solvent & units (`INGR.pdf` pp. 120 & 122):** Allura Red AC in **Water** (`λmax = 501 nm`, `E1% = 540`, `a = 54.0 L/(g·cm)`) vs **0.04 M AmAc** (`λmax = 497 nm`, `E1% = 520`, `a = 52.0 L/(g·cm)`); Brilliant Blue FCF in **Water** (`λmax = 629 nm`, `E1% = 1630`, `a = 163.0 L/(g·cm)`) vs **0.04 M AmAc** (`λmax = 629 nm`, `a = 164.0 L/(g·cm)`).

---

## 2. Lite v1 Fixed-Recipe Point Screen (`lite_v1_recipe_transfer.py`)
- **Classification:** Deterministic **point screen / model sensitivity** using published curves (not an equivalence test).
- **Key numbers (LED-Example Adjusted recipe on Lite v1 `WP7113ID`):**
  - Modeled `A − B2` red difference = **`-0.000626 a_nat`** (`+0.0547 pp`) vs. modeled pooled within-class repeatability margin **`0.000452 a_nat`** -> **EXCEEDS (`1.38×`)**.
  - **Stock-sharing distinction:** Paired-difference SD across sessions is **`0.000295 a_nat`** when `A` and `B2` share working stocks within a session (canceling common stock CV on `12.89` vs `12.86 mL` Blue 1), vs. **`0.000639 a_nat`** (`sqrt(2) × 0.000452`) when prepared from independent working stocks.
  - **Workbook equivalence requirement:** Requires a fresh-session paired 90% Student-$t$ CI strictly inside `±0.000452 a_nat` for both matches. At `-0.000626 a_nat`, the point estimate already falls outside the pooled margin under both stock-sharing assumptions.

---

## 3. Source-and-Estimand Audit (Raw Measured Paired-Band Replicate Search)

### Documented Negative Search — Direct Aqueous Red 40 / Blue 1 Replicate Mixtures
Systematic searches across all branches of `khmccall04-dot/mpit-research`, Zenodo, Figshare, Mendeley Data, and open analytical literature found **zero** publicly downloadable raw paired-band transmission/spectral datasets of **independently prepared replicate aqueous Red 40 / Blue 1 mixtures**.

### Source-and-Estimand Table (Separating Files Opened & Analyzed vs. Sources Located Only)

| Candidate & Persistent Link | Status | Exact File / Table / Rows Inspected | Material, Conc, Path & Band Response | Design, Units & Estimator (`a_nat`) | Per-Band SD & Covariance (`a_nat`) | Confounded Components & Transfer Limits |
| --- | --- | --- | --- | --- | --- | --- |
| **NBS SP 260-54 (`SRM 935`)** [PDF](https://www.govinfo.gov/content/pkg/GOVPUB-C13-124027dbc5d7ba8b8e7ef8f7b1184882/pdf/GOVPUB-C13-124027dbc5d7ba8b8e7ef8f7b1184882.pdf) | **Opened & analyzed** | Table 3 (pp. 20–21 / PDF 34–35, all 30 rows); Table 2 (p. 16 / PDF 30, 7 pos × 3 cycles) | $\text{K}_2\text{Cr}_2\text{O}_7$ in `0.001 N` $\text{HClO}_4$; `20–100 mg/kg`; `10.00 mm` quartz; `257` & `313 nm` (`0.8–1.2 nm` BP); air-bookended, 50 DVM reads/pt | `n = 6` independent preps/level (5 strata); sample SD (`ddof=1`) & cov; **Raw (Mode A)** vs **Mass-Norm (Mode B)** distinct | **Mode A (`20 mg/kg`):** `SD=(0.00315, 0.00108)`, `cov=3.38e-6`, `r=+0.993`. **Mode B (`20..100`):** `SD_257=0.00042–0.00129`, `SD_313=0.00023–0.00049`, `cov=5e-8..4e-7`, `r=+0.40..+0.86` (3/5 CIs incl. 0). **Table 2 (`235 nm` repeat):** pooled `SD=0.000297` | **Nearest usable prep analog.** 6 sets measured across separate runs -> Mode B confounds non-mass prep noise with session drift. Narrowband UV monochromator, not broad-LED visible Red 40/Blue 1. |
| **NIST SP 260-116 (`SRM 930` Set 100)** [PDF](https://nvlpubs.nist.gov/nistpubs/Legacy/SP/nistspecialpublication260-116.pdf) | **Opened & analyzed** | Table 10c (p. 50 / PDF 74, all 19 annual rows 1974–1992); Table 4 (p. 42, 6 repeat scans) | Single physical `30% T` Schott NG glass filter; path unstated in T10c; `546.1` & `635 nm` visible; air-referenced | `n = 19` annual sessions (zero new preps); sample SD & cov on levels, raw diffs (`n=18`), diffs/`sqrt(2)` (`n=18`) | **Levels:** `SD=(0.000981, 0.001074)`, `cov=7.70e-7`, `r=+0.730`. **Raw diffs:** `SD=(0.000894, 0.000776)`, `cov=6.19e-7`, `r=+0.891`. **Diffs/`sqrt(2)`:** `SD=(0.000632, 0.000549)`, `cov=3.09e-7`. **T4 repeat:** `0.00010` | **Nearest visible multi-session analog.** Zero new preparation -> cannot identify between-preparation covariance; longitudinal drift confounds session variance. |
| **Lake et al. (2021)** [Zenodo](https://zenodo.org/records/5713544) | **Repo summaries opened** (raw Zenodo `.xlsx` not re-opened) | `origin/research/issue1-external-evidence` summary JSON/CSV | Suspended soils (`S1`, `S2`, `S4`, `600` & `800 mg/L`); path length & bandpass **missing** in repo summaries | 4-scan repeat blocks + 42 blanks; does not separate fresh independent preps from repeat scans | Not usable for prep covariance (repeat-scan SD ~`0.15–0.20` on turbid soil suspensions) | Missing path length, bandpass, stock/prep IDs, and exposure timing; turbid scattering soil suspensions, not clear dye solutions. |
| **Goto (2026)** [Mendeley](https://data.mendeley.com/datasets/jp2j9hz6v9) | **Metadata opened (rejected)** | Dataset manifest (9 `.xlsx` files) | 6 pH indicator dyes + 1 equimolar MR–BPB pH series (`250–800 nm`, `1 nm`) | Single sample set measured once per pH; **zero replicates** | N/A (rejected) | No replicate series; pH equilibrium variation rather than nominal prep variability. |
| **JECFA Monographs 19** [PDF](https://www.tgdf.org.tr/wp-content/uploads/2016/12/INGR.pdf#page=131) | **Opened & vector-extracted** | Table 1 pp. 120 & 122 (PDF 131 & 133, 601-pt water spectra) | Pure Allura Red AC (`195.3 mg`) & Brilliant Blue FCF (`62.9 mg`) in water, `10 mm` | Single spectrum per dye; **no replicates**, no mixtures | N/A (spectral shape reference only) | Provides optical basis curves only; zero prep-variability or covariance information. |
| **NIST TN 1715 (2011)** [NIST](https://www.nist.gov/document/certified-absorbance-uncertainties-nist-srms-using-transfer-spectrophotometertn-1715) | **Located only** (summary PDF; raw replicates unpublished) | Abstract & TOC (`4 × 3 = 12` reps on Cary 6000i for SRM 930/1930/2031) | Solid glass / metal-on-quartz SRMs (`340–590 nm`) | Summary uncertainty tables only; raw paired replicates not released | N/A | Missing raw replicate-level paired observations and fresh solution preparations. |

---

## 4. Disposition on Physical Transfer
**Do NOT treat published analog datasets as sufficient to certify physical `B2` preparation covariance or to authorize a fixed-cutoff transfer onto Lite v1.**
1. **No existing published dataset identifies MPIT's between-preparation variance and cross-band covariance** for aqueous Red 40 / Blue 1 mixtures on broad visible LEDs (`WP710A10LZGCK` + `WP7113ID` + `BPW34`). NBS SP 260-54 (`SRM 935`) is the nearest usable analog for raw concentration-scaling (`r = +0.97..+1.00`), but its Mode B mass-normalized residual covariance is inconclusive (`3/5` CIs include zero) and confounded with run-to-run drift.
2. **Transferring the LED-Example Adjusted recipe unchanged to Lite v1 (`WP7113ID`) is flagged at point-screen level:** `A − B2` red mismatch (`-0.000626 a_nat`) already exceeds the modeled `0.000452 a_nat` pooled within-class margin (`1.38×`), and a `±5 nm` `WP7113ID` peak uncertainty swings the mismatch by `2.6×`.
3. **Required path forward (software-only until hardware is authorized):** Keep `r = 0` retained as a sensitivity case alongside shared scaling; do **not** adjust Lite v1 aliquots purely from published curves before measuring installed `WP7113ID` transmission on pure Red 40 and Blue 1 working stocks; and once authorized, run the pre-registered multi-session fresh-preparation pilot (`S >= 6` sessions × `P >= 3` fresh preps + fixed check filter × `R = 3` paired repeats) with `ingest_b2_pilot.py` to separate $\hat{\Sigma}_{\text{session}}$, $\hat{\Sigma}_{\text{prep}}$, and $\hat{\Sigma}_{\text{repeat}}$ directly.

## Reproduction Commands
```bash
python3 research/empirical-evidence-library/validate_evidence_library.py
python3 research/empirical-evidence-library/lite_v1_recipe_transfer.py
python3 -m unittest -v research/empirical-evidence-library/test_evidence_library_v2.py
```
