# Issue #1 External Measured Evidence & Fixed-Time Falsification

- **Issue:** https://github.com/khmccall04-dot/mpit-research/issues/1
- **Prior brief:** `research/spatial-search/DECISION.md` (`55f87cd`)
- **Primary measured dataset:** Lake et al. (2021), *J. Soils Sediments*, DOI `10.1007/s11368-021-03107-6`, Zenodo `10.5281/zenodo.5713544` (https://zenodo.org/records/5713544). Reuse terms: workbook header states `CC-BY-NC-4.0` (Zenodo metadata lists `cc-by-4.0`); treat as non-commercial until clarified.
- **Input SHA-256:**
  - `SPECTRAS_absorbance data_raw.xlsx`: `8d843a109bee3ad249021fcb6bf992cbe8bdd423f981fbacdf67c19c8dbf158f`
  - `Measured concentrations.xlsx`: `d3ea263399c95a21703e52b446e1b00f86f3260e60e2db8b3f7b83bcec7390e8`

## Headline Findings
1. **Sequential 50/50 split can lose to single-band on real repeats:** Across 4-scan blocks of Lake et al. (2021) held-out 2-soil mixtures, splitting real consecutive scans `2+2` (non-simultaneous) inflated Soil A RMSE by 2.1×–4.1× vs. simultaneous `4+4` retrospective unmixing, and lost outright to 4-scan Band 1 alone on visible `S1+S4 (63–125 µm)` (`491.0` vs. `226.6 mg/L`, $\kappa = 56.9$, 50% dominant-material ID).
2. **Issue #1 three-specimen test (`A`, `B1`, `B2` + 42 real blanks):** On UV–Vis `S1 vs S4` (`205/500 nm`, $\kappa = 18.6$), where `B1` (`600 mg/L`) matches `A` (`600 mg/L`) within `1.2σ` in Band 1 and `B2` (`800 mg/L`) matches `A` within `3.2σ` in Band 2, both single bands fail `100%` on both confusers while equal-time `2+2` split gets `100%` A / `0%` B1 / `0%` B2—**but** blank false alarms jump from `0.0%` (Band 2) to `28.6%` (`7.9%–8.7%` in visible `400–730 nm`) due to open-beam drift amplified by $\kappa$.
3. **BG40/OG515 bench constraint:** Using digitized `WP710A10LZGCK` (515 nm), `WP710A10SEC/E` (630 nm), and `BPW34` curves (`curves/`), `OG515` is nearly transparent at 630 nm (`OD = 0.0047/mm`), so it **cannot** supply a Band-2 confuser matching `BG40` (`OD = 1.0911` at 2 mm). Issue #1's symmetric bench test requires two materials that both absorb in both bands (e.g., `BG40` + neutral-density `NG` glass, or two aqueous dyes in matched cuvettes).
4. **Gate:** Rotating phantom scans are **not** yet justified; first pass the direct-transmission three-specimen bench test with real timestamps, raw dark/open frames, and blank false alarms $\le 5\%$ under sequential band switching.
