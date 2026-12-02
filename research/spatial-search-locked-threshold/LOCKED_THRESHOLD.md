# MPIT Locked-Threshold 60-Unit Spatial Rerun

Evaluates truly **frozen thresholds** locked once on an independent development cohort (`DEV_SEED = 20261300`, `768` blanks + `768` wrong-material nulls, order statistic `762/768` = `99.22nd` percentile, zero holdout recalibration) across 3 fresh independent holdout sessions (`HOLDOUT_SEEDS = 20261310, 20261320, 20261330`), including **air-corrected full-time Band 1 (`band1_air`)**.

## 1. Frozen Development Thresholds (`results/frozen_thresholds.json`, `DEV_SEED = 20261300`)

| Method | Frozen Threshold | Blank Cutoff (`762/768`) | Wrong-Mat Cutoff (`762/768`) | Driver |
| --- | ---: | ---: | ---: | --- |
| `band1_uncorrected` | `0.356246` | `0.222789` | `0.356246` | `wrong_material` |
| `band1_air` | `0.353793` | `0.223651` | `0.353793` | `wrong_material` |
| `band2_uncorrected` | `0.274056` | `0.085106` | `0.274056` | `wrong_material` |
| `split_uncorrected` | `0.298543` | `0.275483` | `0.298543` | `wrong_material` |
| `split_pin_only` | `0.297404` | `0.275866` | `0.297404` | `wrong_material` |
| `split_air_only` | `0.302120` | `0.274696` | `0.302120` | `wrong_material` |
| `split_pin_and_air` | `0.303067` | `0.274656` | `0.303067` | `wrong_material` |

## 2. Individual Session Pass Counts (Clearing All Three Bounds: `LCL >= 80%`, `Blank UCL <= 5%`, `Wrong-Mat UCL <= 5%`)

| Method | `0%` Added Drift (`n/15`) | `4%` Added Drift (`n/15`) | Passing Cells (`0%` / `4%`) |
| --- | ---: | ---: | --- |
| `band1_uncorrected` | **0/15** | **0/15** | `0%`: none · `4%`: none |
| `band1_air` | **0/15** | **0/15** | `0%`: none · `4%`: none |
| `band2_uncorrected` | **0/15** | **0/15** | `0%`: none · `4%`: none |
| `split_uncorrected` | **6/15** | **0/15** | `0%`: S0_sh-0.5, S0_sh+0.0, S0_sh+0.5, S1_sh-0.5, S1_sh+0.0, S1_sh+0.5 · `4%`: none |
| `split_pin_only` | **10/15** | **0/15** | `0%`: S0_sh-1.5, S0_sh-0.5, S0_sh+0.0, S0_sh+0.5, S0_sh+1.5, S1_sh-1.5, S1_sh-0.5, S1_sh+0.0, S1_sh+0.5, S1_sh+1.5 · `4%`: none |
| `split_air_only` | **3/15** | **1/15** | `0%`: S0_sh-0.5, S0_sh+0.0, S0_sh+0.5 · `4%`: S0_sh-0.5 |
| `split_pin_and_air` | **5/15** | **0/15** | `0%`: S0_sh-1.5, S0_sh-0.5, S0_sh+0.0, S0_sh+0.5, S0_sh+1.5 · `4%`: none |

## 3. Pooled Holdout Results Across 3 Fresh Sessions (`n = 216` Positives, `576` Nulls/Type per Cell)

| Drift | Shift | `Band 1 Unc` | `Band 1 + Air` (FA UCL) | `50/50 Unc` | `50/50 Pin+Air` (95% CI) | `Pin+Air` FA UCL (bl/B) | Pooled Pass? | `Pin+Air` vs `Band 1+Air` |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | :---: | ---: |
| `0%` | `-1.5` | 52.8% | 55.1% (0.7/2.9%) | 88.0% | **86.6%** (81.4–90.5%) | 1.5% / 0.7% | **YES** | `+84/-16` (`p<0.0001`) |
| `0%` | `-0.5` | 52.8% | 55.1% (0.7/2.9%) | 88.9% | **86.1%** (80.9–90.1%) | 1.5% / 1.3% | **YES** | `+83/-16` (`p<0.0001`) |
| `0%` | `+0.0` | 52.8% | 55.1% (0.7/2.9%) | 88.4% | **86.6%** (81.4–90.5%) | 1.5% / 1.3% | **YES** | `+84/-16` (`p<0.0001`) |
| `0%` | `+0.5` | 52.8% | 55.1% (0.7/2.9%) | 88.4% | **86.6%** (81.4–90.5%) | 0.7% / 1.3% | **YES** | `+83/-15` (`p<0.0001`) |
| `0%` | `+1.5` | 52.8% | 55.1% (0.7/2.9%) | 88.9% | **85.6%** (80.3–89.7%) | 1.0% / 0.7% | **YES** | `+81/-15` (`p<0.0001`) |
| `4%` | `-1.5` | 50.0% | 59.3% (0.7/1.3%) | 77.3% | **87.5%** (82.4–91.3%) | 1.0% / 1.8% | **YES** | `+77/-16` (`p<0.0001`) |
| `4%` | `-0.5` | 50.0% | 59.3% (0.7/1.3%) | 80.6% | **86.1%** (80.9–90.1%) | 1.0% / 1.8% | **YES** | `+77/-19` (`p<0.0001`) |
| `4%` | `+0.0` | 50.0% | 59.3% (0.7/1.3%) | 79.2% | **87.5%** (82.4–91.3%) | 0.7% / 1.5% | **YES** | `+79/-18` (`p<0.0001`) |
| `4%` | `+0.5` | 50.0% | 59.3% (0.7/1.3%) | 80.6% | **87.0%** (81.9–90.9%) | 1.0% / 2.0% | **YES** | `+78/-18` (`p<0.0001`) |
| `4%` | `+1.5` | 50.0% | 59.3% (0.7/1.3%) | 78.7% | **87.5%** (82.4–91.3%) | 0.7% / 1.8% | **YES** | `+79/-18` (`p<0.0001`) |

## 4. Key Findings
1. **False-alarm bounds are 100% solved on every individual session:** Freezing thresholds on `768` dev nulls (`762/768`) makes `split_pin_and_air` clear **both** false-alarm bounds (`<= 5%` UCL) in **30/30** individual session × shift cells (`2.0–4.5%` UCL) and **10/10** pooled cells (`0.7–2.0%` UCL).
2. **Why individual `n = 72` sessions still miss at `4%` drift (`0/15` for `Pin+Air`, `1/15` for `Air Only`):** Clearing an `80%` Wilson LCL on `n = 72` requires `>= 65/72` (`90.3%`). Under `4%` added drift, `split_pin_and_air` localized `61–64/72` (`84.7–88.9%`, LCL `74.7–79.6%`) on every single session—just `1–4` targets short per session—while clearing all three bounds in **10/10 pooled cells** (`n = 216`, `85.6–87.5%`, LCL `80.3–82.4%`).
3. **Air-corrected full-time Band 1 (`band1_air`) comparison:** Air correction improves Band 1 at `4%` drift (`50.0% -> 59.3%`, `FA UCL 0.7/1.3%`), but `band1_air` clears `0/15` sessions and `0/10` pooled cells, trailing `split_pin_and_air` by `27–31 pp` (`+77` to `+84` recovered vs `15–19` lost, `p < 0.00001`).

## Reproduction
```bash
python3 research/spatial-search-locked-threshold/run_locked_threshold_60unit.py
```

![Locked-Threshold 60-Unit Chart](results/locked_threshold_chart.png)
