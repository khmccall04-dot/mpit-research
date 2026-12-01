#!/usr/bin/env python3
"""
MPIT Issue #1 — External Measured Evidence for the Three-Specimen Equal-Time Test.
GitHub Issue: https://github.com/khmccall04-dot/mpit-research/issues/1

Tests whether an equal-time two-band transmission scan (2+2 real scans) can distinguish
Specimen A from two single-band confusers (B1 matching A in Band 1; B2 matching A in Band 2)
and Blank controls using:
  1. Real repeated-scan transmission measurements from Lake et al. (2021)
     (Zenodo DOI: 10.5281/zenodo.5713544, SPECTRAS_absorbance data_raw.xlsx),
     where every specimen and interleaved Background_0mgL blank has 4 consecutive scans.
     Evaluated in BOTH:
       - Visible window (400-730 nm, matching MPIT's silicon/LED visible range)
       - Full UV-Vis window (200-730 nm, where Soil 1 & Soil 4 have stronger contrast)
  2. Physical bench-test translation onto SCHOTT BG40 / OG515 using our digitized
     Kingbright WP710A10LZGCK (515 nm), WP710A10SEC/E (630 nm), and Vishay BPW34 curves
     (both unfiltered and 510 nm filtered) to specify realizable (A, B1, B2) coupon stacks.

Outputs:
  issue1_three_specimen_trials.csv
  issue1_three_specimen_summary.json
"""

import csv
import hashlib
import itertools
import json
import re
from pathlib import Path
import numpy as np
import openpyxl

ROOT = Path("/working_dir/c_12d5d90fe67162a1")
LAKE_RAW = ROOT / "artifacts/ext_val_candidates/cand_B_lake2021/SPECTRAS_absorbance data_raw.xlsx"
CURVES_DIR = ROOT / "artifacts/file_generation/ttl=63d/intermediate/mpit_lite_components/curves"
OUT_DIR = ROOT / "artifacts/file_generation/ttl=63d/intermediate/mpit_falsification_lake2021"
OUT_DIR.mkdir(parents=True, exist_ok=True)


def load_lake_blocks():
    wb = openpyxl.load_workbook(LAKE_RAW, read_only=True, data_only=True)
    rows = list(wb[wb.sheetnames[0]].iter_rows(values_only=True))
    wb.close()
    wl = np.array([float(str(x).replace(".nm", "").replace("nm", "")) for x in rows[2][1:]], dtype=np.float64)

    def to_f(v):
        if v is None or str(v).strip().upper() == "NA":
            return np.nan
        return float(v)

    blocks = []
    cur_label, cur_rows, last_bg = None, [], None
    for r in rows[3:]:
        lbl, vals = r[0], r[1:]
        if all(v is None for v in vals[:5]):
            continue
        arr = np.array([to_f(v) for v in vals], dtype=np.float64)
        if lbl is not None and str(lbl).strip() != "":
            if cur_label is not None:
                blk = np.array(cur_rows)
                if cur_label.startswith("Background"):
                    last_bg = blk
                blocks.append({"label": cur_label, "scans": blk, "bg": last_bg})
            cur_label, cur_rows = str(lbl).strip(), [arr]
        else:
            cur_rows.append(arr)
    if cur_label is not None:
        blk = np.array(cur_rows)
        if cur_label.startswith("Background"):
            last_bg = blk
        blocks.append({"label": cur_label, "scans": blk, "bg": last_bg})
    return wl, blocks


def get_pure_series(blocks, soil_id, grain):
    out = []
    pat = re.compile(rf"^Soil_{soil_id}_\({re.escape(grain)}\)_(\d+)mgL$")
    for b in blocks:
        m = pat.match(b["label"])
        if m:
            out.append((float(m.group(1)), b))
    out.sort(key=lambda x: x[0])
    return out


def run_lake_three_specimen(wl, blocks, soil_a, soil_b, grain, win_name, wl_lo, wl_hi):
    wmask = (wl >= wl_lo) & (wl <= wl_hi)
    wl_w = wl[wmask]
    ser_a = get_pure_series(blocks, soil_a, grain)
    ser_b = get_pure_series(blocks, soil_b, grain)
    blanks = [b for b in blocks if b["label"].startswith("Background")]

    # Calibration / Test split by physical concentration:
    # Calibration uses odd-indexed concentrations (100, 300, 500, 700, 900 mg/L) -> 5 pure A + 5 pure B
    # Test specimens (A, B1, B2) are chosen from even-indexed concentrations (200, 400, 600, 800, 1000 mg/L)
    # so NO test specimen is ever used to fit spectral slopes!
    cal_a = [(c, b) for c, b in ser_a if int(c) in (100, 300, 500, 700, 900)]
    cal_b = [(c, b) for c, b in ser_b if int(c) in (100, 300, 500, 700, 900)]
    test_a = [(c, b) for c, b in ser_a if int(c) in (200, 400, 600, 800, 1000)]
    test_b = [(c, b) for c, b in ser_b if int(c) in (200, 400, 600, 800, 1000)]

    def fit_slope(ser):
        X = np.array([c for c, _ in ser])[:, None]
        Y = np.array([b["scans"][:, wmask].mean(axis=0) - b["bg"][:, wmask].mean(axis=0) for _, b in ser])
        return (X.T @ Y).ravel() / float(np.sum(X ** 2))

    slope_a = fit_slope(cal_a)
    slope_b = fit_slope(cal_b)

    # Select best 2-band pair strictly on calibration slopes (min condition number, >=30 nm separation)
    best_cond, best_pair = np.inf, (0, 1)
    for i in range(0, len(wl_w), 2):
        for j in range(0, len(wl_w), 2):
            if wl_w[j] - wl_w[i] < 30.0:
                continue
            M = np.array([[slope_a[i], slope_b[i]], [slope_a[j], slope_b[j]]])
            cond = float(np.linalg.cond(M))
            if cond < best_cond:
                best_cond, best_pair = cond, (i, j)
    i1, i2 = best_pair
    lam1, lam2 = float(wl_w[i1]), float(wl_w[i2])
    M2 = np.array([[slope_a[i1], slope_b[i1]], [slope_a[i2], slope_b[i2]]])
    M2_inv = np.linalg.inv(M2)

    # Pick Specimen A = middle held-out concentration (600 mg/L)
    spec_A_c, spec_A = [x for x in test_a if int(x[0]) == 600][0]
    a_mean_1 = float((spec_A["scans"][:, wmask][:, i1] - spec_A["bg"][:, wmask][:, i1]).mean())
    a_mean_2 = float((spec_A["scans"][:, wmask][:, i2] - spec_A["bg"][:, wmask][:, i2]).mean())

    # Pick B1 (closest held-out Soil B to A in Band 1) and B2 (closest held-out Soil B to A in Band 2)
    def b_means(b):
        m1 = float((b["scans"][:, wmask][:, i1] - b["bg"][:, wmask][:, i1]).mean())
        m2 = float((b["scans"][:, wmask][:, i2] - b["bg"][:, wmask][:, i2]).mean())
        return m1, m2

    spec_B1_c, spec_B1 = min(test_b, key=lambda x: abs(b_means(x[1])[0] - a_mean_1))
    spec_B2_c, spec_B2 = min(test_b, key=lambda x: abs(b_means(x[1])[1] - a_mean_2))
    b1_m1, b1_m2 = b_means(spec_B1)
    b2_m1, b2_m2 = b_means(spec_B2)

    # Repeatability (within-block SD across the 4 consecutive scans) on A, B1, B2
    def rep_sd(b):
        s1 = (b["scans"][:, wmask][:, i1] - b["bg"][:, wmask][:, i1]).std(ddof=1)
        s2 = (b["scans"][:, wmask][:, i2] - b["bg"][:, wmask][:, i2]).std(ddof=1)
        return float(s1), float(s2)

    sd_A1, sd_A2 = rep_sd(spec_A)
    sd_B11, sd_B12 = rep_sd(spec_B1)
    sd_B21, sd_B22 = rep_sd(spec_B2)

    # Frozen calibration-only decision rules (target = Soil A at calibrated 600 mg/L):
    # - Band 1 alone: |A_obs(lam1) - slope_a[i1]*600| <= tau_1, where tau_1 = 3 * cal_resid_sd_1 (or 25% of target)
    # Better & completely transparent: predict target concentration c_hat_A (and c_hat_B for 2-band),
    # and call "Material A present" if c_hat_A > 0.5 * 600 = 300 mg/L AND (for 2-band) c_hat_A > c_hat_B!
    # Wait: for 1-band, if only Band 1 is measured, c_hat_A = A_obs(lam1) / slope_a[i1], and you CANNOT measure c_hat_B,
    # so any specimen whose Band-1 signal is within the A acceptance band (say [300, 900] mg/L, or > 300 mg/L) is called A!
    # Let's evaluate BOTH the 4-scan full-time single-band calls AND all 6 disjoint 2+2 equal-time split partitions!
    partitions = [(list(p1), [k for k in range(4) if k not in p1]) for p1 in itertools.combinations(range(4), 2)]

    # Evaluate on A, B1, B2, and all 43 Blank blocks (using previous blank vs current blank for blank noise)
    def eval_block(blk, true_class, conc):
        S = blk["scans"][:, wmask]
        BG = blk["bg"][:, wmask]
        a1_4 = float(S[:, i1].mean() - BG[:, i1].mean())
        a2_4 = float(S[:, i2].mean() - BG[:, i2].mean())
        cA_b1 = a1_4 / slope_a[i1]
        cA_b2 = a2_4 / slope_a[i2]
        # 2-band 4+4 retrospective
        c_2_4 = M2_inv @ np.array([a1_4, a2_4])

        # 2-band 2+2 TRUE EQUAL TIME across all 6 disjoint partitions
        split_c = []
        for p1, p2 in partitions:
            a1_2 = float(S[p1, i1].mean() - BG[p1, i1].mean())
            a2_2 = float(S[p2, i2].mean() - BG[p2, i2].mean())
            split_c.append(M2_inv @ np.array([a1_2, a2_2]))
        split_c = np.array(split_c)  # (6, 2)

        # Frozen decision rule: call A if c_hat_A >= 300 mg/L (half of 600 mg/L target) AND (for 2-band) c_hat_A > c_hat_B
        call_b1 = int(cA_b1 >= 300.0)
        call_b2 = int(cA_b2 >= 300.0)
        calls_2_split = [int((c[0] >= 300.0) and (c[0] > c[1])) for c in split_c]
        call_2_retro = int((c_2_4[0] >= 300.0) and (c_2_4[0] > c_2_4[1]))

        return {
            "window": win_name,
            "system": f"Soil{soil_a}_vs_Soil{soil_b}_{grain}",
            "specimen_role": true_class,
            "label": blk["label"],
            "conc_mgL": conc,
            "lam1_nm": lam1,
            "lam2_nm": lam2,
            "cond_2band": round(best_cond, 2),
            "abs_band1_4scan": round(a1_4, 4),
            "abs_band2_4scan": round(a2_4, 4),
            "cA_band1_4scan": round(cA_b1, 1),
            "cA_band2_4scan": round(cA_b2, 1),
            "cA_2band_split_mean": round(float(split_c[:, 0].mean()), 1),
            "cB_2band_split_mean": round(float(split_c[:, 1].mean()), 1),
            "cA_2band_split_sd": round(float(split_c[:, 0].std()), 1),
            "callA_band1_4scan": call_b1,
            "callA_band2_4scan": call_b2,
            "callA_2band_split_rate": round(float(np.mean(calls_2_split)), 3),
            "callA_2band_retro_4p4": call_2_retro,
        }

    rows = [
        eval_block(spec_A, "A_target", spec_A_c),
        eval_block(spec_B1, "B1_band1_confuser", spec_B1_c),
        eval_block(spec_B2, "B2_band2_confuser", spec_B2_c),
    ]
    # Also score 42 consecutive blank-minus-previous-blank controls
    blank_calls = {"b1": 0, "b2": 0, "split_sum": 0.0, "retro": 0}
    for k in range(1, len(blanks)):
        b_ctrl = {"label": f"Blank_{k}", "scans": blanks[k]["scans"], "bg": blanks[k-1]["scans"]}
        rb = eval_block(b_ctrl, "Blank_control", 0.0)
        blank_calls["b1"] += rb["callA_band1_4scan"]
        blank_calls["b2"] += rb["callA_band2_4scan"]
        blank_calls["split_sum"] += rb["callA_2band_split_rate"]
        blank_calls["retro"] += rb["callA_2band_retro_4p4"]

    return {
        "window": win_name,
        "system": f"Soil{soil_a}_vs_Soil{soil_b}_{grain}",
        "lam1_nm": lam1,
        "lam2_nm": lam2,
        "cond_2band": round(best_cond, 2),
        "match_closeness": {
            "A_conc_mgL": spec_A_c,
            "B1_conc_mgL": spec_B1_c,
            "B2_conc_mgL": spec_B2_c,
            "band1_diff_B1_minus_A": round(b1_m1 - a_mean_1, 4),
            "band1_repeat_sd_A": round(sd_A1, 4),
            "band1_match_in_sigmas": round(abs(b1_m1 - a_mean_1) / max(sd_A1, 1e-6), 2),
            "band2_diff_B2_minus_A": round(b2_m2 - a_mean_2, 4),
            "band2_repeat_sd_A": round(sd_A2, 4),
            "band2_match_in_sigmas": round(abs(b2_m2 - a_mean_2) / max(sd_A2, 1e-6), 2),
        },
        "specimen_results": rows,
        "blank_false_alarm_rate_42_blanks": {
            "band1_4scan": round(blank_calls["b1"] / 42.0, 4),
            "band2_4scan": round(blank_calls["b2"] / 42.0, 4),
            "twoband_2plus2_split": round(blank_calls["split_sum"] / 42.0, 4),
            "twoband_4plus4_retro": round(blank_calls["retro"] / 42.0, 4),
        },
    }, rows


def compute_bg40_og515_three_specimen_recipe():
    """
    Translate Issue #1's three-specimen table directly onto real SCHOTT BG40 (A) and OG515 (B)
    using our digitized Kingbright WP710A10LZGCK (515 nm), WP710A10SEC/E (630 nm), and BPW34 curves!
    """
    def load_csv(path, col=1):
        xs, ys = [], []
        with path.open("r", encoding="utf-8") as f:
            r = csv.reader(line for line in f if not line.startswith("#"))
            next(r)
            for row in r:
                xs.append(float(row[0]))
                ys.append(float(row[col]))
        return np.array(xs), np.array(ys)

    wl_g, s_g = load_csv(CURVES_DIR / "led_kingbright_WP710A10LZGCK_green_515nm.csv")
    wl_r, s_r = load_csv(CURVES_DIR / "led_kingbright_WP710A10SEC-E_red_630nm.csv")
    wl_p, r_p = load_csv(CURVES_DIR / "detector_vishay_BPW34_Si_photodiode.csv", col=2)
    wl_f510, t_f510 = load_csv(CURVES_DIR / "filter_edmund_65-091_510nm_10nm_OD4.csv")
    wl_bg, ti_bg = load_csv(CURVES_DIR / "glass_schott_BG40_1mm_internal_transmittance.csv")
    wl_og, ti_og = load_csv(CURVES_DIR / "glass_schott_OG515_3mm_internal_transmittance.csv")

    wl = np.arange(400.0, 751.0, 0.5)
    mu_bg = -np.log(np.clip(np.interp(wl, wl_bg, ti_bg), 1e-8, 1.0)) / 1.0
    mu_og = -np.log(np.clip(np.interp(wl, wl_og, ti_og), 1e-8, 1.0)) / 3.0
    R = np.interp(wl, wl_p, r_p)
    Wg_un = np.interp(wl, wl_g, s_g) * R
    Wg_f = np.interp(wl, wl_g, s_g) * np.interp(wl, wl_f510, t_f510) * R
    Wr = np.interp(wl, wl_r, s_r) * R

    def eff_od(t_bg, t_og, Wg):
        tr = np.exp(-t_bg * mu_bg - t_og * mu_og)
        return (
            float(-np.log(np.sum(Wg * tr) / np.sum(Wg))),
            float(-np.log(np.sum(Wr * tr) / np.sum(Wr))),
        )

    recipes = {}
    for name, Wg in [("Config_A_unfiltered_515_630", Wg_un), ("Config_B1a_510nm_filtered_630", Wg_f)]:
        # Specimen A = 2.0 mm OG515 (or 2.0 mm BG40). Check BG40 = 2.0 mm vs OG515 confuser in green!
        # Note: OG515 has ~0.002/mm at 630 nm, so OG515 CANNOT match BG40 in red (630 nm),
        # whereas BG40 CAN match OG515 in green (510/515 nm)! Let's report exact optical depths for 1, 2, 3 mm!
        a_og1 = eff_od(0.0, 1.0, Wg)
        a_og2 = eff_od(0.0, 2.0, Wg)
        a_bg1 = eff_od(1.0, 0.0, Wg)
        a_bg2 = eff_od(2.0, 0.0, Wg)
        a_bg3 = eff_od(3.0, 0.0, Wg)
        # Find thickness of OG515 that matches 2.0 mm BG40 in Green (Band 1)
        ts = np.linspace(0.05, 5.0, 500)
        og_g = np.array([eff_od(0.0, t, Wg)[0] for t in ts])
        t_og_match_bg2_g = float(ts[int(np.argmin(np.abs(og_g - a_bg2[0])))])
        recipes[name] = {
            "BG40_2mm_OD_green_red": [round(a_bg2[0], 4), round(a_bg2[1], 4)],
            "OG515_1mm_OD_green_red": [round(a_og1[0], 4), round(a_og1[1], 4)],
            "OG515_2mm_OD_green_red": [round(a_og2[0], 4), round(a_og2[1], 4)],
            "OG515_mm_matching_BG40_2mm_in_green": round(t_og_match_bg2_g, 2),
            "note": "OG515 is nearly transparent at 630 nm (OD ~0.002/mm), so OG515 can match BG40 in green (Band 1) cleanly, whereas a red-band confuser requires a second absorber with non-zero 630 nm absorption (e.g. ND filter or blue/cyan dye).",
        }
    return recipes


def main():
    print("=== MPIT Issue #1: Three-Specimen Equal-Time Test on Real Measured Repeats ===")
    wl, blocks = load_lake_blocks()
    all_res = []
    all_rows = []
    for win_name, lo, hi in [("visible_400_730nm", 400.0, 730.0), ("full_uvvis_200_730nm", 200.0, 730.0)]:
        for sa, sb, gr in [("1", "4", "63-125"), ("1", "2", "32-63")]:
            res, rows = run_lake_three_specimen(wl, blocks, sa, sb, gr, win_name, lo, hi)
            all_res.append(res)
            all_rows.extend(rows)
            mc = res["match_closeness"]
            print(f"\n[{win_name}] Soil {sa} (A) vs Soil {sb} (B), {gr} um | Bands={res['lam1_nm']:.0f}/{res['lam2_nm']:.0f} nm | cond={res['cond_2band']}")
            print(f"  Confuser match closeness: B1({mc['B1_conc_mgL']:.0f} mg/L) vs A({mc['A_conc_mgL']:.0f} mg/L) in Band1: diff={mc['band1_diff_B1_minus_A']:+.4f} ({mc['band1_match_in_sigmas']:.1f} sigma)")
            print(f"                            B2({mc['B2_conc_mgL']:.0f} mg/L) vs A({mc['A_conc_mgL']:.0f} mg/L) in Band2: diff={mc['band2_diff_B2_minus_A']:+.4f} ({mc['band2_match_in_sigmas']:.1f} sigma)")
            for r in rows:
                print(f"    {r['specimen_role']:18s} ({r['conc_mgL']:4.0f} mg/L): "
                      f"B1_4s_call={r['callA_band1_4scan']} (cA={r['cA_band1_4scan']:5.0f}) | "
                      f"B2_4s_call={r['callA_band2_4scan']} (cA={r['cA_band2_4scan']:5.0f}) | "
                      f"2B_2+2_call={r['callA_2band_split_rate']:.2f} (cA={r['cA_2band_split_mean']:5.0f}+/-{r['cA_2band_split_sd']:4.0f}, cB={r['cB_2band_split_mean']:5.0f}) | "
                      f"2B_4+4_call={r['callA_2band_retro_4p4']}")
            bf = res["blank_false_alarm_rate_42_blanks"]
            print(f"    Blanks (42 controls): B1={bf['band1_4scan']*100:.1f}%, B2={bf['band2_4scan']*100:.1f}%, 2B_2+2={bf['twoband_2plus2_split']*100:.1f}%")

    recipes = compute_bg40_og515_three_specimen_recipe()
    print("\n=== Physical BG40/OG515 Bench Recipe Check ===")
    print(json.dumps(recipes, indent=2))

    csv_path = OUT_DIR / "issue1_three_specimen_trials.csv"
    with csv_path.open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(all_rows[0].keys()))
        w.writeheader()
        w.writerows(all_rows)

    json_path = OUT_DIR / "issue1_three_specimen_summary.json"
    json_path.write_text(json.dumps({
        "issue_url": "https://github.com/khmccall04-dot/mpit-research/issues/1",
        "dataset_doi": "10.5281/zenodo.5713544",
        "lake2021_three_specimen_results": all_res,
        "bg40_og515_bench_recipes": recipes,
    }, indent=2), encoding="utf-8")
    print(f"\nSaved CSV -> {csv_path}")
    print(f"Saved JSON -> {json_path}")


if __name__ == "__main__":
    main()
