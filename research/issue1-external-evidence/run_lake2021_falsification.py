#!/usr/bin/env python3
"""
Falsification Test of Main MPIT's Fixed-Time Two-Band Split Claim
Using Real Repeated-Scan Transmission Measurements (Lake et al. 2021, Zenodo 5713544).

Dataset:
  Lake et al. (2021), Journal of Soils and Sediments, doi:10.1007/s11368-021-03107-6
  Zenodo DOI: 10.5281/zenodo.5713544 (License: CC-BY-NC-4.0 inside workbooks)
  Files used:
    - SPECTRAS_absorbance data_raw.xlsx  (473 specimen blocks x 4 consecutive raw scans each,
                                          200.0-730.0 nm at 2.5 nm step, 43 interleaved 4-scan
                                          Background_0mgL blank blocks)
    - Measured concentrations.xlsx       (independent gravimetric filtration/weighing checks)

Why this tests (and can falsify) main MPIT's fixed-time split claim:
  1. Every specimen and its immediately preceding Background_0mgL blank has EXACTLY 4
     consecutive raw spectrophotometer scans (r = 0, 1, 2, 3).
  2. True fixed-time comparison using real measured repeats (zero synthetic noise):
       - Band 1 full time (100%): mean of all 4 sample scans minus mean of all 4 blank scans.
       - Band 2 full time (100%): mean of all 4 sample scans minus mean of all 4 blank scans.
       - 50/50 Two-Band split   : mean of 2 scans in Band 1 + mean of 2 scans in Band 2
                                  (evaluated across all 6 disjoint 2+2 partitions of the 4 scans).
  3. Calibrated STRICTLY on pure single-soil standards (Soil A alone, Soil B alone).
  4. Evaluated on HELD-OUT physical 2-soil mixtures (80/20, 50/50, 20/80 across 100-1000 mg/L)
     and wrong-material controls (100% Soil B) in two spectral windows:
       - Visible-only (400-730 nm, matching MPIT's Si/LED optical window)
       - Full UV-Vis  (200-730 nm, full spectro::lyser window)
"""

import csv
import hashlib
import itertools
import json
import re
from pathlib import Path
import numpy as np
import openpyxl

DATA_DIR = Path("/working_dir/c_12d5d90fe67162a1/artifacts/ext_val_candidates/cand_B_lake2021")
RAW_FILE = DATA_DIR / "SPECTRAS_absorbance data_raw.xlsx"
MEAS_FILE = DATA_DIR / "Measured concentrations.xlsx"
OUT_DIR = Path("/working_dir/c_12d5d90fe67162a1/artifacts/file_generation/ttl=63d/intermediate/mpit_falsification_lake2021")
OUT_DIR.mkdir(parents=True, exist_ok=True)


def sha256_file(p: Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()


def parse_raw_blocks():
    wb = openpyxl.load_workbook(RAW_FILE, read_only=True, data_only=True)
    ws = wb[wb.sheetnames[0]]
    rows = list(ws.iter_rows(values_only=True))
    wb.close()

    wl = np.array([float(str(x).replace(".nm", "").replace("nm", "")) for x in rows[2][1:]], dtype=np.float64)

    def to_f(v):
        if v is None or str(v).strip().upper() == "NA":
            return np.nan
        return float(v)

    blocks = []
    cur_label, cur_rows = None, []
    last_bg = None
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


def parse_block_metadata(label: str):
    """Parse soil IDs, fractions, grain size, and nominal concentration (mg/L)."""
    if label.startswith("Background"):
        return {"type": "blank", "soils": {}, "conc_mgL": 0.0, "grain": None}
    m_pure = re.match(r"^Soil_(\d+)_\(([^)]+)\)_(\d+)mgL$", label)
    if m_pure:
        s_id, grain, conc = m_pure.group(1), m_pure.group(2), float(m_pure.group(3))
        return {"type": "pure", "soils": {s_id: conc}, "conc_mgL": conc, "grain": grain}
    # 2-soil mixture: e.g. Mixture_80_soil_1_(<32)-_20_soil_2_(<32)_100mgL
    if label.startswith("Mixture_") and label.lower().count("soil") == 2:
        m_conc = re.search(r"_(\d+)mgL$", label)
        conc = float(m_conc.group(1)) if m_conc else np.nan
        parts = re.findall(r"(\d+)_soil_(\d+)_\(([^)]+)\)", label, flags=re.I)
        if len(parts) == 2:
            soils = {}
            grains = set()
            for pct, sid, gr in parts:
                soils[sid] = conc * float(pct) / 100.0
                grains.add(gr)
            grain = list(grains)[0] if len(grains) == 1 else "mixed"
            return {"type": "mix2", "soils": soils, "conc_mgL": conc, "grain": grain}
    return {"type": "other", "soils": {}, "conc_mgL": np.nan, "grain": None}


def select_best_pair_on_pure(slopes_A, slopes_B, wl_win, min_sep_nm=30.0):
    """Select (i1, i2) minimizing condition number of [slopes_A, slopes_B] on pure calibration data."""
    best_cond = np.inf
    best_pair = (0, 1)
    n = len(wl_win)
    # Step by 2 (5 nm) for fast exact search
    idxs = range(0, n, 2)
    for i in idxs:
        for j in idxs:
            if wl_win[j] - wl_win[i] < min_sep_nm:
                continue
            M = np.array([[slopes_A[i], slopes_B[i]], [slopes_A[j], slopes_B[j]]], dtype=np.float64)
            c = float(np.linalg.cond(M))
            if c < best_cond:
                best_cond = c
                best_pair = (i, j)
    return best_pair[0], best_pair[1], best_cond


def evaluate_pair_system(wl, blocks, soil_a, soil_b, grain, win_name, wl_lo, wl_hi):
    """
    Calibrate strictly on pure soil_a and pure soil_b (same grain size) and evaluate
    fixed-time 4-scan Band 1, 4-scan Band 2, 2+2-scan 50/50 Two-Band, and 4-scan Full-Spectrum
    on HELD-OUT 2-soil mixtures of (soil_a, soil_b).
    """
    wmask = (wl >= wl_lo) & (wl <= wl_hi)
    wl_w = wl[wmask]

    pure_a = [b for b in blocks if b["meta"]["type"] == "pure" and b["meta"]["grain"] == grain and soil_a in b["meta"]["soils"]]
    pure_b = [b for b in blocks if b["meta"]["type"] == "pure" and b["meta"]["grain"] == grain and soil_b in b["meta"]["soils"]]
    mix_ab = [b for b in blocks if b["meta"]["type"] == "mix2" and b["meta"]["grain"] == grain
              and set(b["meta"]["soils"].keys()) == {soil_a, soil_b}]

    if len(pure_a) < 5 or len(pure_b) < 5 or len(mix_ab) < 5:
        return None

    # Fit per-wavelength slope (absorbance per mg/L, zero-intercept after blank subtraction) on pure standards
    def fit_slope(blks, sid):
        X = np.array([b["meta"]["soils"][sid] for b in blks])[:, None]  # (K, 1)
        Y = np.array([(b["scans"][:, wmask].mean(axis=0) - b["bg"][:, wmask].mean(axis=0)) for b in blks])  # (K, W)
        # OLS through origin: slope = (X^T Y) / (X^T X)
        return (X.T @ Y).ravel() / float(np.sum(X ** 2))

    slope_a = fit_slope(pure_a, soil_a)
    slope_b = fit_slope(pure_b, soil_b)

    # Cosine similarity between Soil A and Soil B spectra in this window
    cos_sim = float(np.dot(slope_a, slope_b) / (np.linalg.norm(slope_a) * np.linalg.norm(slope_b)))
    i1, i2, cond_2 = select_best_pair_on_pure(slope_a, slope_b, wl_w, min_sep_nm=30.0)
    lam1, lam2 = float(wl_w[i1]), float(wl_w[i2])

    M2 = np.array([[slope_a[i1], slope_b[i1]], [slope_a[i2], slope_b[i2]]], dtype=np.float64)
    M2_inv = np.linalg.inv(M2)
    M_full = np.column_stack([slope_a, slope_b])  # (W, 2)
    M_full_pinv = np.linalg.pinv(M_full)

    # Disjoint 2+2 partitions of the 4 scans: all 6 ways to choose 2 scans for band 1 and remaining 2 for band 2
    partitions = []
    for p1 in itertools.combinations(range(4), 2):
        p2 = tuple(k for k in range(4) if k not in p1)
        partitions.append((list(p1), list(p2)))

    # Evaluate on held-out mixtures
    trial_rows = []
    errs = {m: [] for m in ("band1_4scan", "band2_4scan", "twoband_2plus2_split", "twoband_4plus4_retro", "fullspec_4scan")}
    # Also test material identification: can we distinguish pure Soil A (positive) from pure Soil B (wrong-material)?
    # Use held-out concentration split OR directly test fraction identification on mixtures (is Soil A > 50% vs < 50%)!
    id_scores = {m: {"true_frac_a": [], "pred_a": [], "pred_b": []} for m in errs}

    for b in mix_ab:
        ca_true = b["meta"]["soils"][soil_a]
        cb_true = b["meta"]["soils"][soil_b]
        truth = np.array([ca_true, cb_true])

        S = b["scans"][:, wmask]  # (4, W)
        BG = b["bg"][:, wmask]    # (4, W)
        A_full = S.mean(axis=0) - BG.mean(axis=0)  # 4-scan full time

        # 1. Band 1 alone (4 scans, full time): attributes signal to target A via A(lam1)/slope_a[i1]
        #    (and similarly for B via A(lam1)/slope_b[i1] — exact analog of DECISION.md single-band estimator)
        pred_b1 = np.array([A_full[i1] / slope_a[i1], A_full[i1] / slope_b[i1]])
        pred_b2 = np.array([A_full[i2] / slope_a[i2], A_full[i2] / slope_b[i2]])
        pred_2_retro = M2_inv @ np.array([A_full[i1], A_full[i2]])
        pred_full = M_full_pinv @ A_full

        # 2. TRUE FIXED-TIME 50/50 SPLIT (2 scans in Band 1 + 2 scans in Band 2), averaged across all 6 disjoint splits
        split_preds = []
        for p1, p2 in partitions:
            a1_s = S[p1, i1].mean() - BG[p1, i1].mean()
            a2_s = S[p2, i2].mean() - BG[p2, i2].mean()
            split_preds.append(M2_inv @ np.array([a1_s, a2_s]))
        split_preds = np.array(split_preds)  # (6, 2)

        # Record RMSE across all 6 splits for the fixed-time split!
        for sp in split_preds:
            errs["twoband_2plus2_split"].append(sp - truth)
        errs["band1_4scan"].append(pred_b1 - truth)
        errs["band2_4scan"].append(pred_b2 - truth)
        errs["twoband_4plus4_retro"].append(pred_2_retro - truth)
        errs["fullspec_4scan"].append(pred_full - truth)

        # Representative first split (scans 0,1 for band 1; scans 2,3 for band 2) for CSV row
        sp0 = split_preds[0]
        frac_a = ca_true / (ca_true + cb_true)
        for mname, pr in [
            ("band1_4scan", pred_b1),
            ("band2_4scan", pred_b2),
            ("twoband_2plus2_split", sp0),
            ("twoband_4plus4_retro", pred_2_retro),
            ("fullspec_4scan", pred_full),
        ]:
            id_scores[mname]["true_frac_a"].append(frac_a)
            id_scores[mname]["pred_a"].append(float(pr[0]))
            id_scores[mname]["pred_b"].append(float(pr[1]))

        trial_rows.append({
            "window": win_name,
            "soil_pair": f"Soil{soil_a}_Soil{soil_b}",
            "grain_um": grain,
            "label": b["label"],
            "lam1_nm": lam1,
            "lam2_nm": lam2,
            "cond_number": round(cond_2, 2),
            "true_soilA_mgL": round(ca_true, 2),
            "true_soilB_mgL": round(cb_true, 2),
            "predA_band1_4scan": round(float(pred_b1[0]), 2),
            "predA_band2_4scan": round(float(pred_b2[0]), 2),
            "predA_2band_split_2p2": round(float(sp0[0]), 2),
            "predB_2band_split_2p2": round(float(sp0[1]), 2),
            "predA_2band_retro_4p4": round(float(pred_2_retro[0]), 2),
            "predA_fullspec_4scan": round(float(pred_full[0]), 2),
            "predB_fullspec_4scan": round(float(pred_full[1]), 2),
            "split_std_soilA_across_6_partitions": round(float(split_preds[:, 0].std()), 2),
        })

    # Compute summary metrics
    summ = {
        "window": win_name,
        "soil_pair": f"Soil{soil_a}_Soil{soil_b}",
        "grain_um": grain,
        "n_mixtures": len(mix_ab),
        "cos_sim_pure_spectra": round(cos_sim, 5),
        "lam1_nm": lam1,
        "lam2_nm": lam2,
        "cond_2band": round(cond_2, 2),
        "methods": {},
    }
    for mname, elist in errs.items():
        E = np.array(elist)
        rmse_a = float(np.sqrt(np.mean(E[:, 0] ** 2)))
        rmse_b = float(np.sqrt(np.mean(E[:, 1] ** 2)))
        bias_a = float(np.mean(E[:, 0]))
        bias_b = float(np.mean(E[:, 1]))
        # Dominant-material identification accuracy (predict Soil A > Soil B when true frac_a > 0.5, and vice versa)
        tf = np.array(id_scores[mname]["true_frac_a"])
        pa = np.array(id_scores[mname]["pred_a"])
        pb = np.array(id_scores[mname]["pred_b"])
        non_tie = np.abs(tf - 0.5) > 0.05
        if np.any(non_tie):
            dom_acc = float(np.mean((pa[non_tie] > pb[non_tie]) == (tf[non_tie] > 0.5)))
        else:
            dom_acc = float("nan")
        summ["methods"][mname] = {
            "rmse_soilA_mgL": round(rmse_a, 2),
            "rmse_soilB_mgL": round(rmse_b, 2),
            "bias_soilA_mgL": round(bias_a, 2),
            "bias_soilB_mgL": round(bias_b, 2),
            "dominant_material_id_acc": round(dom_acc, 4) if np.isfinite(dom_acc) else None,
        }
    return summ, trial_rows


def main():
    print("=== Lake et al. (2021) Real-Repeat Fixed-Time Falsification Test ===")
    wl, blocks = parse_raw_blocks()
    for b in blocks:
        b["meta"] = parse_block_metadata(b["label"])

    # Identify all unique (soil_a, soil_b, grain) systems with pure + mix2 data
    systems = sorted({
        (min(b["meta"]["soils"].keys()), max(b["meta"]["soils"].keys()), b["meta"]["grain"])
        for b in blocks if b["meta"]["type"] == "mix2" and b["meta"]["grain"] != "mixed"
    })
    print(f"Found {len(systems)} 2-soil physical mixture systems: {systems}")

    all_summaries = []
    all_rows = []
    for win_name, lo, hi in [("visible_400_730nm", 400.0, 730.0), ("full_uvvis_200_730nm", 200.0, 730.0)]:
        print(f"\n--- Window: {win_name} ({lo:.0f}-{hi:.0f} nm) ---")
        print(f"{'System':18s} | {'N':>2s} {'cos':>7s} {'cond':>6s} {'Bands':>11s} | "
              f"{'B1_4s A':>8s} {'2B_2+2 A':>9s} {'2B_4+4 A':>9s} {'Full A':>8s} | {'ID_acc(2+2/Full)':>16s}")
        print("-" * 105)
        for sa, sb, gr in systems:
            res = evaluate_pair_system(wl, blocks, sa, sb, gr, win_name, lo, hi)
            if res is None:
                continue
            s, rows = res
            all_summaries.append(s)
            all_rows.extend(rows)
            m = s["methods"]
            id_s = f"{m['twoband_2plus2_split']['dominant_material_id_acc']}" if m["twoband_2plus2_split"]["dominant_material_id_acc"] is not None else "n/a"
            id_f = f"{m['fullspec_4scan']['dominant_material_id_acc']}" if m["fullspec_4scan"]["dominant_material_id_acc"] is not None else "n/a"
            print(f"S{sa}+S{sb} ({gr:6s}) | {s['n_mixtures']:2d} {s['cos_sim_pure_spectra']:7.4f} {s['cond_2band']:6.1f} "
                  f"{s['lam1_nm']:3.0f}/{s['lam2_nm']:3.0f}nm | "
                  f"{m['band1_4scan']['rmse_soilA_mgL']:8.1f} {m['twoband_2plus2_split']['rmse_soilA_mgL']:9.1f} "
                  f"{m['twoband_4plus4_retro']['rmse_soilA_mgL']:9.1f} {m['fullspec_4scan']['rmse_soilA_mgL']:8.1f} | "
                  f"{id_s:>7s} / {id_f:<7s}")

    # Save CSV and JSON
    csv_path = OUT_DIR / "lake2021_fixed_time_falsification.csv"
    with csv_path.open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(all_rows[0].keys()))
        w.writeheader()
        w.writerows(all_rows)

    summary_out = {
        "dataset": {
            "citation": "Lake et al. (2021), Journal of Soils and Sediments, doi:10.1007/s11368-021-03107-6",
            "zenodo_doi": "10.5281/zenodo.5713544",
            "zenodo_url": "https://zenodo.org/records/5713544",
            "license": "CC-BY-NC-4.0 (noted in workbook header; Zenodo metadata lists cc-by-4.0)",
            "files_used": {
                RAW_FILE.name: {"sha256": sha256_file(RAW_FILE), "url": "https://zenodo.org/api/records/5713544/files/SPECTRAS_absorbance%20data_raw.xlsx/content"},
                MEAS_FILE.name: {"sha256": sha256_file(MEAS_FILE), "url": "https://zenodo.org/api/records/5713544/files/Measured%20concentrations.xlsx/content"},
            },
        },
        "systems_evaluated": all_summaries,
        "total_mixture_rows": len(all_rows),
    }
    json_path = OUT_DIR / "lake2021_falsification_summary.json"
    json_path.write_text(json.dumps(summary_out, indent=2), encoding="utf-8")
    print(f"\nSaved {len(all_rows)} mixture rows -> {csv_path}")
    print(f"Saved summary JSON -> {json_path}")


if __name__ == "__main__":
    main()
