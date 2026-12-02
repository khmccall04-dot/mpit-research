#!/usr/bin/env python3
"""
MPIT Independent Measurement Study — Published Optical-Metrology Analogs for
Between-Preparation Two-Band Transmission Variability and Inter-Band Covariance
(Benchmarking Core's B2 Audit, Commit 0965766).

Framing:
  The published NIST/NBS datasets below are narrowband UV solution and visible
  solid-glass metrology analogs, not direct measurements of MPIT's broad-LED
  visible-band benchtop B2 material system. They bound plausible regimes and
  test shared concentration/path-length scaling behavior, while r = 0 is
  retained as a sensitivity case until direct multi-session MPIT B2 data exist.

Primary Verified Sources:
  1. NBS Special Publication 260-54 (Burke & Mavrodineanu, 1977):
     "Certification and Use of Acidic Potassium Dichromate Solutions as an Ultraviolet
     Absorbance Standard — SRM 935"
     URL: https://www.govinfo.gov/content/pkg/GOVPUB-C13-124027dbc5d7ba8b8e7ef8f7b1184882/pdf/GOVPUB-C13-124027dbc5d7ba8b8e7ef8f7b1184882.pdf
     - Table 3 (pp. 20-21 / PDF pp. 34-35): 30 independently prepared aqueous solutions
       (6 independent sets x 5 nominal levels: 20, 40, 60, 80, 100 mg/kg K2Cr2O7 in
       0.001 N HClO4, 10.00 mm certified quartz cuvettes, 23.5 +/- 0.2 C, 0.8-1.2 nm BP),
       paired across 4 wavelengths: 235, 257, 313, 350 nm.
       (Note: original print header on p. 21 has a typo "322(1.2) nm" for the 235 nm column.)
     - Table 2 (p. 16 / PDF p. 30): Raw teletype printout of 3 consecutive repeat turntable
       cycles (50 DVM readings/point, air-bookended) on the same loaded cuvettes at a
       single wavelength (235 nm).

  2. NIST Special Publication 260-116 (Mavrodineanu, Burke, Baldwin & Smith, 1994):
     "Glass Filters as a Standard Reference Material for Spectrophotometry — Selection,
     Preparation, Certification, Use — SRM 930 and SRM 1930"
     URL: https://nvlpubs.nist.gov/nistpubs/Legacy/SP/nistspecialpublication260-116.pdf
     - Table 10c (p. 50 / PDF p. 74): 19 independent annual sessions (1974-1992) on the
       same physical SRM 930 Set No. 100 nominal 30% T Schott NG glass filter across
       5 visible wavelengths (440, 465, 546.1, 590, 635 nm) — isolates multi-session drift +
       repositioning in visible green/red bands with zero new preparation.
     - Table 4 (p. 42 / PDF p. 66): 6 within-session repeat scans of 7 Schott NG filters
       (pooled RSD = 0.010% -> ~0.00010 natural-log attenuation SD).

Unit Conversion:
  Decadic net absorbance A = -log10(T_sample / T_blank) = eps_a * (c_mg_per_kg * 1e-3) * b_cm,
  with b_cm = 1.000 cm.
  Natural-log attenuation a_nat = -ln(T_sample / T_blank) = ln(10) * A = 2.302585093 * A.
"""

import csv
import json
import math
from pathlib import Path
import numpy as np
from scipy.stats import chi2
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

OUT_DIR = Path(__file__).resolve().parent / "results"
OUT_DIR.mkdir(parents=True, exist_ok=True)

LN10 = math.log(10.0)  # 2.302585092994046

# ---------------------------------------------------------------------------
# 1. Visually Verified Raw Data: NBS SP 260-54 Table 3 (30 Independent Preps)
#    Columns: (nominal_mg_kg, prep_idx, conc_mg_kg, eps_235, eps_257, eps_313, eps_350)
# ---------------------------------------------------------------------------

SP260_54_TABLE3 = [
    # Nominal 20 mg/kg (printed Av: 20.180 | 12.263, 14.263, 4.803, 10.674 | SD: 0.013, 0.011, 0.005, 0.005)
    (20, 1, 20.346, 12.254, 14.249, 4.801, 10.668),
    (20, 2, 20.112, 12.244, 14.252, 4.796, 10.667),
    (20, 3, 20.269, 12.264, 14.268, 4.802, 10.676),
    (20, 4, 20.112, 12.279, 14.278, 4.811, 10.681),
    (20, 5, 20.136, 12.264, 14.264, 4.806, 10.674),
    (20, 6, 20.107, 12.273, 14.267, 4.805, 10.676),
    # Nominal 40 mg/kg (printed Av: 40.363 | 12.302, 14.317, 4.814, 10.681 | SD: 0.004, 0.005, 0.003, 0.005)
    (40, 1, 40.612, 12.295, 14.314, 4.807, 10.674),
    (40, 2, 40.292, 12.302, 14.320, 4.816, 10.685),
    (40, 3, 40.300, 12.303, 14.323, 4.815, 10.684),
    (40, 4, 40.333, 12.301, 14.311, 4.815, 10.682),
    (40, 5, 40.288, 12.304, 14.320, 4.815, 10.685),
    (40, 6, 40.354, 12.307, 14.315, 4.814, 10.677),
    # Nominal 60 mg/kg (printed Av: 60.417 | 12.346, 14.371, 4.815, 10.688 | SD: 0.004, 0.004, 0.002, 0.002)
    (60, 1, 60.561, 12.343, 14.368, 4.812, 10.685),
    (60, 2, 60.458, 12.342, 14.370, 4.816, 10.690),
    (60, 3, 60.426, 12.348, 14.379, 4.817, 10.690),
    (60, 4, 60.334, 12.345, 14.372, 4.816, 10.688),
    (60, 5, 60.338, 12.349, 14.375, 4.815, 10.690),
    (60, 6, 60.385, 12.351, 14.368, 4.816, 10.687),
    # Nominal 80 mg/kg (printed Av: 80.668 | 12.394, 14.448, 4.822, 10.704 | SD: 0.003, 0.007, 0.002, 0.003)
    (80, 1, 80.534, 12.390, 14.439, 4.820, 10.702),
    (80, 2, 81.119, 12.392, 14.450, 4.824, 10.706),
    (80, 3, 80.528, 12.397, 14.450, 4.823, 10.705),
    (80, 4, 80.999, 12.396, 14.459, 4.824, 10.708),
    (80, 5, 80.442, 12.392, 14.448, 4.821, 10.704),
    (80, 6, 80.383, 12.394, 14.442, 4.821, 10.701),
    # Nominal 100 mg/kg (printed Av: 100.713 | 12.435, 14.484, 4.826, 10.712 | SD: 0.003, 0.005, 0.002, 0.002)
    (100, 1, 100.722, 12.430, 14.482, 4.827, 10.714),
    (100, 2, 100.845, 12.434, 14.488, 4.825, 10.714),
    (100, 3, 100.772, 12.438, 14.491, 4.828, 10.711),
    (100, 4, 101.081, 12.434, 14.481, 4.826, 10.710),
    (100, 5, 100.438, 12.437, 14.486, 4.827, 10.711),
    (100, 6, 100.420, 12.438, 14.477, 4.822, 10.710),
]

SP260_54_PRINTED_CHECKS = {
    20:  (20.180, [12.263, 14.263, 4.803, 10.674], [0.013, 0.011, 0.005, 0.005]),
    40:  (40.363, [12.302, 14.317, 4.814, 10.681], [0.004, 0.005, 0.003, 0.005]),
    60:  (60.417, [12.346, 14.371, 4.815, 10.688], [0.004, 0.004, 0.002, 0.002]),
    80:  (80.668, [12.394, 14.448, 4.822, 10.704], [0.003, 0.007, 0.002, 0.003]),
    100: (100.713, [12.435, 14.484, 4.826, 10.712], [0.003, 0.005, 0.002, 0.002]),
}

# NBS SP 260-54 Table 2 (p. 16 / PDF p. 30): 3 consecutive repeat turntable cycles at 235 nm (decadic absorbance)
SP260_54_TABLE2_CYCLES_AU = {
    "pos2_blank":   [0.0509, 0.0509, 0.0511],
    "pos4_20mgkg":  [0.3005, 0.3006, 0.3004],
    "pos6_40mgkg":  [0.5471, 0.5469, 0.5471],
    "pos8_60mgkg":  [0.7992, 0.7995, 0.7994],
    "pos10_80mgkg": [1.0491, 1.0488, 1.0492],
    "pos12_100mgkg":[1.3047, 1.3046, 1.3047],
    "pos14_glass":  [0.5592, 0.5593, 0.5591],
}

# NIST SP 260-116 Table 10c (p. 50 / PDF p. 74): SRM 930 Set No. 100 Nominal 30% T Filter, 1974-1992 (%T)
# Columns: (year, T_440, T_465, T_546p1, T_590, T_635)
SP260_116_TABLE10C = [
    (1974, 30.85, 34.22, 32.73, 30.60, 31.55),
    (1975, 30.86, 34.25, 32.78, 30.66, 31.60),
    (1976, 30.82, 34.20, 32.75, 30.64, 31.61),
    (1977, 30.81, 34.20, 32.72, 30.62, 31.59),
    (1978, 30.85, 34.19, 32.72, 30.62, 31.58),
    (1979, 30.84, 34.23, 32.76, 30.65, 31.61),
    (1980, 30.85, 34.24, 32.78, 30.66, 31.61),
    (1981, 30.83, 34.23, 32.78, 30.67, 31.62),
    (1982, 30.82, 34.22, 32.80, 30.68, 31.64),
    (1983, 30.81, 34.21, 32.76, 30.67, 31.61),
    (1984, 30.81, 34.19, 32.77, 30.66, 31.61),
    (1985, 30.80, 34.20, 32.77, 30.67, 31.61),
    (1986, 30.84, 34.23, 32.82, 30.71, 31.66),
    (1987, 30.83, 34.22, 32.81, 30.71, 31.67),
    (1988, 30.84, 34.25, 32.82, 30.73, 31.69),
    (1989, 30.83, 34.22, 32.79, 30.70, 31.67),
    (1990, 30.81, 34.19, 32.74, 30.65, 31.63),
    (1991, 30.81, 34.20, 32.74, 30.66, 31.64),
    (1992, 30.80, 34.20, 32.73, 30.65, 31.63),
]


# ---------------------------------------------------------------------------
# 2. Statistical Helpers (Exact chi-square SD CI & Fisher-z correlation CI)
# ---------------------------------------------------------------------------

def sd_ci95(x):
    n = len(x)
    s = float(np.std(x, ddof=1))
    df = n - 1
    lo = s * math.sqrt(df / chi2.ppf(0.975, df))
    hi = s * math.sqrt(df / chi2.ppf(0.025, df))
    return s, lo, hi


def corr_ci95(x, y):
    n = len(x)
    r = float(np.corrcoef(x, y)[0, 1])
    if n <= 3 or abs(r) >= 0.9999999:
        return r, max(-1.0, r), min(1.0, r)
    z = 0.5 * math.log((1.0 + r) / (1.0 - r))
    se = 1.0 / math.sqrt(n - 3)
    lo = math.tanh(z - 1.959964 * se)
    hi = math.tanh(z + 1.959964 * se)
    return r, lo, hi


def verify_transcriptions():
    for nom, (p_c, p_av, p_sd) in SP260_54_PRINTED_CHECKS.items():
        rows = [r for r in SP260_54_TABLE3 if r[0] == nom]
        assert len(rows) == 6
        cs = np.array([r[2] for r in rows])
        assert abs(round(float(cs.mean()), 3) - p_c) <= 0.00105, f"Conc mean mismatch at {nom}: {cs.mean()} vs {p_c}"
        for j in range(4):
            vals = np.array([r[3 + j] for r in rows])
            assert abs(round(float(vals.mean()), 3) - p_av[j]) <= 0.00105, f"Mean mismatch at {nom} col {j}: {vals.mean()} vs {p_av[j]}"
            assert abs(round(float(vals.std(ddof=1)), 3) - p_sd[j]) <= 0.00105, f"SD mismatch at {nom} col {j}: {vals.std(ddof=1)} vs {p_sd[j]}"
    print("Transcription verification PASSED: all 30 rows match NBS SP 260-54 printed Av. and S.D. to <= 0.00105!")


def main():
    verify_transcriptions()

    # 1. Export specimen-level CSV for NBS SP 260-54 Table 3
    spec_rows = []
    for nom, idx, c_mg, e235, e257, e313, e350 in SP260_54_TABLE3:
        c_g = c_mg * 1e-3  # g/kg
        A235, A257, A313, A350 = e235 * c_g, e257 * c_g, e313 * c_g, e350 * c_g
        a235, a257, a313, a350 = LN10 * A235, LN10 * A257, LN10 * A313, LN10 * A350
        spec_rows.append({
            "nominal_conc_mg_kg": nom, "prep_id": idx, "weighed_conc_mg_kg": c_mg,
            "eps_235": e235, "eps_257": e257, "eps_313": e313, "eps_350": e350,
            "A_235_AU": round(A235, 6), "A_257_AU": round(A257, 6),
            "A_313_AU": round(A313, 6), "A_350_AU": round(A350, 6),
            "a_nat_235": round(a235, 6), "a_nat_257": round(a257, 6),
            "a_nat_313": round(a313, 6), "a_nat_350": round(a350, 6),
        })

    with (OUT_DIR / "specimen_table_sp260_54.csv").open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(spec_rows[0].keys()))
        w.writeheader()
        w.writerows(spec_rows)

    # 2. Analyze NBS SP 260-54 paired bands: (257 nm Max, 313 nm Min) has attenuation
    #    ratio ~2.97:1 (analogous to Core's B2 ratio 0.3747/0.1700 = 2.20:1);
    #    also check (235 nm, 350 nm) (ratio ~1.15:1) as a secondary UV pair.
    sp54_results = {}
    mode_b_ci_includes_zero = 0
    print("\n=== NBS SP 260-54 (SRM 935) UV Analog: 30 Independent Preparations (n=6/level), Pair = (257 nm, 313 nm) ===")
    print(f"{'Nom mg/kg':>9s} | {'Mean a_nat (257, 313)':>22s} | {'Mode A Raw SD (257, 313)':>26s} {'r_raw':>7s} | {'Mode B Norm SD (257, 313)':>27s} {'r_norm (95% CI)':>24s} | {'Conc CV%'}")
    print("-" * 135)
    for nom in (20, 40, 60, 80, 100):
        sub = [r for r in spec_rows if r["nominal_conc_mg_kg"] == nom]
        c_arr = np.array([r["weighed_conc_mg_kg"] for r in sub])
        c_nom = float(nom) * 1e-3  # nominal g/kg
        conc_cv_pct = 100.0 * float(np.std(c_arr, ddof=1) / np.mean(c_arr))

        # Mode A: Raw uncorrected natural-log attenuation across independent preparations
        x_raw = np.array([r["a_nat_257"] for r in sub])
        y_raw = np.array([r["a_nat_313"] for r in sub])
        sx_r, sx_r_lo, sx_r_hi = sd_ci95(x_raw)
        sy_r, sy_r_lo, sy_r_hi = sd_ci95(y_raw)
        r_raw, r_raw_lo, r_raw_hi = corr_ci95(x_raw, y_raw)
        cov_raw = float(np.cov(x_raw, y_raw, ddof=1)[0, 1])

        # Mode B: Mass-normalized residual natural-log attenuation (eps_a * c_nom * ln10)
        x_nrm = np.array([r["eps_257"] * c_nom * LN10 for r in sub])
        y_nrm = np.array([r["eps_313"] * c_nom * LN10 for r in sub])
        sx_n, sx_n_lo, sx_n_hi = sd_ci95(x_nrm)
        sy_n, sy_n_lo, sy_n_hi = sd_ci95(y_nrm)
        r_nrm, r_nrm_lo, r_nrm_hi = corr_ci95(x_nrm, y_nrm)
        cov_nrm = float(np.cov(x_nrm, y_nrm, ddof=1)[0, 1])
        ci_includes_zero = bool(r_nrm_lo <= 0.0 <= r_nrm_hi)
        if ci_includes_zero:
            mode_b_ci_includes_zero += 1

        # Also check pair (235 nm, 350 nm) for robustness
        x2_r = np.array([r["a_nat_235"] for r in sub])
        y2_r = np.array([r["a_nat_350"] for r in sub])
        x2_n = np.array([r["eps_235"] * c_nom * LN10 for r in sub])
        y2_n = np.array([r["eps_350"] * c_nom * LN10 for r in sub])

        sp54_results[f"nom_{nom}mgkg"] = {
            "n_preps": 6,
            "conc_mean_mg_kg": round(float(c_arr.mean()), 3),
            "conc_sd_mg_kg": round(float(c_arr.std(ddof=1)), 4),
            "conc_cv_pct": round(conc_cv_pct, 3),
            "mean_a_nat_257": round(float(x_raw.mean()), 5),
            "mean_a_nat_313": round(float(y_raw.mean()), 5),
            "expected_sd_ratio_shared_scaling": round(float(y_raw.mean() / x_raw.mean()), 4),
            "mode_a_raw_uncorrected": {
                "sd_257": round(sx_r, 6), "sd_257_ci95": [round(sx_r_lo, 6), round(sx_r_hi, 6)],
                "sd_313": round(sy_r, 6), "sd_313_ci95": [round(sy_r_lo, 6), round(sy_r_hi, 6)],
                "observed_sd_ratio": round(sy_r / sx_r, 4),
                "cov_257_313": round(cov_raw, 8),
                "corr_r": round(r_raw, 4), "corr_r_ci95": [round(r_raw_lo, 4), round(r_raw_hi, 4)],
                "corr_235_350": round(float(np.corrcoef(x2_r, y2_r)[0, 1]), 4),
            },
            "mode_b_mass_normalized": {
                "sd_257": round(sx_n, 6), "sd_257_ci95": [round(sx_n_lo, 6), round(sx_n_hi, 6)],
                "sd_313": round(sy_n, 6), "sd_313_ci95": [round(sy_n_lo, 6), round(sy_n_hi, 6)],
                "observed_sd_ratio": round(sy_n / sx_n, 4),
                "cov_257_313": round(cov_nrm, 8),
                "corr_r": round(r_nrm, 4), "corr_r_ci95": [round(r_nrm_lo, 4), round(r_nrm_hi, 4)],
                "corr_r_ci95_includes_zero": ci_includes_zero,
                "corr_235_350": round(float(np.corrcoef(x2_n, y2_n)[0, 1]), 4),
            },
        }
        print(
            f"{nom:6d} mg | ({x_raw.mean():.4f}, {y_raw.mean():.4f})       | "
            f"({sx_r:.5f}, {sy_r:.5f})      {r_raw:+6.3f} | "
            f"({sx_n:.5f}, {sy_n:.5f})  {r_nrm:+6.3f} [{r_nrm_lo:+.2f}, {r_nrm_hi:+.2f}] | {conc_cv_pct:5.2f}%"
        )
    print(f"Mode B mass-normalized 95% CIs including zero: {mode_b_ci_includes_zero} / 5 levels")

    # 3. Within-preparation repeat-scan noise from NBS SP 260-54 Table 2 (3 cycles at 235 nm only)
    repeat_sds_nat = {}
    for k, vals in SP260_54_TABLE2_CYCLES_AU.items():
        a_nat = np.array(vals) * LN10
        repeat_sds_nat[k] = round(float(np.std(a_nat, ddof=1)), 6)
    pooled_within_scan_sd = math.sqrt(float(np.mean([v ** 2 for v in repeat_sds_nat.values()])))
    print(f"\nWithin-preparation repeat-scan SD (NBS SP 260-54 Table 2, 3 cycles @ 235 nm single-wavelength ref): "
          f"pooled = {pooled_within_scan_sd:.6f} nat-log units (range {min(repeat_sds_nat.values()):.6f} - {max(repeat_sds_nat.values()):.6f})")

    # 4. Visible-Band Multi-Session Drift + Repositioning Analog: NIST SP 260-116 Table 10c (1974-1992, n=19)
    sess_rows = []
    for yr, t440, t465, t546, t590, t635 in SP260_116_TABLE10C:
        sess_rows.append({
            "year": yr,
            "T_440_pct": t440, "T_465_pct": t465, "T_546p1_pct": t546, "T_590_pct": t590, "T_635_pct": t635,
            "a_nat_546p1": round(-math.log(t546 / 100.0), 6),
            "a_nat_635": round(-math.log(t635 / 100.0), 6),
        })
    with (OUT_DIR / "session_table_sp260_116_10c.csv").open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(sess_rows[0].keys()))
        w.writeheader()
        w.writerows(sess_rows)

    a546 = np.array([r["a_nat_546p1"] for r in sess_rows])
    a635 = np.array([r["a_nat_635"] for r in sess_rows])
    s546, s546_lo, s546_hi = sd_ci95(a546)
    s635, s635_lo, s635_hi = sd_ci95(a635)
    r_vis, r_vis_lo, r_vis_hi = corr_ci95(a546, a635)
    # Year-to-year first differences (descriptive point estimates only; adjacent differences overlap
    # and share endpoints, so an i.i.d. Fisher-z CI is omitted).
    d546 = np.diff(a546) / math.sqrt(2.0)
    d635 = np.diff(a635) / math.sqrt(2.0)
    r_vis_diff = float(np.corrcoef(d546, d635)[0, 1])

    sp116_summary = {
        "n_sessions": 19,
        "years": "1974-1992",
        "mean_a_nat_546p1": round(float(a546.mean()), 5),
        "mean_a_nat_635": round(float(a635.mean()), 5),
        "sd_546p1": round(s546, 6), "sd_546p1_ci95": [round(s546_lo, 6), round(s546_hi, 6)],
        "sd_635": round(s635, 6), "sd_635_ci95": [round(s635_lo, 6), round(s635_hi, 6)],
        "cov_546_635": round(float(np.cov(a546, a635, ddof=1)[0, 1]), 8),
        "corr_r": round(r_vis, 4), "corr_r_ci95": [round(r_vis_lo, 4), round(r_vis_hi, 4)],
        "corr_r_ci95_note": "i.i.d. Fisher-z interval on longitudinal annual series; serial drift may widen true uncertainty.",
        "n_overlapping_year_diffs": len(d546),
        "detrended_session_sd_546p1": round(float(np.std(d546, ddof=1)), 6),
        "detrended_session_sd_635": round(float(np.std(d635, ddof=1)), 6),
        "detrended_corr_r": round(r_vis_diff, 4),
        "detrended_corr_ci95_note": "Omitted: adjacent year-to-year differences overlap and violate i.i.d. Fisher-z assumptions.",
        "within_session_rescan_sd_table4": 0.00010,  # 0.010% pooled RSD from SP 260-116 Table 4
    }
    print(f"\nNIST SP 260-116 Table 10c Visible Glass Analog (19 annual sessions, SRM 930 30% T, 546.1 nm vs 635 nm):")
    print(f"  Total multi-year SD: 546.1nm={s546:.5f} [{s546_lo:.5f}-{s546_hi:.5f}], 635nm={s635:.5f} [{s635_lo:.5f}-{s635_hi:.5f}], r={r_vis:+.3f} [i.i.d. CI {r_vis_lo:+.3f}, {r_vis_hi:+.3f}]")
    print(f"  Year-to-year jump SD (descriptive, overlapping diffs, CI omitted): 546.1nm={sp116_summary['detrended_session_sd_546p1']:.5f}, 635nm={sp116_summary['detrended_session_sd_635']:.5f}, r={r_vis_diff:+.3f}")

    # 5. Save comprehensive JSON summary
    summary = {
        "study": "mpit_between_preparation_variability",
        "framing": "Published optical-metrology analogs (narrowband UV K2Cr2O7 solutions and visible Schott NG glass) for Core's B2 scenarios; not direct measurements of MPIT broad-LED B2 covariance. Retain r = 0 as a sensitivity case.",
        "context_reference": "MPIT_B2_audit_and_followup_0965766.md (Core B2 nominal a_nat = (0.37467, 0.17000); additive SD benchmarks 0.003 and 0.015)",
        "unit_conversion": "a_nat = -ln(T_sample/T_blank) = ln(10) * A_decadic = 2.302585093 * A_decadic",
        "sp260_54_mode_b_ci95_includes_zero_count": mode_b_ci_includes_zero,
        "sp260_54_independent_preparations": sp54_results,
        "sp260_54_within_prep_repeat_scan_table2": {
            "wavelength_nm": 235,
            "single_wavelength_reference": True,
            "per_position_sd_nat": repeat_sds_nat,
            "pooled_within_scan_sd_nat": round(pooled_within_scan_sd, 6),
        },
        "sp260_116_visible_multisession_table10c": sp116_summary,
    }
    (OUT_DIR / "prep_variability_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")

    # 6. Build 2-panel comparison figure
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.8, 5.5), dpi=180, gridspec_kw={"width_ratios": [1.38, 1.0]})

    # Panel A: Natural-log attenuation SD across published analog regimes vs Core's 0.003 and 0.015 lines.
    # Show single-value repeatability references (SP260-116 T4 pooled RSD and SP260-54 T2 235 nm) ONCE as
    # single centered bars rather than duplicating them across paired-band bars.
    cats = [
        "Within-Scan\n(SP260-116 T4)",
        "Within-Scan\n(SP260-54 T2)",
        "Mass-Norm Prep\n(20 mg/kg)",
        "Mass-Norm Prep\n(40 mg/kg)",
        "Multi-Session\n(546.1/635 nm)",
        "Raw Nominal Prep\n(20 mg/kg)",
        "Raw Nominal Prep\n(40 mg/kg)",
        "Raw Nominal Prep\n(80 mg/kg)",
    ]
    x = np.arange(len(cats))
    w = 0.36

    # Single-value within-scan references at x[0] and x[1]
    ax1.bar(
        [x[0], x[1]],
        [0.00010, pooled_within_scan_sd],
        width=w * 1.15,
        color="#64748b",
        alpha=0.88,
        edgecolor="#334155",
        linewidth=0.7,
        label="Single-Wavelength / Pooled Repeatability Ref.",
        zorder=3,
    )
    ax1.text(x[0], 0.00010 * 1.18, "pooled", ha="center", va="bottom", fontsize=7.0, color="#334155")
    ax1.text(x[1], pooled_within_scan_sd * 1.18, "235 nm\n(1-band)", ha="center", va="bottom", fontsize=7.0, color="#334155")

    # Paired-band categories at x[2:]
    paired_x = x[2:]
    b1_sds = [
        sp54_results["nom_20mgkg"]["mode_b_mass_normalized"]["sd_257"],
        sp54_results["nom_40mgkg"]["mode_b_mass_normalized"]["sd_257"],
        sp116_summary["sd_546p1"],
        sp54_results["nom_20mgkg"]["mode_a_raw_uncorrected"]["sd_257"],
        sp54_results["nom_40mgkg"]["mode_a_raw_uncorrected"]["sd_257"],
        sp54_results["nom_80mgkg"]["mode_a_raw_uncorrected"]["sd_257"],
    ]
    b2_sds = [
        sp54_results["nom_20mgkg"]["mode_b_mass_normalized"]["sd_313"],
        sp54_results["nom_40mgkg"]["mode_b_mass_normalized"]["sd_313"],
        sp116_summary["sd_635"],
        sp54_results["nom_20mgkg"]["mode_a_raw_uncorrected"]["sd_313"],
        sp54_results["nom_40mgkg"]["mode_a_raw_uncorrected"]["sd_313"],
        sp54_results["nom_80mgkg"]["mode_a_raw_uncorrected"]["sd_313"],
    ]
    ax1.bar(paired_x - w / 2, b1_sds, w, label="Stronger Band (257 nm / 546.1 nm)", color="#0284c7", alpha=0.9, zorder=3)
    ax1.bar(paired_x + w / 2, b2_sds, w, label="Weaker Band (313 nm / 635 nm)", color="#059669", alpha=0.88, zorder=3)

    ax1.axhline(0.003, color="#d97706", ls="--", lw=1.3, label="Core Low-SD Benchmark (0.003)", zorder=4)
    ax1.axhline(0.015, color="#dc2626", ls="--", lw=1.3, label="Core High-SD Benchmark (0.015)", zorder=4)
    ax1.set_yscale("log")
    ax1.set_ylim(5e-5, 3.2e-2)
    ax1.set_xticks(x)
    ax1.set_xticklabels(cats, fontsize=7.4, rotation=18, ha="right")
    ax1.set_ylabel("Natural-Log Attenuation SD (log scale)", fontsize=9.2)
    ax1.set_title("A. Published Analog Regimes vs. Core B2 Benchmarks", fontsize=10.0, fontweight="bold", pad=10)
    ax1.legend(loc="upper left", fontsize=7.3, framealpha=0.95)
    ax1.grid(axis="y", which="both", alpha=0.25, zorder=0)

    # Panel B: Paired two-band deviations at 20 mg/kg UV analog (a_nat ~ 0.66, 0.22)
    sub20 = [r for r in spec_rows if r["nominal_conc_mg_kg"] == 20]
    xr = np.array([r["a_nat_257"] for r in sub20]); xr = xr - xr.mean()
    yr = np.array([r["a_nat_313"] for r in sub20]); yr = yr - yr.mean()
    xn = np.array([r["eps_257"] * 0.020 * LN10 for r in sub20]); xn = xn - xn.mean()
    yn = np.array([r["eps_313"] * 0.020 * LN10 for r in sub20]); yn = yn - yn.mean()

    r_raw20 = sp54_results["nom_20mgkg"]["mode_a_raw_uncorrected"]["corr_r"]
    r_nrm20 = sp54_results["nom_20mgkg"]["mode_b_mass_normalized"]["corr_r"]
    ax2.scatter(xr * 1e3, yr * 1e3, s=62, color="#dc2626", marker="o",
                label=f"Raw Nominal Preps (r = {r_raw20:+.3f})", zorder=4)
    ax2.scatter(xn * 1e3, yn * 1e3, s=62, color="#0284c7", marker="s",
                label=f"Mass-Normalized Preps (r = {r_nrm20:+.3f})", zorder=5)
    # Shared-thickness/concentration scaling line (slope = mean(313)/mean(257))
    slope_shared = sp54_results["nom_20mgkg"]["expected_sd_ratio_shared_scaling"]
    xs_line = np.linspace(-5.5, 5.5, 50)
    ax2.plot(xs_line, slope_shared * xs_line, ls="--", color="#0f172a", lw=1.1,
             label=f"Shared-Scaling Slope ({slope_shared:.2f})", zorder=3)
    ax2.axhline(0, color="#94a3b8", lw=0.7)
    ax2.axvline(0, color="#94a3b8", lw=0.7)
    ax2.set_xlabel("Band 1 Deviation: Delta a_nat(257 nm) [x 10^-3]", fontsize=9.0)
    ax2.set_ylabel("Band 2 Deviation: Delta a_nat(313 nm) [x 10^-3]", fontsize=9.0)
    ax2.set_title("B. UV Analog Paired Deviations (6 Preps, 20 mg/kg)", fontsize=10.0, fontweight="bold", pad=10)
    ax2.legend(loc="upper left", fontsize=7.8, framealpha=0.95)
    ax2.grid(alpha=0.3, zorder=0)

    plt.tight_layout()
    plt.savefig(OUT_DIR / "prep_variability_chart.png", dpi=180)
    plt.close(fig)
    print(f"\nSaved all outputs -> {OUT_DIR}")


if __name__ == "__main__":
    main()
