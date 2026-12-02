#!/usr/bin/env python3
"""
MPIT Independent Measurement Study — Between-Preparation Two-Band Transmission Variability
(Revised per Review audit of 05cb418).

Revisions applied:
  1. Narrowed B2 covariance claim: raw UV correlations support shared concentration variation;
     after mass normalization (Mode B), 3 of 5 CIs include zero; r = 0 is retained as a
     sensitivity case and projected B2 SDs are labeled as scenarios pending rig measurements.
  2. Glass-filter inference (NIST SP 260-116 Table 10c, 546.1/635 nm visible-band analog):
     r = +0.891 is reported strictly as a descriptive correlation of successive annual
     differences (naive i.i.d. Fisher-z CI omitted because adjacent differences share a year).
  3. Repeatability chart fixed: 235 nm within-scan repeatability (Table 2) and Table 4
     rescan floor are each plotted ONCE as single-wavelength references rather than duplicated
     across two bands.
  4. Missing-measurement design updated: fresh preparations across multiple sessions with
     repeat reads within each session to separately identify session drift, preparation
     covariance, and repeat-read noise.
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
LN10 = math.log(10.0)

SP260_54_TABLE3 = [
    (20, 1, 20.346, 12.254, 14.249, 4.801, 10.668),
    (20, 2, 20.112, 12.244, 14.252, 4.796, 10.667),
    (20, 3, 20.269, 12.264, 14.268, 4.802, 10.676),
    (20, 4, 20.112, 12.279, 14.278, 4.811, 10.681),
    (20, 5, 20.136, 12.264, 14.264, 4.806, 10.674),
    (20, 6, 20.107, 12.273, 14.267, 4.805, 10.676),
    (40, 1, 40.612, 12.295, 14.314, 4.807, 10.674),
    (40, 2, 40.292, 12.302, 14.320, 4.816, 10.685),
    (40, 3, 40.300, 12.303, 14.323, 4.815, 10.684),
    (40, 4, 40.333, 12.301, 14.311, 4.815, 10.682),
    (40, 5, 40.288, 12.304, 14.320, 4.815, 10.685),
    (40, 6, 40.354, 12.307, 14.315, 4.814, 10.677),
    (60, 1, 60.561, 12.343, 14.368, 4.812, 10.685),
    (60, 2, 60.458, 12.342, 14.370, 4.816, 10.690),
    (60, 3, 60.426, 12.348, 14.379, 4.817, 10.690),
    (60, 4, 60.334, 12.345, 14.372, 4.816, 10.688),
    (60, 5, 60.338, 12.349, 14.375, 4.815, 10.690),
    (60, 6, 60.385, 12.351, 14.368, 4.816, 10.687),
    (80, 1, 80.534, 12.390, 14.439, 4.820, 10.702),
    (80, 2, 81.119, 12.392, 14.450, 4.824, 10.706),
    (80, 3, 80.528, 12.397, 14.450, 4.823, 10.705),
    (80, 4, 80.999, 12.396, 14.459, 4.824, 10.708),
    (80, 5, 80.442, 12.392, 14.448, 4.821, 10.704),
    (80, 6, 80.383, 12.394, 14.442, 4.821, 10.701),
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

SP260_54_TABLE2_CYCLES_AU = {
    "pos2_blank":    [0.0509, 0.0509, 0.0511],
    "pos4_20mgkg":   [0.3005, 0.3006, 0.3004],
    "pos6_40mgkg":   [0.5471, 0.5469, 0.5471],
    "pos8_60mgkg":   [0.7992, 0.7995, 0.7994],
    "pos10_80mgkg":  [1.0491, 1.0488, 1.0492],
    "pos12_100mgkg": [1.3047, 1.3046, 1.3047],
    "pos14_glass":   [0.5592, 0.5593, 0.5591],
}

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


def sd_ci95(x):
    n = len(x)
    s = float(np.std(x, ddof=1))
    df = n - 1
    return s, s * math.sqrt(df / chi2.ppf(0.975, df)), s * math.sqrt(df / chi2.ppf(0.025, df))


def corr_ci95(x, y):
    n = len(x)
    r = float(np.corrcoef(x, y)[0, 1])
    if n <= 3 or abs(r) >= 0.9999999:
        return r, max(-1.0, r), min(1.0, r)
    z = 0.5 * math.log((1.0 + r) / (1.0 - r))
    se = 1.0 / math.sqrt(n - 3)
    return r, math.tanh(z - 1.959964 * se), math.tanh(z + 1.959964 * se)


def verify_transcriptions():
    for nom, (p_c, p_av, p_sd) in SP260_54_PRINTED_CHECKS.items():
        rows = [r for r in SP260_54_TABLE3 if r[0] == nom]
        assert len(rows) == 6
        assert abs(round(float(np.mean([r[2] for r in rows])), 3) - p_c) <= 0.00105
        for j in range(4):
            vals = np.array([r[3 + j] for r in rows])
            assert abs(round(float(vals.mean()), 3) - p_av[j]) <= 0.00105
            assert abs(round(float(vals.std(ddof=1)), 3) - p_sd[j]) <= 0.00105


def main():
    verify_transcriptions()

    spec_rows = []
    for nom, idx, c_mg, e235, e257, e313, e350 in SP260_54_TABLE3:
        c_g = c_mg * 1e-3
        A235, A257, A313, A350 = e235 * c_g, e257 * c_g, e313 * c_g, e350 * c_g
        spec_rows.append({
            "nominal_conc_mg_kg": nom, "prep_id": idx, "weighed_conc_mg_kg": c_mg,
            "eps_235": e235, "eps_257": e257, "eps_313": e313, "eps_350": e350,
            "A_235_AU": round(A235, 6), "A_257_AU": round(A257, 6),
            "A_313_AU": round(A313, 6), "A_350_AU": round(A350, 6),
            "a_nat_235": round(LN10 * A235, 6), "a_nat_257": round(LN10 * A257, 6),
            "a_nat_313": round(LN10 * A313, 6), "a_nat_350": round(LN10 * A350, 6),
        })

    with (OUT_DIR / "specimen_table_sp260_54.csv").open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(spec_rows[0].keys()))
        w.writeheader()
        w.writerows(spec_rows)

    sp54_results = {}
    for nom in (20, 40, 60, 80, 100):
        sub = [r for r in spec_rows if r["nominal_conc_mg_kg"] == nom]
        c_arr = np.array([r["weighed_conc_mg_kg"] for r in sub])
        c_nom = float(nom) * 1e-3
        x_raw = np.array([r["a_nat_257"] for r in sub])
        y_raw = np.array([r["a_nat_313"] for r in sub])
        sx_r, sx_r_lo, sx_r_hi = sd_ci95(x_raw)
        sy_r, sy_r_lo, sy_r_hi = sd_ci95(y_raw)
        r_raw, r_raw_lo, r_raw_hi = corr_ci95(x_raw, y_raw)

        x_nrm = np.array([r["eps_257"] * c_nom * LN10 for r in sub])
        y_nrm = np.array([r["eps_313"] * c_nom * LN10 for r in sub])
        sx_n, sx_n_lo, sx_n_hi = sd_ci95(x_nrm)
        sy_n, sy_n_lo, sy_n_hi = sd_ci95(y_nrm)
        r_nrm, r_nrm_lo, r_nrm_hi = corr_ci95(x_nrm, y_nrm)

        sp54_results[f"nom_{nom}mgkg"] = {
            "n_preps": 6,
            "conc_cv_pct": round(100.0 * float(np.std(c_arr, ddof=1) / np.mean(c_arr)), 3),
            "mean_a_nat_257": round(float(x_raw.mean()), 5),
            "mean_a_nat_313": round(float(y_raw.mean()), 5),
            "expected_sd_ratio_shared_scaling": round(float(y_raw.mean() / x_raw.mean()), 4),
            "mode_a_raw_uncorrected": {
                "sd_257": round(sx_r, 6), "sd_257_ci95": [round(sx_r_lo, 6), round(sx_r_hi, 6)],
                "sd_313": round(sy_r, 6), "sd_313_ci95": [round(sy_r_lo, 6), round(sy_r_hi, 6)],
                "observed_sd_ratio": round(sy_r / sx_r, 4),
                "corr_r": round(r_raw, 4), "corr_r_ci95": [round(r_raw_lo, 4), round(r_raw_hi, 4)],
            },
            "mode_b_mass_normalized": {
                "sd_257": round(sx_n, 6), "sd_257_ci95": [round(sx_n_lo, 6), round(sx_n_hi, 6)],
                "sd_313": round(sy_n, 6), "sd_313_ci95": [round(sy_n_lo, 6), round(sy_n_hi, 6)],
                "observed_sd_ratio": round(sy_n / sx_n, 4),
                "corr_r": round(r_nrm, 4), "corr_r_ci95": [round(r_nrm_lo, 4), round(r_nrm_hi, 4)],
                "ci95_includes_zero": bool(r_nrm_lo <= 0.0 <= r_nrm_hi),
            },
        }

    repeat_sds_nat = {k: round(float(np.std(np.array(v) * LN10, ddof=1)), 6) for k, v in SP260_54_TABLE2_CYCLES_AU.items()}
    pooled_within_scan_sd = math.sqrt(float(np.mean([v ** 2 for v in repeat_sds_nat.values()])))

    sess_rows = []
    for yr, t440, t465, t546, t590, t635 in SP260_116_TABLE10C:
        sess_rows.append({
            "year": yr, "T_440_pct": t440, "T_465_pct": t465, "T_546p1_pct": t546,
            "T_590_pct": t590, "T_635_pct": t635,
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
    r_vis = float(np.corrcoef(a546, a635)[0, 1])
    d546 = np.diff(a546) / math.sqrt(2.0)
    d635 = np.diff(a635) / math.sqrt(2.0)
    r_vis_diff = float(np.corrcoef(d546, d635)[0, 1])

    sp116_summary = {
        "description": "Visible-band analog (546.1 nm vs 635 nm, SRM 930 Set 100 30% T filter, 1974-1992)",
        "n_sessions": 19,
        "sd_546p1": round(s546, 6), "sd_546p1_ci95": [round(s546_lo, 6), round(s546_hi, 6)],
        "sd_635": round(s635, 6), "sd_635_ci95": [round(s635_lo, 6), round(s635_hi, 6)],
        "descriptive_corr_r_levels": round(r_vis, 4),
        "detrended_session_sd_546p1": round(float(np.std(d546, ddof=1)), 6),
        "detrended_session_sd_635": round(float(np.std(d635, ddof=1)), 6),
        "descriptive_corr_r_successive_diffs": round(r_vis_diff, 4),
        "interval_note": "Naive i.i.d. Fisher-z CI omitted for successive differences and annual time series because adjacent differences share a year (lag-1 dependence).",
        "within_session_rescan_sd_table4_single_lambda": 0.00010,
    }

    summary = {
        "study": "mpit_between_preparation_variability_revised",
        "sp260_54_independent_preparations": sp54_results,
        "sp260_54_within_prep_repeat_scan_table2_235nm": {
            "per_position_sd_nat": repeat_sds_nat,
            "pooled_within_scan_sd_nat": round(pooled_within_scan_sd, 6),
        },
        "sp260_116_visible_analog_table10c": sp116_summary,
    }
    (OUT_DIR / "prep_variability_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")

    # Revised 2-panel chart: single-wavelength repeatability references plotted ONCE (distinct neutral bar)
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.8, 5.5), dpi=180, gridspec_kw={"width_ratios": [1.4, 1.0]})

    # Positions 0 & 1: Single-wavelength repeat-scan references (plotted ONCE each)
    # Positions 2..7: Paired-band regimes (two bars each)
    labels = [
        "Rescan Floor\n(SP260-116 T4,\nSingle-λ Ref)",
        "Repeat-Scan\n(235 nm T2,\nSingle-λ Ref)",
        "Mass-Norm Prep\n(20 mg/kg)",
        "Mass-Norm Prep\n(40 mg/kg)",
        "Multi-Session\n(546.1/635 nm\nVisible Analog)",
        "Raw Nominal\nPrep (20 mg/kg)",
        "Raw Nominal\nPrep (40 mg/kg)",
        "Raw Nominal\nPrep (80 mg/kg)",
    ]
    w = 0.36
    # Single-wavelength references plotted once centered on ticks 0 and 1
    ax1.bar([0, 1], [0.00010, pooled_within_scan_sd], width=0.46, color="#64748b", alpha=0.9,
            label="Single-λ Repeatability Reference", zorder=3)

    paired_x = np.arange(2, 8)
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
    ax1.bar(paired_x - w / 2, b1_sds, w, label="Band 1 (257 nm UV / 546.1 nm Vis)", color="#0284c7", alpha=0.9, zorder=3)
    ax1.bar(paired_x + w / 2, b2_sds, w, label="Band 2 (313 nm UV / 635 nm Vis)", color="#059669", alpha=0.88, zorder=3)
    ax1.axhline(0.003, color="#d97706", ls="--", lw=1.3, label="Core Low-SD Scenario (0.003)", zorder=4)
    ax1.axhline(0.015, color="#dc2626", ls="--", lw=1.3, label="Core High-SD Scenario (0.015)", zorder=4)
    ax1.set_yscale("log")
    ax1.set_ylim(5e-5, 3.5e-2)
    ax1.set_xticks(np.arange(len(labels)))
    ax1.set_xticklabels(labels, fontsize=7.5, rotation=16, ha="right")
    ax1.set_ylabel("Natural-Log Attenuation SD (log scale)", fontsize=9.2)
    ax1.set_title("A. Empirical Variability Regimes vs. Core B2 Scenarios", fontsize=10.0, fontweight="bold", pad=10)
    ax1.legend(loc="upper left", fontsize=7.4, framealpha=0.95)
    ax1.grid(axis="y", which="both", alpha=0.25, zorder=0)

    # Panel B: Paired deviations at 20 mg/kg
    sub20 = [r for r in spec_rows if r["nominal_conc_mg_kg"] == 20]
    xr = np.array([r["a_nat_257"] for r in sub20]); xr -= xr.mean()
    yr = np.array([r["a_nat_313"] for r in sub20]); yr -= yr.mean()
    xn = np.array([r["eps_257"] * 0.020 * LN10 for r in sub20]); xn -= xn.mean()
    yn = np.array([r["eps_313"] * 0.020 * LN10 for r in sub20]); yn -= yn.mean()

    r_raw20 = sp54_results["nom_20mgkg"]["mode_a_raw_uncorrected"]["corr_r"]
    r_nrm20 = sp54_results["nom_20mgkg"]["mode_b_mass_normalized"]["corr_r"]
    slope_shared = sp54_results["nom_20mgkg"]["expected_sd_ratio_shared_scaling"]
    ax2.scatter(xr * 1e3, yr * 1e3, s=62, color="#dc2626", marker="o",
                label=f"Raw Nominal Preps (r = {r_raw20:+.3f})", zorder=4)
    ax2.scatter(xn * 1e3, yn * 1e3, s=62, color="#0284c7", marker="s",
                label=f"Mass-Normalized Preps (r = {r_nrm20:+.3f})", zorder=5)
    xs_line = np.linspace(-5.5, 5.5, 50)
    ax2.plot(xs_line, slope_shared * xs_line, ls="--", color="#0f172a", lw=1.1,
             label=f"Shared-Scaling Slope ({slope_shared:.2f})", zorder=3)
    ax2.axhline(0, color="#94a3b8", lw=0.7)
    ax2.axvline(0, color="#94a3b8", lw=0.7)
    ax2.set_xlabel("Band 1 Deviation: Delta a_nat(257 nm) [x 10^-3]", fontsize=9.0)
    ax2.set_ylabel("Band 2 Deviation: Delta a_nat(313 nm) [x 10^-3]", fontsize=9.0)
    ax2.set_title("B. Paired Deviations Across 6 Independent Preps (20 mg/kg)", fontsize=10.0, fontweight="bold", pad=10)
    ax2.legend(loc="upper left", fontsize=8.0, framealpha=0.95)
    ax2.grid(alpha=0.3, zorder=0)

    plt.tight_layout()
    plt.savefig(OUT_DIR / "prep_variability_chart.png", dpi=180)
    plt.close(fig)
    print("Revised preparation variability outputs & chart saved.")


if __name__ == "__main__":
    main()
