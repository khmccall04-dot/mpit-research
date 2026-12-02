#!/usr/bin/env python3
"""
Standalone Multi-Session MPIT B2 Preparation-Variability Intake & Variance-Components Analyzer.

Reads a flat benchtop CSV of fresh, independently prepared B2 specimens measured across
multiple sessions (with paired-band repeat reads and optional fixed check filter),
decomposes bivariate natural-log attenuation covariance into:
  a_{s,p,r} = mu + u_s (session) + v_{s,p} (between-prep) + eps_{s,p,r} (within-prep repeat)
and outputs a JSON summary aligned with Core's B2 audit (commit 0965766).

Usage:
  python3 ingest_b2_pilot.py --csv path/to/b2_pilot.csv --out summary.json
  python3 ingest_b2_pilot.py --self-test
"""

import argparse
import csv
import json
import math
from collections import defaultdict
from pathlib import Path
import numpy as np


CORE_B2_NOMINAL = (0.37467, 0.17000)
CORE_B2_SHARED_RATIO = CORE_B2_NOMINAL[1] / CORE_B2_NOMINAL[0]  # 0.453733


def compute_a_nat(sample, b_before, b_after, estimator="interpolated", before_weight=0.5):
    """Convert raw sample & bookend blank readings to natural-log attenuation.

    For interpolated bookends, before_weight = (t_after - t_sample) / (t_after - t_before)
    (0.5 for symmetric bookends; e.g., 0.75 when sample sits 0.5 s after before-blank
    and 1.5 s before after-blank). Pooled uses the unweighted mean of the two blanks.
    """
    if sample <= 0 or b_before <= 0 or b_after <= 0:
        return math.nan
    if estimator == "interpolated":
        blank = before_weight * b_before + (1.0 - before_weight) * b_after
    elif estimator == "pooled":
        blank = 0.5 * (b_before + b_after)
    else:
        raise ValueError(f"Unknown estimator: {estimator}")
    return -math.log(sample / blank)


def _safe_corr(cov2):
    v0, v1 = float(cov2[0, 0]), float(cov2[1, 1])
    if v0 <= 0.0 or v1 <= 0.0:
        return None
    r = float(cov2[0, 1] / math.sqrt(v0 * v1))
    return max(-1.0, min(1.0, r))


def _psd_project(mat):
    """Clip tiny negative eigenvalues from method-of-moments subtraction."""
    sym = 0.5 * (mat + mat.T)
    vals, vecs = np.linalg.eigh(sym)
    vals = np.maximum(vals, 0.0)
    return (vecs * vals) @ vecs.T


def bivariate_nested_manova(records):
    """
    Balanced or unbalanced bivariate nested random-effects (MANOVA MoM) decomposition:
      a_{s,p,r} = mu + u_s + v_{s,p} + eps_{s,p,r}
    records: list of dicts with keys 'session_id', 'prep_id', 'a_g', 'a_r'.
    Returns dict with raw & PSD-projected 2x2 covariance matrices and derived metrics.
    """
    by_sp = defaultdict(list)
    by_s = defaultdict(list)
    all_vecs = []
    for rec in records:
        v = np.array([rec["a_g"], rec["a_r"]], dtype=float)
        by_sp[(rec["session_id"], rec["prep_id"])].append(v)
        by_s[rec["session_id"]].append((rec["prep_id"], v))
        all_vecs.append(v)

    N = len(all_vecs)
    sessions = sorted(by_s.keys())
    S = len(sessions)
    prep_keys = sorted(by_sp.keys())
    P_tot = len(prep_keys)
    if S < 2 or P_tot <= S or N <= P_tot:
        raise ValueError(
            f"Need >=2 sessions, >=2 preps in at least one session, and >=2 repeats "
            f"(got S={S}, P_tot={P_tot}, N={N})."
        )

    grand_mean = np.mean(all_vecs, axis=0)

    # Means per (session, prep) and per session
    sp_means = {k: np.mean(vs, axis=0) for k, vs in by_sp.items()}
    sp_counts = {k: len(vs) for k, vs in by_sp.items()}

    s_means = {}
    s_counts = {}
    s_preps = defaultdict(list)
    for s, p in prep_keys:
        s_preps[s].append(p)
    for s in sessions:
        vs = [v for _, v in by_s[s]]
        s_means[s] = np.mean(vs, axis=0)
        s_counts[s] = len(vs)

    # Sums of squares and cross-products (2x2)
    SS_rep = np.zeros((2, 2))
    for k, vs in by_sp.items():
        m = sp_means[k]
        for v in vs:
            d = v - m
            SS_rep += np.outer(d, d)

    SS_prep = np.zeros((2, 2))
    for s in sessions:
        ms = s_means[s]
        for p in s_preps[s]:
            n_sp = sp_counts[(s, p)]
            d = sp_means[(s, p)] - ms
            SS_prep += n_sp * np.outer(d, d)

    SS_sess = np.zeros((2, 2))
    for s in sessions:
        d = s_means[s] - grand_mean
        SS_sess += s_counts[s] * np.outer(d, d)

    df_rep = N - P_tot
    df_prep = P_tot - S
    df_sess = S - 1

    MS_rep = SS_rep / df_rep
    MS_prep = SS_prep / df_prep
    MS_sess = SS_sess / df_sess

    # Satterthwaite / Searle unbalanced MoM coefficients (exact for balanced designs)
    k1 = (N - sum(sum(sp_counts[(s, p)] ** 2 for p in s_preps[s]) / s_counts[s] for s in sessions)) / df_prep
    k2 = (
        sum(sum(sp_counts[(s, p)] ** 2 for p in s_preps[s]) / s_counts[s] for s in sessions)
        - sum(n_sp ** 2 for n_sp in sp_counts.values()) / N
    ) / df_sess
    k3 = (N - sum(n_s ** 2 for n_s in s_counts.values()) / N) / df_sess

    Sigma_rep_raw = MS_rep
    Sigma_prep_raw = (MS_prep - MS_rep) / k1
    Sigma_sess_raw = (MS_sess - MS_rep - k2 * Sigma_prep_raw) / k3

    Sigma_rep = _psd_project(Sigma_rep_raw)
    Sigma_prep = _psd_project(Sigma_prep_raw)
    Sigma_sess = _psd_project(Sigma_sess_raw)
    Sigma_total = Sigma_sess + Sigma_prep + Sigma_rep

    sd_g = math.sqrt(float(Sigma_total[0, 0]))
    sd_r = math.sqrt(float(Sigma_total[1, 1]))
    sd_prep_g = math.sqrt(float(Sigma_prep[0, 0]))
    sd_prep_r = math.sqrt(float(Sigma_prep[1, 1]))
    sd_sess_g = math.sqrt(float(Sigma_sess[0, 0]))
    sd_sess_r = math.sqrt(float(Sigma_sess[1, 1]))
    sd_rep_g = math.sqrt(float(Sigma_rep[0, 0]))
    sd_rep_r = math.sqrt(float(Sigma_rep[1, 1]))

    denom_g = float(Sigma_sess[0, 0] + Sigma_prep[0, 0])
    denom_r = float(Sigma_sess[1, 1] + Sigma_prep[1, 1])

    return {
        "counts": {"sessions": S, "preps_total": P_tot, "reads_total": N,
                   "df_session": df_sess, "df_prep": df_prep, "df_repeat": df_rep},
        "mean_a_nat": {"green": round(float(grand_mean[0]), 6), "red": round(float(grand_mean[1]), 6)},
        "sd_total": {"green": round(sd_g, 6), "red": round(sd_r, 6)},
        "sd_session": {"green": round(sd_sess_g, 6), "red": round(sd_sess_r, 6)},
        "sd_prep": {"green": round(sd_prep_g, 6), "red": round(sd_prep_r, 6)},
        "sd_repeat": {"green": round(sd_rep_g, 6), "red": round(sd_rep_r, 6)},
        "corr": {
            "total": None if _safe_corr(Sigma_total) is None else round(_safe_corr(Sigma_total), 4),
            "session": None if _safe_corr(Sigma_sess) is None else round(_safe_corr(Sigma_sess), 4),
            "prep": None if _safe_corr(Sigma_prep) is None else round(_safe_corr(Sigma_prep), 4),
            "repeat": None if _safe_corr(Sigma_rep) is None else round(_safe_corr(Sigma_rep), 4),
        },
        "observed_sd_ratio_r_over_g": None if sd_g <= 0 else round(sd_r / sd_g, 4),
        "core_b2_shared_scaling_ratio": round(CORE_B2_SHARED_RATIO, 4),
        "session_variance_share_of_nonrepeat": {
            "green": None if denom_g <= 0 else round(float(Sigma_sess[0, 0] / denom_g), 4),
            "red": None if denom_r <= 0 else round(float(Sigma_sess[1, 1] / denom_r), 4),
            "core_assumed_share": 0.75,
        },
        "cov_matrices": {
            "session": np.round(Sigma_sess, 9).tolist(),
            "prep": np.round(Sigma_prep, 9).tolist(),
            "repeat": np.round(Sigma_rep, 9).tolist(),
            "total": np.round(Sigma_total, 9).tolist(),
        },
    }


def whole_session_bootstrap(records, n_boot=2000, seed=1260300):
    """Resample whole sessions with replacement to respect nested dependence."""
    by_s = defaultdict(list)
    for r in records:
        by_s[r["session_id"]].append(r)
    sessions = sorted(by_s.keys())
    S = len(sessions)
    rng = np.random.default_rng(seed)

    metrics = defaultdict(list)
    for _ in range(n_boot):
        picked = rng.integers(0, S, size=S)
        boot_recs = []
        for idx, s_idx in enumerate(picked):
            s_id = sessions[s_idx]
            new_s = f"boot_{idx}"
            for r in by_s[s_id]:
                rec = dict(r)
                rec["session_id"] = new_s
                boot_recs.append(rec)
        try:
            res = bivariate_nested_manova(boot_recs)
        except ValueError:
            continue
        metrics["sd_total_g"].append(res["sd_total"]["green"])
        metrics["sd_total_r"].append(res["sd_total"]["red"])
        if res["corr"]["total"] is not None:
            metrics["corr_total"].append(res["corr"]["total"])
        if res["corr"]["prep"] is not None:
            metrics["corr_prep"].append(res["corr"]["prep"])
        if res["observed_sd_ratio_r_over_g"] is not None:
            metrics["sd_ratio_r_over_g"].append(res["observed_sd_ratio_r_over_g"])
        if res["session_variance_share_of_nonrepeat"]["green"] is not None:
            metrics["sess_share_g"].append(res["session_variance_share_of_nonrepeat"]["green"])

    ci = {}
    for k, vals in metrics.items():
        if len(vals) >= 20:
            lo, hi = np.percentile(vals, [2.5, 97.5])
            ci[k] = [round(float(lo), 5), round(float(hi), 5)]
    return ci


def load_csv_records(csv_path, estimator="interpolated", before_weight=0.5):
    b2_raw, b2_norm, check_rows = [], [], []
    blank_drifts_g, blank_drifts_r = [], []
    with Path(csv_path).open("r", encoding="utf-8") as f:
        for row in csv.DictReader(f):
            role = row["specimen_role"].strip().lower()
            bb_g, s_g, ba_g = float(row["blank_before_g"]), float(row["sample_g"]), float(row["blank_after_g"])
            bb_r, s_r, ba_r = float(row["blank_before_r"]), float(row["sample_r"]), float(row["blank_after_r"])
            a_g = compute_a_nat(s_g, bb_g, ba_g, estimator=estimator, before_weight=before_weight)
            a_r = compute_a_nat(s_r, bb_r, ba_r, estimator=estimator, before_weight=before_weight)
            blank_drifts_g.append(abs(math.log(ba_g / bb_g)))
            blank_drifts_r.append(abs(math.log(ba_r / bb_r)))
            rec = {
                "session_id": row["session_id"].strip(),
                "prep_id": row["prep_id"].strip(),
                "repeat_id": row["repeat_id"].strip(),
                "a_g": a_g,
                "a_r": a_r,
            }
            if role == "b2":
                b2_raw.append(rec)
                m_str = row.get("mass_or_thick_val", "").strip()
                if m_str:
                    rec_m = dict(rec)
                    rec_m["mass_or_thick_val"] = float(m_str)
                    b2_norm.append(rec_m)
            elif role in ("check_filter", "check", "reference"):
                check_rows.append(rec)

    # Mode B: normalize B2 attenuations to mean logged mass/thickness if available for all B2 rows
    b2_mass_normalized = []
    if len(b2_norm) == len(b2_raw) and len(b2_norm) > 0:
        mean_m = float(np.mean([r["mass_or_thick_val"] for r in b2_norm]))
        for r in b2_norm:
            scale = mean_m / r["mass_or_thick_val"]
            b2_mass_normalized.append({
                "session_id": r["session_id"],
                "prep_id": r["prep_id"],
                "repeat_id": r["repeat_id"],
                "a_g": r["a_g"] * scale,
                "a_r": r["a_r"] * scale,
            })

    qc = {
        "n_rows_total": len(blank_drifts_g),
        "max_abs_blank_log_drift_g": round(max(blank_drifts_g), 6) if blank_drifts_g else None,
        "max_abs_blank_log_drift_r": round(max(blank_drifts_r), 6) if blank_drifts_r else None,
    }
    return b2_raw, b2_mass_normalized, check_rows, qc


def run_self_test():
    """Verify unbiased recovery on synthetic S=8, P=3, R=3 shared-scaling B2 data."""
    rng = np.random.default_rng(42)
    S, P, R = 8, 3, 3
    # Ground-truth Core-like high-SD shared-scaling scenario: SD_g=0.015, SD_r=0.00681, r=0.95, 75/25 split
    sd_g, sd_r, r_true = 0.015, 0.00681, 0.95
    cov_tot_nonrep = np.array([[sd_g ** 2, r_true * sd_g * sd_r],
                               [r_true * sd_g * sd_r, sd_r ** 2]])
    cov_sess = 0.75 * cov_tot_nonrep
    cov_prep = 0.25 * cov_tot_nonrep
    cov_rep = np.diag([0.0005 ** 2, 0.0005 ** 2])

    # Average over 200 Monte Carlo replications to check unbiasedness of MoM estimator
    est_sess_g, est_prep_g, est_rep_g, est_r_tot = [], [], [], []
    for _ in range(200):
        recs = []
        for s in range(S):
            u = rng.multivariate_normal([0.0, 0.0], cov_sess)
            for p in range(P):
                v = rng.multivariate_normal([0.0, 0.0], cov_prep)
                for r in range(R):
                    e = rng.multivariate_normal([0.0, 0.0], cov_rep)
                    a = np.array(CORE_B2_NOMINAL) + u + v + e
                    recs.append({"session_id": f"S{s}", "prep_id": f"P{p}", "repeat_id": f"R{r}",
                                 "a_g": float(a[0]), "a_r": float(a[1])})
        res = bivariate_nested_manova(recs)
        est_sess_g.append(res["cov_matrices"]["session"][0][0])
        est_prep_g.append(res["cov_matrices"]["prep"][0][0])
        est_rep_g.append(res["cov_matrices"]["repeat"][0][0])
        if res["corr"]["total"] is not None:
            est_r_tot.append(res["corr"]["total"])

    print("=== Self-Test (200 MC runs, S=8 x P=3 x R=3, Core 0.015 shared-scaling truth) ===")
    print(f"  Session var_g: mean={np.mean(est_sess_g):.6e} vs truth={cov_sess[0,0]:.6e}")
    print(f"  Prep    var_g: mean={np.mean(est_prep_g):.6e} vs truth={cov_prep[0,0]:.6e}")
    print(f"  Repeat  var_g: mean={np.mean(est_rep_g):.6e} vs truth={cov_rep[0,0]:.6e}")
    print(f"  Total   corr : mean={np.mean(est_r_tot):.4f} vs truth~{r_true:.4f}")
    assert abs(math.sqrt(np.mean(est_sess_g)) - math.sqrt(cov_sess[0, 0])) / math.sqrt(cov_sess[0, 0]) < 0.08
    assert abs(math.sqrt(np.mean(est_prep_g)) - math.sqrt(cov_prep[0, 0])) / math.sqrt(cov_prep[0, 0]) < 0.08
    assert abs(math.sqrt(np.mean(est_rep_g)) - math.sqrt(cov_rep[0, 0])) / math.sqrt(cov_rep[0, 0]) < 0.05
    print("Self-test PASSED!")


def main():
    ap = argparse.ArgumentParser(description="Analyze multi-session MPIT B2 preparation-variability CSV.")
    ap.add_argument("--csv", type=str, help="Path to multi-session B2 intake CSV.")
    ap.add_argument("--out", type=str, default=None, help="Optional output JSON path.")
    ap.add_argument("--estimator", choices=["interpolated", "pooled"], default="interpolated")
    ap.add_argument("--before-weight", type=float, default=0.5, help="Linear interpolation weight on blank_before (0.5 symmetric; 0.75 for 0.5s/1.5s asymmetric).")
    ap.add_argument("--n-boot", type=int, default=2000)
    ap.add_argument("--self-test", action="store_true", help="Run Monte Carlo recovery self-test.")
    args = ap.parse_args()

    if args.self_test:
        run_self_test()
        return

    if not args.csv:
        ap.error("Provide --csv or --self-test")

    b2_raw, b2_norm, check_rows, qc = load_csv_records(args.csv, estimator=args.estimator, before_weight=args.before_weight)
    out = {
        "input_csv": str(args.csv),
        "estimator": args.estimator,
        "qc": qc,
        "mode_a_raw_b2": bivariate_nested_manova(b2_raw),
        "mode_a_bootstrap_ci95": whole_session_bootstrap(b2_raw, n_boot=args.n_boot),
    }
    if b2_norm:
        out["mode_b_mass_normalized_b2"] = bivariate_nested_manova(b2_norm)
        out["mode_b_bootstrap_ci95"] = whole_session_bootstrap(b2_norm, n_boot=args.n_boot)
    if check_rows:
        # Check-filter session-to-session drift anchor (one physical filter across sessions)
        by_s = defaultdict(list)
        for r in check_rows:
            by_s[r["session_id"]].append([r["a_g"], r["a_r"]])
        s_means = np.array([np.mean(v, axis=0) for v in by_s.values()])
        out["check_filter_multisession_anchor"] = {
            "n_sessions": len(by_s),
            "sd_green": round(float(np.std(s_means[:, 0], ddof=1)), 6) if len(s_means) > 1 else None,
            "sd_red": round(float(np.std(s_means[:, 1], ddof=1)), 6) if len(s_means) > 1 else None,
            "corr_r": round(float(np.corrcoef(s_means[:, 0], s_means[:, 1])[0, 1]), 4) if len(s_means) > 2 else None,
        }

    text = json.dumps(out, indent=2)
    if args.out:
        Path(args.out).write_text(text, encoding="utf-8")
    else:
        print(text)


if __name__ == "__main__":
    main()