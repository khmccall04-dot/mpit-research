#!/usr/bin/env python3
"""
MPIT Track 2 — Real-Imperfection Stress Test of the 2D Spatial-Search Crossover.

Extends the v0.1.8 unknown-location spatial-search benchmark
(research/spatial-search/DECISION.md, commit 55f87cd) by injecting six real-world
hardware imperfections one-by-one into the borderline regime
(4-pitch diameter Material-A target at 0.37 relative density, with a 4-pitch
0.75-density Material-B distractor at a separate off-grid location) using
Common Random Numbers (CRN) across all conditions to isolate causal effects:

  C0_ideal_baseline           : Idealized v0.1.8 narrowband simultaneous 24-bin baseline
  C1_misreg_0p5bin            : Inter-band detector misregistration (Delta_s = 0.5 bin)
  C2_misreg_1p5bin            : Inter-band detector misregistration (Delta_s = 1.5 bins)
  C3_blur_1p0bin              : Optical / detector PSF blur (sigma = 1.0 bin)
  C4_polychromatic_unfilt_LED : Real digitized WP710A10LZGCK (515nm) + WP710A10SEC/E (630nm)
                                + Vishay BPW34 on OG515/BG40 with 1-pt linear calibration
  C5_traversing_photodiode    : Sequential 24-bin traversing photodiode (same 60-unit budget)
  C6_interband_drift_4pct     : Uncorrelated +/-4% residual flat/source drift between bands

All conditions use:
  - 24 detector bins, 60 uniform views (0..180 deg), 5 sub-rays/bin continuous disks
  - 200 independent calibration blanks + 200 calibration wrong-material (B-only) nulls
  - 120 independent holdout blanks + 120 holdout wrong-material nulls + 72 holdout positives
  - Frozen 99th-percentile control threshold = max(q99(blank_cal), q99(wrong_mat_cal))
  - 1-pitch Gaussian smoothing, whole-field max peak, localization success <= 2.0 pitches
  - Identical NN-FISTA (40 iter, reg=0.04) solver and CRN noise streams per arm

Outputs:
  spatial_search_stress_results.csv
  spatial_search_stress_summary.json
  spatial_search_stress_chart.png
"""

import csv
import json
import time
from pathlib import Path
import numpy as np
from scipy.ndimage import gaussian_filter, gaussian_filter1d, shift as nd_shift
from scipy.sparse import coo_matrix
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent
CURVES_DIR = HERE / "curves"
OUT_DIR = HERE / "results"
OUT_DIR.mkdir(parents=True, exist_ok=True)

# Exact v0.1.8 spatial-search parameters
N = 24
N_VIEWS = 60
THETA_DEG = np.linspace(0.0, 180.0, N_VIEWS, endpoint=False)
MU_NOM = np.array([[0.045, 0.015], [0.020, 0.050]], dtype=np.float64)
SEARCH_RADIUS = 7.0
LOC_RADIUS = 2.0
MIN_SEP = 5.25
GAUSS_SIGMA = 1.0
READ_NOISE_E = 3.0
OPEN_RATE = 500.0  # electrons / time unit / bin

# Borderline target/distractor contrast matching v0.1.8 crossover regime
DENS_A = 0.37
DENS_B = 0.75

# Sample counts (200 cal nulls -> stable 99th-percentile threshold)
N_CAL_NULL = 200
N_HOLD_NULL = 120
N_HOLD_POS = 72

# Elapsed-time allocations (matching design.json 60-unit budget)
T_SAMPLE_1B = 44.528 / N_VIEWS
T_FLAT_1B = 11.132
T_SAMPLE_2B = 20.75 / N_VIEWS   # per band (half of ~41.5 after switching overhead)
T_FLAT_2B = 5.18                # per band


# ---------------------------------------------------------------------------
# 1. Geometry, Forward Model & Solvers (24x24, fast vectorized)
# ---------------------------------------------------------------------------

def build_radon_matrix(n=N, theta_deg=THETA_DEG):
    n_ang = len(theta_deg)
    yy, xx = np.indices((n, n), dtype=np.float64)
    xx = xx - (n - 1) / 2.0
    yy = yy - (n - 1) / 2.0
    in_circle = (xx ** 2 + yy ** 2) <= (n / 2.0 - 0.25) ** 2
    pix_idx = np.flatnonzero(in_circle)
    xf, yf = xx.ravel()[pix_idx], yy.ravel()[pix_idx]

    rows_l, cols_l, vals_l = [], [], []
    for a_idx, ang in enumerate(theta_deg):
        rad = np.deg2rad(ang)
        s_pos = (xf * np.cos(rad) - yf * np.sin(rad)) + (n - 1) / 2.0
        s0 = np.floor(s_pos).astype(np.int64)
        frac = s_pos - s0
        s1 = s0 + 1
        m0 = (s0 >= 0) & (s0 < n)
        if np.any(m0):
            rows_l.append(s0[m0] * n_ang + a_idx)
            cols_l.append(pix_idx[m0])
            vals_l.append(1.0 - frac[m0])
        m1 = (s1 >= 0) & (s1 < n)
        if np.any(m1):
            rows_l.append(s1[m1] * n_ang + a_idx)
            cols_l.append(pix_idx[m1])
            vals_l.append(frac[m1])
    A = coo_matrix((np.concatenate(vals_l), (np.concatenate(rows_l), np.concatenate(cols_l))),
                   shape=(n * n_ang, n * n), dtype=np.float64).tocsr()
    return A, in_circle


def sample_centers(rng, n_specs, has_a=True, has_b=True):
    """Draw off-grid (x, y) centers inside SEARCH_RADIUS with >= MIN_SEP separation."""
    out = []
    for _ in range(n_specs):
        ca = cb = None
        if has_b:
            while True:
                p = rng.uniform(-SEARCH_RADIUS, SEARCH_RADIUS, size=2)
                if np.hypot(p[0], p[1]) <= SEARCH_RADIUS - 2.0:
                    cb = p
                    break
        if has_a:
            while True:
                p = rng.uniform(-SEARCH_RADIUS, SEARCH_RADIUS, size=2)
                if np.hypot(p[0], p[1]) <= SEARCH_RADIUS - 2.0:
                    if cb is None or np.hypot(p[0] - cb[0], p[1] - cb[1]) >= MIN_SEP:
                        ca = p
                        break
        out.append((ca, cb))
    return out


def chord_paths_5subray(center_a, center_b, diam_a=4.0, dens_a=DENS_A, diam_b=4.0, dens_b=DENS_B):
    """Continuous-disk chord lengths across 5 sub-rays per detector bin, plus circular background."""
    sub = np.linspace(-0.4, 0.4, 5)
    s_centers = np.arange(N, dtype=np.float64) - (N - 1) / 2.0
    s_sub = (s_centers[:, None] + sub[None, :]).ravel()  # (N*5,)
    t = np.deg2rad(THETA_DEG)

    bg_r = 10.5
    bg_chord = 2.0 * np.sqrt(np.maximum(0.0, bg_r ** 2 - s_sub[:, None] ** 2))
    out = np.zeros((2, N * 5, N_VIEWS), dtype=np.float64)
    out[0] += 0.08 * bg_chord
    out[1] += 0.08 * bg_chord

    if center_a is not None:
        xa, ya = center_a
        ra = diam_a / 2.0
        dist = s_sub[:, None] - (xa * np.cos(t) - ya * np.sin(t))[None, :]
        out[0] += dens_a * 2.0 * np.sqrt(np.maximum(0.0, ra ** 2 - dist ** 2))
    if center_b is not None:
        xb, yb = center_b
        rb = diam_b / 2.0
        dist = s_sub[:, None] - (xb * np.cos(t) - yb * np.sin(t))[None, :]
        out[1] += dens_b * 2.0 * np.sqrt(np.maximum(0.0, rb ** 2 - dist ** 2))

    # Return sub-ray paths (2, N, 5, N_VIEWS) so Beer-Lambert exponentiation precedes bin averaging
    return out.reshape(2, N, 5, N_VIEWS)


def _grad_reg_24(x):
    g = np.zeros_like(x)
    dx = x[:, :, 1:] - x[:, :, :-1]
    g[:, :, :-1] -= dx
    g[:, :, 1:] += dx
    dy = x[:, 1:, :] - x[:, :-1, :]
    g[:, :-1, :] -= dy
    g[:, 1:, :] += dy
    return g


def precompute_fista_L(A, mu, reg_lambda=0.04):
    AT = A.T.tocsr()
    n_pix = A.shape[1]
    v = np.random.default_rng(77).standard_normal((2, n_pix))
    v /= np.linalg.norm(v)
    for _ in range(18):
        Av = np.vstack([A @ v[0], A @ v[1]])
        Hv = np.vstack([AT @ (mu.T @ (mu @ Av))[0], AT @ (mu.T @ (mu @ Av))[1]])
        if reg_lambda > 0:
            Hv += reg_lambda * _grad_reg_24(v.reshape(2, N, N)).reshape(2, -1)
        L = float(np.linalg.norm(Hv))
        v = Hv / max(L, 1e-12)
    return L * 1.05


def nn_fista_24(att, A, AT, mu, step, reg_lambda=0.04, n_iter=40):
    y = att.reshape(mu.shape[0], -1)
    n_pix = A.shape[1]
    x = np.zeros((2, n_pix), dtype=np.float64)
    z = np.zeros_like(x)
    t = 1.0
    for _ in range(n_iter):
        Az = np.vstack([A @ z[0], A @ z[1]])
        res = (mu @ Az) - y
        gp = mu.T @ res
        grad = np.vstack([AT @ gp[0], AT @ gp[1]])
        if reg_lambda > 0:
            grad += reg_lambda * _grad_reg_24(z.reshape(2, N, N)).reshape(2, -1)
        xn = np.maximum(z - step * grad, 0.0)
        tn = 0.5 * (1.0 + np.sqrt(1.0 + 4.0 * t * t))
        if np.sum((z - xn) * (xn - x)) > 0.0:
            tn = 1.0
            z = xn.copy()
        else:
            z = xn + ((t - 1.0) / tn) * (xn - x)
        x, t = xn, tn
    return x.reshape(2, N, N)


def wilson_ci(k, n, z=1.959963984540054):
    if n == 0:
        return (0.0, 1.0)
    p = k / n
    denom = 1.0 + z * z / n
    center = (p + z * z / (2.0 * n)) / denom
    half = z * np.sqrt((p * (1.0 - p) + z * z / (4.0 * n)) / n) / denom
    return (max(0.0, center - half), min(1.0, center + half))


# ---------------------------------------------------------------------------
# 2. Load Real Digitized LED/BPW34/SCHOTT Curves for Stress C4
# ---------------------------------------------------------------------------

def load_polychromatic_model():
    def lcsv(name, col=1):
        xs, ys = [], []
        with (CURVES_DIR / name).open("r", encoding="utf-8") as f:
            r = csv.reader(l for l in f if not l.startswith("#"))
            next(r)
            for row in r:
                xs.append(float(row[0]))
                ys.append(float(row[col]))
        return np.array(xs), np.array(ys)

    wl_g, sg = lcsv("led_kingbright_WP710A10LZGCK_green_515nm.csv")
    wl_r, sr = lcsv("led_kingbright_WP710A10SEC-E_red_630nm.csv")
    wl_p, rp = lcsv("detector_vishay_BPW34_Si_photodiode.csv", col=2)
    wl_bg, tibg = lcsv("glass_schott_BG40_1mm_internal_transmittance.csv")
    wl_og, tiog = lcsv("glass_schott_OG515_3mm_internal_transmittance.csv")

    wl = np.arange(440.0, 701.0, 2.0)  # 2 nm grid
    R = np.interp(wl, wl_p, rp)
    Wg = np.interp(wl, wl_g, sg) * R
    Wg /= Wg.sum()
    Wr = np.interp(wl, wl_r, sr) * R
    Wr /= Wr.sum()

    # Scale physical mm to pitch units (1 pitch ~ 0.12 mm -> comparable per-pitch optical depth)
    mm_per_pitch = 0.12
    mu_og = (-np.log(np.clip(np.interp(wl, wl_og, tiog), 1e-8, 1.0)) / 3.0) * mm_per_pitch
    mu_bg = (-np.log(np.clip(np.interp(wl, wl_bg, tibg), 1e-8, 1.0)) / 1.0) * mm_per_pitch

    def fwd_t(pA, pB):
        tr = np.exp(-pA[..., None] * mu_og - pB[..., None] * mu_bg)
        return np.stack([np.sum(tr * Wg, axis=-1), np.sum(tr * Wr, axis=-1)], axis=0)

    # 1-point linear calibrated 2x2 matrix at 1.5 mm (= 12.5 pitches) pure coupons
    tA = fwd_t(np.array(12.5), np.array(0.0))
    tB = fwd_t(np.array(0.0), np.array(12.5))
    mu_lin = np.column_stack([-np.log(tA) / 12.5, -np.log(tB) / 12.5])
    return fwd_t, mu_lin


# ---------------------------------------------------------------------------
# 3. Run One Stress Condition (CRN per arm across all conditions)
# ---------------------------------------------------------------------------

def run_condition(name, cfg, A, AT, in_circle, poly_pack, cal_blanks, cal_b_only, hold_blanks, hold_b_only, hold_pos):
    fwd_poly, mu_poly_lin = poly_pack
    use_poly = cfg.get("polychromatic", False)
    mu_recon = mu_poly_lin if use_poly else MU_NOM

    step_1b = 1.0 / precompute_fista_L(A, mu_recon[:1], reg_lambda=0.04)
    step_2b = 1.0 / precompute_fista_L(A, mu_recon, reg_lambda=0.04)

    trav_div = cfg.get("traversing_divisor", 1.0)
    n_open_1b = OPEN_RATE * T_SAMPLE_1B / trav_div
    n_flat_1b = OPEN_RATE * T_FLAT_1B / trav_div
    n_open_2b = OPEN_RATE * T_SAMPLE_2B / trav_div
    n_flat_2b = OPEN_RATE * T_FLAT_2B / trav_div

    misreg = cfg.get("misreg_bins", 0.0)
    blur_sig = cfg.get("blur_sigma", 0.0)
    inter_drift = cfg.get("interband_drift_std", 0.0)

    yy, xx = np.indices((N, N), dtype=np.float64)
    xx = xx - (N - 1) / 2.0
    yy = yy - (N - 1) / 2.0
    search_mask = (xx ** 2 + yy ** 2) <= (SEARCH_RADIUS + 2.0) ** 2

    def sim_and_score_specimen(paths_sub, arm, rng):
        if use_poly:
            trans_sub = fwd_poly(paths_sub[0], paths_sub[1])  # (2, N, 5, V)
        else:
            od_sub = np.einsum("bm,mdsv->bdsv", MU_NOM, paths_sub)
            trans_sub = np.exp(-od_sub)
        trans = trans_sub.mean(axis=2)  # (2, N, V)

        if blur_sig > 0.0:
            for b in range(2):
                trans[b] = gaussian_filter1d(trans[b], sigma=blur_sig, axis=0, mode="nearest")

        if misreg != 0.0:
            trans[1] = nd_shift(trans[1], shift=(misreg, 0.0), order=1, mode="nearest")

        if arm == "band1":
            res_drift = rng.normal(0.0, 0.008, size=(1, 1, 1))
            lam_s = np.maximum(n_open_1b * trans[:1] * (1.0 + res_drift), 1.0)
            lam_f = np.maximum(n_flat_1b * np.ones((1, N, 1)), 1.0)
            cnt_s = rng.poisson(lam_s) + rng.normal(0.0, READ_NOISE_E, size=lam_s.shape)
            cnt_f = rng.poisson(lam_f) + rng.normal(0.0, READ_NOISE_E, size=lam_f.shape)
            ratio = np.clip((cnt_s / n_open_1b) / np.maximum(cnt_f / n_flat_1b, 1e-6), 1e-4, 2.0)
            att = -np.log(ratio)
            rec = nn_fista_24(att, A, AT, mu_recon[:1], step_1b, reg_lambda=0.04, n_iter=40)
        else:
            sig_d = np.hypot(0.008, inter_drift)
            res_drift = rng.normal(0.0, sig_d, size=(2, 1, 1))
            lam_s = np.maximum(n_open_2b * trans * (1.0 + res_drift), 1.0)
            lam_f = np.maximum(n_flat_2b * np.ones((2, N, 1)), 1.0)
            cnt_s = rng.poisson(lam_s) + rng.normal(0.0, READ_NOISE_E, size=lam_s.shape)
            cnt_f = rng.poisson(lam_f) + rng.normal(0.0, READ_NOISE_E, size=lam_f.shape)
            ratio = np.clip((cnt_s / n_open_2b) / np.maximum(cnt_f / n_flat_2b, 1e-6), 1e-4, 2.0)
            att = -np.log(ratio)
            rec = nn_fista_24(att, A, AT, mu_recon, step_2b, reg_lambda=0.04, n_iter=40)

        sm = gaussian_filter(rec[0], sigma=GAUSS_SIGMA)
        sm_masked = np.where(search_mask, sm, -np.inf)
        idx = int(np.argmax(sm_masked))
        ry, rx = divmod(idx, N)
        return float(sm[ry, rx]), np.array([xx[ry, rx], yy[ry, rx]])

    out = {"condition": name, "label": cfg["label"], "description": cfg["desc"]}
    for arm, arm_seed in (("band1", 20260401), ("split50", 20260402)):
        # CRN: identical noise sequence per arm across all conditions
        rng = np.random.default_rng(arm_seed)
        cal_bl_peaks = np.array([sim_and_score_specimen(p, arm, rng)[0] for p in cal_blanks])
        cal_bm_peaks = np.array([sim_and_score_specimen(p, arm, rng)[0] for p in cal_b_only])
        thr_bl = float(np.quantile(cal_bl_peaks, 0.99))
        thr_bm = float(np.quantile(cal_bm_peaks, 0.99))
        thr = max(thr_bl, thr_bm)

        fa_bl = sum(1 for p in hold_blanks if sim_and_score_specimen(p, arm, rng)[0] > thr)
        fa_bm = sum(1 for p in hold_b_only if sim_and_score_specimen(p, arm, rng)[0] > thr)

        det_only = 0
        det_loc = 0
        for p, ca in hold_pos:
            pk, pxy = sim_and_score_specimen(p, arm, rng)
            if pk > thr:
                det_only += 1
                if np.hypot(pxy[0] - ca[0], pxy[1] - ca[1]) <= LOC_RADIUS:
                    det_loc += 1

        ci_loc = wilson_ci(det_loc, N_HOLD_POS)
        ci_bl = wilson_ci(fa_bl, N_HOLD_NULL)
        ci_bm = wilson_ci(fa_bm, N_HOLD_NULL)
        out[arm] = {
            "threshold": round(thr, 5),
            "threshold_driver": "wrong_material" if thr_bm >= thr_bl else "blank",
            "loc_success": det_loc,
            "loc_rate_pct": round(100.0 * det_loc / N_HOLD_POS, 1),
            "loc_ci95_pct": [round(100 * ci_loc[0], 1), round(100 * ci_loc[1], 1)],
            "det_only_pct": round(100.0 * det_only / N_HOLD_POS, 1),
            "fa_blank": fa_bl,
            "fa_blank_pct": round(100.0 * fa_bl / N_HOLD_NULL, 2),
            "fa_blank_ucl_pct": round(100.0 * ci_bl[1], 2),
            "fa_wrong_mat": fa_bm,
            "fa_wrong_mat_pct": round(100.0 * fa_bm / N_HOLD_NULL, 2),
            "fa_wrong_mat_ucl_pct": round(100.0 * ci_bm[1], 2),
        }
    out["split_minus_band1_loc_pp"] = round(out["split50"]["loc_rate_pct"] - out["band1"]["loc_rate_pct"], 1)
    return out


def main():
    t0 = time.perf_counter()
    print(f"=== MPIT 2D Spatial-Search Real-Imperfection Stress Test (4-pitch, {DENS_A:.2f} A vs {DENS_B:.2f} B, CRN) ===")
    A, in_circle = build_radon_matrix()
    AT = A.T.tocsr()
    poly_pack = load_polychromatic_model()

    # Shared specimen geometries across all conditions
    g_rng = np.random.default_rng(20261201)
    cal_blanks = [chord_paths_5subray(None, None) for _ in range(N_CAL_NULL)]
    cal_b_only = [chord_paths_5subray(None, cb) for _, cb in sample_centers(g_rng, N_CAL_NULL, False, True)]
    hold_blanks = [chord_paths_5subray(None, None) for _ in range(N_HOLD_NULL)]
    hold_b_only = [chord_paths_5subray(None, cb) for _, cb in sample_centers(g_rng, N_HOLD_NULL, False, True)]
    hold_pos = [(chord_paths_5subray(ca, cb, 4.0, DENS_A, 4.0, DENS_B), ca)
                for ca, cb in sample_centers(g_rng, N_HOLD_POS, True, True)]

    conditions = [
        ("C0_ideal_baseline", {
            "label": "C0: Ideal\nBaseline",
            "desc": "Idealized v0.1.8 baseline (narrowband, 24-bin simultaneous)",
        }),
        ("C1_misreg_0p5bin", {
            "label": "C1: Misreg.\n(0.5 bin)",
            "desc": "Inter-band spatial misregistration (0.5 bin)",
            "misreg_bins": 0.5,
        }),
        ("C2_misreg_1p5bin", {
            "label": "C2: Misreg.\n(1.5 bins)",
            "desc": "Inter-band spatial misregistration (1.5 bins)",
            "misreg_bins": 1.5,
        }),
        ("C3_blur_1p0bin", {
            "label": "C3: PSF Blur\n(sigma=1.0)",
            "desc": "Optical/detector PSF blur (sigma = 1.0 bin)",
            "blur_sigma": 1.0,
        }),
        ("C4_polychromatic_unfilt_LED", {
            "label": "C4: Unfiltered\nLEDs (1-pt)",
            "desc": "Unfiltered WP710A10LZGCK/SEC-E + BPW34 on OG515/BG40 (1-pt cal)",
            "polychromatic": True,
        }),
        ("C5_traversing_photodiode", {
            "label": "C5: Traversing\nPhotodiode",
            "desc": "Sequential 24-bin traversing photodiode (same 60-unit budget)",
            "traversing_divisor": 28.8,
        }),
        ("C6_interband_drift_4pct", {
            "label": "C6: Inter-Band\nDrift (+/-4%)",
            "desc": "Uncorrelated +/-4% residual flat/source drift between bands",
            "interband_drift_std": 0.04,
        }),
    ]

    results = []
    print(f"\n{'Condition':28s} | {'B1 Loc%':>8s} {'50/50 Loc%':>10s} {'Delta':>7s} | {'B1 FA(bl/B)':>11s} {'50/50 FA(bl/B)':>14s} | {'50/50 Thr Driver'}")
    print("-" * 105)
    for cname, cfg in conditions:
        res = run_condition(cname, cfg, A, AT, in_circle, poly_pack, cal_blanks, cal_b_only, hold_blanks, hold_b_only, hold_pos)
        results.append(res)
        b1, sp = res["band1"], res["split50"]
        print(f"{cname:28s} | {b1['loc_rate_pct']:7.1f}% {sp['loc_rate_pct']:9.1f}% {res['split_minus_band1_loc_pp']:+6.1f} | "
              f"{b1['fa_blank_pct']:4.1f}/{b1['fa_wrong_mat_pct']:4.1f}%   {sp['fa_blank_pct']:4.1f}/{sp['fa_wrong_mat_pct']:4.1f}%     | {sp['threshold_driver']}")

    # Save CSV
    csv_path = OUT_DIR / "spatial_search_stress_results.csv"
    with csv_path.open("w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["condition", "description", "b1_loc_pct", "b1_ci95_lo", "b1_ci95_hi",
                    "split50_loc_pct", "split50_ci95_lo", "split50_ci95_hi", "split_minus_b1_pp",
                    "b1_fa_blank_pct", "b1_fa_wrong_pct", "split50_fa_blank_pct", "split50_fa_wrong_pct",
                    "split50_threshold_driver"])
        for r in results:
            w.writerow([
                r["condition"], r["description"],
                r["band1"]["loc_rate_pct"], r["band1"]["loc_ci95_pct"][0], r["band1"]["loc_ci95_pct"][1],
                r["split50"]["loc_rate_pct"], r["split50"]["loc_ci95_pct"][0], r["split50"]["loc_ci95_pct"][1],
                r["split_minus_band1_loc_pp"],
                r["band1"]["fa_blank_pct"], r["band1"]["fa_wrong_mat_pct"],
                r["split50"]["fa_blank_pct"], r["split50"]["fa_wrong_mat_pct"],
                r["split50"]["threshold_driver"],
            ])

    # Save JSON
    json_path = OUT_DIR / "spatial_search_stress_summary.json"
    json_path.write_text(json.dumps({
        "dens_a": DENS_A,
        "dens_b": DENS_B,
        "n_cal_null": N_CAL_NULL,
        "n_hold_null": N_HOLD_NULL,
        "n_hold_pos": N_HOLD_POS,
        "crn_enabled": True,
        "elapsed_s": round(time.perf_counter() - t0, 2),
        "results": results,
    }, indent=2), encoding="utf-8")

    # Save comparison bar chart with Wilson 95% error bars and delta callouts
    labels = [r["label"] for r in results]
    x = np.arange(len(results))
    w_bar = 0.36
    fig, ax = plt.subplots(figsize=(11.4, 5.4), dpi=180)
    b1_vals = [r["band1"]["loc_rate_pct"] for r in results]
    sp_vals = [r["split50"]["loc_rate_pct"] for r in results]
    b1_err = [
        [r["band1"]["loc_rate_pct"] - r["band1"]["loc_ci95_pct"][0] for r in results],
        [r["band1"]["loc_ci95_pct"][1] - r["band1"]["loc_rate_pct"] for r in results],
    ]
    sp_err = [
        [r["split50"]["loc_rate_pct"] - r["split50"]["loc_ci95_pct"][0] for r in results],
        [r["split50"]["loc_ci95_pct"][1] - r["split50"]["loc_rate_pct"] for r in results],
    ]

    ax.bar(x - w_bar / 2, b1_vals, w_bar, yerr=b1_err, capsize=3,
           error_kw={"elinewidth": 1.0, "ecolor": "#334155"},
           label="Band 1 Only (NN-FISTA)", color="#64748b", alpha=0.92)
    ax.bar(x + w_bar / 2, sp_vals, w_bar, yerr=sp_err, capsize=3,
           error_kw={"elinewidth": 1.0, "ecolor": "#075985"},
           label="50/50 Two-Band Split (NN-FISTA)", color="#0284c7", alpha=0.95)
    ax.axhline(80.0, color="#0f172a", ls="--", lw=1.0, alpha=0.75, label="80% Decision Floor")

    for i, r in enumerate(results):
        v1, v2 = b1_vals[i], sp_vals[i]
        top1 = r["band1"]["loc_ci95_pct"][1]
        top2 = r["split50"]["loc_ci95_pct"][1]
        ax.text(i - w_bar / 2, min(top1 + 1.8, 106.0), f"{v1:.1f}%", ha="center", va="bottom", fontsize=7.5, color="#334155")
        ax.text(i + w_bar / 2, min(top2 + 1.8, 106.0), f"{v2:.1f}%", ha="center", va="bottom", fontsize=7.5, fontweight="bold", color="#0369a1")
        delta = r["split_minus_band1_loc_pp"]
        d_col = "#15803d" if delta > 2.0 else ("#b91c1c" if delta < -2.0 else "#475569")
        y_badge = min(max(top1, top2) + 8.5, 114.0)
        ax.text(i, y_badge, f"{delta:+.1f} pp", ha="center", va="bottom", fontsize=8.0, fontweight="bold",
                color=d_col, bbox={"boxstyle": "round,pad=0.2", "facecolor": "#f8fafc", "edgecolor": d_col, "lw": 0.8})

    ax.set_xticks(x)
    ax.set_xticklabels(labels, fontsize=8.5)
    ax.set_ylabel("Correct Localization Rate (%, +/- 95% Wilson CI)", fontsize=9.5)
    ax.set_ylim(0, 125)
    ax.set_yticks([0, 20, 40, 60, 80, 100])
    ax.set_title(
        f"MPIT 2D Spatial-Search Crossover Stress Test (4-Pitch Target: {DENS_A:.2f} A vs {DENS_B:.2f} B, CRN, 60 Time Units)",
        fontsize=10.5, fontweight="bold", pad=10,
    )
    ax.legend(loc="upper right", fontsize=8.5, framealpha=0.95)
    ax.grid(axis="y", alpha=0.3)
    plt.tight_layout()
    plt.savefig(OUT_DIR / "spatial_search_stress_chart.png", dpi=180)
    plt.close(fig)
    print(f"\nCompleted in {time.perf_counter()-t0:.1f}s -> {OUT_DIR}")


if __name__ == "__main__":
    main()
