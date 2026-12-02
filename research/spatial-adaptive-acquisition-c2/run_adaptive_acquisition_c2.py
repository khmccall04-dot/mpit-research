"""MPIT Spatial — Adaptive Acquisition Optimization Under C2 Physics.

Isolated exploratory branch: `research/spatial-adaptive-acquisition-c2` (off origin/main 90639aa).
Leaves all frozen submissions (`28df565`, `b9fe182`, `55ff603`, `6dbcfc5`, `df6aee9`, `3e3da41`) untouched.

Two equal-elapsed-time (60.0 s) acquisition optimization studies under physically correct
C2 finite-bin subray-wavelength intensity averaging + 0.35-bin PSF + dark-corrected unequal-dwell
count rates (using Core's exact timing constants from `reference_exposure_study.py`):

  - Investigation 1 (Band-Split Allocation):
      Sweep Green/Red sample exposure fraction f_green in {0.20, 0.35, 0.50, 0.65, 0.80}
      at fixed V = 60 views (41.056 s total sample time, 10.264 s flat time).
      Evaluates:
        (a) Faint & moderate target localization (c_target in {0.25, 0.35}, c_wrong = 0.75, n=60)
            with per-split calibration-only 98th-pct cutoffs and wrong-material FA checks.
        (b) Quantitative thickness RMSE via Mixed-2D LUT & NN-FISTA (d=0.75 & d=1.25, n=36).

  - Investigation 2 (View-Count vs. Per-View Integration Trade-Off):
      Sweep V in {15, 24, 36, 60, 90} views under Core's exact 60.0 s overhead ledger:
      overhead(V) = (2*V + 4)*0.02 + V*0.05 + 4*0.05 + V*0.05 = 0.28 + 0.14*V.
      Evaluates:
        (a) Target localization (c_target = 0.30, c_wrong = 0.75, n=60) & wrong-material FA.
        (b) Quantitative thickness RMSE via Mixed-2D LUT & NN-FISTA (d=0.75, n=36) & wall-clock speed.

Reproduce:
    python3 research/spatial-adaptive-acquisition-c2/run_adaptive_acquisition_c2.py
"""

from __future__ import annotations

import csv
import json
import os
from pathlib import Path
import sys
import time

for _k in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_k] = "1"

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.ndimage import gaussian_filter, gaussian_filter1d

REPO_ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO_ROOT))
sys.path.insert(0, str(Path(__file__).resolve().parent))

from iterative_material_reconstruction import parallel_projector, reconstruct_iterative
from physics_core import attenuation_from_counts, finite_bin_polychromatic_transmission

OUT_DIR = Path(__file__).resolve().parent / "results"
CURVE_DIR = Path(__file__).resolve().parent / "curves"
OUT_DIR.mkdir(parents=True, exist_ok=True)

BINS = 24
Y_GRID, X_GRID = np.indices((BINS, BINS)) - BINS // 2
SEARCH_MASK = (X_GRID**2 + Y_GRID**2) <= 7.0**2
AIR_BINS = np.array([0, 23])

# Exact timing ledger constants from reference_exposure_study.py
TOTAL_TIME = 60.0
OPEN_RATE = 500.0
FLAT_FRACTION = 0.20
FRAME_OVERHEAD = 0.02
BAND_SWITCH = 0.05
BLANK_CYCLE = 0.05
ANGLE_MOVE = 0.05

WL_GRID = np.arange(400.0, 751.0, 1.0)
SUB_OFFSETS = np.linspace(-0.45, 0.45, 11)


def split_ledger(views: int, f_green: float = 0.50) -> dict[str, float]:
    """Exact 60.0 s dual-band shared-cadence timing ledger for arbitrary views and band split."""
    overhead = (2 * views + 4) * FRAME_OVERHEAD + views * BAND_SWITCH + 4 * BLANK_CYCLE + views * ANGLE_MOVE
    free = TOTAL_TIME - overhead
    assert free > 0, f"Negative free time for views={views}"
    t_sample_total = (1.0 - FLAT_FRACTION) * free
    t_flat_total = FLAT_FRACTION * free
    t_samp_b0 = (f_green * t_sample_total) / views
    t_samp_b1 = ((1.0 - f_green) * t_sample_total) / views
    # Split flat time proportionally to band split (2 flats per band), capped below saturation (10000)
    t_flat_b0 = (f_green * t_flat_total) / 2.0
    t_flat_b1 = ((1.0 - f_green) * t_flat_total) / 2.0
    return {
        "views": views,
        "f_green": f_green,
        "overhead_s": round(overhead, 4),
        "sample_total_s": round(t_sample_total, 4),
        "flat_total_s": round(t_flat_total, 4),
        "t_samp_b0": t_samp_b0,
        "t_samp_b1": t_samp_b1,
        "t_flat_b0": t_flat_b0,
        "t_flat_b1": t_flat_b1,
    }


def _load_curve(filename: str, col_idx: int = 1):
    xs, ys = [], []
    with open(CURVE_DIR / filename, "r", encoding="utf-8") as f:
        reader = csv.reader(line for line in f if not line.lstrip().startswith("#"))
        next(reader, None)
        for row in reader:
            if len(row) > col_idx:
                xs.append(float(row[0]))
                ys.append(float(row[col_idx]))
    return np.asarray(xs, dtype=float), np.asarray(ys, dtype=float)


def load_optical_system():
    w_g, i_g = _load_curve("led_kingbright_WP710A10LZGCK_green_515nm.csv", 1)
    w_r, i_r = _load_curve("led_kingbright_WP710A10SEC-E_red_630nm.csv", 1)
    w_d, s_d = _load_curve("detector_vishay_BPW34_Si_photodiode.csv", 1)
    w_og, t_og3 = _load_curve("glass_schott_OG515_3mm_internal_transmittance.csv", 1)
    det = np.interp(WL_GRID, w_d, s_d, left=0.0, right=0.0)
    w0 = np.clip(np.interp(WL_GRID, w_g, i_g, left=0.0, right=0.0) * det, 0.0, None)
    w1 = np.clip(np.interp(WL_GRID, w_r, i_r, left=0.0, right=0.0) * det, 0.0, None)
    w0 /= w0.sum()
    w1 /= w1.sum()
    weights = np.vstack([w0, w1])

    t_og = np.clip(np.interp(WL_GRID, w_og, t_og3, left=1e-5, right=1.0), 1e-5, 1.0)
    mu_pair = np.vstack([(-np.log(t_og) / 3.0) * 0.22, np.full_like(WL_GRID, 0.35) * 0.65])
    coeff = np.zeros((2, 2), dtype=float)
    for m in range(2):
        meas = weights @ np.exp(-mu_pair[m] * 0.5)
        coeff[:, m] = -np.log(np.clip(meas, 1e-12, 1.0)) / 0.5

    # Mixed-2D LUT
    p0 = np.linspace(0.0, 16.0, 141)
    p1 = np.linspace(0.0, 16.0, 141)
    P0, P1 = np.meshgrid(p0, p1, indexing="ij")
    pf = np.stack([P0.ravel(), P1.ravel()], axis=0)
    tau = mu_pair[0][:, None] * pf[0][None, :] + mu_pair[1][:, None] * pf[1][None, :]
    att_grid = -np.log(np.clip(weights @ np.exp(-np.clip(tau, 0.0, 50.0)), 1e-12, 1.0))
    lut = (P0.ravel(), P1.ravel(), att_grid.T)
    return weights, mu_pair, coeff, lut


def chord_subrays(center, radius, angles_deg):
    theta = np.deg2rad(angles_deg)
    ray = (np.arange(BINS, dtype=float) - BINS // 2)[:, None]
    proj = center[0] * np.cos(theta) - center[1] * np.sin(theta)
    d = ray[:, :, None] - proj[None, :, None] + SUB_OFFSETS[None, None, :]
    return 2.0 * np.sqrt(np.maximum(radius**2 - d**2, 0.0))


def ellipse_subrays(angles_deg, rx=9.6, ry=9.0, phi_deg=25.0):
    theta = np.deg2rad(angles_deg) - np.deg2rad(phi_deg)
    ray = (np.arange(BINS, dtype=float) - BINS // 2)[:, None]
    d = ray[:, :, None] + SUB_OFFSETS[None, None, :]
    r_eff = np.sqrt((rx * np.cos(theta)) ** 2 + (ry * np.sin(theta)) ** 2)
    return 2.0 * (rx * ry / r_eff[None, :, None]) * np.sqrt(np.maximum(1.0 - (d / r_eff[None, :, None]) ** 2, 0.0))


def apply_psf(trans, sigma=0.35):
    out = np.empty_like(trans)
    for b in range(trans.shape[0]):
        out[b] = gaussian_filter1d(trans[b], sigma=sigma, axis=0, mode="nearest")
    return np.clip(out, 1e-12, 1.0)


def draw_and_estimate_asymmetric(trans: np.ndarray, ledg: dict, rng: np.random.Generator):
    """Draw raw counts with band-specific sample & flat dwells and compute rate-normalized attenuation."""
    n_s0 = OPEN_RATE * ledg["t_samp_b0"]
    n_s1 = OPEN_RATE * ledg["t_samp_b1"]
    n_f0 = OPEN_RATE * ledg["t_flat_b0"]
    n_f1 = OPEN_RATE * ledg["t_flat_b1"]

    s0 = rng.poisson(np.clip(n_s0 * trans[0:1], 1e-6, None)).astype(float)
    s1 = rng.poisson(np.clip(n_s1 * trans[1:2], 1e-6, None)).astype(float)
    f0 = rng.poisson(np.full((1, BINS, 2), n_f0)).mean(axis=-1)
    f1 = rng.poisson(np.full((1, BINS, 2), n_f1)).mean(axis=-1)

    a0, v0 = attenuation_from_counts(s0, f0, ledg["t_samp_b0"], ledg["t_flat_b0"], mode="rate")
    a1, v1 = attenuation_from_counts(s1, f1, ledg["t_samp_b1"], ledg["t_flat_b1"], mode="rate")
    att = np.concatenate([a0, a1], axis=0)
    val = np.concatenate([v0, v1], axis=0)
    for b in range(2):
        att[b] -= float(np.mean(att[b, AIR_BINS, :]))
    return att, val


def solve_lut_fista(att, valid, P_sp, lut, views, penalty=0.04):
    p0_flat, p1_flat, att_table = lut
    a_flat = att.reshape(2, -1).T
    n = a_flat.shape[0]
    out0 = np.empty(n, dtype=float)
    out1 = np.empty(n, dtype=float)
    for i in range(0, n, 256):
        sub = a_flat[i : i + 256]
        idx = np.argmin(np.sum((sub[:, None, :] - att_table[None, :, :]) ** 2, axis=-1), axis=1)
        out0[i : i + 256] = p0_flat[idx]
        out1[i : i + 256] = p1_flat[idx]
    p_est = np.stack([out0, out1], axis=0).reshape(2, BINS, views)
    return reconstruct_iterative(p_est, valid, np.eye(2), P_sp, penalty=penalty, iterations=40)


def observe_peak(image):
    scores = gaussian_filter(image, sigma=1.0, mode="nearest")
    idx = int(np.argmax(np.where(SEARCH_MASK, scores, -np.inf)))
    return float(scores.flat[idx]), int(X_GRID.flat[idx]), int(Y_GRID.flat[idx])


def target_mean_density(image, center, radius=2.0):
    m = ((X_GRID - center[0]) ** 2 + (Y_GRID - center[1]) ** 2) <= radius**2
    return float(image[m].mean()) if np.any(m) else 0.0


# ---------------- Investigation 1: Band-Split Allocation ----------------

def run_inv1_band_split(weights, mu_pair, coeff, lut) -> dict:
    print("Running Investigation 1: Asymmetric Band-Split Allocation (f_green = 0.20..0.80)...")
    views = 60
    angles = np.linspace(0.0, 180.0, views, endpoint=False)
    P_sp = parallel_projector(BINS, angles)
    bg_sub = ellipse_subrays(angles)

    splits = [0.20, 0.35, 0.50, 0.65, 0.80]
    n_cal = 80
    n_det = 60
    n_quant = 36
    rows = []

    for si, fg in enumerate(splits):
        ledg = split_ledger(views, f_green=fg)
        # 1a. Calibration-only 98th-pct cutoff on wrong-material nulls
        rng_cal = np.random.default_rng(np.random.SeedSequence([20262100, 0, si]))
        cal_scores = []
        for _ in range(n_cal):
            ang = rng_cal.uniform(0.0, 2.0 * np.pi)
            rad = 5.5 * np.sqrt(rng_cal.uniform())
            wc = (float(rad * np.cos(ang)), float(rad * np.sin(ang)))
            bg0, bg1 = rng_cal.uniform(0.08, 0.12), rng_cal.uniform(0.08, 0.12)
            ps = np.zeros((2, BINS, views, len(SUB_OFFSETS)))
            ps[0] = bg0 * bg_sub
            ps[1] = bg1 * bg_sub + 0.75 * chord_subrays(wc, 2.0, angles)
            tr = apply_psf(finite_bin_polychromatic_transmission(ps, weights, mu_pair), 0.35)
            att, val = draw_and_estimate_asymmetric(tr, ledg, rng_cal)
            cal_scores.append(observe_peak(reconstruct_iterative(att, val, coeff, P_sp, penalty=0.04, iterations=40)[0])[0])
        thr = float(np.quantile(cal_scores, 0.98))

        # 1b. Detection/Localization at c_target = 0.25 and 0.35 + wrong-material FA
        det_res = {}
        for ci, ct in enumerate((0.25, 0.35)):
            rng = np.random.default_rng(np.random.SeedSequence([20262100, 1, si, ci]))
            hits = 0
            wfa = 0
            for _ in range(n_det):
                def _pt():
                    ang = rng.uniform(0.0, 2.0 * np.pi)
                    rad = 5.5 * np.sqrt(rng.uniform())
                    return (float(rad * np.cos(ang)), float(rad * np.sin(ang)))

                wc = _pt()
                tc = _pt()
                while np.hypot(wc[0] - tc[0], wc[1] - tc[1]) < 5.25:
                    tc = _pt()
                bg0, bg1 = rng.uniform(0.08, 0.12), rng.uniform(0.08, 0.12)
                t_sub = chord_subrays(tc, 2.0, angles)
                w_sub = chord_subrays(wc, 2.0, angles)

                # Target
                ps = np.zeros((2, BINS, views, len(SUB_OFFSETS)))
                ps[0] = bg0 * bg_sub + ct * t_sub
                ps[1] = bg1 * bg_sub + 0.75 * w_sub
                tr = apply_psf(finite_bin_polychromatic_transmission(ps, weights, mu_pair), 0.35)
                att, val = draw_and_estimate_asymmetric(tr, ledg, rng)
                sc, px, py = observe_peak(reconstruct_iterative(att, val, coeff, P_sp, penalty=0.04, iterations=40)[0])
                if sc > thr and np.hypot(px - tc[0], py - tc[1]) <= 1.5:
                    hits += 1

                # Wrong-only null (only needed once at ci == 0)
                if ci == 0:
                    psn = np.zeros((2, BINS, views, len(SUB_OFFSETS)))
                    psn[0] = bg0 * bg_sub
                    psn[1] = bg1 * bg_sub + 0.75 * w_sub
                    trn = apply_psf(finite_bin_polychromatic_transmission(psn, weights, mu_pair), 0.35)
                    attn, valn = draw_and_estimate_asymmetric(trn, ledg, rng)
                    if observe_peak(reconstruct_iterative(attn, valn, coeff, P_sp, penalty=0.04, iterations=40)[0])[0] > thr:
                        wfa += 1
            det_res[f"ct_{ct:.2f}"] = {"loc": f"{hits}/{n_det}", "loc_pct": round(hits / n_det * 100.0, 2)}
            if ci == 0:
                det_res["wrong_fa"] = f"{wfa}/{n_det}"
                det_res["wrong_fa_pct"] = round(wfa / n_det * 100.0, 2)

        # 1c. Quantitative thickness (d=0.75 & d=1.25) with Mixed-2D LUT
        quant_res = {}
        for di, td in enumerate((0.75, 1.25)):
            rng_q = np.random.default_rng(np.random.SeedSequence([20262100, 2, si, di]))
            errs = []
            for _ in range(n_quant):
                def _pt():
                    ang = rng_q.uniform(0.0, 2.0 * np.pi)
                    rad = 5.5 * np.sqrt(rng_q.uniform())
                    return (float(rad * np.cos(ang)), float(rad * np.sin(ang)))

                wc = _pt()
                tc = _pt()
                while np.hypot(wc[0] - tc[0], wc[1] - tc[1]) < 5.25:
                    tc = _pt()
                bg0, bg1 = rng_q.uniform(0.08, 0.12), rng_q.uniform(0.08, 0.12)
                ps = np.zeros((2, BINS, views, len(SUB_OFFSETS)))
                ps[0] = bg0 * bg_sub + td * chord_subrays(tc, 2.0, angles)
                ps[1] = bg1 * bg_sub + 0.75 * chord_subrays(wc, 2.0, angles)
                tr = apply_psf(finite_bin_polychromatic_transmission(ps, weights, mu_pair), 0.35)
                att, val = draw_and_estimate_asymmetric(tr, ledg, rng_q)
                maps = solve_lut_fista(att, val, P_sp, lut, views, penalty=0.04)
                est_d = target_mean_density(maps[0], tc, 2.0) - bg0
                errs.append((est_d - td) / td)
            arr = np.asarray(errs)
            quant_res[f"d_{td:.2f}"] = {
                "lut_rmse_pct": round(float(np.sqrt(np.mean(arr**2)) * 100.0), 2),
                "lut_sd_pct": round(float(np.std(arr, ddof=1) * 100.0), 2),
            }

        rows.append({
            "f_green": fg,
            "threshold": round(thr, 6),
            "photons_green_per_view": round(OPEN_RATE * ledg["t_samp_b0"], 1),
            "photons_red_per_view": round(OPEN_RATE * ledg["t_samp_b1"], 1),
            "detection": det_res,
            "quantitative": quant_res,
        })
    return {"views": views, "splits": rows}


# ---------------- Investigation 2: Angular View-Count Trade-Off ----------------

def run_inv2_view_count(weights, mu_pair, coeff, lut) -> dict:
    print("Running Investigation 2: Angular View-Count vs. Integration Trade-Off (V = 15..90 under 60.0 s ledger)...")
    view_list = [15, 24, 36, 60, 90]
    n_cal = 80
    n_det = 60
    n_quant = 36
    rows = []

    for vi, v in enumerate(view_list):
        ledg = split_ledger(v, f_green=0.50)
        angles = np.linspace(0.0, 180.0, v, endpoint=False)
        P_sp = parallel_projector(BINS, angles)
        bg_sub = ellipse_subrays(angles)

        # Calibration-only 98th-pct cutoff
        rng_cal = np.random.default_rng(np.random.SeedSequence([20262200, 0, vi]))
        cal_scores = []
        for _ in range(n_cal):
            ang = rng_cal.uniform(0.0, 2.0 * np.pi)
            rad = 5.5 * np.sqrt(rng_cal.uniform())
            wc = (float(rad * np.cos(ang)), float(rad * np.sin(ang)))
            bg0, bg1 = rng_cal.uniform(0.08, 0.12), rng_cal.uniform(0.08, 0.12)
            ps = np.zeros((2, BINS, v, len(SUB_OFFSETS)))
            ps[0] = bg0 * bg_sub
            ps[1] = bg1 * bg_sub + 0.75 * chord_subrays(wc, 2.0, angles)
            tr = apply_psf(finite_bin_polychromatic_transmission(ps, weights, mu_pair), 0.35)
            att, val = draw_and_estimate_asymmetric(tr, ledg, rng_cal)
            cal_scores.append(observe_peak(reconstruct_iterative(att, val, coeff, P_sp, penalty=0.04, iterations=40)[0])[0])
        thr = float(np.quantile(cal_scores, 0.98))

        # Detection at c_target = 0.30, c_wrong = 0.75
        rng = np.random.default_rng(np.random.SeedSequence([20262200, 1, vi]))
        hits, wfa = 0, 0
        fista_times = []
        for _ in range(n_det):
            def _pt():
                ang = rng.uniform(0.0, 2.0 * np.pi)
                rad = 5.5 * np.sqrt(rng.uniform())
                return (float(rad * np.cos(ang)), float(rad * np.sin(ang)))

            wc = _pt()
            tc = _pt()
            while np.hypot(wc[0] - tc[0], wc[1] - tc[1]) < 5.25:
                tc = _pt()
            bg0, bg1 = rng.uniform(0.08, 0.12), rng.uniform(0.08, 0.12)
            t_sub = chord_subrays(tc, 2.0, angles)
            w_sub = chord_subrays(wc, 2.0, angles)

            ps = np.zeros((2, BINS, v, len(SUB_OFFSETS)))
            ps[0] = bg0 * bg_sub + 0.30 * t_sub
            ps[1] = bg1 * bg_sub + 0.75 * w_sub
            tr = apply_psf(finite_bin_polychromatic_transmission(ps, weights, mu_pair), 0.35)
            att, val = draw_and_estimate_asymmetric(tr, ledg, rng)
            t1 = time.perf_counter()
            maps = reconstruct_iterative(att, val, coeff, P_sp, penalty=0.04, iterations=40)
            fista_times.append((time.perf_counter() - t1) * 1000.0)
            sc, px, py = observe_peak(maps[0])
            if sc > thr and np.hypot(px - tc[0], py - tc[1]) <= 1.5:
                hits += 1

            psn = np.zeros((2, BINS, v, len(SUB_OFFSETS)))
            psn[0] = bg0 * bg_sub
            psn[1] = bg1 * bg_sub + 0.75 * w_sub
            trn = apply_psf(finite_bin_polychromatic_transmission(psn, weights, mu_pair), 0.35)
            attn, valn = draw_and_estimate_asymmetric(trn, ledg, rng)
            if observe_peak(reconstruct_iterative(attn, valn, coeff, P_sp, penalty=0.04, iterations=40)[0])[0] > thr:
                wfa += 1

        # Quantitative thickness (d = 0.75) with Mixed-2D LUT
        rng_q = np.random.default_rng(np.random.SeedSequence([20262200, 2, vi]))
        errs = []
        lut_times = []
        for _ in range(n_quant):
            def _pt():
                ang = rng_q.uniform(0.0, 2.0 * np.pi)
                rad = 5.5 * np.sqrt(rng_q.uniform())
                return (float(rad * np.cos(ang)), float(rad * np.sin(ang)))

            wc = _pt()
            tc = _pt()
            while np.hypot(wc[0] - tc[0], wc[1] - tc[1]) < 5.25:
                tc = _pt()
            bg0, bg1 = rng_q.uniform(0.08, 0.12), rng_q.uniform(0.08, 0.12)
            ps = np.zeros((2, BINS, v, len(SUB_OFFSETS)))
            ps[0] = bg0 * bg_sub + 0.75 * chord_subrays(tc, 2.0, angles)
            ps[1] = bg1 * bg_sub + 0.75 * chord_subrays(wc, 2.0, angles)
            tr = apply_psf(finite_bin_polychromatic_transmission(ps, weights, mu_pair), 0.35)
            att, val = draw_and_estimate_asymmetric(tr, ledg, rng_q)
            t1 = time.perf_counter()
            maps = solve_lut_fista(att, val, P_sp, lut, v, penalty=0.04)
            lut_times.append((time.perf_counter() - t1) * 1000.0)
            errs.append((target_mean_density(maps[0], tc, 2.0) - bg0 - 0.75) / 0.75)
        arr = np.asarray(errs)

        rows.append({
            "views": v,
            "overhead_s": ledg["overhead_s"],
            "sample_total_s": ledg["sample_total_s"],
            "photons_per_band_view": round(OPEN_RATE * ledg["t_samp_b0"], 1),
            "threshold": round(thr, 6),
            "loc": f"{hits}/{n_det}",
            "loc_pct": round(hits / n_det * 100.0, 2),
            "wrong_fa": f"{wfa}/{n_det}",
            "wrong_fa_pct": round(wfa / n_det * 100.0, 2),
            "lut_rmse_pct": round(float(np.sqrt(np.mean(arr**2)) * 100.0), 2),
            "lut_sd_pct": round(float(np.std(arr, ddof=1) * 100.0), 2),
            "fista_ms": round(float(np.mean(fista_times)), 1),
            "lut_ms": round(float(np.mean(lut_times)), 1),
        })
    return {"views_sweep": rows}


def make_chart(inv1: dict, inv2: dict) -> Path:
    fig, axes = plt.subplots(2, 2, figsize=(12.5, 9.0), dpi=150)

    # Panel A: Band-split localization
    ax = axes[0, 0]
    fg = [r["f_green"] * 100 for r in inv1["splits"]]
    ax.plot(fg, [r["detection"]["ct_0.25"]["loc_pct"] for r in inv1["splits"]], "o-", lw=2.2, color="#4C78A8", label="Faint Target (c=0.25)")
    ax.plot(fg, [r["detection"]["ct_0.35"]["loc_pct"] for r in inv1["splits"]], "s-", lw=2.2, color="#54A24B", label="Moderate Target (c=0.35)")
    ax.plot(fg, [r["detection"]["wrong_fa_pct"] for r in inv1["splits"]], "^:", lw=1.6, color="#E45756", label="Wrong-Material FA (%)")
    ax.axvline(50, color="gray", ls="--", alpha=0.5, label="50/50 Baseline")
    ax.set_xlabel("Green Band Exposure Fraction (% of 41.056 s)")
    ax.set_ylabel("Rate (%)")
    ax.set_title("A. Band-Split Allocation: Detection & Localization (C2)")
    ax.set_ylim(-3, 105)
    ax.legend(fontsize=8)
    ax.grid(alpha=0.3)

    # Panel B: Band-split quantitative thickness RMSE
    ax = axes[0, 1]
    ax.plot(fg, [r["quantitative"]["d_0.75"]["lut_rmse_pct"] for r in inv1["splits"]], "o-", lw=2.2, color="#4C78A8", label="Mixed-2D LUT (d=0.75)")
    ax.plot(fg, [r["quantitative"]["d_1.25"]["lut_rmse_pct"] for r in inv1["splits"]], "s-", lw=2.2, color="#F58518", label="Mixed-2D LUT (d=1.25)")
    ax.axvline(50, color="gray", ls="--", alpha=0.5)
    ax.set_xlabel("Green Band Exposure Fraction (% of 41.056 s)")
    ax.set_ylabel("Target Thickness RMSE (%)")
    ax.set_title("B. Band-Split Allocation: Quantitative Thickness (C2)")
    ax.legend(fontsize=8)
    ax.grid(alpha=0.3)

    # Panel C: View-count localization & overhead
    ax = axes[1, 0]
    vs = [r["views"] for r in inv2["views_sweep"]]
    ax.plot(vs, [r["loc_pct"] for r in inv2["views_sweep"]], "o-", lw=2.2, color="#4C78A8", label="Target Loc (c=0.30, %)")
    ax.plot(vs, [r["wrong_fa_pct"] for r in inv2["views_sweep"]], "^:", lw=1.6, color="#E45756", label="Wrong-Material FA (%)")
    ax.axvline(60, color="gray", ls="--", alpha=0.5, label="60-View Baseline")
    ax.set_xlabel("Number of Projection Views (60.0 s Equal Elapsed Time)")
    ax.set_ylabel("Rate (%)")
    ax.set_title("C. View Count vs. Integration Trade-Off: Localization (C2)")
    ax.set_ylim(-3, 105)
    ax.legend(fontsize=8)
    ax.grid(alpha=0.3)

    # Panel D: View-count quantitative thickness & speed
    ax = axes[1, 1]
    ax.plot(vs, [r["lut_rmse_pct"] for r in inv2["views_sweep"]], "o-", lw=2.2, color="#F58518", label="Mixed-2D LUT RMSE (%)")
    ax.axvline(60, color="gray", ls="--", alpha=0.5)
    ax.set_xlabel("Number of Projection Views (60.0 s Equal Elapsed Time)")
    ax.set_ylabel("Target Thickness RMSE (%)", color="#F58518")
    ax2 = ax.twinx()
    ax2.plot(vs, [r["lut_ms"] for r in inv2["views_sweep"]], "d--", lw=1.6, color="#72B7B2", label="LUT Recon Time (ms)")
    ax2.set_ylabel("Reconstruction Time (ms)", color="#72B7B2")
    ax.set_title("D. View Count Trade-Off: Quantitative RMSE & Speed (C2)")
    ax.grid(alpha=0.3)

    plt.tight_layout()
    chart = OUT_DIR / "adaptive_acquisition_c2_chart.png"
    plt.savefig(chart)
    plt.close(fig)
    return chart


def main():
    t0 = time.perf_counter()
    weights, mu_pair, coeff, lut = load_optical_system()
    inv1 = run_inv1_band_split(weights, mu_pair, coeff, lut)
    inv2 = run_inv2_view_count(weights, mu_pair, coeff, lut)
    chart = make_chart(inv1, inv2)
    elapsed = round(time.perf_counter() - t0, 2)

    payload = {
        "elapsed_sec": elapsed,
        "investigation1_band_split": inv1,
        "investigation2_view_count": inv2,
    }
    out_json = OUT_DIR / "adaptive_acquisition_c2_summary.json"
    out_json.write_text(json.dumps(payload, indent=2), encoding="utf-8")
    print(f"Completed in {elapsed}s -> {out_json} & {chart}")

    print("\n=== INVESTIGATION 1: BAND-SPLIT ALLOCATION (V=60, 60.0s LEDGER) ===")
    for r in inv1["splits"]:
        d = r["detection"]
        q = r["quantitative"]
        print(
            f"f_green={r['f_green']:.2f} ({r['photons_green_per_view']:>5.1f}/{r['photons_red_per_view']:>5.1f} ph/v): "
            f"loc(0.25)={d['ct_0.25']['loc']} ({d['ct_0.25']['loc_pct']:>5.1f}%) "
            f"loc(0.35)={d['ct_0.35']['loc']} ({d['ct_0.35']['loc_pct']:>5.1f}%) "
            f"wFA={d['wrong_fa']} | LUT RMSE d0.75={q['d_0.75']['lut_rmse_pct']:>5.2f}% d1.25={q['d_1.25']['lut_rmse_pct']:>5.2f}%"
        )

    print("\n=== INVESTIGATION 2: VIEW-COUNT TRADE-OFF (50/50 SPLIT, 60.0s LEDGER) ===")
    for r in inv2["views_sweep"]:
        print(
            f"V={r['views']:>2} (ovh={r['overhead_s']:>5.2f}s, samp={r['sample_total_s']:>5.2f}s, {r['photons_per_band_view']:>5.1f} ph/v): "
            f"loc(0.30)={r['loc']} ({r['loc_pct']:>5.1f}%) wFA={r['wrong_fa']} | "
            f"LUT RMSE={r['lut_rmse_pct']:>5.2f}% | FISTA={r['fista_ms']}ms LUT={r['lut_ms']}ms"
        )


if __name__ == "__main__":
    main()
