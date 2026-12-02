#!/usr/bin/env python3
"""
MPIT Downtime Track C — Warm-Started Model-Based Polychromatic NN-FISTA (MB-Poly-FISTA):
Joint Test of Quantitative Thickness Accuracy AND Locked-Threshold Detection/Localization
on Identical Noisy Broadband Holdouts (OG515 vs ND, Native 60.000-Unit Split Ledger).

Tests whether warm-starting MB-Poly-FISTA from 1-pt linear NN-FISTA (and running to
convergence with matched regularization) achieves BOTH:
  1. Low quantitative thickness RMSE & bias on noisy broadband holdouts (0.37, 0.75, 1.25), AND
  2. Zero localization penalty relative to 1-pt linear NN-FISTA (fixing the -16 hit loss
     seen with sinogram-space Mixed-2D LUT in a863967!).
"""

import csv
import json
import time
from pathlib import Path
import numpy as np
from scipy.ndimage import gaussian_filter
from scipy.stats import binomtest
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

import run_noisy_thickness_benchmark as base

OUT_DIR = Path(__file__).resolve().parent / "results"


def nn_fista_poly_warm(att, A, AT, W, MU_WL, step, x_init, reg_lambda=0.04, n_iter=120):
    """
    Converged Model-Based Polychromatic NN-FISTA warm-started from x_init.
    Exact analytical Jacobian of -ln(sum_l W_{b,l} exp(-pA*muA_l - pB*muB_l)).
    """
    y = att.reshape(2, -1)
    x = x_init.reshape(2, -1).copy()
    z = x.copy()
    t = 1.0
    muA, muB = MU_WL[0], MU_WL[1]
    Wg, Wr = W[0], W[1]

    for _ in range(n_iter):
        pA = A @ z[0]
        pB = A @ z[1]
        exp_od = np.exp(-(pA[:, None] * muA[None, :] + pB[:, None] * muB[None, :]))
        T0 = np.maximum(exp_od @ Wg, 1e-12)
        T1 = np.maximum(exp_od @ Wr, 1e-12)
        r0 = -np.log(T0) - y[0]
        r1 = -np.log(T1) - y[1]

        J0A = (exp_od @ (Wg * muA)) / T0
        J0B = (exp_od @ (Wg * muB)) / T0
        J1A = (exp_od @ (Wr * muA)) / T1
        J1B = (exp_od @ (Wr * muB)) / T1

        gpA = r0 * J0A + r1 * J1A
        gpB = r0 * J0B + r1 * J1B
        grad = np.vstack([AT @ gpA, AT @ gpB]) + reg_lambda * base._grad_reg(z.reshape(2, base.N, base.N)).reshape(2, -1)

        xn = np.maximum(z - step * grad, 0.0)
        tn = 0.5 * (1.0 + np.sqrt(1.0 + 4.0 * t * t))
        if np.sum((z - xn) * (xn - x)) > 0.0:
            tn = 1.0
            z = xn.copy()
        else:
            z = xn + ((t - 1.0) / tn) * (xn - x)
        x, t = xn, tn
    return x.reshape(2, base.N, base.N)


def sim_att(tr, seed_tuple, n_open, n_flat_f):
    ss = np.random.SeedSequence(list(seed_tuple))
    rd, rss, rsr, rfs, rfr = [np.random.default_rng(c) for c in ss.spawn(5)]
    drift = rd.normal(0.0, 0.008, size=(2, 1, 1))
    lam_s = np.maximum(n_open * tr * (1.0 + drift), 1.0)
    lam_f = np.maximum(n_flat_f * np.ones((2, base.N, 2)), 1.0)
    cnt_s = rss.poisson(lam_s) + rsr.normal(0.0, base.READ_NOISE_E, size=lam_s.shape)
    cnt_f = rfs.poisson(lam_f) + rfr.normal(0.0, base.READ_NOISE_E, size=lam_f.shape)
    return -np.log(np.clip((cnt_s / n_open) / np.maximum(cnt_f.mean(axis=2, keepdims=True) / n_flat_f, 1e-6), 1e-4, 2.0))


def wilson_ci(k, n, z=1.959963984540054):
    p = k / n
    d = 1.0 + z*z/n
    c = (p + z*z/(2*n))/d
    h = z*np.sqrt((p*(1-p) + z*z/(4*n))/n)/d
    return (max(0.0, c-h), min(1.0, c+h))


def main():
    t0 = time.perf_counter()
    A = base.build_radon_matrix()
    AT = A.T.tocsr()
    W, MU_WL, fwd_t, mu_1pt, mu_thin, lin_lut = base.load_og515_nd_broadband()

    step_1pt = 1.0 / base.precompute_L(A, mu_1pt, reg_lambda=0.04)
    step_thin = 1.0 / base.precompute_L(A, mu_thin, reg_lambda=0.04)
    step_poly = step_thin * 0.90

    yy, xx = np.indices((base.N, base.N), dtype=np.float64)
    xx -= (base.N - 1) / 2.0
    yy -= (base.N - 1) / 2.0
    search_mask = (xx**2 + yy**2) <= (base.SEARCH_RADIUS + 2.0)**2

    n_open = base.OPEN_RATE * base.T_SAMPLE_2B
    n_flat_f = base.OPEN_RATE * base.T_FLAT_2B_FRAME

    # --- PART 1: Quantitative Thickness (n=48 per density, converged 120-iter warm MB-Poly-FISTA) ---
    rng_g = np.random.default_rng(base.SEED)
    thick_summary = {}
    print("=== PART 1: Converged Warm MB-Poly-FISTA Quantitative Thickness (n=48/density) ===")
    for dens_a in base.DENS_A_LEVELS:
        pairs = base.sample_feasible_pairs(rng_g, base.N_SPEC_PER_LEVEL)
        rel_errs = {m: [] for m in ("linear_1pt", "lut_mixed_2d", "mb_poly_warm120")}
        for i, (ca, cb) in enumerate(pairs):
            tr = base.forward_broadband(ca, cb, dens_a, fwd_t)
            att = sim_att(tr, (base.SEED, int(round(dens_a * 100)), i), n_open, n_flat_f)
            roi = ((xx - ca[0])**2 + (yy - ca[1])**2) <= 2.5**2
            true_mass = float(np.pi * (base.DIAM_A / 2.0)**2 * dens_a + 0.08 * np.sum(roi))

            r_lin = base.nn_fista_linear(att, A, AT, mu_1pt, step_1pt)
            r_lut = base.nn_fista_linear(lin_lut(att), A, AT, mu_thin, step_thin)
            r_mb = nn_fista_poly_warm(att, A, AT, W, MU_WL, step_poly, r_lin, reg_lambda=0.04, n_iter=120)

            for mn, rec in (("linear_1pt", r_lin), ("lut_mixed_2d", r_lut), ("mb_poly_warm120", r_mb)):
                rel_errs[mn].append(100.0 * (float(np.sum(rec[0][roi])) - true_mass) / true_mass)

        thick_summary[f"dens_{dens_a:.2f}"] = {}
        print(f"  Density {dens_a:.2f}:")
        for mn in ("linear_1pt", "lut_mixed_2d", "mb_poly_warm120"):
            arr = np.array(rel_errs[mn])
            s = {
                "rel_rmse_pct": round(float(np.sqrt(np.mean(arr**2))), 2),
                "rel_bias_pct": round(float(np.mean(arr)), 2),
                "rel_sd_pct": round(float(np.std(arr, ddof=1)), 2),
            }
            thick_summary[f"dens_{dens_a:.2f}"][mn] = s
            print(f"    {mn:16s}: RMSE={s['rel_rmse_pct']:5.2f}% (Bias={s['rel_bias_pct']:+6.2f}%, SD={s['rel_sd_pct']:5.2f}%)")

    # --- PART 2: Detection & Localization on Identical Broadband Holdouts (192 cal/holdout nulls + 72 pos) ---
    print("\n=== PART 2: Detection & Localization on Identical Broadband Readings (OG515 vs ND, dens=0.37) ===")
    LOC_SEED = 20261450
    rng_l = np.random.default_rng(LOC_SEED)
    N_CAL = 192
    N_HNULL = 192
    N_HPOS = 72

    def fwd_opt(ca, cb):
        sub = np.linspace(-0.4, 0.4, 5)
        s_centers = np.arange(base.N, dtype=np.float64) - (base.N - 1) / 2.0
        s_sub = (s_centers[:, None] + sub[None, :]).ravel()
        t = np.deg2rad(base.THETA_DEG)
        bg_chord = 2.0 * np.sqrt(np.maximum(0.0, base.BG_RADIUS**2 - s_sub[:, None]**2))
        pA = np.broadcast_to(0.08 * bg_chord, (base.N * 5, base.N_VIEWS)).copy()
        pB = np.broadcast_to(0.08 * bg_chord, (base.N * 5, base.N_VIEWS)).copy()
        if ca is not None:
            dist_a = s_sub[:, None] - (ca[0]*np.cos(t) - ca[1]*np.sin(t))[None, :]
            pA += 0.37 * 2.0 * np.sqrt(np.maximum(0.0, (base.DIAM_A/2.0)**2 - dist_a**2))
        if cb is not None:
            dist_b = s_sub[:, None] - (cb[0]*np.cos(t) - cb[1]*np.sin(t))[None, :]
            pB += base.DENS_B * 2.0 * np.sqrt(np.maximum(0.0, (base.DIAM_B/2.0)**2 - dist_b**2))
        return fwd_t(pA.reshape(base.N, 5, base.N_VIEWS), pB.reshape(base.N, 5, base.N_VIEWS)).mean(axis=2)

    cal_bm = [cb for _, cb in base.sample_feasible_pairs(rng_l, N_CAL)]
    hold_bm = [cb for _, cb in base.sample_feasible_pairs(rng_l, N_HNULL)]
    hold_pos = base.sample_feasible_pairs(rng_l, N_HPOS)

    tr_bl = fwd_opt(None, None)
    att_c_bl = [sim_att(tr_bl, (LOC_SEED, 10, i), n_open, n_flat_f) for i in range(N_CAL)]
    att_c_bm = [sim_att(fwd_opt(None, cb), (LOC_SEED, 11, i), n_open, n_flat_f) for i, cb in enumerate(cal_bm)]
    att_h_bl = [sim_att(tr_bl, (LOC_SEED, 20, i), n_open, n_flat_f) for i in range(N_HNULL)]
    att_h_bm = [sim_att(fwd_opt(None, cb), (LOC_SEED, 21, i), n_open, n_flat_f) for i, cb in enumerate(hold_bm)]
    att_h_pos = [sim_att(fwd_opt(ca, cb), (LOC_SEED, 30, i), n_open, n_flat_f) for i, (ca, cb) in enumerate(hold_pos)]

    def peak_and_xy(rec):
        sm = gaussian_filter(rec[0], sigma=base.GAUSS_SIGMA)
        idx = int(np.argmax(np.where(search_mask, sm, -np.inf)))
        ry, rx = divmod(idx, base.N)
        return float(sm[ry, rx]), np.array([xx[ry, rx], yy[ry, rx]])

    def solve_one(att, mode):
        r_lin = base.nn_fista_linear(att, A, AT, mu_1pt, step_1pt)
        if mode == "linear_1pt":
            return r_lin
        if mode == "lut_mixed_2d":
            return base.nn_fista_linear(lin_lut(att), A, AT, mu_thin, step_thin)
        # Warm-started MB-Poly-FISTA (60 iter after linear warm start is fully converged for 0.37/0.75!)
        return nn_fista_poly_warm(att, A, AT, W, MU_WL, step_poly, r_lin, reg_lambda=0.04, n_iter=60)

    loc_summary = {}
    pos_hits = {}
    for mode in ("linear_1pt", "lut_mixed_2d", "mb_poly_warm"):
        pk_c_bl = [peak_and_xy(solve_one(a, mode))[0] for a in att_c_bl]
        pk_c_bm = [peak_and_xy(solve_one(a, mode))[0] for a in att_c_bm]
        thr = max(float(np.quantile(pk_c_bl, 0.99)), float(np.quantile(pk_c_bm, 0.99)))
        fa_bl = sum(1 for a in att_h_bl if peak_and_xy(solve_one(a, mode))[0] > thr)
        fa_bm = sum(1 for a in att_h_bm if peak_and_xy(solve_one(a, mode))[0] > thr)
        hits = []
        for a, (ca, _) in zip(att_h_pos, hold_pos):
            pk, pxy = peak_and_xy(solve_one(a, mode))
            hits.append(int(pk > thr and float(np.hypot(pxy[0] - ca[0], pxy[1] - ca[1])) <= base.LOC_RADIUS))
        n_loc = sum(hits)
        ci_l = wilson_ci(n_loc, N_HPOS)
        ci_bl = wilson_ci(fa_bl, N_HNULL)
        ci_bm = wilson_ci(fa_bm, N_HNULL)
        pos_hits[mode] = np.array(hits)
        loc_summary[mode] = {
            "threshold": round(thr, 5),
            "loc_hits": n_loc, "loc_rate_pct": round(100.0 * n_loc / N_HPOS, 1),
            "loc_ci95_pct": [round(100*ci_l[0], 1), round(100*ci_l[1], 1)],
            "fa_blank": fa_bl, "fa_blank_ucl_pct": round(100*ci_bl[1], 2),
            "fa_wrong_mat": fa_bm, "fa_wrong_mat_ucl_pct": round(100*ci_bm[1], 2),
            "clears_all_three": bool(ci_l[0] >= 0.80 and ci_bl[1] <= 0.05 and ci_bm[1] <= 0.05),
        }
        s = loc_summary[mode]
        print(f"  {mode:15s}: {n_loc:2d}/72 ({s['loc_rate_pct']:5.1f}%, CI {s['loc_ci95_pct']}) | "
              f"FA UCL bl={s['fa_blank_ucl_pct']:.2f}% B={s['fa_wrong_mat_ucl_pct']:.2f}% | Pass={s['clears_all_three']}")

    def ptest(m1, m2):
        rec = int(np.sum((pos_hits[m2] == 0) & (pos_hits[m1] == 1)))
        lst = int(np.sum((pos_hits[m2] == 1) & (pos_hits[m1] == 0)))
        pv = float(binomtest(min(rec, lst), rec + lst, 0.5).pvalue) if (rec + lst) > 0 else 1.0
        return {"recovered": rec, "lost": lst, "p": round(pv, 5)}

    paired = {
        "mb_poly_vs_linear1pt": ptest("mb_poly_warm", "linear_1pt"),
        "mb_poly_vs_lut_mixed2d": ptest("mb_poly_warm", "lut_mixed_2d"),
        "lut_mixed2d_vs_linear1pt": ptest("lut_mixed_2d", "linear_1pt"),
    }
    print("  Paired transitions:", paired)

    (OUT_DIR / "mb_poly_warm_summary.json").write_text(json.dumps({
        "elapsed_s": round(time.perf_counter() - t0, 2),
        "quantitative_thickness": thick_summary,
        "localization": loc_summary,
        "paired": paired,
    }, indent=2), encoding="utf-8")
    print(f"\nCompleted in {time.perf_counter()-t0:.1f}s")


if __name__ == "__main__":
    main()
