#!/usr/bin/env python3
"""
MPIT Downtime Track A — Noisy-Holdout Quantitative Thickness & Localization Benchmark:
1-pt Linear NN-FISTA vs. Mixed-2D Sinogram LUT vs. Model-Based Polychromatic NN-FISTA.

Directly tests Review's open question on a863967:
  - Evaluates quantitative Material-A & Material-B thickness/mass recovery on NOISY
    broadband holdouts (real digitized Kingbright WP710A10LZGCK 515 nm + WP710A10SEC/E
    630 nm + Vishay BPW34 on Band-1-matched OG515 vs ND, native 60.000-unit split ledger).
  - Tests a NEW solver improvement: Model-Based Polychromatic NN-FISTA (MB-Poly-FISTA),
    which evaluates the exact broadband Beer-Lambert forward model and analytical gradient
    directly inside NN-FISTA—eliminating sinogram-space LUT noise amplification while
    removing 1-pt linear beam-hardening thickness bias!

Outputs:
  noisy_thickness_summary.json
  noisy_thickness_specimens.csv
  noisy_thickness_chart.png
"""

import csv
import json
import time
from pathlib import Path
import numpy as np
from scipy.ndimage import gaussian_filter
from scipy.sparse import coo_matrix
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent
CURVES_DIR = HERE / "curves"
OUT_DIR = HERE / "results"
OUT_DIR.mkdir(parents=True, exist_ok=True)

N = 24
N_VIEWS = 60
THETA_DEG = np.linspace(0.0, 180.0, N_VIEWS, endpoint=False)
SEARCH_RADIUS = 7.0
PLACE_RADIUS = 5.0
MIN_SEP = 5.25
BG_RADIUS = 9.5
LOC_RADIUS = 2.0
GAUSS_SIGMA = 1.0
READ_NOISE_E = 3.0
OPEN_RATE = 500.0

# Native 60.000-unit split ledger
T_SAMPLE_2B = 41.056 / (2.0 * N_VIEWS)
T_FLAT_2B_FRAME = 10.264 / 4.0

DIAM_A, DIAM_B = 4.0, 4.0
DENS_A_LEVELS = [0.37, 0.75, 1.25]  # Low (detection regime), medium, high (strong beam hardening!)
DENS_B = 0.75
N_SPEC_PER_LEVEL = 48
SEED = 20261401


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
            rows_l.append(s0[m0] * n_ang + a_idx); cols_l.append(pix_idx[m0]); vals_l.append(1.0 - frac[m0])
        m1 = (s1 >= 0) & (s1 < n)
        if np.any(m1):
            rows_l.append(s1[m1] * n_ang + a_idx); cols_l.append(pix_idx[m1]); vals_l.append(frac[m1])
    return coo_matrix((np.concatenate(vals_l), (np.concatenate(rows_l), np.concatenate(cols_l))),
                      shape=(n * n_ang, n * n), dtype=np.float64).tocsr()


def load_og515_nd_broadband():
    def lcsv(name, col=1):
        xs, ys = [], []
        with (CURVES_DIR / name).open("r", encoding="utf-8") as f:
            r = csv.reader(l for l in f if not l.startswith("#"))
            next(r)
            for row in r:
                xs.append(float(row[0])); ys.append(float(row[col]))
        return np.array(xs), np.array(ys)

    wl_g, sg = lcsv("led_kingbright_WP710A10LZGCK_green_515nm.csv")
    wl_r, sr = lcsv("led_kingbright_WP710A10SEC-E_red_630nm.csv")
    wl_p, rp = lcsv("detector_vishay_BPW34_Si_photodiode.csv", col=2)
    wl_og, tiog = lcsv("glass_schott_OG515_3mm_internal_transmittance.csv")

    # 5 nm grid (53 wavelengths) for fast exact broadband gradient inside MB-Poly-FISTA
    wl = np.arange(440.0, 701.0, 5.0)
    R = np.interp(wl, wl_p, rp)
    Wg = np.interp(wl, wl_g, sg) * R; Wg /= Wg.sum()
    Wr = np.interp(wl, wl_r, sr) * R; Wr /= Wr.sum()

    mm_p = 0.16
    mu_a = (-np.log(np.clip(np.interp(wl, wl_og, tiog), 1e-8, 1.0)) / 3.0) * mm_p
    t_a_ref = np.sum(np.exp(-12.5 * mu_a) * Wg)
    mu_a_eff = -np.log(t_a_ref) / 12.5
    mu_b = np.full_like(wl, mu_a_eff / 2.2)

    W = np.vstack([Wg, Wr])           # (2, L)
    MU_WL = np.vstack([mu_a, mu_b])   # (2, L)

    def fwd_t(pA, pB):
        tr = np.exp(-pA[..., None] * mu_a - pB[..., None] * mu_b)
        return np.stack([np.sum(tr * Wg, axis=-1), np.sum(tr * Wr, axis=-1)], axis=0)

    tA = fwd_t(np.array(12.5), np.array(0.0))
    tB = fwd_t(np.array(0.0), np.array(12.5))
    mu_1pt = np.column_stack([-np.log(tA) / 12.5, -np.log(tB) / 12.5])

    eps = 0.25
    tA0 = fwd_t(np.array(eps), np.array(0.0))
    tB0 = fwd_t(np.array(0.0), np.array(eps))
    mu_thin = np.column_stack([-np.log(tA0) / eps, -np.log(tB0) / eps])

    # Fit 5x5 mixed-coupon degree-3 2D LUT
    gp = np.linspace(0.0, 12.5, 5)
    pa_g, pb_g = np.meshgrid(gp, gp, indexing="ij")
    pa_f, pb_f = pa_g.ravel(), pb_g.ravel()
    tr_g = fwd_t(pa_f, pb_f)
    a1_g, a2_g = -np.log(np.clip(tr_g[0], 1e-8, 1.0)), -np.log(np.clip(tr_g[1], 1e-8, 1.0))

    def poly2d(x1, x2):
        return np.stack([x1, x2, x1*x1, x1*x2, x2*x2, x1**3, (x1**2)*x2, x1*(x2**2), x2**3], axis=-1)

    Phi = poly2d(a1_g, a2_g)
    ca, _, _, _ = np.linalg.lstsq(Phi, pa_f, rcond=None)
    cb, _, _, _ = np.linalg.lstsq(Phi, pb_f, rcond=None)

    def linearize_lut(att_2b):
        F = poly2d(att_2b[0], att_2b[1])
        pA = np.tensordot(F, ca, axes=([-1], [0]))
        pB = np.tensordot(F, cb, axes=([-1], [0]))
        return np.stack([mu_thin[0, 0]*pA + mu_thin[0, 1]*pB, mu_thin[1, 0]*pA + mu_thin[1, 1]*pB], axis=0)

    return W, MU_WL, fwd_t, mu_1pt, mu_thin, linearize_lut


def _grad_reg(x):
    g = np.zeros_like(x)
    dx = x[:, :, 1:] - x[:, :, :-1]
    g[:, :, :-1] -= dx; g[:, :, 1:] += dx
    dy = x[:, 1:, :] - x[:, :-1, :]
    g[:, :-1, :] -= dy; g[:, 1:, :] += dy
    return g


def precompute_L(A, mu, reg_lambda=0.04):
    AT = A.T.tocsr()
    v = np.random.default_rng(77).standard_normal((2, A.shape[1]))
    v /= np.linalg.norm(v)
    for _ in range(18):
        Av = np.vstack([A @ v[0], A @ v[1]])
        Hv = np.vstack([AT @ (mu.T @ (mu @ Av))[0], AT @ (mu.T @ (mu @ Av))[1]])
        Hv += reg_lambda * _grad_reg(v.reshape(2, N, N)).reshape(2, -1)
        L = float(np.linalg.norm(Hv))
        v = Hv / max(L, 1e-12)
    return L * 1.05


def nn_fista_linear(att, A, AT, mu, step, reg_lambda=0.04, n_iter=40):
    y = att.reshape(2, -1)
    x = np.zeros((2, A.shape[1]), dtype=np.float64)
    z = np.zeros_like(x)
    t = 1.0
    for _ in range(n_iter):
        Az = np.vstack([A @ z[0], A @ z[1]])
        res = (mu @ Az) - y
        gp = mu.T @ res
        grad = np.vstack([AT @ gp[0], AT @ gp[1]]) + reg_lambda * _grad_reg(z.reshape(2, N, N)).reshape(2, -1)
        xn = np.maximum(z - step * grad, 0.0)
        tn = 0.5 * (1.0 + np.sqrt(1.0 + 4.0 * t * t))
        if np.sum((z - xn) * (xn - x)) > 0.0:
            tn = 1.0; z = xn.copy()
        else:
            z = xn + ((t - 1.0) / tn) * (xn - x)
        x, t = xn, tn
    return x.reshape(2, N, N)


def nn_fista_poly_model_based(att, A, AT, W, MU_WL, step, reg_lambda=0.04, n_iter=45):
    """
    Model-Based Polychromatic NN-FISTA:
      Minimizes 0.5 * || (-ln T_poly(A x)) - y ||_2^2 + 0.5 * reg_lambda * ||grad x||_2^2
      subject to x >= 0, using the EXACT analytical Jacobian of -ln(sum_l W_{b,l} exp(-pA*muA_l - pB*muB_l)):
        d(-ln T_b)/dp_m = (sum_l W_{b,l} * mu_{m,l} * exp(-od_l)) / T_b.
    Zero sinogram-space LUT inversion -> zero nonlinear noise amplification!
    """
    y = att.reshape(2, -1)  # (2, R)
    x = np.zeros((2, A.shape[1]), dtype=np.float64)
    z = np.zeros_like(x)
    t = 1.0
    muA, muB = MU_WL[0], MU_WL[1]
    Wg, Wr = W[0], W[1]

    for _ in range(n_iter):
        pA = A @ z[0]  # (R,)
        pB = A @ z[1]
        exp_od = np.exp(-(pA[:, None] * muA[None, :] + pB[:, None] * muB[None, :]))  # (R, L)
        T0 = np.maximum(exp_od @ Wg, 1e-12)
        T1 = np.maximum(exp_od @ Wr, 1e-12)
        pred0 = -np.log(T0)
        pred1 = -np.log(T1)
        r0 = pred0 - y[0]
        r1 = pred1 - y[1]

        # Exact effective local slope J_{b,m}(ray) = d(-ln T_b)/dp_m
        J0A = (exp_od @ (Wg * muA)) / T0
        J0B = (exp_od @ (Wg * muB)) / T0
        J1A = (exp_od @ (Wr * muA)) / T1
        J1B = (exp_od @ (Wr * muB)) / T1

        gpA = r0 * J0A + r1 * J1A
        gpB = r0 * J0B + r1 * J1B
        grad = np.vstack([AT @ gpA, AT @ gpB]) + reg_lambda * _grad_reg(z.reshape(2, N, N)).reshape(2, -1)

        xn = np.maximum(z - step * grad, 0.0)
        tn = 0.5 * (1.0 + np.sqrt(1.0 + 4.0 * t * t))
        if np.sum((z - xn) * (xn - x)) > 0.0:
            tn = 1.0; z = xn.copy()
        else:
            z = xn + ((t - 1.0) / tn) * (xn - x)
        x, t = xn, tn
    return x.reshape(2, N, N)


def sample_feasible_pairs(rng, n_pairs):
    pairs = []
    while len(pairs) < n_pairs:
        r1 = PLACE_RADIUS * np.sqrt(rng.uniform(0, 1)); a1 = rng.uniform(0, 2*np.pi)
        r2 = PLACE_RADIUS * np.sqrt(rng.uniform(0, 1)); a2 = rng.uniform(0, 2*np.pi)
        ca = np.array([r1*np.cos(a1), r1*np.sin(a1)])
        cb = np.array([r2*np.cos(a2), r2*np.sin(a2)])
        if np.hypot(ca[0]-cb[0], ca[1]-cb[1]) >= MIN_SEP:
            pairs.append((ca, cb))
    return pairs


def forward_broadband(ca, cb, dens_a, fwd_t):
    sub = np.linspace(-0.4, 0.4, 5)
    s_centers = np.arange(N, dtype=np.float64) - (N - 1) / 2.0
    s_sub = (s_centers[:, None] + sub[None, :]).ravel()
    t = np.deg2rad(THETA_DEG)
    bg_chord = 2.0 * np.sqrt(np.maximum(0.0, BG_RADIUS ** 2 - s_sub[:, None] ** 2))
    pA = np.broadcast_to(0.08 * bg_chord, (N * 5, N_VIEWS)).copy()
    pB = np.broadcast_to(0.08 * bg_chord, (N * 5, N_VIEWS)).copy()
    dist_a = s_sub[:, None] - (ca[0] * np.cos(t) - ca[1] * np.sin(t))[None, :]
    pA += dens_a * 2.0 * np.sqrt(np.maximum(0.0, (DIAM_A / 2.0) ** 2 - dist_a ** 2))
    dist_b = s_sub[:, None] - (cb[0] * np.cos(t) - cb[1] * np.sin(t))[None, :]
    pB += DENS_B * 2.0 * np.sqrt(np.maximum(0.0, (DIAM_B / 2.0) ** 2 - dist_b ** 2))
    return fwd_t(pA.reshape(N, 5, N_VIEWS), pB.reshape(N, 5, N_VIEWS)).mean(axis=2)


def main():
    t0 = time.perf_counter()
    A = build_radon_matrix()
    AT = A.T.tocsr()
    W, MU_WL, fwd_t, mu_1pt, mu_thin, lin_lut = load_og515_nd_broadband()

    step_1pt = 1.0 / precompute_L(A, mu_1pt, reg_lambda=0.04)
    step_thin = 1.0 / precompute_L(A, mu_thin, reg_lambda=0.04)
    # Conservative step for MB-Poly-FISTA (upper bounded by thin-limit curvature!)
    step_poly = step_thin * 0.90

    yy, xx = np.indices((N, N), dtype=np.float64)
    xx -= (N - 1) / 2.0
    yy -= (N - 1) / 2.0

    n_open = OPEN_RATE * T_SAMPLE_2B
    n_flat_f = OPEN_RATE * T_FLAT_2B_FRAME

    rng_g = np.random.default_rng(SEED)
    rows = []
    summary_by_level = {}

    print("=== Noisy-Holdout Quantitative Thickness Benchmark (OG515 vs ND, 60-Unit Split Ledger) ===")
    for dens_a in DENS_A_LEVELS:
        pairs = sample_feasible_pairs(rng_g, N_SPEC_PER_LEVEL)
        # True integrated Material-A mass inside target ROI (radius <= 2.5 pitches around ca)
        errs = {m: [] for m in ("linear_1pt", "lut_mixed_2d", "mb_poly_fista")}
        rel_bias = {m: [] for m in ("linear_1pt", "lut_mixed_2d", "mb_poly_fista")}
        loc_err = {m: [] for m in ("linear_1pt", "lut_mixed_2d", "mb_poly_fista")}

        for i, (ca, cb) in enumerate(pairs):
            tr = forward_broadband(ca, cb, dens_a, fwd_t)
            ss = np.random.SeedSequence([SEED, int(round(dens_a * 100)), i])
            rd, rss, rsr, rfs, rfr = [np.random.default_rng(c) for c in ss.spawn(5)]
            drift = rd.normal(0.0, 0.008, size=(2, 1, 1))
            lam_s = np.maximum(n_open * tr * (1.0 + drift), 1.0)
            lam_f = np.maximum(n_flat_f * np.ones((2, N, 2)), 1.0)
            cnt_s = rss.poisson(lam_s) + rsr.normal(0.0, READ_NOISE_E, size=lam_s.shape)
            cnt_f = rfs.poisson(lam_f) + rfr.normal(0.0, READ_NOISE_E, size=lam_f.shape)
            att = -np.log(np.clip((cnt_s / n_open) / np.maximum(cnt_f.mean(axis=2, keepdims=True) / n_flat_f, 1e-6), 1e-4, 2.0))

            # True ROI integrated Material-A density (disk area = pi*2^2 * dens_a + bg 0.08 * roi_area)
            roi = ((xx - ca[0]) ** 2 + (yy - ca[1]) ** 2) <= 2.5 ** 2
            true_mass = float(np.pi * (DIAM_A / 2.0) ** 2 * dens_a + 0.08 * np.sum(roi))

            recons = {
                "linear_1pt": nn_fista_linear(att, A, AT, mu_1pt, step_1pt),
                "lut_mixed_2d": nn_fista_linear(lin_lut(att), A, AT, mu_thin, step_thin),
                "mb_poly_fista": nn_fista_poly_model_based(att, A, AT, W, MU_WL, step_poly),
            }
            row = {"dens_a": dens_a, "spec_id": i, "true_roi_mass_a": round(true_mass, 4)}
            for mname, rec in recons.items():
                est_mass = float(np.sum(rec[0][roi]))
                e = est_mass - true_mass
                errs[mname].append(e)
                rel_bias[mname].append(100.0 * e / true_mass)
                sm = gaussian_filter(rec[0], sigma=GAUSS_SIGMA)
                ry, rx = divmod(int(np.argmax(sm)), N)
                le = float(np.hypot(xx[ry, rx] - ca[0], yy[ry, rx] - ca[1]))
                loc_err[mname].append(le)
                row[f"{mname}_est_mass"] = round(est_mass, 4)
                row[f"{mname}_rel_err_pct"] = round(100.0 * e / true_mass, 2)
                row[f"{mname}_loc_err"] = round(le, 3)
            rows.append(row)

        summary_by_level[f"dens_{dens_a:.2f}"] = {}
        print(f"\nTarget density = {dens_a:.2f} (n = {N_SPEC_PER_LEVEL} noisy holdouts):")
        for mname in ("linear_1pt", "lut_mixed_2d", "mb_poly_fista"):
            ea = np.array(errs[mname])
            rb = np.array(rel_bias[mname])
            le = np.array(loc_err[mname])
            summary_by_level[f"dens_{dens_a:.2f}"][mname] = {
                "rel_rmse_pct": round(float(np.sqrt(np.mean(rb ** 2))), 2),
                "rel_bias_pct": round(float(np.mean(rb)), 2),
                "rel_sd_pct": round(float(np.std(rb, ddof=1)), 2),
                "loc_within_2p_pct": round(100.0 * float(np.mean(le <= LOC_RADIUS)), 1),
            }
            s = summary_by_level[f"dens_{dens_a:.2f}"][mname]
            print(f"  {mname:15s}: Rel RMSE = {s['rel_rmse_pct']:6.2f}% (Bias = {s['rel_bias_pct']:+6.2f}%, SD = {s['rel_sd_pct']:5.2f}%) | Peak<=2p = {s['loc_within_2p_pct']:5.1f}%")

    with (OUT_DIR / "noisy_thickness_specimens.csv").open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)

    (OUT_DIR / "noisy_thickness_summary.json").write_text(json.dumps({
        "elapsed_s": round(time.perf_counter() - t0, 2),
        "n_spec_per_level": N_SPEC_PER_LEVEL,
        "summary_by_level": summary_by_level,
    }, indent=2), encoding="utf-8")

    # 2-panel chart: Left = Relative Thickness RMSE (%), Right = Relative Thickness Bias (%)
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.4, 4.9), dpi=180)
    x = np.arange(len(DENS_A_LEVELS))
    w = 0.25
    ms = [("linear_1pt", "1-pt Linear", "#dc2626"), ("lut_mixed_2d", "Mixed-2D LUT", "#d97706"), ("mb_poly_fista", "Model-Based Poly-FISTA", "#059669")]
    for idx, (mk, ml, mc) in enumerate(ms):
        rmses = [summary_by_level[f"dens_{d:.2f}"][mk]["rel_rmse_pct"] for d in DENS_A_LEVELS]
        biases = [summary_by_level[f"dens_{d:.2f}"][mk]["rel_bias_pct"] for d in DENS_A_LEVELS]
        b1 = ax1.bar(x + (idx - 1)*w, rmses, w*0.92, label=ml, color=mc, alpha=0.92, zorder=3)
        b2 = ax2.bar(x + (idx - 1)*w, biases, w*0.92, label=ml, color=mc, alpha=0.92, zorder=3)
        for b, v in zip(b1, rmses):
            ax1.text(b.get_x() + b.get_width()/2, v + 0.8, f"{v:.1f}%", ha="center", va="bottom", fontsize=7.8, fontweight="bold")
        for b, v in zip(b2, biases):
            va = "bottom" if v >= 0 else "top"
            off = 0.8 if v >= 0 else -0.8
            ax2.text(b.get_x() + b.get_width()/2, v + off, f"{v:+.1f}%", ha="center", va=va, fontsize=7.8, fontweight="bold")
    for ax in (ax1, ax2):
        ax.set_xticks(x)
        ax.set_xticklabels([f"Density {d:.2f}" for d in DENS_A_LEVELS], fontsize=9.0)
        ax.grid(axis="y", alpha=0.3, zorder=0)
    ax1.set_ylabel("Material-A ROI Mass Relative RMSE (%)", fontsize=9.2)
    ax1.set_ylim(0, max(summary_by_level[f"dens_{d:.2f}"]["linear_1pt"]["rel_rmse_pct"] for d in DENS_A_LEVELS) * 1.25)
    ax1.set_title("A. Noisy-Holdout Quantitative Thickness RMSE", fontsize=10.0, fontweight="bold")
    ax1.legend(loc="upper right", fontsize=8.0, framealpha=0.95)
    ax2.axhline(0, color="#0f172a", lw=1.0)
    ax2.set_ylabel("Material-A ROI Mass Relative Bias (%)", fontsize=9.2)
    ax2.set_ylim(-25, 48)
    ax2.set_title("B. Noisy-Holdout Systematic Thickness Bias", fontsize=10.0, fontweight="bold")
    plt.tight_layout()
    plt.savefig(OUT_DIR / "noisy_thickness_chart.png", dpi=180)
    plt.close(fig)
    print(f"\nCompleted in {time.perf_counter()-t0:.1f}s -> {OUT_DIR}")


if __name__ == "__main__":
    main()
