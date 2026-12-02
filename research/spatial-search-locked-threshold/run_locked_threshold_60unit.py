#!/usr/bin/env python3
"""
MPIT Locked-Threshold 60-Unit Rerun (Fresh Development Lock + 3 Independent Holdout Sessions).

Addresses Review's audit of 801a620:
  - Freezes every method's detection threshold ONCE on an independent development cohort
    (DEV_SEED = 20261300; 768 dev blanks + 768 dev wrong-material nulls, 0% added drift,
    0.0 bin shift, matching Core's 768-null cutoff partition; order statistic 762/768 =
    99.22nd percentile, max of blank and wrong-material cutoffs).
  - Evaluates those EXACT frozen thresholds (zero recalibration on holdout!) across
    3 completely fresh independent holdout sessions (HOLDOUT_SEEDS = 20261310, 20261320,
    20261330), each with 192 blanks + 192 wrong-material nulls + 72 positives, crossing:
      * 5 signed Band-2 shifts: -1.5, -0.5, 0.0, +0.5, +1.5 detector bins
      * 2 added scan-wide drift levels: 0% (0.80% baseline) and 4% (4.08% quadrature),
        same marginal drift per active band, independent split-band draws
  - Includes air-corrected full-time Band 1 (band1_air) alongside band1_uncorrected,
    band2_uncorrected, and the four 50/50 variants on identical split readings
    (split_uncorrected, split_pin_only, split_air_only, split_pin_and_air).
  - Exact native 60.000-unit elapsed-time ledger (44.528 + 11.132 + 4.340 singles;
    41.056 + 10.264 + 8.680 split; separate 60.000-unit M1 pin calibration).
  - Verified 100.000% outer air-bin clearance (BG_RADIUS = 9.5) at every angle & shift.
  - Reports per-session pass/fail across all three bounds (LCL >= 80%, blank UCL <= 5%,
    wrong-mat UCL <= 5%), exact count of passing sessions (out of 15 at 0% and 15 at 4%),
    paired transitions, and pooled summaries.
"""

import csv
import json
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import numpy as np
from scipy.ndimage import gaussian_filter, shift as nd_shift
from scipy.optimize import minimize_scalar
from scipy.sparse import coo_matrix
from scipy.stats import binomtest
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

OUT_DIR = Path(__file__).resolve().parent / "results"
OUT_DIR.mkdir(parents=True, exist_ok=True)

# ---------------------------------------------------------------------------
# 1. Geometry, Native 60.000-Unit Ledger & Fresh Seeds
# ---------------------------------------------------------------------------

N = 24
N_VIEWS = 60
THETA_DEG = np.linspace(0.0, 180.0, N_VIEWS, endpoint=False)
MU_NOM = np.array([[0.045, 0.015], [0.020, 0.050]], dtype=np.float64)

SEARCH_RADIUS = 7.0
PLACE_RADIUS = SEARCH_RADIUS - 2.0  # 5.0
LOC_RADIUS = 2.0
MIN_SEP = 5.25
BG_RADIUS = 9.5  # Guaranteed clear on bins 0 & 23 across [-1.5, +1.5]
GAUSS_SIGMA = 1.0
READ_NOISE_E = 3.0
OPEN_RATE = 500.0

DIAM_A, DENS_A = 4.0, 0.37
DIAM_B, DENS_B = 4.0, 0.75

# Disjoint Development Lock & Holdout Session Seeds
DEV_SEED = 20261300
N_DEV_NULL = 768          # Matches Core's 768-null cutoff cohort
DEV_ORDER_STAT_IDX = 761  # 0-indexed 762nd of 768 (~99.22nd percentile, matching Core's 762/768 lock)

HOLDOUT_SEEDS = [20261310, 20261320, 20261330]
N_HOLD_NULL = 192
N_HOLD_POS = 72
TRUE_SHIFTS = [-1.5, -0.5, 0.0, 0.5, 1.5]
ADDED_DRIFTS = [0.0, 0.04]
BASE_DRIFT = 0.008

LEDGER_SINGLE = {
    "frame_overhead": 1.24, "band_switch": 0.0, "blank_cycle": 0.1, "angle_move": 3.0,
    "sample_integration": 44.528, "flat_integration": 11.132, "sample_frames": 60, "flat_frames": 2,
    "elapsed": 60.0,
}
LEDGER_SPLIT = {
    "frame_overhead": 2.48, "band_switch": 3.0, "blank_cycle": 0.2, "angle_move": 3.0,
    "sample_integration": 41.056, "flat_integration": 10.264, "sample_frames": 120, "flat_frames": 4,
    "elapsed": 60.0,
}
PIN_CAL_ELAPSED_UNITS = 60.0

for _nm, _ld in (("single", LEDGER_SINGLE), ("split", LEDGER_SPLIT)):
    _tot = (_ld["frame_overhead"] + _ld["band_switch"] + _ld["blank_cycle"]
            + _ld["angle_move"] + _ld["sample_integration"] + _ld["flat_integration"])
    assert abs(_tot - 60.0) < 1e-12

T_SAMPLE_1B = LEDGER_SINGLE["sample_integration"] / N_VIEWS
T_FLAT_1B_FRAME = LEDGER_SINGLE["flat_integration"] / 2.0
T_SAMPLE_2B = LEDGER_SPLIT["sample_integration"] / (2.0 * N_VIEWS)
T_FLAT_2B_FRAME = LEDGER_SPLIT["flat_integration"] / 4.0

METHODS_ORDER = (
    "band1_uncorrected",
    "band1_air",
    "band2_uncorrected",
    "split_uncorrected",
    "split_pin_only",
    "split_air_only",
    "split_pin_and_air",
)


def encode_shift_seed(shift_bins: float) -> tuple:
    sign_code = 0 if shift_bins < 0.0 else (2 if shift_bins > 0.0 else 1)
    mag_milli = int(round(abs(shift_bins) * 1000.0))
    return sign_code, mag_milli


# ---------------------------------------------------------------------------
# 2. Radon, Batched NN-FISTA, Placement Sampler & Stats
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
    return coo_matrix((np.concatenate(vals_l), (np.concatenate(rows_l), np.concatenate(cols_l))),
                      shape=(n * n_ang, n * n), dtype=np.float64).tocsr()


def _grad_reg_batch(x):
    g = np.zeros_like(x)
    dx = x[:, :, 1:, :] - x[:, :, :-1, :]
    g[:, :, :-1, :] -= dx
    g[:, :, 1:, :] += dx
    dy = x[:, 1:, :, :] - x[:, :-1, :, :]
    g[:, :-1, :, :] -= dy
    g[:, 1:, :, :] += dy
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
            Hv += reg_lambda * _grad_reg_batch(v.reshape(2, N, N, 1)).reshape(2, -1)
        L = float(np.linalg.norm(Hv))
        v = Hv / max(L, 1e-12)
    return L * 1.05


def nn_fista_24_batch(att_batch, A, AT, mu, step, reg_lambda=0.04, n_iter=40):
    M = att_batch.shape[0]
    B = mu.shape[0]
    n_pix = A.shape[1]
    y = np.transpose(att_batch.reshape(M, B, -1), (1, 2, 0))
    x = np.zeros((2, n_pix, M), dtype=np.float64)
    z = np.zeros_like(x)
    t = np.ones((1, 1, M), dtype=np.float64)

    for _ in range(n_iter):
        Az0 = A @ z[0]
        Az1 = A @ z[1]
        res = np.empty((B, Az0.shape[0], M), dtype=np.float64)
        for b in range(B):
            res[b] = mu[b, 0] * Az0 + mu[b, 1] * Az1 - y[b]
        gp0 = np.zeros_like(Az0)
        gp1 = np.zeros_like(Az1)
        for b in range(B):
            gp0 += mu[b, 0] * res[b]
            gp1 += mu[b, 1] * res[b]
        grad = np.empty_like(x)
        grad[0] = AT @ gp0
        grad[1] = AT @ gp1
        if reg_lambda > 0:
            grad += reg_lambda * _grad_reg_batch(z.reshape(2, N, N, M)).reshape(2, n_pix, M)
        xn = np.maximum(z - step * grad, 0.0)
        tn = 0.5 * (1.0 + np.sqrt(1.0 + 4.0 * t * t))
        restart = np.sum((z - xn) * (xn - x), axis=(0, 1), keepdims=True) > 0.0
        tn = np.where(restart, 1.0, tn)
        z = np.where(restart, xn, xn + ((t - 1.0) / tn) * (xn - x))
        x, t = xn, tn

    return np.transpose(x.reshape(2, N, N, M), (3, 0, 1, 2))


def _draw_uniform_disk(rng, radius, n):
    r = radius * np.sqrt(rng.uniform(0.0, 1.0, size=n))
    ang = rng.uniform(0.0, 2.0 * np.pi, size=n)
    return np.column_stack([r * np.cos(ang), r * np.sin(ang)])


def sample_feasible_pairs(rng, n_pairs, radius=PLACE_RADIUS, min_sep=MIN_SEP):
    pairs = []
    batch = max(64, n_pairs * 2)
    while len(pairs) < n_pairs:
        ca_c = _draw_uniform_disk(rng, radius, batch)
        cb_c = _draw_uniform_disk(rng, radius, batch)
        ok = np.flatnonzero(np.hypot(ca_c[:, 0] - cb_c[:, 0], ca_c[:, 1] - cb_c[:, 1]) >= min_sep)
        for idx in ok:
            pairs.append((ca_c[idx], cb_c[idx]))
            if len(pairs) == n_pairs:
                break
    return pairs


def wilson_ci(k, n, z=1.959963984540054):
    if n == 0:
        return (0.0, 1.0)
    p = k / n
    denom = 1.0 + z * z / n
    center = (p + z * z / (2.0 * n)) / denom
    half = z * np.sqrt((p * (1.0 - p) + z * z / (4.0 * n)) / n) / denom
    return (max(0.0, center - half), min(1.0, center + half))


def exact_mcnemar_p(n01, n10):
    n_disc = n01 + n10
    if n_disc == 0:
        return 1.0
    return float(binomtest(min(n01, n10), n_disc, 0.5, alternative="two-sided").pvalue)


# ---------------------------------------------------------------------------
# 3. Forward Model, Pin Calibration, Ratio Simulator & Transforms
# ---------------------------------------------------------------------------

def forward_transmittance_5subray(center_a, center_b, band2_shift_bins=0.0):
    sub = np.linspace(-0.4, 0.4, 5)
    s_centers = np.arange(N, dtype=np.float64) - (N - 1) / 2.0
    s_base = (s_centers[:, None] + sub[None, :]).ravel()
    t = np.deg2rad(THETA_DEG)

    trans_out = np.empty((2, N, N_VIEWS), dtype=np.float64)
    for b_idx, s_shift in ((0, 0.0), (1, band2_shift_bins)):
        s_sub = s_base - s_shift
        bg_chord = 2.0 * np.sqrt(np.maximum(0.0, BG_RADIUS ** 2 - s_sub[:, None] ** 2))
        pA = np.broadcast_to(0.08 * bg_chord, (N * 5, N_VIEWS)).copy()
        pB = np.broadcast_to(0.08 * bg_chord, (N * 5, N_VIEWS)).copy()
        if center_a is not None:
            xa, ya = center_a
            dist = s_sub[:, None] - (xa * np.cos(t) - ya * np.sin(t))[None, :]
            pA += DENS_A * 2.0 * np.sqrt(np.maximum(0.0, (DIAM_A / 2.0) ** 2 - dist ** 2))
        if center_b is not None:
            xb, yb = center_b
            dist = s_sub[:, None] - (xb * np.cos(t) - yb * np.sin(t))[None, :]
            pB += DENS_B * 2.0 * np.sqrt(np.maximum(0.0, (DIAM_B / 2.0) ** 2 - dist ** 2))
        od = MU_NOM[b_idx, 0] * pA + MU_NOM[b_idx, 1] * pB
        trans_out[b_idx] = np.exp(-od).reshape(N, 5, N_VIEWS).mean(axis=1)
    return trans_out


def audit_air_bin_clearance():
    report = {}
    worst_pos = ((5.0, 0.0), (-5.0, 0.0))
    for sh in TRUE_SHIFTS:
        tr_bl = forward_transmittance_5subray(None, None, band2_shift_bins=sh)
        tr_wp = forward_transmittance_5subray(worst_pos[0], worst_pos[1], band2_shift_bins=sh)
        assert np.all(tr_bl[:, [0, N - 1], :] == 1.0) and np.all(tr_wp[:, [0, N - 1], :] == 1.0)
        sub = np.linspace(-0.4, 0.4, 5)
        min_r = float(min(np.min(np.abs((-(N - 1) / 2.0 + sub) - sh)),
                          np.min(np.abs((+(N - 1) / 2.0 + sub) - sh))))
        report[f"shift_{sh:+.1f}"] = {"min_air_trans": 1.0, "clearance_margin_pitches": round(min_r - BG_RADIUS, 3)}
    return report


def calibrate_shift_from_pin_m1(true_shift_bins, added_drift_std, session_seed):
    sign_c, mag_m = encode_shift_seed(true_shift_bins)
    drift_m = int(round(added_drift_std * 10000))
    ss = np.random.SeedSequence([session_seed, 9002, sign_c, mag_m, drift_m])
    rng_geom, rng_drift, rng_ss, rng_sr, rng_fs, rng_fr = [np.random.default_rng(c) for c in ss.spawn(6)]

    ang_p = float(rng_geom.uniform(0.0, 2.0 * np.pi))
    rad_p = float(rng_geom.uniform(2.5, 4.5))
    pin_xy = (rad_p * np.cos(ang_p), rad_p * np.sin(ang_p))

    sub = np.linspace(-0.4, 0.4, 5)
    s_centers = np.arange(N, dtype=np.float64) - (N - 1) / 2.0
    s_base = (s_centers[:, None] + sub[None, :]).ravel()
    t = np.deg2rad(THETA_DEG)

    trans = np.empty((2, N, N_VIEWS), dtype=np.float64)
    for b_idx, s_shift in ((0, 0.0), (1, true_shift_bins)):
        s_sub = s_base - s_shift
        bg_chord = 2.0 * np.sqrt(np.maximum(0.0, BG_RADIUS ** 2 - s_sub[:, None] ** 2))
        dist = s_sub[:, None] - (pin_xy[0] * np.cos(t) - pin_xy[1] * np.sin(t))[None, :]
        pin_chord = 2.0 * np.sqrt(np.maximum(0.0, 1.0 ** 2 - dist ** 2))
        pA = np.broadcast_to(0.08 * bg_chord, (N * 5, N_VIEWS)) + 4.0 * pin_chord
        pB = np.broadcast_to(0.08 * bg_chord, (N * 5, N_VIEWS)) + 4.0 * pin_chord
        od = MU_NOM[b_idx, 0] * pA + MU_NOM[b_idx, 1] * pB
        trans[b_idx] = np.exp(-od).reshape(N, 5, N_VIEWS).mean(axis=1)

    n_open = OPEN_RATE * T_SAMPLE_2B
    n_flat_f = OPEN_RATE * T_FLAT_2B_FRAME
    sig_d = np.hypot(BASE_DRIFT, added_drift_std)
    res_drift = rng_drift.normal(0.0, sig_d, size=(2, 1, 1))
    lam_s = np.maximum(n_open * trans * (1.0 + res_drift), 1.0)
    lam_f = np.maximum(n_flat_f * np.ones((2, N, 2)), 1.0)
    cnt_s = rng_ss.poisson(lam_s) + rng_sr.normal(0.0, READ_NOISE_E, size=lam_s.shape)
    cnt_f = rng_fs.poisson(lam_f) + rng_fr.normal(0.0, READ_NOISE_E, size=lam_f.shape)
    att = -np.log(np.clip((cnt_s / n_open) / np.maximum(cnt_f.mean(axis=2, keepdims=True) / n_flat_f, 1e-6), 1e-4, 2.0))

    a0 = att[0] - att[0].mean(axis=0, keepdims=True)
    a1 = att[1] - att[1].mean(axis=0, keepdims=True)

    def loss(delta):
        s1 = nd_shift(a1, shift=(-delta, 0.0), order=3, mode="nearest")
        alpha = np.sum(a0 * s1) / max(np.sum(s1 * s1), 1e-12)
        return float(np.mean((a0 - alpha * s1) ** 2))

    res = minimize_scalar(loss, bounds=(-3.5, 3.5), method="bounded")
    return {
        "pin_xy": [round(pin_xy[0], 3), round(pin_xy[1], 3)],
        "true_shift_bins": float(true_shift_bins),
        "est_shift_bins": round(float(res.x), 5),
        "error_bins": round(float(res.x - true_shift_bins), 5),
    }


def simulate_ratio(trans_2b, session_seed, split_code, spec_id, arm_mode, added_drift_std):
    arm_code = {"band1": 1, "band2": 2, "split50": 3}[arm_mode]
    drift_m = int(round(added_drift_std * 10000))
    ss = np.random.SeedSequence([session_seed, split_code, spec_id, arm_code, drift_m])
    rng_d, rng_ss, rng_sr, rng_fs, rng_fr = [np.random.default_rng(c) for c in ss.spawn(5)]
    sig_d = np.hypot(BASE_DRIFT, added_drift_std)

    if arm_mode in ("band1", "band2"):
        b_idx = 0 if arm_mode == "band1" else 1
        t_sel = trans_2b[b_idx:b_idx + 1]
        n_open = OPEN_RATE * T_SAMPLE_1B
        n_flat_f = OPEN_RATE * T_FLAT_1B_FRAME
        drift = rng_d.normal(0.0, sig_d, size=(1, 1, 1))
        lam_s = np.maximum(n_open * t_sel * (1.0 + drift), 1.0)
        lam_f = np.maximum(n_flat_f * np.ones((1, N, 2)), 1.0)
    else:
        n_open = OPEN_RATE * T_SAMPLE_2B
        n_flat_f = OPEN_RATE * T_FLAT_2B_FRAME
        drift = rng_d.normal(0.0, sig_d, size=(2, 1, 1))
        lam_s = np.maximum(n_open * trans_2b * (1.0 + drift), 1.0)
        lam_f = np.maximum(n_flat_f * np.ones((2, N, 2)), 1.0)

    cnt_s = rng_ss.poisson(lam_s) + rng_sr.normal(0.0, READ_NOISE_E, size=lam_s.shape)
    cnt_f = rng_fs.poisson(lam_f) + rng_fr.normal(0.0, READ_NOISE_E, size=lam_f.shape)
    return (cnt_s / n_open) / np.maximum(cnt_f.mean(axis=2, keepdims=True) / n_flat_f, 1e-6)


def ratio_to_att(ratio_batch, use_air_norm=False, shift_b2=0.0):
    r = ratio_batch
    if use_air_norm:
        air_scale = np.mean(r[:, :, [0, N - 1], :], axis=(2, 3), keepdims=True)
        r = r / np.maximum(air_scale, 0.5)
    att = -np.log(np.clip(r, 1e-4, 2.0))
    if shift_b2 != 0.0:
        out = att.copy()
        for i in range(out.shape[0]):
            out[i, 1] = nd_shift(out[i, 1], shift=(-shift_b2, 0.0), order=3, mode="nearest")
        return out
    return att


def score_recons(rec_batch, xx, yy, search_mask):
    M = rec_batch.shape[0]
    peaks = np.empty(M, dtype=np.float64)
    pxys = np.empty((M, 2), dtype=np.float64)
    for i in range(M):
        sm = gaussian_filter(rec_batch[i, 0], sigma=GAUSS_SIGMA)
        sm_m = np.where(search_mask, sm, -np.inf)
        idx = int(np.argmax(sm_m))
        ry, rx = divmod(idx, N)
        peaks[i] = float(sm[ry, rx])
        pxys[i, 0] = xx[ry, rx]
        pxys[i, 1] = yy[ry, rx]
    return peaks, pxys


# ---------------------------------------------------------------------------
# 4. Freeze Thresholds ONCE on Independent Development Cohort (DEV_SEED)
# ---------------------------------------------------------------------------

def calibrate_frozen_thresholds(A, AT, steps, xx, yy, search_mask):
    """
    Freeze each method's detection threshold ONCE on an independent 768-blank +
    768-wrong-material development cohort (DEV_SEED = 20261300) at baseline
    (shift = 0.0, added_drift = 0.0), using order statistic 762/768 (~99.22nd pct).
    """
    step_b1, step_b2, step_sp = steps
    g_rng = np.random.default_rng(DEV_SEED)
    dev_bm_cbs = [cb for _, cb in sample_feasible_pairs(g_rng, N_DEV_NULL)]
    dev_bl_g = [(None, None)] * N_DEV_NULL
    dev_bm_g = [(None, cb) for cb in dev_bm_cbs]

    def build_dev(glist, scode):
        M = len(glist)
        r_b1 = np.empty((M, 1, N, N_VIEWS), dtype=np.float64)
        r_b2 = np.empty((M, 1, N, N_VIEWS), dtype=np.float64)
        r_sp = np.empty((M, 2, N, N_VIEWS), dtype=np.float64)
        for i, (ca, cb) in enumerate(glist):
            tr = forward_transmittance_5subray(ca, cb, band2_shift_bins=0.0)
            r_b1[i] = simulate_ratio(tr, DEV_SEED, scode, i, "band1", 0.0)
            r_b2[i] = simulate_ratio(tr, DEV_SEED, scode, i, "band2", 0.0)
            r_sp[i] = simulate_ratio(tr, DEV_SEED, scode, i, "split50", 0.0)
        return r_b1, r_b2, r_sp

    bl_b1, bl_b2, bl_sp = build_dev(dev_bl_g, 10)
    bm_b1, bm_b2, bm_sp = build_dev(dev_bm_g, 11)

    # Pin calibration on dev baseline (0.0 shift) for pin-registered methods
    dev_pin = calibrate_shift_from_pin_m1(0.0, 0.0, DEV_SEED)
    dev_est_sh = dev_pin["est_shift_bins"]

    configs = {
        "band1_uncorrected": (MU_NOM[0:1], step_b1, ratio_to_att(bl_b1, False, 0.0), ratio_to_att(bm_b1, False, 0.0)),
        "band1_air":         (MU_NOM[0:1], step_b1, ratio_to_att(bl_b1, True, 0.0),  ratio_to_att(bm_b1, True, 0.0)),
        "band2_uncorrected": (MU_NOM[1:2], step_b2, ratio_to_att(bl_b2, False, 0.0), ratio_to_att(bm_b2, False, 0.0)),
        "split_uncorrected": (MU_NOM,      step_sp, ratio_to_att(bl_sp, False, 0.0), ratio_to_att(bm_sp, False, 0.0)),
        "split_pin_only":    (MU_NOM,      step_sp, ratio_to_att(bl_sp, False, dev_est_sh), ratio_to_att(bm_sp, False, dev_est_sh)),
        "split_air_only":    (MU_NOM,      step_sp, ratio_to_att(bl_sp, True, 0.0),  ratio_to_att(bm_sp, True, 0.0)),
        "split_pin_and_air": (MU_NOM,      step_sp, ratio_to_att(bl_sp, True, dev_est_sh),  ratio_to_att(bm_sp, True, dev_est_sh)),
    }

    frozen = {}
    for mname, (mu_m, step_m, att_bl, att_bm) in configs.items():
        pk_bl, _ = score_recons(nn_fista_24_batch(att_bl, A, AT, mu_m, step_m), xx, yy, search_mask)
        pk_bm, _ = score_recons(nn_fista_24_batch(att_bm, A, AT, mu_m, step_m), xx, yy, search_mask)
        thr_bl = float(np.sort(pk_bl)[DEV_ORDER_STAT_IDX])
        thr_bm = float(np.sort(pk_bm)[DEV_ORDER_STAT_IDX])
        frozen[mname] = {
            "threshold": round(max(thr_bl, thr_bm), 6),
            "thr_blank": round(thr_bl, 6),
            "thr_wrong_mat": round(thr_bm, 6),
            "driver": "wrong_material" if thr_bm >= thr_bl else "blank",
        }
    return frozen, dev_pin


# ---------------------------------------------------------------------------
# 5. Evaluate Frozen Thresholds on One Drift Slice (3 Holdout Sessions x 5 Shifts)
# ---------------------------------------------------------------------------

def eval_drift_slice(args):
    added_drift, frozen = args
    A = build_radon_matrix(N, THETA_DEG)
    AT = A.T.tocsr()
    step_b1 = 1.0 / precompute_fista_L(A, MU_NOM[0:1], reg_lambda=0.04)
    step_b2 = 1.0 / precompute_fista_L(A, MU_NOM[1:2], reg_lambda=0.04)
    step_sp = 1.0 / precompute_fista_L(A, MU_NOM, reg_lambda=0.04)

    yy, xx = np.indices((N, N), dtype=np.float64)
    xx = xx - (N - 1) / 2.0
    yy = yy - (N - 1) / 2.0
    search_mask = (xx ** 2 + yy ** 2) <= (SEARCH_RADIUS + 2.0) ** 2

    def score_holdout(mname, mu_m, step_m, h_bl, h_bm, h_pos, hold_pos_pairs):
        thr = frozen[mname]["threshold"]
        pk_bl, _ = score_recons(nn_fista_24_batch(h_bl, A, AT, mu_m, step_m), xx, yy, search_mask)
        pk_bm, _ = score_recons(nn_fista_24_batch(h_bm, A, AT, mu_m, step_m), xx, yy, search_mask)
        fa_bl = int(np.sum(pk_bl > thr))
        fa_bm = int(np.sum(pk_bm > thr))

        pk_pos, pxy_pos = score_recons(nn_fista_24_batch(h_pos, A, AT, mu_m, step_m), xx, yy, search_mask)
        hits = [
            int(bool(pk_pos[i] > thr) and float(np.hypot(pxy_pos[i, 0] - ca[0], pxy_pos[i, 1] - ca[1])) <= LOC_RADIUS)
            for i, (ca, _) in enumerate(hold_pos_pairs)
        ]
        n_loc = int(sum(hits))
        ci_l = wilson_ci(n_loc, N_HOLD_POS)
        ci_bl = wilson_ci(fa_bl, N_HOLD_NULL)
        ci_bm = wilson_ci(fa_bm, N_HOLD_NULL)
        clears_loc = bool(ci_l[0] >= 0.80)
        clears_bl = bool(ci_bl[1] <= 0.05)
        clears_bm = bool(ci_bm[1] <= 0.05)
        return {
            "threshold": thr,
            "loc_hits": n_loc, "loc_total": N_HOLD_POS,
            "loc_rate_pct": round(100.0 * n_loc / N_HOLD_POS, 1),
            "loc_ci95_pct": [round(100.0 * ci_l[0], 1), round(100.0 * ci_l[1], 1)],
            "fa_blank": fa_bl, "fa_blank_pct": round(100.0 * fa_bl / N_HOLD_NULL, 2),
            "fa_blank_ucl_pct": round(100.0 * ci_bl[1], 2),
            "fa_wrong_mat": fa_bm, "fa_wrong_mat_pct": round(100.0 * fa_bm / N_HOLD_NULL, 2),
            "fa_wrong_mat_ucl_pct": round(100.0 * ci_bm[1], 2),
            "clears_loc_lcl_80": clears_loc,
            "clears_blank_ucl_5": clears_bl,
            "clears_wrong_mat_ucl_5": clears_bm,
            "clears_all_three": bool(clears_loc and clears_bl and clears_bm),
        }, hits

    session_runs = []
    spec_rows = []

    for s_id, s_seed in enumerate(HOLDOUT_SEEDS):
        g_rng = np.random.default_rng(s_seed)
        hold_bm_cbs = [cb for _, cb in sample_feasible_pairs(g_rng, N_HOLD_NULL)]
        hold_pos_pairs = sample_feasible_pairs(g_rng, N_HOLD_POS)
        hold_bl_g = [(None, None)] * N_HOLD_NULL
        hold_bm_g = [(None, cb) for cb in hold_bm_cbs]

        # Band 1 (uncorrected + air-corrected) is shift-invariant -> compute ONCE per (session, drift)
        def build_b1(glist, scode):
            out = np.empty((len(glist), 1, N, N_VIEWS), dtype=np.float64)
            for i, (ca, cb) in enumerate(glist):
                tr = forward_transmittance_5subray(ca, cb, band2_shift_bins=0.0)
                out[i] = simulate_ratio(tr, s_seed, scode, i, "band1", added_drift)
            return out

        h_bl_b1 = build_b1(hold_bl_g, 20)
        h_bm_b1 = build_b1(hold_bm_g, 21)
        h_pos_b1 = build_b1(hold_pos_pairs, 30)

        b1_unc_s, b1_unc_h = score_holdout("band1_uncorrected", MU_NOM[0:1], step_b1,
                                           ratio_to_att(h_bl_b1, False), ratio_to_att(h_bm_b1, False),
                                           ratio_to_att(h_pos_b1, False), hold_pos_pairs)
        b1_air_s, b1_air_h = score_holdout("band1_air", MU_NOM[0:1], step_b1,
                                           ratio_to_att(h_bl_b1, True), ratio_to_att(h_bm_b1, True),
                                           ratio_to_att(h_pos_b1, True), hold_pos_pairs)

        for sh in TRUE_SHIFTS:
            pin_cal = calibrate_shift_from_pin_m1(sh, added_drift, s_seed)
            est_sh = pin_cal["est_shift_bins"]

            def build_b2_sp(glist, scode):
                M = len(glist)
                r_b2 = np.empty((M, 1, N, N_VIEWS), dtype=np.float64)
                r_sp = np.empty((M, 2, N, N_VIEWS), dtype=np.float64)
                for i, (ca, cb) in enumerate(glist):
                    tr = forward_transmittance_5subray(ca, cb, band2_shift_bins=sh)
                    r_b2[i] = simulate_ratio(tr, s_seed, scode, i, "band2", added_drift)
                    r_sp[i] = simulate_ratio(tr, s_seed, scode, i, "split50", added_drift)
                return r_b2, r_sp

            h_bl_b2, h_bl_sp = build_b2_sp(hold_bl_g, 20)
            h_bm_b2, h_bm_sp = build_b2_sp(hold_bm_g, 21)
            h_pos_b2, h_pos_sp = build_b2_sp(hold_pos_pairs, 30)

            b2_s, b2_h = score_holdout("band2_uncorrected", MU_NOM[1:2], step_b2,
                                       ratio_to_att(h_bl_b2, False), ratio_to_att(h_bm_b2, False),
                                       ratio_to_att(h_pos_b2, False), hold_pos_pairs)

            m_summs = {"band1_uncorrected": b1_unc_s, "band1_air": b1_air_s, "band2_uncorrected": b2_s}
            m_hits = {"band1_uncorrected": b1_unc_h, "band1_air": b1_air_h, "band2_uncorrected": b2_h}

            for vname, (use_air, sh_v) in (
                ("split_uncorrected", (False, 0.0)),
                ("split_pin_only",    (False, est_sh)),
                ("split_air_only",    (True, 0.0)),
                ("split_pin_and_air", (True, est_sh)),
            ):
                vs, vh = score_holdout(vname, MU_NOM, step_sp,
                                       ratio_to_att(h_bl_sp, use_air, sh_v),
                                       ratio_to_att(h_bm_sp, use_air, sh_v),
                                       ratio_to_att(h_pos_sp, use_air, sh_v), hold_pos_pairs)
                m_summs[vname] = vs
                m_hits[vname] = vh

            def pstat(m_new, m_old):
                hn, ho = np.array(m_hits[m_new]), np.array(m_hits[m_old])
                rec = int(np.sum((ho == 0) & (hn == 1)))
                lst = int(np.sum((ho == 1) & (hn == 0)))
                return {"recovered_0_to_1": rec, "lost_1_to_0": lst, "net_gain": rec - lst,
                        "mcnemar_exact_p": round(exact_mcnemar_p(rec, lst), 5)}

            paired = {
                "pin_and_air_vs_uncorrected": pstat("split_pin_and_air", "split_uncorrected"),
                "pin_and_air_vs_band1_air": pstat("split_pin_and_air", "band1_air"),
                "band1_air_vs_band1_unc": pstat("band1_air", "band1_uncorrected"),
            }

            session_runs.append({
                "added_drift_pct": int(round(added_drift * 100)),
                "session_id": s_id, "session_seed": s_seed, "true_shift_bins": sh,
                "pin_calibration": pin_cal, "methods": m_summs, "paired": paired,
            })

            for i in range(N_HOLD_POS):
                spec_rows.append({
                    "added_drift_pct": int(round(added_drift * 100)),
                    "session_id": s_id, "session_seed": s_seed, "true_shift_bins": sh,
                    "specimen_id": i,
                    **{f"{mn}_loc": m_hits[mn][i] for mn in METHODS_ORDER},
                })

            b = m_summs["split_pin_and_air"]
            b1a = m_summs["band1_air"]
            print(
                f"drift={int(added_drift*100)}% S{s_id} sh={sh:+4.1f} | "
                f"B1unc={m_summs['band1_uncorrected']['loc_hits']:2d} B1air={b1a['loc_hits']:2d} (pass={int(b1a['clears_all_three'])}) | "
                f"Unc={m_summs['split_uncorrected']['loc_hits']:2d} Pin={m_summs['split_pin_only']['loc_hits']:2d} "
                f"Air={m_summs['split_air_only']['loc_hits']:2d} Both={b['loc_hits']:2d}/72 "
                f"[LCL={b['loc_ci95_pct'][0]:.1f}%, FA_UCL={b['fa_blank_ucl_pct']:.1f}/{b['fa_wrong_mat_ucl_pct']:.1f}%, PASS={b['clears_all_three']}]",
                flush=True,
            )

    return session_runs, spec_rows


def main():
    t0 = time.perf_counter()
    print("=== MPIT Locked-Threshold 60-Unit Rerun (Dev Lock 20261300 + 3 Holdout Sessions) ===")
    clearance = audit_air_bin_clearance()
    A = build_radon_matrix(N, THETA_DEG)
    AT = A.T.tocsr()
    steps = (
        1.0 / precompute_fista_L(A, MU_NOM[0:1], reg_lambda=0.04),
        1.0 / precompute_fista_L(A, MU_NOM[1:2], reg_lambda=0.04),
        1.0 / precompute_fista_L(A, MU_NOM, reg_lambda=0.04),
    )
    yy, xx = np.indices((N, N), dtype=np.float64)
    xx = xx - (N - 1) / 2.0
    yy = yy - (N - 1) / 2.0
    search_mask = (xx ** 2 + yy ** 2) <= (SEARCH_RADIUS + 2.0) ** 2

    frozen, dev_pin = calibrate_frozen_thresholds(A, AT, steps, xx, yy, search_mask)
    print("\nFrozen Development Thresholds (DEV_SEED=20261300, order stat 762/768):")
    for k, v in frozen.items():
        print(f"  {k:20s}: thr={v['threshold']:.6f} (bl={v['thr_blank']:.6f}, bm={v['thr_wrong_mat']:.6f}, driver={v['driver']})")
    (OUT_DIR / "frozen_thresholds.json").write_text(json.dumps({
        "dev_seed": DEV_SEED, "n_dev_null_per_type": N_DEV_NULL,
        "order_stat_1based": DEV_ORDER_STAT_IDX + 1, "dev_pin_cal": dev_pin, "thresholds": frozen,
    }, indent=2), encoding="utf-8")

    all_runs = []
    all_specs = []
    with ProcessPoolExecutor(max_workers=2) as ex:
        for sr, sp in ex.map(eval_drift_slice, [(d, frozen) for d in ADDED_DRIFTS]):
            all_runs.extend(sr)
            all_specs.extend(sp)

    # Compute individual session pass counts (out of 15 per drift level) and pooled summaries
    pass_counts = {}
    pooled = {}
    for dr in ADDED_DRIFTS:
        dp = int(round(dr * 100))
        d_runs = [r for r in all_runs if r["added_drift_pct"] == dp]
        pass_counts[f"drift_{dp}pct"] = {
            mn: {
                "sessions_passing_all_three": sum(1 for r in d_runs if r["methods"][mn]["clears_all_three"]),
                "total_session_shift_cells": len(d_runs),
                "passing_cells": [
                    f"S{r['session_id']}_sh{r['true_shift_bins']:+.1f}"
                    for r in d_runs if r["methods"][mn]["clears_all_three"]
                ],
            }
            for mn in METHODS_ORDER
        }
        for sh in TRUE_SHIFTS:
            ck = f"drift_{dp}pct_shift_{sh:+.1f}"
            runs = [r for r in d_runs if r["true_shift_bins"] == sh]
            m_pool = {}
            for mn in METHODS_ORDER:
                hits = sum(r["methods"][mn]["loc_hits"] for r in runs)
                tot = sum(r["methods"][mn]["loc_total"] for r in runs)
                fa_bl = sum(r["methods"][mn]["fa_blank"] for r in runs)
                fa_bm = sum(r["methods"][mn]["fa_wrong_mat"] for r in runs)
                n_null = N_HOLD_NULL * len(runs)
                ci_l = wilson_ci(hits, tot)
                ci_bl = wilson_ci(fa_bl, n_null)
                ci_bm = wilson_ci(fa_bm, n_null)
                m_pool[mn] = {
                    "loc_hits": hits, "loc_total": tot,
                    "loc_rate_pct": round(100.0 * hits / tot, 1),
                    "loc_ci95_pct": [round(100.0 * ci_l[0], 1), round(100.0 * ci_l[1], 1)],
                    "fa_blank": fa_bl, "fa_blank_ucl_pct": round(100.0 * ci_bl[1], 2),
                    "fa_wrong_mat": fa_bm, "fa_wrong_mat_ucl_pct": round(100.0 * ci_bm[1], 2),
                    "clears_all_three_pooled": bool(ci_l[0] >= 0.80 and ci_bl[1] <= 0.05 and ci_bm[1] <= 0.05),
                    "individual_sessions_passing": sum(1 for r in runs if r["methods"][mn]["clears_all_three"]),
                }
            p_pool = {}
            for pk in ("pin_and_air_vs_uncorrected", "pin_and_air_vs_band1_air", "band1_air_vs_band1_unc"):
                rec = sum(r["paired"][pk]["recovered_0_to_1"] for r in runs)
                lst = sum(r["paired"][pk]["lost_1_to_0"] for r in runs)
                p_pool[pk] = {"recovered_0_to_1": rec, "lost_1_to_0": lst, "net_gain": rec - lst,
                              "mcnemar_exact_p": round(exact_mcnemar_p(rec, lst), 6)}
            pooled[ck] = {"added_drift_pct": dp, "true_shift_bins": sh, "methods": m_pool, "paired": p_pool}

    print("\n=== INDIVIDUAL SESSION PASS COUNTS (out of 15 session x shift cells per drift level) ===")
    for dk, dv in pass_counts.items():
        print(f"  {dk}:")
        for mn in METHODS_ORDER:
            print(f"    {mn:20s}: {dv[mn]['sessions_passing_all_three']:2d}/15")

    print("\n=== POOLED HOLDOUT SUMMARY (n = 216 Positives, 576 Nulls/Type per Cell) ===")
    for ck, cv in pooled.items():
        m = cv["methods"]
        b = m["split_pin_and_air"]
        b1a = m["band1_air"]
        p_b1a = cv["paired"]["pin_and_air_vs_band1_air"]
        print(
            f"{ck:23s} | B1unc={m['band1_uncorrected']['loc_rate_pct']:5.1f}% B1air={b1a['loc_rate_pct']:5.1f}% (FA={b1a['fa_blank_ucl_pct']:.1f}/{b1a['fa_wrong_mat_ucl_pct']:.1f}%, PoolPass={b1a['clears_all_three_pooled']}) | "
            f"Unc={m['split_uncorrected']['loc_rate_pct']:5.1f}% Both={b['loc_rate_pct']:5.1f}% [{b['loc_ci95_pct'][0]:.1f}-{b['loc_ci95_pct'][1]:.1f}] "
            f"(FA={b['fa_blank_ucl_pct']:.1f}/{b['fa_wrong_mat_ucl_pct']:.1f}%, PoolPass={b['clears_all_three_pooled']}, SessPass={b['individual_sessions_passing']}/3) | "
            f"Both vs B1air: +{p_b1a['recovered_0_to_1']}/-{p_b1a['lost_1_to_0']} (p={p_b1a['mcnemar_exact_p']:.5f})"
        )

    # Save per-session CSV, specimen CSV, and JSON summary
    with (OUT_DIR / "per_session_results.csv").open("w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["added_drift_pct", "session_id", "session_seed", "true_shift_bins", "est_shift_bins",
                    "method", "threshold", "loc_hits", "loc_rate_pct", "loc_lcl95_pct",
                    "fa_blank", "fa_blank_ucl_pct", "fa_wrong_mat", "fa_wrong_mat_ucl_pct", "clears_all_three"])
        for r in all_runs:
            for mn in METHODS_ORDER:
                m = r["methods"][mn]
                w.writerow([
                    r["added_drift_pct"], r["session_id"], r["session_seed"], r["true_shift_bins"],
                    r["pin_calibration"]["est_shift_bins"], mn, m["threshold"],
                    m["loc_hits"], m["loc_rate_pct"], m["loc_ci95_pct"][0],
                    m["fa_blank"], m["fa_blank_ucl_pct"], m["fa_wrong_mat"], m["fa_wrong_mat_ucl_pct"],
                    m["clears_all_three"],
                ])

    with (OUT_DIR / "locked_specimen_results.csv").open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(all_specs[0].keys()))
        w.writeheader()
        w.writerows(all_specs)

    summary = {
        "experiment": "mpit_locked_threshold_60unit",
        "elapsed_s": round(time.perf_counter() - t0, 2),
        "dev_seed": DEV_SEED, "n_dev_null_per_type": N_DEV_NULL,
        "dev_order_stat_1based": DEV_ORDER_STAT_IDX + 1,
        "holdout_seeds": HOLDOUT_SEEDS,
        "frozen_thresholds": frozen,
        "time_ledger": {"single_band": LEDGER_SINGLE, "split_50_50": LEDGER_SPLIT, "pin_cal_separate_units": PIN_CAL_ELAPSED_UNITS},
        "air_bin_clearance": clearance,
        "individual_session_pass_counts": pass_counts,
        "pooled_by_cell": pooled,
        "per_session_runs": all_runs,
    }
    (OUT_DIR / "locked_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")

    # Build 2-panel comparison chart including Band 1 (Air-Corrected)
    fig, axes = plt.subplots(1, 2, figsize=(13.2, 5.7), dpi=180, sharey=True)
    x = np.arange(len(TRUE_SHIFTS))
    w = 0.13
    series = [
        ("band1_uncorrected", "Band 1 Uncorr.", "#94a3b8", -2.5 * w),
        ("band1_air",         "Band 1 + Air",   "#475569", -1.5 * w),
        ("split_uncorrected", "50/50 Uncorr.",  "#dc2626", -0.5 * w),
        ("split_pin_only",    "50/50 Pin Only", "#d97706", +0.5 * w),
        ("split_air_only",    "50/50 Air Only", "#0284c7", +1.5 * w),
        ("split_pin_and_air", "50/50 Pin+Air",  "#059669", +2.5 * w),
    ]
    for ax, dr, title in zip(axes, ADDED_DRIFTS, ["A. 0% Added Drift (Locked Dev Thresholds)", "B. 4% Added Independent Drift (Locked Dev Thresholds)"]):
        dp = int(round(dr * 100))
        for mk, ml, mc, off in series:
            vals = [pooled[f"drift_{dp}pct_shift_{s:+.1f}"]["methods"][mk]["loc_rate_pct"] for s in TRUE_SHIFTS]
            lo = [vals[i] - pooled[f"drift_{dp}pct_shift_{s:+.1f}"]["methods"][mk]["loc_ci95_pct"][0] for i, s in enumerate(TRUE_SHIFTS)]
            hi = [pooled[f"drift_{dp}pct_shift_{s:+.1f}"]["methods"][mk]["loc_ci95_pct"][1] - vals[i] for i, s in enumerate(TRUE_SHIFTS)]
            ax.bar(x + off, vals, w * 0.92, yerr=[lo, hi], capsize=2.0,
                   error_kw={"elinewidth": 0.8, "ecolor": "#1e293b"},
                   label=ml, color=mc, alpha=0.92, zorder=3)
        ax.axhline(80.0, color="#0f172a", ls="--", lw=1.1, alpha=0.8, label="80% LCL Floor", zorder=2)
        ax.set_xticks(x)
        ax.set_xticklabels([f"{s:+.1f}" for s in TRUE_SHIFTS], fontsize=9.0)
        ax.set_xlabel("Band-2 Shift (detector bins)", fontsize=9.2)
        ax.set_ylim(0, 108)
        ax.set_title(title, fontsize=10.2, fontweight="bold", pad=10)
        ax.grid(axis="y", alpha=0.3, zorder=0)
    axes[0].set_ylabel("Correct Localization Rate (%, +/- 95% Wilson CI)", fontsize=9.5)
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="upper center", bbox_to_anchor=(0.5, 0.99), ncol=7, fontsize=8.0, framealpha=0.95)
    plt.tight_layout(rect=[0, 0, 1, 0.92])
    plt.savefig(OUT_DIR / "locked_threshold_chart.png", dpi=180)
    plt.close(fig)
    print(f"\nCompleted in {time.perf_counter()-t0:.1f}s -> {OUT_DIR}")


if __name__ == "__main__":
    main()
