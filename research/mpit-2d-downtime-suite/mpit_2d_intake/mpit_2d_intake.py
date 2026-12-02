"""
mpit_2d_intake — Standalone 2D Parallel-Beam Optical Tomography Intake, QC,
Pin-Registration & Locked-Threshold Scoring Module.

Designed as clean, dependency-minimal engineering scaffolding (NumPy + SciPy only)
ready for future physical 2D rig exports without altering any locked research baselines.
"""

from dataclasses import dataclass
import json
from pathlib import Path
import numpy as np
from scipy.ndimage import gaussian_filter, shift as nd_shift
from scipy.optimize import minimize_scalar
from scipy.sparse import coo_matrix


@dataclass(frozen=True)
class Rig2DConfig:
    n_bins: int = 24
    n_views: int = 60
    saturation_ceiling: float = 10000.0
    air_bins: tuple = (0, -1)
    air_clearance_tol: float = 0.025
    search_radius: float = 7.0
    gauss_sigma: float = 1.0
    reg_lambda: float = 0.04
    n_iter: int = 40


def encode_shift_seed(shift_bins: float) -> tuple:
    """Deterministic nonnegative (sign_code, mag_milli) encoding preserving shift sign."""
    sign_code = 0 if shift_bins < 0.0 else (2 if shift_bins > 0.0 else 1)
    mag_milli = int(round(abs(shift_bins) * 1000.0))
    return sign_code, mag_milli


def validate_sinogram_packet(sample_counts, flat_counts, dark_counts=None, cfg: Rig2DConfig = Rig2DConfig()):
    """
    Validate raw 2D two-band transmission counts before reconstruction.
    Catches shape mismatches, NaNs/Infs, detector saturation, non-positive flats,
    and outer air-bin clipping/asymmetry (e.g., beam shift clipping outer reference rays).
    """
    sc = np.asarray(sample_counts, dtype=np.float64)
    fc = np.asarray(flat_counts, dtype=np.float64)
    issues = []

    if sc.ndim != 3 or sc.shape[0] != 2 or sc.shape[1] != cfg.n_bins:
        issues.append(f"Expected sample_counts shape (2, {cfg.n_bins}, N_views), got {sc.shape}")
        return {"passed": False, "issues": issues}
    if fc.ndim not in (2, 3) or fc.shape[:2] != sc.shape[:2]:
        issues.append(f"flat_counts shape {fc.shape} incompatible with sample_counts {sc.shape}")
        return {"passed": False, "issues": issues}

    if not (np.all(np.isfinite(sc)) and np.all(np.isfinite(fc))):
        issues.append("Non-finite values in sample or flat counts")
    if np.any(sc >= cfg.saturation_ceiling) or np.any(fc >= cfg.saturation_ceiling):
        issues.append(f"Detector saturation detected (>= {cfg.saturation_ceiling})")

    if dark_counts is not None:
        dc = np.asarray(dark_counts, dtype=np.float64)
        sc = sc - dc
        fc = fc - dc

    flat_mean = fc.mean(axis=2, keepdims=True) if fc.ndim == 3 else fc[:, :, None]
    if np.any(flat_mean <= 0.0):
        issues.append("Non-positive flat-field mean counts")
        return {"passed": False, "issues": issues}

    ratio = sc / flat_mean
    idx_l = cfg.air_bins[0]
    idx_r = cfg.n_bins - 1 if cfg.air_bins[1] == -1 else cfg.air_bins[1]
    air_l = ratio[:, idx_l, :].mean(axis=1)
    air_r = ratio[:, idx_r, :].mean(axis=1)
    lr_asym = np.abs(air_l - air_r) / np.maximum(0.5 * (air_l + air_r), 1e-6)
    if np.any(lr_asym > cfg.air_clearance_tol):
        issues.append(
            f"Outer air-bin L/R asymmetry {np.round(lr_asym, 4).tolist()} exceeds {cfg.air_clearance_tol}"
        )

    return {
        "passed": len(issues) == 0,
        "issues": issues,
        "air_mean_left": [round(float(v), 5) for v in air_l],
        "air_mean_right": [round(float(v), 5) for v in air_r],
        "air_lr_asymmetry": [round(float(v), 5) for v in lr_asym],
        "ratio": ratio,
    }


def estimate_pin_shift_m1(pin_ratio, max_shift_bins: float = 3.5) -> float:
    """
    Estimate subpixel Band-2 detector shift relative to Band 1 from a separate
    alignment-pin scan ratio (2, N_bins, N_views). Mean-subtraction per view
    makes the shift estimate invariant to scan-wide multiplicative drift.
    """
    att = -np.log(np.clip(pin_ratio, 1e-4, 2.0))
    a0 = att[0] - att[0].mean(axis=0, keepdims=True)
    a1 = att[1] - att[1].mean(axis=0, keepdims=True)

    def loss(delta):
        s1 = nd_shift(a1, shift=(-delta, 0.0), order=3, mode="nearest")
        alpha = np.sum(a0 * s1) / max(np.sum(s1 * s1), 1e-12)
        return float(np.mean((a0 - alpha * s1) ** 2))

    res = minimize_scalar(loss, bounds=(-max_shift_bins, max_shift_bins), method="bounded")
    return float(res.x)


def preprocess_2d_sinogram(ratio, use_air_norm: bool = True, est_shift_bins: float = 0.0,
                           cfg: Rig2DConfig = Rig2DConfig()):
    """Apply optional outer air-ray drift normalization and cubic-spline Band-2 alignment."""
    r = np.asarray(ratio, dtype=np.float64)
    if use_air_norm:
        idx_l = cfg.air_bins[0]
        idx_r = r.shape[1] - 1 if cfg.air_bins[1] == -1 else cfg.air_bins[1]
        air_scale = np.mean(r[:, [idx_l, idx_r], :], axis=(1, 2), keepdims=True)
        r = r / np.maximum(air_scale, 0.5)
    att = -np.log(np.clip(r, 1e-4, 2.0))
    if est_shift_bins != 0.0 and att.shape[0] == 2:
        att = att.copy()
        att[1] = nd_shift(att[1], shift=(-est_shift_bins, 0.0), order=3, mode="nearest")
    return att


def build_radon_matrix(n_bins: int = 24, n_views: int = 60):
    theta_deg = np.linspace(0.0, 180.0, n_views, endpoint=False)
    yy, xx = np.indices((n_bins, n_bins), dtype=np.float64)
    xx = xx - (n_bins - 1) / 2.0
    yy = yy - (n_bins - 1) / 2.0
    in_circle = (xx ** 2 + yy ** 2) <= (n_bins / 2.0 - 0.25) ** 2
    pix_idx = np.flatnonzero(in_circle)
    xf, yf = xx.ravel()[pix_idx], yy.ravel()[pix_idx]
    rows_l, cols_l, vals_l = [], [], []
    for a_idx, ang in enumerate(theta_deg):
        rad = np.deg2rad(ang)
        s_pos = (xf * np.cos(rad) - yf * np.sin(rad)) + (n_bins - 1) / 2.0
        s0 = np.floor(s_pos).astype(np.int64)
        frac = s_pos - s0
        s1 = s0 + 1
        m0 = (s0 >= 0) & (s0 < n_bins)
        if np.any(m0):
            rows_l.append(s0[m0] * n_views + a_idx); cols_l.append(pix_idx[m0]); vals_l.append(1.0 - frac[m0])
        m1 = (s1 >= 0) & (s1 < n_bins)
        if np.any(m1):
            rows_l.append(s1[m1] * n_views + a_idx); cols_l.append(pix_idx[m1]); vals_l.append(frac[m1])
    return coo_matrix((np.concatenate(vals_l), (np.concatenate(rows_l), np.concatenate(cols_l))),
                      shape=(n_bins * n_views, n_bins * n_bins), dtype=np.float64).tocsr()


def score_reconstruction_locked(rec_a, frozen_threshold: float, cfg: Rig2DConfig = Rig2DConfig()):
    """Apply 1-pitch Gaussian smoothing, search mask, and frozen threshold decision."""
    n = rec_a.shape[0]
    yy, xx = np.indices((n, n), dtype=np.float64)
    xx -= (n - 1) / 2.0
    yy -= (n - 1) / 2.0
    mask = (xx ** 2 + yy ** 2) <= (cfg.search_radius + 2.0) ** 2
    sm = gaussian_filter(rec_a, sigma=cfg.gauss_sigma)
    idx = int(np.argmax(np.where(mask, sm, -np.inf)))
    ry, rx = divmod(idx, n)
    peak = float(sm[ry, rx])
    return {
        "detected": bool(peak > frozen_threshold),
        "peak_score": round(peak, 6),
        "threshold": float(frozen_threshold),
        "pred_xy": [round(float(xx[ry, rx]), 2), round(float(yy[ry, rx]), 2)],
    }
