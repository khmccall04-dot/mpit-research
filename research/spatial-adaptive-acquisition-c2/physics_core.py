"""Core exposure-rate estimator and finite-bin polychromatic transmission physics.

Used by `run_falsification_v2_physics_fix.py` and verified by `test_physics_and_exposure.py`.
"""

from __future__ import annotations

import numpy as np


def attenuation_from_counts(
    samp: np.ndarray,
    flat: np.ndarray,
    t_sample: float,
    t_flat: float,
    *,
    dark_sample: float = 0.0,
    dark_flat: float = 0.0,
    mode: str = "rate",
    sample_floor: float = 0.5,
    flat_floor: float = 1.0,
    saturation: float = 10000.0,
) -> tuple[np.ndarray, np.ndarray]:
    """Compute attenuation sinogram and validity mask from raw sample/flat counts.

    Parameters
    ----------
    samp : ndarray, shape (B, D, V)
        Raw sample counts (before dark subtraction).
    flat : ndarray, shape (B, D) or (B, D, 1)
        Mean raw reference (flat-field) counts per detector bin.
    t_sample, t_flat : float
        Actual sample and reference exposure dwells (same time units).
    dark_sample, dark_flat : float
        Expected dark counts accumulated during sample and reference dwells.
    mode : {"rate", "frozen_b9fe182"}
        - "rate": physically correct dark-corrected count-rate ratio
          ((samp - dark_sample) / t_sample) / ((flat - dark_flat) / t_flat).
        - "frozen_b9fe182": legacy uncorrected raw-count ratio from b9fe182.
    """
    flat_b = flat[:, :, None] if flat.ndim == 2 else flat
    if mode == "frozen_b9fe182":
        ratio = np.clip(samp, sample_floor, None) / np.clip(flat_b, flat_floor, None)
    elif mode == "rate":
        samp_net = np.clip(samp - dark_sample, sample_floor, None)
        flat_net = np.clip(flat_b - dark_flat, flat_floor, None)
        samp_rate = samp_net / float(t_sample)
        flat_rate = flat_net / float(t_flat)
        ratio = samp_rate / flat_rate
    else:
        raise ValueError(f"Unknown estimator mode: {mode}")

    att = -np.log(np.clip(ratio, 1e-12, None))
    valid = np.isfinite(att) & (samp < saturation) & (flat_b < saturation)
    return att, valid


def finite_bin_polychromatic_transmission(
    paths_sub: np.ndarray,
    weights: np.ndarray,
    mu_pair: np.ndarray,
) -> np.ndarray:
    """Physically correct finite-bin polychromatic transmission.

    Combines paths of all materials on each subray, transmits at each wavelength,
    and averages transmitted intensities over wavelengths AND subrays:

        T_b(d, v) = mean_s [ sum_l w_{b,l} * exp(-sum_m mu_{m,l} * p_{m,s}(d, v)) ]

    Parameters
    ----------
    paths_sub : ndarray, shape (M, ..., S)
        Material path lengths on each subray s = 0..S-1.
    weights : ndarray, shape (B, N_wl)
        Normalized band spectral weights (sum_l w_{b,l} = 1).
    mu_pair : ndarray, shape (M, N_wl)
        Wavelength-dependent linear attenuation coefficients per material.

    Returns
    -------
    trans : ndarray, shape (B, ...)
        Subray- and wavelength-averaged transmitted intensity in [0, 1].
    """
    n_mat = paths_sub.shape[0]
    spatial_shape = paths_sub.shape[1:-1]
    n_sub = paths_sub.shape[-1]
    n_bands = weights.shape[0]
    p_flat = paths_sub.reshape(n_mat, -1, n_sub)  # (M, N_rays, S)
    n_rays = p_flat.shape[1]

    trans_acc = np.zeros((n_bands, n_rays), dtype=float)
    for s in range(n_sub):
        # tau: (N_wl, N_rays)
        tau = np.zeros((mu_pair.shape[1], n_rays), dtype=float)
        for m in range(n_mat):
            tau += mu_pair[m][:, None] * p_flat[m, :, s][None, :]
        trans_acc += weights @ np.exp(-np.clip(tau, 0.0, 50.0))

    trans_mean = trans_acc / float(n_sub)
    return trans_mean.reshape((n_bands,) + spatial_shape)
