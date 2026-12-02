"""Threshold-independent ROC-AUC & matched-FA verification of Investigation 1 & 2.

Eliminates n_cal=80 quantile-cutoff jitter by evaluating paired target scores vs
wrong-material null scores (n=120 each) using:
  1. Threshold-independent localization-aware ROC AUC (target localized within 1.5 px
     AND score > t vs wrong-material null score > t), and
  2. Exact empirical specificity-matched TPR at 2.5% wrong-material FA (3/120).
"""

from __future__ import annotations

import json
import os
from pathlib import Path
import sys
import time

for _k in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_k] = "1"

import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO_ROOT))
sys.path.insert(0, str(Path(__file__).resolve().parent))

from iterative_material_reconstruction import parallel_projector, reconstruct_iterative
from physics_core import finite_bin_polychromatic_transmission
from run_adaptive_acquisition_c2 import (
    BINS, SUB_OFFSETS, apply_psf, chord_subrays, draw_and_estimate_asymmetric,
    ellipse_subrays, load_optical_system, observe_peak, split_ledger,
)

OUT_DIR = Path(__file__).resolve().parent / "results"


def eval_matched_fa_and_lroc(weights, mu_pair, coeff, views: int, f_green: float, c_target: float, seed_id: int, n: int = 120) -> dict:
    ledg = split_ledger(views, f_green=f_green)
    angles = np.linspace(0.0, 180.0, views, endpoint=False)
    P_sp = parallel_projector(BINS, angles)
    bg_sub = ellipse_subrays(angles)
    rng = np.random.default_rng(np.random.SeedSequence([20262300, seed_id]))

    null_scores = np.empty(n, dtype=float)
    pos_scores = np.empty(n, dtype=float)
    pos_loc_ok = np.empty(n, dtype=bool)

    for i in range(n):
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

        # Wrong-material null
        psn = np.zeros((2, BINS, views, len(SUB_OFFSETS)))
        psn[0] = bg0 * bg_sub
        psn[1] = bg1 * bg_sub + 0.75 * w_sub
        trn = apply_psf(finite_bin_polychromatic_transmission(psn, weights, mu_pair), 0.35)
        attn, valn = draw_and_estimate_asymmetric(trn, ledg, rng)
        null_scores[i] = observe_peak(reconstruct_iterative(attn, valn, coeff, P_sp, penalty=0.04, iterations=40)[0])[0]

        # Target + wrong
        psp = np.zeros((2, BINS, views, len(SUB_OFFSETS)))
        psp[0] = bg0 * bg_sub + c_target * t_sub
        psp[1] = bg1 * bg_sub + 0.75 * w_sub
        trp = apply_psf(finite_bin_polychromatic_transmission(psp, weights, mu_pair), 0.35)
        attp, valp = draw_and_estimate_asymmetric(trp, ledg, rng)
        sc, px, py = observe_peak(reconstruct_iterative(attp, valp, coeff, P_sp, penalty=0.04, iterations=40)[0])
        pos_scores[i] = sc
        pos_loc_ok[i] = np.hypot(px - tc[0], py - tc[1]) <= 1.5

    # Exact Localization-ROC (LROC) AUC: P(localized_target_score > null_score)
    # Unlocalized targets count as 0 (never beat any threshold)
    eff_pos = np.where(pos_loc_ok, pos_scores, -np.inf)
    lroc_auc = float(np.mean(eff_pos[:, None] > null_scores[None, :]))
    # Matched-FA TPR at exact 2.5% empirical FA (97.5th pct of null_scores)
    thr_2p5 = float(np.quantile(null_scores, 0.975))
    tpr_2p5 = float(np.mean(eff_pos > thr_2p5))
    return {
        "views": views,
        "f_green": f_green,
        "c_target": c_target,
        "n": n,
        "lroc_auc": round(lroc_auc, 4),
        "tpr_at_2p5_fa_pct": round(tpr_2p5 * 100.0, 2),
        "raw_loc_pct": round(float(np.mean(pos_loc_ok)) * 100.0, 2),
    }


def main():
    t0 = time.perf_counter()
    weights, mu_pair, coeff, _ = load_optical_system()

    print("Running threshold-independent LROC-AUC verification (n=120 targets + 120 nulls per cell)...")
    split_checks = []
    for i, fg in enumerate((0.35, 0.50, 0.65)):
        r = eval_matched_fa_and_lroc(weights, mu_pair, coeff, views=60, f_green=fg, c_target=0.25, seed_id=10 + i, n=120)
        split_checks.append(r)
        print("  Split:", r)

    view_checks = []
    for i, v in enumerate((15, 24, 36, 60, 90)):
        r = eval_matched_fa_and_lroc(weights, mu_pair, coeff, views=v, f_green=0.50, c_target=0.30, seed_id=20 + i, n=120)
        view_checks.append(r)
        print("  Views:", r)

    elapsed = round(time.perf_counter() - t0, 2)
    out = {"elapsed_sec": elapsed, "band_split_lroc": split_checks, "view_count_lroc": view_checks}
    out_path = OUT_DIR / "lroc_verification_summary.json"
    out_path.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"LROC verification done in {elapsed}s -> {out_path}")


if __name__ == "__main__":
    main()
