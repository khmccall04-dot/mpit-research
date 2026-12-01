"""Unknown-location, material-A phantom search using native MPIT v0.1.8 solvers."""
import argparse
import csv
import hashlib
import json
import os
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
from pathlib import Path
import sys

for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[key] = "1"

import numpy as np
from scipy.ndimage import gaussian_filter

BINS = 24
ANGLES = np.arange(60) * 3.
Y, X = np.indices((BINS, BINS)) - BINS // 2
SEARCH = X**2 + Y**2 <= 7**2
DIAMETERS = (2, 4, 6)
CONTRASTS = (.25, .5, 1.)
ARMS = ((0,), (1,), (0, 1))
METHODS = ("fbp", "nn_fista")
NULL_N = 192
POSITIVE_N = 72
ROOT_SEED = 191203
CORE_FILES = ("reference_exposure_study.py", "projection_calibration.py", "regularization_design.py",
              "spectral_sweep.py", "run_archive.py", "material_reconstruction.py",
              "iterative_material_reconstruction.py")

def jobs():
    for stage in ("cal", "holdout"):
        for kind in ("blank", "wrong"):
            for i in range(NULL_N):
                yield stage, kind, 0, 0., i
    for diameter in DIAMETERS:
        for contrast in CONTRASTS:
            for i in range(POSITIVE_N):
                yield "holdout", "target", diameter, contrast, i

def positions(rng):
    def point():
        angle = rng.uniform(0, 2*np.pi)
        radius = 6 * np.sqrt(rng.uniform())
        return radius*np.array([np.cos(angle), np.sin(angle)])
    # Draw a nuisance center first so its distribution matches on both hypotheses.
    wrong = point()
    target = point()
    while np.linalg.norm(wrong-target) < 5.25:
        target = point()
    return wrong, target

def chord(center, diameter):
    theta = np.deg2rad(ANGLES)
    ray = (np.arange(BINS) - BINS//2)[:, None]
    projected = center[0]*np.cos(theta) - center[1]*np.sin(theta)
    # Finite detector aperture approximated by five ray centers per bin.
    distances = ray[..., None] - projected[None, :, None] + np.linspace(-.4, .4, 5)
    return (2*np.sqrt(np.maximum((diameter/2)**2 - distances**2, 0))).mean(axis=-1)

@lru_cache(maxsize=1)
def setup(core):
    sys.path.insert(0, core)
    from iterative_material_reconstruction import parallel_projector
    from reference_exposure_study import Setting, acquisition_plan
    from regularization_design import SPECTRA
    setting = Setting("nominal", 500, .08)
    plans = [acquisition_plan(setting, "shared", bands) for bands in ARMS]
    for plan in plans:
        ledger = sum(plan[k] for k in ("sample_integration", "flat_integration", "angle_move",
                                       "blank_cycle", "frame_overhead", "band_switch"))
        np.testing.assert_allclose(ledger, 60., atol=1e-10, rtol=0)
        assert setting.open_rate*plan["flat_duration"]*np.exp(.08) < 8000
    return (setting, np.array(SPECTRA["well_separated"]), plans, parallel_projector(BINS, ANGLES),
            chord((0., 0.), 22.))

def observe(image):
    scores = gaussian_filter(image, sigma=1., mode="nearest")
    index = np.argmax(np.where(SEARCH, scores, -np.inf))
    return float(scores.flat[index]), int(X.flat[index]), int(Y.flat[index])

def trial(task):
    core, (stage, kind, diameter, contrast, i) = task
    setting, matrix, plans, projector, background = setup(core)
    from reference_exposure_study import calibrated_readings, draw_readings
    from material_reconstruction import reconstruct_materials
    from iterative_material_reconstruction import reconstruct_iterative
    condition = ("blank", "wrong", "target").index(kind)
    # Positive levels reuse specimen geometry, drift and background, with independent read noise.
    identity = [ROOT_SEED, int(stage == "holdout"), condition, i]
    rng = np.random.default_rng(identity)
    wrong, center = positions(rng)
    paths = rng.uniform(.07, .13, size=(2, 1, 1)) * background
    if kind in ("wrong", "target"):
        paths[1] += .75 * chord(wrong, 4)
    if kind == "target":
        paths[0] += contrast * chord(center, diameter)
    phases = rng.uniform(0, 2*np.pi, size=(2, 2))
    records = []
    for ai, bands in enumerate(ARMS):
        b = list(bands)
        coeff = matrix[b]
        transmission = np.exp(-np.einsum("bm,mda->bda", coeff, paths))
        noise = np.random.default_rng([*identity, diameter, round(contrast*100), ai, 1])
        sample, flat = draw_readings(setting, plans[ai], transmission, phases[b], noise,
                                     np.full(len(b), setting.open_rate))
        sample = np.where(sample >= 10000, np.nan, sample)
        flat = np.where(flat >= 10000, np.nan, flat)
        data = calibrated_readings(sample, flat, plans[ai], "shared", estimator="pool")
        a, valid = data["attenuation"], data["valid"]
        for method in METHODS:
            try:
                if method == "fbp":
                    maps = reconstruct_materials(a, valid, ANGLES, coeff, 1.)
                else:
                    maps = reconstruct_iterative(a, valid, coeff, projector, penalty=.04, iterations=40)
                if not np.isfinite(maps).all():
                    raise ValueError("nonfinite map")
                score, px, py = observe(maps[0])
                error = ""
            except (ValueError, RuntimeError) as exc:
                score, px, py, error = "", "", "", str(exc)
            records.append(dict(stage=stage, kind=kind, diameter=diameter, contrast=contrast,
                                trial=i, arm=("A", "B", "split")[ai], method=method,
                                true_x=center[0] if kind=="target" else "",
                                true_y=center[1] if kind=="target" else "", wrong_x=wrong[0] if kind!="blank" else "",
                                wrong_y=wrong[1] if kind!="blank" else "", peak_x=px, peak_y=py,
                                score=score, invalid_rays=int((~valid).sum()), error=error))
    return records

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--core", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--workers", type=int, default=4)
    args = parser.parse_args()
    core = args.core.resolve()
    args.out.mkdir(parents=True, exist_ok=True)
    _, _, plans, _, _ = setup(str(core))
    import scipy, skimage
    hashes = {name:hashlib.sha256((core/name).read_bytes()).hexdigest() for name in CORE_FILES}
    design = dict(seed=ROOT_SEED, calibration_per_null=NULL_N, holdout_per_null=NULL_N,
                  positives_per_cell=POSITIVE_N, diameters=DIAMETERS, contrasts=CONTRASTS,
                  pitches_per_pixel=1, search_radius=7, localization_radius=2, gaussian_sigma=1,
                  cap=10000, threshold_quantile=.99, null_ceiling=.05, localized_power_floor=.8,
                  core_sha256=hashes, numpy=np.__version__, scipy=scipy.__version__,
                  skimage=skimage.__version__, python=sys.version, plans=plans)
    (args.out/"design.json").write_text(json.dumps(design, indent=2)+"\n", encoding="utf-8")
    work = ((str(core), job) for job in jobs())
    with ProcessPoolExecutor(args.workers) as pool, (args.out/"trials.csv").open("w", newline="") as f:
        writer = None
        for n, block in enumerate(pool.map(trial, work, chunksize=4), start=1):
            if writer is None:
                writer = csv.DictWriter(f, fieldnames=list(block[0]))
                writer.writeheader()
            writer.writerows(block)
            if n % 200 == 0:
                print(n, "specimens complete", flush=True)

if __name__ == "__main__":
    main()
