"""Replay Gemini's seven conditions, retain paired hits and add a matched linear control."""
import hashlib
import json
import os
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

for name in ("MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[name] = "1"

import numpy as np
from scipy.stats import binomtest

HERE = Path(__file__).resolve().parent
STUDY = HERE.parent / "run_spatial_search_stress_test.py"
CONDITIONS = (
    {}, {"misreg_bins": 0.5}, {"misreg_bins": 1.5}, {"blur_sigma": 1.0},
    {"polychromatic": True}, {"traversing_divisor": 28.8}, {"interband_drift_std": .04},
    {"matched_linear": True},
)

def instrumented_study():
    # Patch only in memory. Require each insertion site to occur exactly once.
    src = STUDY.read_text(encoding="utf8")
    changes = [
        ("det_only = 0", "positive_bits = []\n        det_only = 0"),
        ("if pk > thr:", "positive_bits.append(bool(pk > thr and np.linalg.norm(pxy-ca)<=LOC_RADIUS))\n            if pk > thr:"),
        ('"loc_success": det_loc,', '"bits": positive_bits, "loc_success": det_loc,'),
        ("MU_NOM, paths_sub)", "(mu_recon if cfg.get('matched_linear') else MU_NOM), paths_sub)"),
        ("if use_poly else MU_NOM", "if use_poly or cfg.get('matched_linear') else MU_NOM"),
    ]
    for before, after in changes:
        assert src.count(before) == 1
        src = src.replace(before, after)
    namespace = {"__file__": str(STUDY), "__name__": "instrumented_study"}
    exec(compile(src, str(STUDY), "exec"), namespace)
    return namespace

def simulate(index):
    model = instrumented_study()
    geometry = np.random.default_rng(20261201)
    chord = model["chord_paths_5subray"]
    centers = model["sample_centers"]
    projector, circle = model["build_radon_matrix"]()
    def distractors(n):
        return [chord(None, b) for _, b in centers(geometry, n, False, True)]
    calibration, held_out = distractors(200), distractors(120)
    positives = [(chord(a, b), a) for a, b in centers(geometry, 72, True, True)]
    blank = chord(None, None)
    return model["run_condition"](str(index), dict(label="", desc="", **CONDITIONS[index]),
        projector, projector.T.tocsr(), circle, model["load_polychromatic_model"](),
        [blank]*200, calibration, [blank]*120, held_out, positives)

def main():
    reference = json.loads((STUDY.parent/"results/spatial_search_stress_summary.json").read_text())["results"]
    with ProcessPoolExecutor(6) as workers:
        results = list(workers.map(simulate, range(len(CONDITIONS))))
    for i, result in enumerate(results):
        for arm in ("band1", "split50"):
            if i < len(reference):
                assert {k:v for k,v in result[arm].items() if k!="bits"} == reference[i][arm]
        single, split = (np.array(result[arm]["bits"]) for arm in ("band1","split50"))
        single_only, split_only = int(sum(single & ~split)), int(sum(split & ~single))
        n = single_only + split_only
        result["paired"] = dict(single_only=single_only, split_only=split_only,
            exact_two_sided_p=binomtest(split_only, n).pvalue if n else 1.)
    out = dict(study_sha256=hashlib.sha256(STUDY.read_bytes()).hexdigest(), results=results)
    (HERE/"paired_replay.json").write_text(json.dumps(out, separators=(",",":"))+"\n",encoding="utf8")

if __name__ == "__main__":
    main()
