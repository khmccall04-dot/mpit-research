"""Compare reference estimators on paired timed reads with calibration-only rules."""

import argparse
import csv
import json
from pathlib import Path

import numpy as np

from research.three_specimen.study import fit_rule, scores

from .intake import ARMS, CLASSES, file_hash, require
from .pilot import CONTROL_TARGET, bootstrap, seal
from .stress import (
    AMPLITUDES, BOOTSTRAPS, NOMINAL, PREPARATIONS, PROFILES, QC_BATCHES, SEED, SESSIONS,
    fixed_design, latents, observe, outcome, qc_result, reduce_observations,
)


DESIGN = "mpit-timed-transmission-bookends-v1"
METHODS = ("pooled", "interpolated")
CALIBRATION_SEED = 741030
CALIBRATION_COUNTS = {"fit": 256, "cutoff": 768}
BEFORE_FRACTION = .25


def sample_weight(band):
    """Time weight of the after group at the dwell-weighted sample centroid."""
    is_sample = band.is_sample
    samples = np.flatnonzero(is_sample)
    before = np.arange(len(is_sample)) < samples[0]
    after = np.arange(len(is_sample)) > samples[-1]
    midpoint = band.start + band.dwell/2

    def time(mask):
        return np.average(midpoint[..., mask], weights=band.dwell[mask], axis=-1)

    t_before, t_sample, t_after = (time(mask) for mask in (before, is_sample, after))
    require(np.all((t_before < t_sample) & (t_sample < t_after)), "specimen must be inside its reference bracket")
    return before, after, (t_sample-t_before)/(t_after-t_before)


def interpolate(band):
    before, after, weight = sample_weight(band)
    before_rate = band.corrected[..., before].sum(axis=-1)/band.dwell[before].sum()
    after_rate = band.corrected[..., after].sum(axis=-1)/band.dwell[after].sum()
    return (1-weight)*before_rate + weight*after_rate


def reduce_both(raw):
    return {"pooled": reduce_observations(raw), "interpolated": reduce_observations(raw, interpolate)}


def check_symmetric(raw):
    errors = []
    for bands in raw.values():
        for band in bands:
            before, after, weight = sample_weight(band)
            pooled = band.dwell[after].sum()/band.dwell[before | after].sum()
            errors.append(float(np.max(np.abs(weight-pooled))))
    error = max(errors)
    require(error < 1e-12, "baseline is not a symmetric bookend fixture")
    methods = reduce_both(raw)
    differences = []
    for arm in ARMS:
        a, a_invalid = methods["pooled"][arm]
        b, b_invalid = methods["interpolated"][arm]
        require(np.array_equal(a_invalid, b_invalid), "symmetric estimators disagree on read validity")
        differences.append(float(np.max(np.abs(a-b))))
    require(max(differences) < 1e-12, "symmetric estimators disagree on attenuation")
    return {"max_weight_difference": error, "max_attenuation_difference": max(differences)}


def asymmetric_schedule(templates, detector):
    """Reallocate bookend exposure while retaining subread count and band-window end time."""
    adjusted = {}
    extended = {band: dict(dwells) for band, dwells in detector.items()}
    for key, bands in templates.items():
        adjusted[key] = {}
        for band, readings in bands.items():
            original = readings[[0, -1], 1]
            require(tuple(readings[:, 2]) == (0., *([1.]*(len(readings)-2)), 0.)
                    and np.array_equal(original, [1., 1.]), "unexpected fixture open subreads")
            new = readings.copy()
            total = float(original.sum())
            new[0, 1], new[-1, 1] = total*BEFORE_FRACTION, total*(1-BEFORE_FRACTION)
            new[1:, 0] += new[0, 1]-original[0]
            require(np.isclose(np.sum(new[:, 1]), np.sum(readings[:, 1]))
                    and np.isclose(new[-1, :2].sum(), readings[-1, :2].sum()), "elapsed budget changed")
            adjusted[key][band] = new
            base = detector[band]["1.0"]
            dark = base["dark"]
            # Synthetic linear count response and a dwell-independent per-read dark offset.
            for dwell in new[[0, -1], 1]:
                extended[band][str(dwell)] = {"dark": dark,
                                             "raw_min": max(0., dark + dwell*(base["raw_min"]-dark)),
                                             "raw_max": min(10_000_000., dark + dwell*(base["raw_max"]-dark))}
    return adjusted, extended


def observe_material(seed, design, templates, detector, period=12., phase=0., amplitude=0., sd=.003):
    return observe(seed, design, templates, detector, NOMINAL[None, :, None, :],
                   period, phase, amplitude, sd, .75)


def calibrate(templates, detector, elapsed):
    calibration = {}
    for index, (stage, count) in enumerate(CALIBRATION_COUNTS.items()):
        seed = CALIBRATION_SEED + 100*index
        design = latents(np.random.default_rng(seed), count, len(CLASSES), 1, elapsed)
        calibration[stage] = reduce_both(observe_material(seed+1, design, templates, detector))
    rules = {}
    for method in METHODS:
        rules[method] = {}
        for arm in ARMS:
            fits, fit_failed = calibration["fit"][method][arm]
            cutoff, cutoff_failed = calibration["cutoff"][method][arm]
            require(not (fit_failed.any() or cutoff_failed.any()), "invalid modeled calibration reads")
            rule = fit_rule(fits[:, :, 0, :].transpose(1, 0, 2))
            controls = np.sort(scores(cutoff[:, 1:, 0, :], rule), axis=0)
            rank = min(len(controls), int(np.ceil((1-CONTROL_TARGET)*(len(controls)+1))))
            thresholds = dict(zip(CLASSES[1:], controls[rank-1].tolist()))
            rules[method][arm] = {**rule, "threshold": max(thresholds.values()),
                                  "control_thresholds": thresholds, "cutoff_rank": rank}
    return rules


def session_events(exposures, rule):
    observed, failures = exposures
    calls = ~failures & (scores(observed, rule) > rule["threshold"])
    controls = (calls[:, 1:] | failures[:, 1:]).any(axis=2)
    return np.column_stack((calls[:, 0].all(axis=1), controls))


def paired_split(exposures, rules, indices):
    events = {name: session_events(exposures[name]["split_50_50"], rules[name]["split_50_50"])
              for name in METHODS}
    changes = events["interpolated"].astype(int)-events["pooled"]
    n = len(changes)
    return {label: {"difference": float(delta.mean()),
                    "ci95": bootstrap(delta, np.ones(n), indices),
                    "interpolated_only": int(np.count_nonzero(delta == 1)),
                    "pooled_only": int(np.count_nonzero(delta == -1))}
            for label, delta in zip(CLASSES, changes.T)}


def flatten(cell):
    row = {key: cell[key] for key in ("profile", "gain_amplitude", "preparation_sd")}
    for method in METHODS:
        result = cell[method]
        row[f"{method}_qc_stops"] = result["qc"]["stops"]
        for arm, values in result["outcome"]["arms"].items():
            row[f"{method}_{arm}_gate"] = values["clears_gate"]
            for label, record in values["classes"].items():
                row[f"{method}_{arm}_{label}_bound"] = f'{record["session_bound95"][0 if label == "A" else 1]:.8f}'
    for label, values in cell["paired_split_session"].items():
        row[f"delta_{label}"] = f'{values["difference"]:.8f}'
        row[f"delta_{label}_ci95_low"], row[f"delta_{label}_ci95_high"] = (f"{n:.8f}" for n in values["ci95"])
    return row


def write_json(path, record):
    path.write_text(json.dumps(record, indent=2, allow_nan=False) + "\n", encoding="utf-8")


def run(calibration, lock_path, output, seed):
    original, templates = fixed_design(calibration, lock_path)
    output = Path(output)
    output.mkdir(parents=True, exist_ok=False)
    policy = original["rig"]["policy"]
    elapsed = policy["elapsed_s"]
    detector = original["detector_characterization"]
    rng = np.random.default_rng(seed)
    design = latents(rng, SESSIONS, len(CLASSES), PREPARATIONS, elapsed)
    blank = latents(rng, QC_BATCHES*2, 1, 3, elapsed)
    indices = rng.integers(SESSIONS, size=(BOOTSTRAPS, SESSIONS))
    symmetric = check_symmetric(observe_material(seed+2, design, templates, detector, amplitude=.03))
    templates, detector = asymmetric_schedule(templates, detector)
    rules = calibrate(templates, detector, elapsed)
    method_lock = seal({"design": DESIGN, "evidence": "synthetic", "original_lock_sha256": original["sha256"],
                        "before_fraction": BEFORE_FRACTION, "elapsed_s": elapsed,
                        "calibration_seed": CALIBRATION_SEED, "calibration_sessions": CALIBRATION_COUNTS,
                        "calibration_amplitude": 0., "calibration_sd": .003,
                        "calibration_session_fraction": .75,
                        "source_sha256": {name: file_hash(Path(__file__).with_name(name))
                                          for name in ("bookends.py", "stress.py")},
                        "rules": rules})
    write_json(output / "method-lock.json", method_lock)
    cells = []
    for profile, (period, phase) in PROFILES.items():
        for amplitude in AMPLITUDES:
            if amplitude == 0. and profile != "fast_common":
                continue
            blank_reads = reduce_both(observe(seed+1, blank, templates, detector, np.zeros((1, 1, 1, 2)),
                                             period, phase, amplitude, 0., 0.))
            qc = {method: qc_result(results, policy["max_abs_blank_log_residual"], QC_BATCHES)
                  for method, results in blank_reads.items()}
            for sd in (.003, .015):
                raw = observe_material(seed+2, design, templates, detector, period, phase, amplitude, sd)
                readings = reduce_both(raw)
                cell = {"profile": profile, "gain_amplitude": amplitude, "preparation_sd": sd}
                for method in METHODS:
                    cell[method] = {"qc": qc[method],
                                    "outcome": outcome(readings[method], rules[method], indices, PREPARATIONS)}
                cell["paired_split_session"] = paired_split(readings, rules, indices)
                cells.append(cell)
    report = {"design": DESIGN, "evidence": "synthetic", "method_lock_sha256": method_lock["sha256"],
              "seed": seed, "elapsed_s": elapsed, "sessions_per_cell": SESSIONS, "qc_batches": QC_BATCHES,
              "preparations_per_class_session": PREPARATIONS, "session_variance_fraction": .75,
              "profiles": PROFILES, "symmetric": symmetric, "cells": cells}
    write_json(output / "summary.json", report)
    rows = [flatten(cell) for cell in cells]
    with (output / "grid.csv").open("w", newline="", encoding="utf-8") as target:
        writer = csv.DictWriter(target, fieldnames=rows[0])
        writer.writeheader()
        writer.writerows(rows)
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--calibration", required=True)
    parser.add_argument("--lock", required=True)
    parser.add_argument("--out", required=True)
    parser.add_argument("--seed", default=SEED, type=int)
    args = parser.parse_args()
    report = run(args.calibration, args.lock, args.out, args.seed)
    print(f"{len(report['cells'])} matched cells at {report['elapsed_s']} s per arm")


if __name__ == "__main__":
    main()
