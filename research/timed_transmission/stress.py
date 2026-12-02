"""Replay a frozen synthetic pilot under drift and session-correlated preparation error."""

import argparse
import csv
from dataclasses import dataclass
import json
from pathlib import Path

import numpy as np

from research.three_specimen.study import scores, wilson

from .intake import ARMS, BANDS, CLASSES, file_hash, load_packet, require
from .pilot import REVIEW, bootstrap, read_sealed, source_hashes
from .synthetic import MATRIX, RATES, RECIPES, RIG


DESIGN = "mpit-timed-transmission-stress-v1"
SEED = 967702
SESSIONS = 768
PREPARATIONS = 2
BOOTSTRAPS = 2000
QC_BATCHES = 128
PROFILES = {"fast_common": (12., 0.), "fast_opposed": (12., np.pi), "slow_common": (60., 0.)}
AMPLITUDES = (0., .004, .012, .03, .06)
PREP_SDS = (.003, .015, .04)
SESSION_FRACTIONS = (0., .75)
READ_EVENTS = ("open_before", "sample", "open_after")
NODES, WEIGHTS = np.polynomial.legendre.leggauss(3)
NOMINAL = np.asarray(list(RECIPES.values())) @ MATRIX.T


def fixed_design(calibration, lock_path):
    lock = read_sealed(lock_path, "lock")
    packet = load_packet(calibration, "calibration")
    require(lock["status"] == "ready_for_blind" and lock["evidence"] == "synthetic"
            and lock["review_commit"] == REVIEW and lock["implementation_sha256"] == source_hashes(),
            "a passing, compatible synthetic lock is required")
    require(packet.rig == lock["rig"] == RIG and packet.manifest["fixture"] == "passing"
            and packet.hashes == lock["calibration_sha256"], "provide the exact passing fixture for this lock")
    templates = {}
    for window in packet.stage("blank_check"):
        # Store the clock offsets and dwell for every exposed subread in the original schedule.
        order = lock["ledger"][window.id]["band_order"]
        reversed_order = order[0] == "band_2" and len(order) == 2
        templates[window.arm, int(reversed_order)] = {
            band: np.asarray([(e.start-window.start, e.dwell, e.name == "sample")
                              for e in window.events if e.band == band and e.name in READ_EVENTS])
            for band in ARMS[window.arm]
        }
    return lock, templates


def latents(rng, sessions, classes, preparations, elapsed):
    # Every specimen gets all three arms. Arm windows are separate and have the same elapsed budget.
    shape = (sessions, classes, preparations, len(ARMS))
    slot = rng.random(shape).reshape(sessions, -1).argsort(axis=1).argsort(axis=1).reshape(shape)
    return {
        "time": slot * (elapsed + 2.),
        "phase": rng.uniform(0., 2*np.pi, (sessions, 1, 1, 1)),
        "reversed": rng.integers(0, 2, shape[:-1]),
        "prep": rng.normal(size=(*shape[:-1], len(BANDS))),
        "session": rng.normal(size=(sessions, 1, 1, len(BANDS))),
    }


def gain_average(phase, start, dwell, amplitude, period):
    """Integrate the log-sinusoidal gain over each recorded exposure."""
    if amplitude == 0:
        return 1.
    midpoint = start + dwell/2
    angle = phase + (2*np.pi/period)*midpoint
    span = (np.pi/period)*dwell
    return sum(weight * np.exp(amplitude * np.sin(angle + node * span))
               for node, weight in zip(NODES, WEIGHTS)) / 2


@dataclass(frozen=True)
class BandReads:
    corrected: np.ndarray
    start: np.ndarray
    dwell: np.ndarray
    is_sample: np.ndarray
    invalid: np.ndarray


def observe(rng_seed, design, templates, detector, nominal, period, band_phase, amplitude, prep_sd, rho):
    variation = prep_sd * (np.sqrt(rho)*design["session"] + np.sqrt(1-rho)*design["prep"])
    actual = nominal + variation * np.any(nominal != 0, axis=-1, keepdims=True)
    return observe_attenuation(rng_seed, design, templates, detector, actual, period, band_phase, amplitude)


def observe_attenuation(rng_seed, design, templates, detector, actual, period, band_phase, amplitude):
    rng = np.random.default_rng(rng_seed)
    exposures = {arm: [] for arm in ARMS}
    for arm_index, (arm, bands) in enumerate(ARMS.items()):
        for band in bands:
            band_index = BANDS.index(band)
            first = templates[arm, 0][band]
            second = templates.get((arm, 1), templates[arm, 0])[band]
            # Band order only changes offsets. The validated schedule holds dwell and read count fixed.
            require(np.array_equal(first[:, 1:], second[:, 1:]), "unexpected band-specific read layout")
            start = np.where(design["reversed"][..., None], second[:, 0], first[:, 0])
            start += design["time"][..., arm_index, None]
            dwell = first[:, 1]
            is_sample = first[:, 2].astype(bool)
            phase = design["phase"] + band_index*band_phase
            gain = gain_average(phase, start, dwell, amplitude, period)
            expected = RATES[band_index] * dwell * gain * np.exp(-actual[..., band_index, None]*is_sample)
            mean = expected + 2000.
            # Normal approximation to Poisson plus read noise at around two million counts per open read.
            raw = mean + np.sqrt(mean+9.)*rng.standard_normal(expected.shape)
            dark = np.array([detector[band][str(t)]["dark"] for t in dwell])
            low = np.array([detector[band][str(t)]["raw_min"] for t in dwell])
            high = np.array([detector[band][str(t)]["raw_max"] for t in dwell])
            invalid = ((raw < low) | (raw > high)).any(axis=-1)
            exposures[arm].append(BandReads(raw-dark, start, dwell, is_sample, invalid))
    return exposures


def reduce_observations(exposures, reference_rate=None):
    """Reduce one shared set of detector draws, optionally substituting a reference estimator."""
    result = {}
    for arm, bands in exposures.items():
        attenuation, failed = [], []
        for band in bands:
            sample = band.is_sample
            specimen = band.corrected[..., sample].sum(axis=-1)/band.dwell[sample].sum()
            if reference_rate is None:
                reference = band.corrected[..., ~sample].sum(axis=-1)/band.dwell[~sample].sum()
            else:
                reference = reference_rate(band)
            invalid = band.invalid.copy()
            invalid |= (specimen <= 0) | (reference <= 0)
            attenuation.append(np.log(np.where(invalid, 1., reference)) - np.log(np.where(invalid, 1., specimen)))
            failed.append(invalid)
        result[arm] = (np.stack(attenuation, axis=-1), np.logical_or.reduce(failed))
    return result


def sample_values(rng_seed, design, templates, detector, nominal, period, band_phase, amplitude, prep_sd, rho):
    return reduce_observations(observe(rng_seed, design, templates, detector, nominal, period, band_phase,
                                       amplitude, prep_sd, rho))


def outcome(exposures, rules, indices, preparations):
    """Compute per-preparation counts and the locked all/any session endpoints."""
    result = {}
    a_calls = {}
    for arm, (observed, failures) in exposures.items():
        failures = failures[..., :preparations]
        rule = rules[arm]
        calls = ~failures & (scores(observed[..., :preparations, :], rule) > rule["threshold"])
        a_calls[arm] = calls[:, 0, :]
        rows = {}
        for index, label in enumerate(CLASSES):
            events = calls[:, index, :]
            adverse = events if index == 0 else events | failures[:, index, :]
            session_events = adverse.all(axis=1) if index == 0 else adverse.any(axis=1)
            rows[label] = {"n": int(events.size), "calls_A": int(events.sum()),
                           "failed": int(failures[:, index, :].sum()), "adverse": int(adverse.sum()),
                           "session_events": int(session_events.sum()),
                           "session_bound95": wilson(int(session_events.sum()), len(session_events))}
        gates = {"A": rows["A"]["session_bound95"][0] >= .8}
        gates.update({label: rows[label]["session_bound95"][1] <= .05 for label in CLASSES[1:]})
        result[arm] = {"classes": rows, "clears_gate": all(gates.values()),
                       "failed_gate_classes": [label for label, passes in gates.items() if not passes]}
    paired = {}
    sizes = np.full(len(a_calls["band_1"]), preparations)
    for arm in ("band_1", "band_2"):
        differences = a_calls["split_50_50"].sum(axis=1) - a_calls[arm].sum(axis=1)
        paired[arm] = {"difference": float(differences.sum()/sizes.sum()),
                       "ci95": bootstrap(differences, sizes, indices)}
    separated = all(value["ci95"][0] > 0 for value in paired.values())
    return {"arms": result, "split_minus_single_A": paired,
            "split_preferred": bool(separated and result["split_50_50"]["clears_gate"])}


def qc_result(exposures, limit, batches):
    """Each simulated blank check reserves two independent sessions with three handled blanks apiece."""
    max_residual = np.zeros(batches)
    invalid = np.zeros(batches, dtype=bool)
    for values, failures in exposures.values():
        max_residual = np.maximum(max_residual, np.abs(values).reshape(batches, -1).max(axis=1))
        invalid |= failures.reshape(batches, -1).any(axis=1)
    stops = int(((max_residual > limit) | invalid).sum())
    return {"batches": batches, "stops": stops, "stop_wilson95": wilson(stops, batches),
            "max_residual_median": float(np.median(max_residual)),
            "max_residual_p95": float(np.quantile(max_residual, .95))}


def flatten(cell, preparations):
    summary = cell["endpoints"][str(preparations)]
    row = {key: cell[key] for key in ("profile", "gain_amplitude", "preparation_sd", "session_fraction")}
    row.update({"preparations_per_class_session": preparations, "qc_stops": cell["qc"]["stops"],
                "qc_batches": cell["qc"]["batches"], "split_preferred": summary["split_preferred"]})
    for arm, result in summary["arms"].items():
        row[f"{arm}_gate_pass"] = result["clears_gate"]
        row[f"{arm}_failed_gates"] = ",".join(result["failed_gate_classes"])
        for label, record in result["classes"].items():
            bound = record["session_bound95"][0 if label == "A" else 1]
            row[f"{arm}_{label}_calls_A"] = record["calls_A"]
            row[f"{arm}_{label}_failed"] = record["failed"]
            row[f"{arm}_{label}_session_bound"] = f"{bound:.8f}"
    return row


def run(calibration, lock_path, output, seed=SEED):
    lock, templates = fixed_design(calibration, lock_path)
    output = Path(output)
    output.mkdir(parents=True, exist_ok=False)
    policy = lock["rig"]["policy"]
    rng = np.random.default_rng(seed)
    design = latents(rng, SESSIONS, len(CLASSES), PREPARATIONS, policy["elapsed_s"])
    qc = latents(rng, QC_BATCHES*2, 1, 3, policy["elapsed_s"])
    indices = rng.integers(SESSIONS, size=(BOOTSTRAPS, SESSIONS))
    detector = lock["detector_characterization"]
    cells = []
    grid = [(profile, amplitude, period, phase) for profile, (period, phase) in PROFILES.items()
            for amplitude in AMPLITUDES if amplitude or profile == "fast_common"]
    for profile, amplitude, period, phase in grid:
        blanks = sample_values(seed+1, qc, templates, detector, np.zeros((1, 1, 1, 2)),
                               period, phase, amplitude, 0., 0.)
        blank_checks = qc_result(blanks, policy["max_abs_blank_log_residual"], QC_BATCHES)
        for prep_sd in PREP_SDS:
            for rho in SESSION_FRACTIONS:
                readings = sample_values(seed+2, design, templates, detector, NOMINAL[None, :, None, :],
                                         period, phase, amplitude, prep_sd, rho)
                endpoints = {str(n): outcome(readings, lock["rules"], indices, n)
                             for n in (1, PREPARATIONS)}
                cells.append({"profile": profile, "gain_amplitude": amplitude, "preparation_sd": prep_sd,
                              "session_fraction": rho, "qc": blank_checks, "endpoints": endpoints})
    files = ("stress.py", "synthetic.py")
    report = {"design": DESIGN, "evidence": "synthetic", "review_commit": REVIEW, "seed": seed,
              "lock_sha256": lock["sha256"], "calibration_sha256": lock["calibration_sha256"],
              "elapsed_s": policy["elapsed_s"], "sessions_per_cell": SESSIONS, "bootstrap_draws": BOOTSTRAPS,
              "qc_sessions_per_batch": 2, "qc_preparations_per_session": 3,
              "profiles": PROFILES, "source_sha256": {name: file_hash(Path(__file__).with_name(name)) for name in files},
              "numpy": np.__version__, "cells": cells}
    (output / "summary.json").write_text(json.dumps(report, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    rows = [flatten(cell, n) for cell in cells for n in (1, PREPARATIONS)]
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
    parser.add_argument("--seed", type=int, default=SEED)
    args = parser.parse_args()
    report = run(args.calibration, args.lock, args.out, args.seed)
    print(f"{len(report['cells'])} synthetic model cells at {report['elapsed_s']} s per arm")


if __name__ == "__main__":
    main()
