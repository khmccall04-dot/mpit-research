"""Exploratory synthetic B2 transfer under a class-specific mean shift after calibration."""

import argparse
from pathlib import Path

from .b2_recalibration import (
    PROTOCOL_COMMIT, ROOT, SPLIT, attenuation, classify, load_json, make_cohort, observations,
    save_json, session_events, summarize, write_csv,
)
from .bookends import asymmetric_schedule
from .intake import CLASSES, require
from .pilot import digest
from .stress import fixed_design


SEEDS = (1270801, 1270802)
DECLINES = (0., .01, .02, .04, .06)
ASSUMED_SD = (.015, .0224)


def run(calibration_path, lock_path, b2_lock, output):
    protocol = load_json(ROOT / "B2_PROTOCOL.json")
    original, templates = fixed_design(calibration_path, lock_path)
    templates, detector = asymmetric_schedule(templates, original["detector_characterization"])
    locked = load_json(Path(b2_lock))
    signature = locked.pop("sha256")
    require(signature == digest(locked) and locked["protocol_commit"] == PROTOCOL_COMMIT
            and locked["passing_lock_sha256"] == original["sha256"], "incompatible B2 comparison lock")
    rules = locked["calibration_replicates"][0]["models"]
    output = Path(output)
    output.mkdir(parents=True, exist_ok=False)
    save_json(output / "design.json", {
        "design": "mpit-b2-shift-transfer-exploratory-v1", "evidence": "synthetic",
        "b2_rules_sha256": signature, "seeds": SEEDS, "B2_mean_relative_declines": DECLINES,
        "B2_band_1_sd_before_mean_shift": ASSUMED_SD, "model": "shared_thickness",
        "elapsed_s": protocol["elapsed_s"], "calibration_replicate": 0,
    })
    rows = []
    for seed in SEEDS:
        cohort = make_cohort(protocol, seed, protocol["evaluation_sessions"], len(CLASSES),
                             protocol["evaluation_preparations_per_class"])
        for sd in ASSUMED_SD:
            for decline in DECLINES:
                actual = attenuation(protocol, cohort, "shared_thickness", sd)
                actual[:, 2] *= 1-decline
                readings = observations(protocol, seed, cohort, actual, templates, detector)
                for estimator in protocol["estimators"]:
                    for source, policy in (("independent", "T"), ("independent", "R"), ("shared_thickness", "R")):
                        rule = rules[source][estimator][SPLIT][policy]
                        calls, invalid = classify(readings[estimator][SPLIT], rule)
                        summary = summarize(protocol, calls, invalid, session_events(calls, invalid))
                        rows.append({
                            "seed": seed, "sd": sd, "B2_relative_decline": decline, "estimator": estimator,
                            "source": source, "policy": policy,
                            "A_lower95": summary["A"]["session_lower95"], "B2_upper95": summary["B2"]["session_upper95"],
                            "B2_false_calls": summary["B2"]["calls_A"],
                            "all_gates": all(item["passes"] for item in summary.values()),
                        })
    write_csv(output / "transfer.csv", rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--calibration", required=True)
    parser.add_argument("--lock", required=True)
    parser.add_argument("--b2-lock", required=True)
    parser.add_argument("--out", required=True)
    args = parser.parse_args()
    run(args.calibration, args.lock, args.b2_lock, args.out)


if __name__ == "__main__":
    main()
