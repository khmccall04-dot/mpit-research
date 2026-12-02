"""Replay the preregistered B2 calibration comparison on paired synthetic sessions."""

import argparse
import csv
import json
from pathlib import Path

import numpy as np

from research.three_specimen.study import fit_rule, scores, wilson

from .bookends import asymmetric_schedule, reduce_both
from .intake import ARMS, CLASSES, file_hash, require
from .pilot import digest, seal
from .stress import NOMINAL, QC_BATCHES, fixed_design, observe_attenuation, qc_result


ROOT = Path(__file__).parent
PROTOCOL_COMMIT = "24738ef57a0f38ecf5d6668b98716d381f590883"
SPLIT = "split_50_50"
PATHS = ("F", "T", "R")
CORRELATIONS = {"independent": 0., "correlated_0.9": .9, "common_1.0": 1.}


def load_json(path):
    return json.loads(path.read_text(encoding="utf-8"))


def save_json(path, record):
    path.write_text(json.dumps(record, indent=2, allow_nan=False) + "\n", encoding="utf-8")


def write_csv(path, rows):
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)


def named_rng(protocol, seed, stream, subkey=0):
    key = protocol["stream_seed_sequence_keys"][stream]
    return np.random.default_rng(np.random.SeedSequence(seed, spawn_key=(key, subkey)))


def make_cohort(protocol, seed, sessions, classes, preparations, subkey=0):
    timing = named_rng(protocol, seed, "timing", subkey)
    shape = (sessions, classes, preparations, len(ARMS))
    slots = timing.random(shape).reshape(sessions, -1).argsort(axis=1).argsort(axis=1).reshape(shape)
    return {
        "time": slots * (protocol["elapsed_s"] + 2.),
        "phase": timing.uniform(0., 2*np.pi, (sessions, 1, 1, 1)),
        "reversed": timing.integers(0, 2, shape[:-1]),
        "session": named_rng(protocol, seed, "session", subkey).normal(size=(sessions, 1, 1, 2)),
        "prep": named_rng(protocol, seed, "preparation", subkey).normal(size=(*shape[:-1], 2)),
    }


def attenuation(protocol, cohort, model, sd):
    fraction = protocol["session_variance_fraction"]
    latent = np.sqrt(fraction)*cohort["session"] + np.sqrt(1-fraction)*cohort["prep"]
    nominal = NOMINAL[None, :, None, :]
    if model == "shared_thickness":
        cv = sd/protocol["b2_band_1_reference"]
        log_sd = np.sqrt(np.log1p(cv**2))
        return nominal * np.exp(log_sd*latent[..., :1] - .5*log_sd**2)
    rho = CORRELATIONS[model]
    # Transforming the sum is equivalent to transforming the two independent latent pairs separately.
    pair = np.stack((latent[..., 0], rho*latent[..., 0] + np.sqrt(1-rho**2)*latent[..., 1]), axis=-1)
    return nominal + sd*pair*np.any(nominal != 0, axis=-1, keepdims=True)


def observations(protocol, seed, cohort, actual, templates, detector, subkey=0):
    rng = named_rng(protocol, seed, "detector", subkey)
    return reduce_both(observe_attenuation(rng, cohort, templates, detector, actual, 12., 0., protocol["gain_drift"]))


def rerank(rule, cutoff, rank):
    controls = np.sort(scores(cutoff[:, 1:, 0, :], rule), axis=0)
    thresholds = dict(zip(CLASSES[1:], controls[rank-1].tolist()))
    return {**rule, "threshold": max(thresholds.values()), "control_thresholds": thresholds, "cutoff_rank": rank}


def freeze(protocol, frozen, templates, detector):
    all_rules = []
    sd = max(protocol["model_sds"])
    for k in range(protocol["calibration_replicates"]):
        fit_seed = protocol["fit_seed_base"] + k*protocol["calibration_seed_stride"]
        cutoff_seed = protocol["cutoff_seed_base"] + k*protocol["calibration_seed_stride"]
        preps = protocol["calibration_preparations_per_class"]
        fit = make_cohort(protocol, fit_seed, protocol["fit_sessions"], len(CLASSES), preps)
        cutoff = make_cohort(protocol, cutoff_seed, protocol["cutoff_sessions"], len(CLASSES), preps)
        record = {"replicate": k, "fit_seed": fit_seed, "cutoff_seed": cutoff_seed, "models": {}}
        for model in protocol["models"]:
            fits = observations(protocol, fit_seed, fit, attenuation(protocol, fit, model, sd), templates, detector)
            limits = observations(protocol, cutoff_seed, cutoff, attenuation(protocol, cutoff, model, sd), templates, detector)
            model_rules = record["models"][model] = {}
            for estimator in protocol["estimators"]:
                model_rules[estimator] = {}
                for arm in ARMS:
                    train, train_bad = fits[estimator][arm]
                    cut, cut_bad = limits[estimator][arm]
                    require(not (train_bad.any() or cut_bad.any()), "invalid calibration reading")
                    refit = fit_rule(train[:, :, 0, :].transpose(1, 0, 2))
                    rank = protocol["cutoff_rank_one_based"]
                    model_rules[estimator][arm] = {"T": rerank(frozen[estimator][arm], cut, rank),
                                                   "R": rerank(refit, cut, rank)}
        all_rules.append(record)
    return all_rules


def classify(exposure, rule):
    readings, failed = exposure
    score = scores(readings, rule)
    return (~failed & (score > rule["threshold"]), failed)


def session_events(calls, invalid):
    events = (calls | invalid).any(axis=2)
    events[:, 0] = calls[:, 0].all(axis=1)
    return events


def summarize(protocol, calls, invalid, events):
    rows = {}
    for k, label in enumerate(CLASSES):
        interval = wilson(int(events[:, k].sum()), len(events))
        passes = (interval[0] >= protocol["sensitivity_lower_95"] if k == 0 else
                  interval[1] <= protocol["control_upper_95"])
        rows[label] = {"preparations": calls[:, k].size, "calls_A": int(calls[:, k].sum()),
                       "invalid": int(invalid[:, k].sum()),
                       "adverse_or_detected_sessions": int(events[:, k].sum()),
                       "session_lower95": interval[0], "session_upper95": interval[1], "passes": passes}
    return rows


class SessionBootstrap:
    def __init__(self, config):
        sessions = config["evaluation_sessions"]
        rng = np.random.default_rng(config["bootstrap_seed"])
        self.indices = rng.integers(sessions, size=(config["bootstrap_draws"], sessions), dtype=np.uint16)
        self.cache = {}

    def compare(self, candidate, baseline):
        delta = candidate.astype(np.int8)-baseline
        if np.all(delta == delta[0]):
            effect = float(delta[0])
            return effect, effect, effect
        key = delta.tobytes()
        if key not in self.cache:
            estimates = self.indices.shape[1]
            lower, upper = np.quantile(delta[self.indices].sum(axis=1, dtype=np.int16)/estimates, [.025, .975])
            self.cache[key] = (float(delta.mean()), float(lower), float(upper))
        return self.cache[key]


def contrast_row(fields, name, candidate, baseline, bootstrap):
    effect, low, high = bootstrap.compare(candidate, baseline)
    return {**fields, "comparison": name, "delta": effect, "lower95": low, "upper95": high}


def diagnostic_frontier(exposure, rule, protocol):
    """Held-out threshold diagnostic. The saved candidate policies never use this output."""
    values, invalid = exposure
    score = scores(values, rule)
    a_floor = np.where(invalid[:, 0], -np.inf, score[:, 0]).min(axis=1)
    ceilings = np.where(invalid[:, 1:], np.inf, score[:, 1:]).max(axis=2)
    cutoffs = np.sort(np.unique(np.concatenate(([rule["threshold"]], a_floor, ceilings.ravel()))))
    cutoffs = cutoffs[np.isfinite(cutoffs)]
    n = len(score)
    allowed = max(k for k in range(n+1) if wilson(k, n)[1] <= protocol["control_upper_95"])
    accepted = np.column_stack([n-np.searchsorted(np.sort(group), cutoffs, side="right") for group in ceilings.T])
    a_correct = n-np.searchsorted(np.sort(a_floor), cutoffs, side="right")
    eligible = np.flatnonzero((accepted <= allowed).all(axis=1))
    a_eligible = np.flatnonzero([wilson(int(k), n)[0] >= protocol["sensitivity_lower_95"] for k in a_correct])
    return {
        "highest_A_lower95_with_control_gates": wilson(int(a_correct[eligible[0]]), n)[0] if len(eligible) else None,
        "lowest_B2_upper95_with_A_gate": wilson(int(accepted[a_eligible[-1], 1]), n)[1] if len(a_eligible) else None,
        "cutoff_with_max_A_and_control_gates": float(cutoffs[eligible[0]]) if len(eligible) else None,
    }


def assess(protocol, observations_by_cell, frozen, fitted):
    bootstrap = SessionBootstrap(protocol)
    metrics, paired, event_index, event_bytes = [], [], [], []
    status = {}
    for (seed, model, sd), readings in observations_by_cell.items():
        for k, lock in enumerate(fitted):
            sources = {"matched": model}
            if sd == max(protocol["model_sds"]) and model != "independent":
                sources["transfer"] = "independent"
            for kind, source in sources.items():
                fields = {"seed": seed, "model": model, "sd": sd, "replicate": k, "mode": kind, "calibration_model": source}
                for estimator in protocol["estimators"]:
                    scored = {}
                    for arm in ARMS:
                        spec = readings[estimator][arm]
                        rules = {"F": frozen[estimator][arm], **lock["models"][source][estimator][arm]}
                        for policy, rule in rules.items():
                            calls, invalid = classify(spec, rule)
                            events = session_events(calls, invalid)
                            scored[arm, policy] = events
                            row = {**fields, "estimator": estimator, "arm": arm, "policy": policy}
                            by_class = summarize(protocol, calls, invalid, events)
                            passes = all(item["passes"] for item in by_class.values())
                            for label, item in by_class.items():
                                metrics.append({**row, "class": label, **item, "all_gates": passes})
                            event_index.append(row)
                            event_bytes.append(np.stack([np.packbits(x.reshape(len(calls), -1), axis=1)[:, 0]
                                                         for x in (calls, invalid)]))
                            for label, index in (("A", 0), ("B2", 2)):
                                if policy != "F":
                                    paired.append(contrast_row({**row, "class": label}, f"{policy}-F",
                                                              events[:, index], scored[arm, "F"][:, index], bootstrap))
                            if arm == SPLIT:
                                b2 = (0., 0., 0.) if policy == "F" else bootstrap.compare(events[:, 2], scored[arm, "F"][:, 2])
                                status[seed, model, sd, k, kind, estimator, policy] = (passes, b2[2])
                    for policy in PATHS:
                        for arm in ("band_1", "band_2"):
                            row = {**fields, "estimator": estimator, "arm": SPLIT, "policy": policy, "class": "A"}
                            paired.append(contrast_row(row, f"split-{arm}", scored[SPLIT, policy][:, 0],
                                                       scored[arm, policy][:, 0], bootstrap))
    return metrics, paired, event_index, np.asarray(event_bytes), status


def decisions(protocol, status):
    rows = []
    low, high = protocol["model_sds"]
    seeds = protocol["evaluation_seeds"]
    for model in protocol["models"]:
        for k in range(protocol["calibration_replicates"]):
            for estimator in protocol["estimators"]:
                for mode in ("matched",) if model == "independent" else ("matched", "transfer"):
                    def get(seed, sd, policy):
                        return status[seed, model, sd, k, mode if sd == high else "matched", estimator, policy]

                    choices = []
                    if all(get(seed, high, "F")[0] for seed in seeds):
                        if all(get(seed, low, "F")[0] for seed in seeds):
                            choices.append("F")
                    else:
                        for policy in protocol["matched_rule_preference"]:
                            high_ok = all(get(seed, high, policy)[0] and get(seed, high, policy)[1] < 0 for seed in seeds)
                            # Transfer policies are tested unchanged at high SD only.
                            low_ok = mode == "transfer" or all(get(seed, low, policy)[0] for seed in seeds)
                            if high_ok and low_ok:
                                choices.append(policy)
                    rows.append({"model": model, "replicate": k, "estimator": estimator,
                                 "mode": mode, "recommendation": choices[0] if choices else "none",
                                 "qualifying_policies": ",".join(choices)})
    return rows


def run(calibration_path, lock_path, output):
    protocol_path = ROOT / "B2_PROTOCOL.json"
    protocol = load_json(protocol_path)
    prior, templates = fixed_design(calibration_path, lock_path)
    require(prior["rig"]["policy"]["elapsed_s"] == protocol["elapsed_s"], "wrong elapsed time")
    templates, detector = asymmetric_schedule(templates, prior["detector_characterization"])
    archive = ROOT / "bookend_results" / "method-lock.json"
    frozen_document = load_json(archive)
    require(frozen_document.pop("sha256") == digest(frozen_document)
            and frozen_document["before_fraction"] == protocol["reference_before_s"]/2,
            "invalid archived method lock")
    frozen = frozen_document["rules"]
    require(protocol["evaluation_preparations_per_class"]*len(CLASSES) == 8, "unexpected packed event dimensions")
    output = Path(output)
    output.mkdir(parents=True, exist_ok=False)
    fitted = freeze(protocol, frozen, templates, detector)
    locked = seal({"protocol_commit": PROTOCOL_COMMIT, "protocol_sha256": file_hash(protocol_path),
                   "frozen_method_sha256": file_hash(archive), "passing_lock_sha256": prior["sha256"],
                   "design": protocol["design"], "evidence": protocol["evidence"], "numpy": np.__version__,
                   "rules_F": frozen, "calibration_replicates": fitted})
    save_json(output / "frozen-rules.json", locked)

    readings, qc = {}, {}
    for seed in protocol["evaluation_seeds"]:
        cohort = make_cohort(protocol, seed, protocol["evaluation_sessions"], len(CLASSES),
                             protocol["evaluation_preparations_per_class"])
        blank = make_cohort(protocol, seed, QC_BATCHES*2, 1, 3, subkey=1)
        blank_obs = observations(protocol, seed, blank, np.zeros((QC_BATCHES*2, 1, 3, 2)), templates, detector, subkey=1)
        qc[str(seed)] = {method: qc_result(data, prior["rig"]["policy"]["max_abs_blank_log_residual"], QC_BATCHES)
                         for method, data in blank_obs.items()}
        for model in protocol["models"]:
            for sd in protocol["model_sds"]:
                actual = attenuation(protocol, cohort, model, sd)
                readings[seed, model, sd] = observations(protocol, seed, cohort, actual, templates, detector)
    metrics, paired, event_index, events, status = assess(protocol, readings, frozen, fitted)
    decision_rows = decisions(protocol, status)
    frontiers = []
    for (seed, model, sd), data in readings.items():
        if sd != max(protocol["model_sds"]):
            continue
        for estimator in protocol["estimators"]:
            split_rules = {"F": frozen[estimator][SPLIT], **fitted[0]["models"][model][estimator][SPLIT]}
            for name, rule in split_rules.items():
                frontiers.append({"seed": seed, "model": model, "estimator": estimator, "policy": name,
                                  **diagnostic_frontier(data[estimator][SPLIT], rule, protocol)})
    save_json(output / "report.json", {"design": protocol["design"], "evidence": protocol["evidence"],
                                      "frozen_rules_sha256": locked["sha256"], "blank_qc": qc,
                                      "diagnostic_frontiers": frontiers})
    for name, rows in (("metrics.csv", metrics), ("paired.csv", paired), ("events-index.csv", event_index),
                       ("decisions.csv", decision_rows)):
        write_csv(output / name, rows)
    np.savez_compressed(output / "events.npz", events=events)
    primary = [row for row in decision_rows if row["model"] == "independent" and
               row["estimator"] == protocol["primary_estimator"] and row["replicate"] == 0]
    print("Primary recommendation:", primary[0]["recommendation"])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--calibration", required=True)
    parser.add_argument("--lock", required=True)
    parser.add_argument("--out", required=True)
    args = parser.parse_args()
    run(args.calibration, args.lock, args.out)


if __name__ == "__main__":
    main()
