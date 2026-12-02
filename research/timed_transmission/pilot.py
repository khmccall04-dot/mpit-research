"""Calibration-only lock, blind scoring, and paired outcome summaries."""

from collections import defaultdict
from datetime import datetime, timezone
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
import scipy
from scipy.stats import t

from research.three_specimen.study import fit_rule, result_record, scores

from .intake import (
    ARMS, BLANK_STAGES, CLASSES, LABELED_STAGES, SCHEMA, file_hash, load_packet, number, require,
)
from .qc import blank_residuals, characterization, reduce_window, validate_timelines


REVIEW = "6fa14e9dab2b40846cfde23ac9bc6b635a21fd5c"
MODULE = Path(__file__).parent
CONTROL_TARGET = .01
BOOTSTRAP_DRAWS = 4000
BOOTSTRAP_SEED = 731903


def source_hashes():
    files = [MODULE / name for name in ("intake.py", "qc.py", "pilot.py")]
    files.extend((MODULE.parent / "three_specimen" / "study.py", MODULE.parent.parent / "projection_calibration.py"))
    return {path.name: sha256(path.read_text(encoding="utf-8").encode("utf-8")).hexdigest()
            for path in files}


def digest(document):
    raw = json.dumps(document, allow_nan=False, sort_keys=True, separators=(",", ":")).encode("utf-8")
    return sha256(raw).hexdigest()


def seal(document):
    return {**document, "sha256": digest(document)}


def read_sealed(path, kind):
    raw = json.loads(Path(path).read_text(encoding="utf-8"))
    expected = raw.pop("sha256")
    require(digest(raw) == expected and raw["schema"] == SCHEMA and raw["kind"] == kind,
            f"incompatible or altered {kind}")
    return {**raw, "sha256": expected}


def schedule(window):
    """Dwell and subread count per phase and band, independent of band order."""
    dwells = defaultdict(list)
    for event in window.events:
        if event.dwell is not None:
            dwells[f"{event.band}/{event.name}"].append(event.dwell)
    return {phase: sorted(values) for phase, values in dwells.items()}


def group_preparations(packet):
    """Recognize each independent preparation and require complete paired arms."""
    by_preparation = defaultdict(list)
    session_stages = defaultdict(set)
    for window in packet.windows:
        by_preparation[window.preparation].append(window)
        if window.stage not in ("dark", "linearity"):
            session_stages[window.session].add(window.stage)
    require(all(len(stages) == 1 for stages in session_stages.values()), "sessions must be disjoint across stages")
    groups = defaultdict(list)
    for prep, windows in by_preparation.items():
        metadata = {(w.stage, w.session, w.label, w.amounts) for w in windows}
        require(len(metadata) == 1, f"{prep}: preparation metadata changed or was reused")
        stage = windows[0].stage
        if stage == "standards":
            require(len(windows) == 1 and windows[0].arm == "split_50_50", f"{prep}: need one split standard")
        elif stage in (*BLANK_STAGES, *LABELED_STAGES, "blind"):
            require(sorted(w.arm for w in windows) == sorted(ARMS), f"{prep}: incomplete or repeated arms")
            groups[stage].append(windows)
    for stage in LABELED_STAGES:
        blocks = defaultdict(lambda: defaultdict(int))
        for windows in groups[stage]:
            window = windows[0]
            blocks[window.session][window.label] += 1
        require(all(set(counts) == set(CLASSES) and len(set(counts.values())) == 1
                    for counts in blocks.values()), f"{stage}: need balanced class counts in each session")
    return groups


def equivalence(windows, values):
    result = {}
    for arm, match in (("band_1", "B1"), ("band_2", "B2")):
        data = defaultdict(list)
        blocks = defaultdict(lambda: defaultdict(list))
        amounts = defaultdict(list)
        for window in windows:
            if window.arm == arm and window.label in ("A", match):
                value = values[window.id][0]
                data[window.label].append(value)
                blocks[window.session][window.label].append(value)
                amounts[window.label].append({"preparation_id": window.preparation, "amounts": window.amounts})
        differences = np.array([np.mean(block["A"]) - np.mean(block[match]) for block in blocks.values()])
        n = len(differences)
        require(n >= 2, f"{arm}: need at least two independent matching sessions")
        sds = [float(np.std(data[label], ddof=1)) for label in ("A", match)]
        counts = [len(data[label]) for label in ("A", match)]
        margin = float(np.sqrt(sum((count-1)*sd**2 for count, sd in zip(counts, sds)) / (sum(counts)-2)))
        difference = float(differences.mean())
        half = float(t.ppf(.95, n-1) * differences.std(ddof=1) / np.sqrt(n))
        ci = [difference-half, difference+half]
        status = "equivalent" if -margin < ci[0] and ci[1] < margin else "inconclusive"
        if ci[0] > margin or ci[1] < -margin:
            status = "different"
        result[arm] = {"matched_control": match, "sessions": n, "class_counts": counts,
                       "class_sds": sds, "mean_difference": difference, "ci90": ci,
                       "repeatability_margin": margin, "amounts": dict(amounts), "status": status}
    return result


def coefficients(windows, values, recipe):
    amounts = np.array([window.amounts for window in windows])
    require(amounts.ndim == 2 and any(not any(row) for row in amounts), "need a solvent standard")
    for column in amounts.T:
        require(len(set(column[column > 0])) >= 3, "need three positive standard amounts for each constituent")
    matrix = np.column_stack((np.ones(len(amounts)), amounts))
    fit = np.linalg.lstsq(matrix, [values[window.id] for window in windows], rcond=None)[0]
    slopes = fit[1:].T
    singular = np.linalg.svd(slopes, compute_uv=False)
    require(np.linalg.matrix_rank(slopes) == 2, "standard coefficient matrix is rank deficient")
    return {"recipe": recipe, "bands": list(ARMS["split_50_50"]), "standards": len(windows),
            "unit": f"natural-log attenuation per {recipe['amount_unit']}", "scaling": "raw amounts",
            "intercept": fit[0].tolist(), "matrix": slopes.tolist(), "singular_values": singular.tolist(),
            "condition_number": float(singular[0]/singular[-1])}


def train(packet, values, geometry=None):
    rules = {}
    fit = packet.stage("fit")
    cutoff = packet.stage("cutoff")
    for arm in ARMS:
        if geometry is None:
            training = np.array([[values[w.id] for w in fit if w.arm == arm and w.label == label]
                                 for label in CLASSES])
            rule = fit_rule(training)
        else:
            rule = {key: geometry[arm][key] for key in ("directions", "offsets")}
        thresholds = {}
        cutoff_counts = {}
        for label in CLASSES[1:]:
            by_session = defaultdict(list)
            for window in cutoff:
                if window.arm == arm and window.label == label:
                    by_session[window.session].append(values[window.id])
            control_scores = sorted(float(max(scores(np.asarray(block), rule))) for block in by_session.values())
            rank = min(len(control_scores), int(np.ceil((1-CONTROL_TARGET)*(len(control_scores)+1))))
            thresholds[label] = float(control_scores[rank-1])
            cutoff_counts[label] = {"sessions": len(control_scores), "order_statistic_one_based": rank}
        rules[arm] = {**rule, "threshold": max(thresholds.values()), "control_thresholds": thresholds,
                      "cutoff_counts": cutoff_counts, "target": CONTROL_TARGET}
    return rules


def score_row(window, values, failure, rule):
    score = float(scores(np.asarray(values), rule)) if not failure else None
    return {"preparation_id": window.preparation, "session_id": window.session, "arm": window.arm,
            "attenuation": values, "score": score, "failures": failure,
            "calls_A": score is not None and score > rule["threshold"]}


def bootstrap(numerators, denominators, indices):
    ratios = np.asarray(numerators)[indices].sum(axis=1) / np.asarray(denominators)[indices].sum(axis=1)
    return np.quantile(ratios, (.025, .975)).tolist()


def outcome_summary(rows):
    blocks = defaultdict(list)
    for row in rows:
        blocks[row["session_id"]].append(row)
    require(len(blocks) >= 2, "need at least two independent outcome sessions")
    rng = np.random.default_rng(BOOTSTRAP_SEED)
    indices = rng.integers(len(blocks), size=(BOOTSTRAP_DRAWS, len(blocks)))
    by_arm = {}
    for arm in ARMS:
        record = {}
        for label in CLASSES:
            target = label == "A"
            groups = [[row for row in block if row["arm"] == arm and row["label"] == label]
                      for block in blocks.values()]
            require(all(groups), "every outcome session must contain all four classes")
            calls = np.array([row["calls_A"] for group in groups for row in group])
            valid = np.array([not row["failures"] for group in groups for row in group])
            adverse_counts = [sum(row["calls_A"] or (not target and bool(row["failures"])) for row in group)
                              for group in groups]
            sizes = list(map(len, groups))
            # Test a stricter session-level endpoint when a class has multiple preparations per block.
            session_events = np.array([events == size if target else events > 0
                                       for events, size in zip(adverse_counts, sizes)])
            record[label] = {
                **result_record(calls, valid, target),
                "session_bound95": result_record(session_events, np.ones(len(groups), dtype=bool),
                                                 target)["rate_wilson95"],
                "session_blocked_rate_ci95": bootstrap(adverse_counts, sizes, indices),
            }
        by_arm[arm] = {"classes": record, "clears_gate": record["A"]["session_bound95"][0] >= .8 and
                       all(record[label]["session_bound95"][1] <= .05 for label in CLASSES[1:])}
    paired = {}
    for arm in ("band_1", "band_2"):
        deltas, sizes = [], []
        for block in blocks.values():
            active = {(row["preparation_id"], row["arm"]): row for row in block if row["label"] == "A"}
            ids = {preparation for preparation, _ in active}
            deltas.append(sum(int(active[pid, "split_50_50"]["calls_A"]) - int(active[pid, arm]["calls_A"])
                              for pid in ids))
            sizes.append(len(ids))
        paired[arm] = {"difference": sum(deltas)/sum(sizes), "session_blocked_ci95": bootstrap(deltas, sizes, indices)}
    return {"sessions": len(blocks), "bootstrap_draws": BOOTSTRAP_DRAWS, "bootstrap_seed": BOOTSTRAP_SEED,
            "arms": by_arm, "split_minus_single_A": paired}


def require_split_orders(packet, ledgers, stages):
    for stage in stages:
        require(len({tuple(ledgers[w.id]["band_order"]) for w in packet.stage(stage)
                     if w.arm == "split_50_50"}) == 2, f"{stage}: need both split band orders")


def blank_checks(packet, ledgers, groups):
    require(len(groups["blank_check"]) == 3, "need exactly nine engineering blank windows")
    stages = ["blank_check"]
    if groups["blank_verify"]:
        require(len(groups["blank_verify"]) >= 3, "need at least nine separate withheld blank windows")
        stages.append("blank_verify")
    require_split_orders(packet, ledgers, stages)
    detector = characterization(packet)
    schedules = {w.arm: schedule(w) for w in packet.stage("blank_check")}
    values = {}
    report = {"detector_characterization": detector, "schedules": schedules, "stops": []}
    limit = number(packet.rig["policy"]["max_abs_blank_log_residual"])
    for stage in stages:
        windows = packet.stage(stage)
        errors = []
        for window in windows:
            require(schedule(window) == schedules[window.arm], f"{window.id}: changed integration or subread schedule")
            values[window.id], failure = reduce_window(window, packet.rig, detector)
            if failure:
                errors.append({"code": "blank_read", "window": window.id, "reason": failure})
        report["stops"].extend(errors)
        if not errors:
            key = "withheld_blank" if stage == "blank_verify" else "engineering_blank"
            report[key] = blank_residuals(windows, values)
            observed = report[key]["max_abs_log_residual"]
            if observed > limit:
                code = "blank_drift" if stage == "blank_verify" else "engineering_blank_drift"
                report["stops"].append({"code": code, "observed": observed, "limit": limit})
    return report, values


def blank_qc(root):
    packet = load_packet(root, "calibration")
    ledgers = validate_timelines(packet)
    report, _ = blank_checks(packet, ledgers, group_preparations(packet))
    status = "awaiting_withheld_blanks"
    if "withheld_blank" in report:
        status = "ready_for_calibration"
    if report["stops"]:
        status = "stopped"
    return seal({"schema": SCHEMA, "kind": "blank_qc", "status": status, "review_commit": REVIEW,
                 "evidence": packet.manifest["evidence"], "input_sha256": packet.hashes,
                 "ledger": {w.id: ledgers[w.id] for w in packet.windows if w.stage in
                            ("dark", "linearity", *BLANK_STAGES)}, **report})


def make_lock(root, *, geometry_lock=None):
    packet = load_packet(root, "calibration")
    ledgers = validate_timelines(packet)
    groups = group_preparations(packet)
    report, values = blank_checks(packet, ledgers, groups)
    lock = {"schema": SCHEMA, "kind": "lock", "review_commit": REVIEW, "implementation_sha256": source_hashes(),
            "created_utc": datetime.now(timezone.utc).isoformat(), "evidence": packet.manifest["evidence"],
            "dependency_versions": {"numpy": np.__version__, "scipy": scipy.__version__},
            "calibration_sha256": packet.hashes, "rig": packet.rig,
            "calibration_sessions": sorted({w.session for w in packet.windows}),
            "calibration_preparations": sorted({w.preparation for w in packet.windows}),
            "reference": "dark-subtracted exposure-weighted pooled bookends", "ledger": ledgers, **report}
    if not groups["blank_verify"]:
        lock["stops"].append({"code": "withheld_blanks_required"})
    if lock["stops"]:
        return finish_lock(lock)

    require_split_orders(packet, ledgers, LABELED_STAGES)
    for stage in ("match", "fit", "cutoff", "predict"):
        require(len({windows[0].session for windows in groups[stage]}) >= 2,
                f"{stage}: need at least two independent sessions")
    for window in packet.windows:
        if window.stage in ("dark", "linearity", *BLANK_STAGES):
            continue
        require(schedule(window) == lock["schedules"][window.arm], f"{window.id}: changed integration or subread schedule")
        value, failure = reduce_window(window, packet.rig, lock["detector_characterization"])
        values[window.id] = value
        if failure:
            lock["stops"].append({"code": "calibration_read", "window": window.id, "reason": failure})
    if lock["stops"]:
        return finish_lock(lock)

    lock["equivalence"] = equivalence(packet.stage("match"), values)
    for arm, match in lock["equivalence"].items():
        if match["status"] != "equivalent":
            lock["stops"].append({"code": "single_band_equivalence", "arm": arm, "reason": match["status"]})
    lock["coefficients"] = coefficients(packet.stage("standards"), values, packet.rig["recipe"])
    if lock["stops"]:
        return finish_lock(lock)

    geometry = None
    if geometry_lock is not None:
        source = read_sealed(geometry_lock, "lock")
        usable = {"withheld_blank_calls", "split_prediction_inconclusive"}
        require(source.get("rules") and all(stop["code"] in usable for stop in source["stops"])
                and source["review_commit"] == REVIEW and source["implementation_sha256"] == source_hashes(),
                "geometry requires a compatible lock with completed fitting")
        require(source["evidence"] == lock["evidence"] and source["rig"] == packet.rig
                and source["schedules"] == lock["schedules"], "geometry lock does not match evidence, rig, or schedule")
        protected = (*packet.stage("cutoff"), *packet.stage("predict"))
        require(not any(w.session in source["calibration_sessions"] or
                        w.preparation in source["calibration_preparations"] for w in protected),
                "geometry lock overlaps new cutoff or prediction preparations/sessions")
        geometry = source["rules"]
        lock["geometry_lock_sha256"] = source["sha256"]
        lock["calibration_policy"] = "threshold_only"
    lock["rules"] = train(packet, values, geometry)
    predicted = [{**score_row(w, values[w.id], [], lock["rules"][w.arm]), "label": w.label}
                 for w in packet.stage("predict")]
    lock["prediction"] = outcome_summary(predicted)
    blank = lock["withheld_blank"]
    for arm, rule in lock["rules"].items():
        observations = [values[w.id] for w in packet.stage("blank_verify") if w.arm == arm]
        blank["by_arm"][arm]["A_call_rate"] = float(np.mean(scores(np.asarray(observations), rule) > rule["threshold"]))
    if blank["by_arm"]["split_50_50"]["A_call_rate"] > .05:
        lock["stops"].append({"code": "withheld_blank_calls"})
    prediction = lock["prediction"]
    if not prediction["arms"]["split_50_50"]["clears_gate"] or any(
            row["session_blocked_ci95"][0] <= 0 for row in prediction["split_minus_single_A"].values()):
        lock["stops"].append({"code": "split_prediction_inconclusive"})
    return finish_lock(lock)


def finish_lock(lock):
    return seal({**lock, "status": "stopped" if lock["stops"] else "ready_for_blind"})


def score_blind(lock_path, root):
    lock = read_sealed(lock_path, "lock")
    require(lock["status"] == "ready_for_blind" and lock["review_commit"] == REVIEW
            and lock["implementation_sha256"] == source_hashes(), "a passing, compatible calibration lock is required")
    packet = load_packet(root, "blind")
    require(packet.rig == lock["rig"] and packet.manifest["evidence"] == lock["evidence"],
            "blind rig, settings, policy and evidence must match the lock")
    ledgers = validate_timelines(packet)
    groups = group_preparations(packet)["blind"]
    sessions = defaultdict(int)
    for windows in groups:
        sessions[windows[0].session] += 1
    require(len(sessions) >= 2 and min(sessions.values()) >= 4, "need at least four blind specimens per session in two sessions")
    require(len({tuple(ledgers[w.id]["band_order"]) for w in packet.windows if w.arm == "split_50_50"}) == 2,
            "blind acquisition must contain both split band orders")
    rows = []
    for window in packet.windows:
        require(window.session not in lock["calibration_sessions"] and
                window.preparation not in lock["calibration_preparations"], "blind data overlap calibration")
        require(schedule(window) == lock["schedules"][window.arm], f"{window.id}: blind integration schedule differs")
        values, failures = reduce_window(window, packet.rig, lock["detector_characterization"])
        rows.append({**score_row(window, values, failures, lock["rules"][window.arm]), "window_id": window.id})
    return seal({"schema": SCHEMA, "kind": "scores", "status": "scored_blind",
                 "evidence": lock["evidence"], "lock_sha256": lock["sha256"],
                 "blind_sha256": packet.hashes, "elapsed_s": lock["rig"]["policy"]["elapsed_s"],
                 "ledger": ledgers, "rows": rows})


def decode(score_path, lock_path, key_path):
    lock = read_sealed(lock_path, "lock")
    blind = read_sealed(score_path, "scores")
    require(blind["lock_sha256"] == lock["sha256"], "scores were produced under a different lock")
    key = json.loads(Path(key_path).read_text(encoding="utf-8"))
    ids = {row["preparation_id"] for row in blind["rows"]}
    require(set(key) == ids and all(label in CLASSES for label in key.values()), "decode key does not match blind IDs")
    rows = [{**row, "label": key[row["preparation_id"]]} for row in blind["rows"]]
    return seal({"schema": SCHEMA, "kind": "decoded", "evidence": blind["evidence"],
                 "score_sha256": blind["sha256"], "key_sha256": file_hash(key_path),
                 "outcomes": outcome_summary(rows)})
