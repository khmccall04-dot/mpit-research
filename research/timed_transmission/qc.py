"""Validate the time ledger and reduce raw detector readings."""

from collections import Counter, defaultdict
from itertools import groupby

import numpy as np

from .intake import ARMS, BANDS, CHARACTERIZATION, READS, number, require


def window_ledger(window, policy):
    """Verify an exclusive timeline, retaining the time charged to each event."""
    close = lambda a, b: abs(a - b) <= number(policy["clock_tolerance_s"])
    events = sorted(window.events, key=lambda event: event.start)
    cursor = window.start
    charged = Counter()
    for event in events:
        duration = event.end - event.start
        require(close(event.start, cursor) and duration > 0, f"{window.id}: gap, overlap or invalid event")
        if event.dwell is not None:
            require(event.dwell > 0 and close(duration, event.dwell), f"{window.id}: dwell/timestamp mismatch")
        charged[event.name] += duration
        cursor = event.end
    elapsed = window.end - window.start
    require(window.start >= 0 and close(cursor, window.end) and close(sum(charged.values()), elapsed),
            f"{window.id}: elapsed ledger mismatch")

    events = [event for event in events if event.name != "idle"]
    sequence = []
    for index, event in enumerate(events):
        if event.name in READS:
            require(index + 1 < len(events) and events[index + 1].name == "readout"
                    and events[index + 1].band == event.band, f"{window.id}: readout must follow every read")
        if event.name == "readout":
            require(index > 0 and events[index - 1].name in READS, f"{window.id}: orphan readout")
        else:
            sequence.append(event)
    groups = [(band, list(group)) for band, group in groupby(sequence, key=lambda event: event.band)]
    require(sorted(band for band, _ in groups) == list(ARMS[window.arm]), f"{window.id}: wrong band sequence")

    if window.stage in CHARACTERIZATION:
        require(len(groups) == 1 and all(event.name == window.stage for event in sequence),
                f"{window.id}: invalid characterization sequence")
    else:
        require(close(elapsed, number(policy["elapsed_s"])), f"{window.id}: unequal elapsed budget")
        integrations = []
        for position, (_, group) in enumerate(groups):
            names = [name for name, _ in groupby(event.name for event in group)]
            expected = ["switch", "settle"] if position else []
            if len(names) > len(expected) and names[len(expected)] == "dark":
                expected.append("dark")
            expected.extend(("open_before", "insert", "sample", "remove", "open_after"))
            require(names == expected, f"{window.id}: invalid open/sample/handling or switch order")
            for name in ("insert", "remove", "switch", "settle"):
                require(sum(event.name == name for event in group) == expected.count(name),
                        f"{window.id}: duplicated {name}")
            integrations.append(sum(event.dwell for event in group if event.name == "sample"))
        require(min(integrations) >= number(policy["min_sample_integration_s_per_band"]),
                f"{window.id}: inadequate specimen integration")
        require(close(min(integrations), max(integrations)), f"{window.id}: split integration is not 50/50")

    return {"elapsed_s": elapsed, "charged_s": dict(charged),
            "band_order": [band for band, _ in groups]}


def validate_timelines(packet):
    ledgers = {}
    sessions = defaultdict(list)
    for window in packet.windows:
        ledgers[window.id] = window_ledger(window, packet.rig["policy"])
        sessions[window.session].append(window)
    for session, windows in sessions.items():
        ordered = sorted(windows, key=lambda window: window.start)
        tolerance = number(packet.rig["policy"]["clock_tolerance_s"])
        require(all(right.start >= left.end - tolerance for left, right in zip(ordered, ordered[1:])),
                f"{session}: overlapping windows")
    return ledgers


def read_issue(event, detector):
    if event.status != "ok":
        return event.status
    if not number(detector["clip_low"]) < event.value < number(detector["clip_high"]):
        return "detector rail"
    return None


def characterization(packet):
    detector = packet.rig["detector"]
    tolerance = number(packet.rig["policy"]["linearity_rel_tol"])
    dark_groups = defaultdict(list)
    ladder = defaultdict(lambda: defaultdict(list))
    for stage, target in (("dark", dark_groups), ("linearity", ladder)):
        for window in packet.stage(stage):
            for event in window.events:
                if event.name != stage:
                    continue
                issue = read_issue(event, detector)
                require(not issue, f"{window.id}: characterization {stage} is {issue}")
                key = (event.band, event.dwell)
                if stage == "dark":
                    target[key].append(event.value)
                else:
                    target[key][event.level].append(event.value)
    require(set(ladder) == set(dark_groups) and {band for band, _ in ladder} == set(BANDS),
            "need dark and linearity coverage at the same dwells in both bands")
    result = {band: {} for band in BANDS}
    for (band, dwell), groups in ladder.items():
        dark = dark_groups[band, dwell]
        require(len(dark) >= 2 and len(groups) >= 3 and min(map(len, groups.values())) >= 2,
                f"{band}/{dwell}s: need repeated darks and repetitions at three or more light levels")
        baseline = float(np.mean(dark))
        levels = np.array(sorted(groups))
        responses = np.array([np.mean(groups[level]) - baseline for level in levels])
        slope = float(levels @ responses / (levels @ levels))
        require(slope > 0 and np.all(np.diff(responses) > 0), f"{band}/{dwell}s: nonmonotone light ladder")
        error = float(np.max(np.abs(responses / (slope * levels) - 1)))
        require(error <= tolerance, f"{band}/{dwell}s: nonlinear ladder residual {error:.6g} exceeds {tolerance:.6g}")
        result[band][str(dwell)] = {
            "dark": baseline, "dark_sd": float(np.std(dark, ddof=1)), "darks": len(dark),
            "raw_min": min(groups[levels[0]]), "raw_max": max(groups[levels[-1]]),
            "levels": levels.tolist(), "dark_subtracted_means": responses.tolist(),
            "max_rel_error": error, "slope": slope,
        }
    return result


def reduce_window(window, rig, calibration, *, interpolate=False):
    detector = rig["detector"]
    selected = defaultdict(list)
    local_dark = defaultdict(list)
    failures = []
    for event in window.events:
        if event.name not in READS:
            continue
        issue = read_issue(event, detector)
        setting = calibration[event.band].get(str(event.dwell))
        if issue or setting is None:
            failures.append(f"{event.band}/{event.name}: {issue or 'uncharacterized dwell'}")
        elif event.name == "dark":
            local_dark[event.band, event.dwell].append(event.value)
        else:
            if not setting["raw_min"] <= event.value <= setting["raw_max"]:
                failures.append(f"{event.band}/{event.name}: outside measured linear range")
            selected[event.band, event.name].append((event, setting))
    if failures:
        return None, failures

    def rate(reads):
        signal, exposure = 0., 0.
        for event, setting in reads:
            dark = local_dark.get((event.band, event.dwell))
            baseline = np.mean(dark) if dark else setting["dark"]
            corrected = event.value - baseline
            signal += corrected if detector["mode"] == "integrated" else corrected * event.dwell
            exposure += event.dwell
        return signal / exposure

    attenuation = []
    for band in ARMS[window.arm]:
        before = selected[band, "open_before"]
        sample = selected[band, "sample"]
        after = selected[band, "open_after"]
        specimen = rate(sample)
        if interpolate:
            def centroid(group):
                return sum((event.start + event.end)*event.dwell/2 for event, _ in group) / sum(
                    event.dwell for event, _ in group)

            first, middle, last = map(centroid, (before, sample, after))
            if not first < middle < last:
                return None, [f"{band}: sample centroid outside the reference bracket"]
            weight = (middle-first)/(last-first)
            reference = (1-weight)*rate(before) + weight*rate(after)
        else:
            reference = rate(before + after)
        if specimen <= 0 or reference <= 0:
            return None, [f"{band}: nonpositive dark-subtracted signal"]
        attenuation.append(float(np.log(reference) - np.log(specimen)))
    return attenuation, []


def blank_residuals(windows, values):
    """Joint signed log residuals, kept in original paired session blocks."""
    residuals = defaultdict(list)
    for window in windows:
        if window.arm == "split_50_50":
            residuals[window.session].append(values[window.id])
    joint = np.array([value for block in residuals.values() for value in block])
    by_arm = {}
    for arm in ARMS:
        observations = np.array([values[window.id] for window in windows if window.arm == arm])
        by_arm[arm] = {"mean": observations.mean(axis=0).tolist(),
                       "max_abs": np.max(np.abs(observations), axis=0).tolist()}
    return {"by_arm": by_arm, "joint_split_covariance": np.cov(joint, rowvar=False).tolist(),
            "joint_split_residuals_by_session": dict(residuals),
            "max_abs_log_residual": max(max(row["max_abs"]) for row in by_arm.values())}
