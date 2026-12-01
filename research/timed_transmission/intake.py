"""Versioned input packets for the timed direct-transmission pilot."""

import csv
from collections import defaultdict
from dataclasses import dataclass
from hashlib import sha256
import json
import math
from pathlib import Path

import numpy as np


SCHEMA = "mpit-timed-transmission-v1"
CLASSES = ("A", "B1", "B2", "blank")
ARMS = {"band_1": ("band_1",), "band_2": ("band_2",), "split_50_50": ("band_1", "band_2")}
BANDS = ARMS["split_50_50"]
CHARACTERIZATION = ("dark", "linearity")
BLANK_STAGES = ("blank_check", "blank_verify")
LABELED_STAGES = ("match", "fit", "cutoff", "predict")
CALIBRATION_STAGES = (*CHARACTERIZATION, *BLANK_STAGES, "standards", *LABELED_STAGES)
READS = ("dark", "linearity", "open_before", "sample", "open_after")
OVERHEAD = ("insert", "remove", "switch", "settle", "readout", "idle")
WINDOW_COLUMNS = (
    "window_id", "stage", "session_id", "preparation_id", "arm", "start_s", "end_s",
    "label", "amount_1", "amount_2",
)
EVENT_COLUMNS = (
    "window_id", "event", "band", "start_s", "end_s", "integration_s", "raw_index",
    "status", "input_level",
)
PACKET_FILES = ("manifest.json", "windows.csv", "events.csv", "raw.npz")


def require(condition, message):
    if not condition:
        raise ValueError(message)


def file_hash(path):
    with Path(path).open("rb") as source:
        return sha256(source.read()).hexdigest()


def number(value):
    result = float(value)
    require(math.isfinite(result), "numbers must be finite")
    return result


def read_csv(path, columns):
    with path.open(newline="", encoding="utf-8") as stream:
        reader = csv.DictReader(stream)
        require(tuple(reader.fieldnames or ()) == columns, f"{path.name}: expected {','.join(columns)}")
        for line, row in enumerate(reader, 2):
            require(None not in row and None not in row.values(), f"{path.name}:{line}: wrong field count")
            yield {key: value.strip() for key, value in row.items()}


def nonempty(value):
    return isinstance(value, str) and bool(value.strip())


def validate_manifest(manifest, kind):
    require(manifest["schema"] == SCHEMA and manifest["kind"] == kind, "incompatible packet schema or kind")
    require(manifest["evidence"] in ("synthetic", "measured"), "invalid evidence label")
    rig = manifest["rig"]
    detector = rig["detector"]
    recipe = rig["recipe"]
    policy = rig["policy"]
    names = (rig["id"], rig["clock"], detector["model"], detector["raw_unit"], detector["gain"],
             rig["bands"]["band_1"]["id"], rig["bands"]["band_2"]["id"], recipe["amount_unit"])
    require(all(map(nonempty, names)), "missing rig, clock, detector, band or recipe metadata")
    require(isinstance(detector["settings"], dict), "detector settings must be an object")
    require(detector["mode"] in ("integrated", "mean"), "invalid detector mode")
    require(number(detector["clip_low"]) < number(detector["clip_high"]), "invalid detector rails")
    wavelengths = [number(rig["bands"][band]["center_nm"]) for band in BANDS]
    require(min(wavelengths) > 0 and wavelengths[0] != wavelengths[1], "invalid band centers")
    amounts = recipe["constituents"]
    require(isinstance(amounts, list) and len(amounts) == 2 and all(map(nonempty, amounts))
            and amounts[0] != amounts[1], "expected two distinct constituents")
    require(number(recipe["path_length_mm"]) > 0, "path length must be positive")
    require(0 < number(policy["clock_tolerance_s"]) < number(policy["elapsed_s"]) / 100,
            "clock tolerance must be positive and below 1% of budget")
    require(0 < number(policy["linearity_rel_tol"]) < 1, "invalid linearity tolerance")
    require(number(policy["min_sample_integration_s_per_band"]) > 0, "minimum integration must be positive")
    require(number(policy["max_abs_blank_log_residual"]) > 0, "blank tolerance must be positive")


@dataclass(frozen=True)
class Event:
    name: str
    band: str
    start: float
    end: float
    dwell: float | None
    value: float | None
    status: str
    level: float | None


@dataclass(frozen=True)
class Window:
    id: str
    stage: str
    session: str
    preparation: str
    arm: str
    start: float
    end: float
    label: str
    amounts: tuple
    events: tuple


@dataclass(frozen=True)
class Packet:
    manifest: dict
    hashes: dict
    windows: tuple

    @property
    def rig(self):
        return self.manifest["rig"]

    def stage(self, name):
        return [window for window in self.windows if window.stage == name]


def load_events(root):
    with np.load(root / "raw.npz", allow_pickle=False) as archive:
        require(archive.files == ["values"], "raw.npz must contain only values")
        values = archive["values"]
    require(values.ndim == 1 and values.dtype.kind in "iuf" and np.isfinite(values).all(),
            "raw.values must be a finite real numeric vector")
    used = set()
    events = defaultdict(list)
    for row in read_csv(root / "events.csv", EVENT_COLUMNS):
        name, band, status = row["event"], row["band"], row["status"]
        raw, dwell, level = row["raw_index"], row["integration_s"], row["input_level"]
        require(name in (*READS, *OVERHEAD), f"unknown event {name}")
        value = None
        if name in READS:
            require(band in BANDS and status in ("ok", "missing", "clipped") and dwell,
                    f"{name}: missing or invalid read fields")
            require(bool(raw) == (status != "missing"), f"{name}: invalid raw index for {status} read")
            if raw:
                index = int(raw)
                require(0 <= index < len(values) and index not in used, "invalid or reused raw index")
                used.add(index)
                value = float(values[index])
            require(bool(level) == (name == "linearity"), f"{name}: invalid input level field")
            require(not level or number(level) > 0, "linearity levels must be positive")
        else:
            require(not any((raw, dwell, level, status)), f"{name}: unexpected read fields")
            require(band in BANDS or (name == "idle" and not band), f"{name}: invalid overhead band")
        events[row["window_id"]].append(Event(name, band, number(row["start_s"]), number(row["end_s"]),
                                             number(dwell) if dwell else None, value, status,
                                             number(level) if level else None))
    require(len(used) == len(values), "raw.npz contains unreferenced rows")
    return events


def load_packet(root, kind):
    root = Path(root)
    hashes = {name: file_hash(root / name) for name in PACKET_FILES}
    manifest = json.loads((root / "manifest.json").read_text(encoding="utf-8"))
    validate_manifest(manifest, kind)
    events = load_events(root)
    windows = []
    for row in read_csv(root / "windows.csv", WINDOW_COLUMNS):
        wid, stage, label = row["window_id"], row["stage"], row["label"]
        session, prep, arm = row["session_id"], row["preparation_id"], row["arm"]
        require(wid and wid in events and session and prep and arm in ARMS, f"invalid window {wid}")
        require(stage in (("blind",) if kind == "blind" else CALIBRATION_STAGES), f"{wid}: invalid stage")
        raw_amounts = (row["amount_1"], row["amount_2"])
        amounts = ()
        if stage in (*LABELED_STAGES, "standards"):
            amounts = tuple(map(number, raw_amounts))
            require(min(amounts) >= 0, f"{wid}: negative material amount")
            if stage in LABELED_STAGES:
                require(label in CLASSES and (label == "blank") == (max(amounts) == 0),
                        f"{wid}: invalid label or recipe")
            else:
                require(not label and sum(amount > 0 for amount in amounts) <= 1,
                        f"{wid}: standard must be pure or solvent")
        else:
            require(not label and not any(raw_amounts), f"{wid}: unexpected specimen labels or amounts")
        windows.append(Window(wid, stage, session, prep, arm, number(row["start_s"]),
                              number(row["end_s"]), label, amounts, tuple(events.pop(wid))))
    require(windows and not events, "missing windows or events for unknown windows")
    return Packet(manifest, hashes, tuple(windows))
