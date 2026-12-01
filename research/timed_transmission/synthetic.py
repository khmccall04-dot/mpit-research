"""Deterministic synthetic packets. No measured hardware data are implied."""

import csv
import json
from pathlib import Path

import numpy as np

from .intake import ARMS, BANDS, CLASSES, EVENT_COLUMNS, SCHEMA, WINDOW_COLUMNS


RATES = (2_000_000, 2_300_000)
MATRIX = np.array([[.12, .02], [.02, .15]])
RECIPES = dict(zip(CLASSES, ((1., 1.), (2/3, 3.), (3., 11/15), (0., 0.))))
ELAPSED = 12.8
RIG = {
    "id": "synthetic-only", "clock": "simulated monotonic seconds",
    "detector": {"model": "synthetic counter", "settings": {"adc": "synthetic"}, "mode": "integrated",
                 "gain": "1", "raw_unit": "modeled counts", "clip_low": 0, "clip_high": 10_000_000},
    "bands": {band: {"id": f"synthetic-{nm}", "center_nm": nm} for band, nm in zip(BANDS, (510, 630))},
    "recipe": {"constituents": ["synthetic constituent 1", "synthetic constituent 2"],
               "amount_unit": "normalized amount", "path_length_mm": 10},
    "policy": {"elapsed_s": ELAPSED, "clock_tolerance_s": .00001, "linearity_rel_tol": .02,
               "min_sample_integration_s_per_band": 3, "max_abs_blank_log_residual": .004},
}


class Generator:
    def __init__(self, destination, kind, rng, scenario):
        self.destination, self.kind, self.rng, self.scenario = destination, kind, rng, scenario
        self.windows, self.events, self.raw = [], [], []
        self.clock_by_session = {}
        self.split_order = {}

    def window(self, stage, session, prep, arm, label="", amounts=(), attenuation=(0., 0.)):
        wid = f"w{len(self.windows)+1:05d}"
        start = self.clock_by_session.get(session, 0.)
        clock = start

        def event(name, band, duration, value=None, dwell=None, level=None):
            nonlocal clock
            raw_index = len(self.raw) if value is not None else ""
            if value is not None:
                self.raw.append(value)
            end = round(clock + duration, 9)
            self.events.append((wid, name, band, clock, end, dwell, raw_index, "ok" if value is not None else "", level))
            clock = end

        def read(name, band, expected, level=None):
            value = self.rng.poisson(expected + 2000) + self.rng.normal(0, 3)
            event(name, band, 1., value, 1., level)
            event("readout", band, .05)

        bands = ARMS[arm]
        if len(bands) == 2:
            order = self.split_order.get(stage, 0)
            self.split_order[stage] = order + 1
            if order % 2:
                bands = bands[::-1]
        for index, band in enumerate(bands):
            band_index = BANDS.index(band)
            rate = RATES[band_index]
            if stage == "dark":
                for _ in range(4):
                    read("dark", band, 0.)
                continue
            if stage == "linearity":
                for level in (.35, .7, 1., 1.2):
                    for _ in range(3):
                        read("linearity", band, rate * level, level)
                continue
            if index:
                event("switch", band, .3)
                event("settle", band, 1.6)
            a = attenuation[band_index]
            if stage == "blank_verify" and self.scenario == "excess-drift":
                a += (.018, -.013)[band_index]
            read("open_before", band, rate)
            event("insert", band, .1)
            for _ in range(3 if len(bands) == 2 else 10):
                read("sample", band, rate * np.exp(-a))
            event("remove", band, .1)
            read("open_after", band, rate)
        self.clock_by_session[session] = clock + 2.
        a1, a2 = amounts or ("", "")
        self.windows.append((wid, stage, session, prep, arm, start, clock, label, a1, a2))

    def preparation(self, stage, session, prep, label=None):
        amounts = RECIPES[label or "blank"]
        attenuation = MATRIX @ amounts
        if label and label != "blank":
            attenuation += self.rng.normal(0, .003, 2)
        if stage == "match" and label == "B1" and self.scenario == "failed-equivalence":
            attenuation[0] += .025
        for arm in self.rng.permutation(list(ARMS)):
            self.window(stage, session, prep, arm, label if label and stage != "blind" else "",
                        amounts if label and stage != "blind" else (), attenuation)

    def save(self):
        self.destination.mkdir()
        manifest = {"schema": SCHEMA, "evidence": "synthetic", "kind": self.kind,
                    "fixture": self.scenario, "rig": RIG}
        (self.destination / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
        for filename, columns, rows in (("windows.csv", WINDOW_COLUMNS, self.windows),
                                        ("events.csv", EVENT_COLUMNS, self.events)):
            with (self.destination / filename).open("w", newline="", encoding="utf-8") as target:
                writer = csv.writer(target)
                writer.writerow(columns)
                writer.writerows(rows)
        np.savez(self.destination / "raw.npz", values=np.array(self.raw, dtype=np.float64))


def generate(root, scenario):
    root = Path(root)
    root.mkdir(parents=True, exist_ok=False)
    rng = np.random.default_rng(414172)
    calibration = Generator(root / "calibration", "calibration", rng, scenario)
    for stage in ("dark", "linearity"):
        for band in BANDS:
            calibration.window(stage, stage, f"{stage}-{band}", band)
    for stage, num_sessions in (("blank_check", 1), ("blank_verify", 2)):
        for index in range(num_sessions):
            session = f"{stage}-{index}"
            for prep in range(3):
                calibration.preparation(stage, session, f"{session}-{prep}")
    standards = [(0., 0.), (.5, 0.), (1., 0.), (2., 0.), (0., .5), (0., 1.), (0., 2.)]
    for index, amounts in enumerate(standards):
        calibration.window("standards", "standards", f"standard-{index}", "split_50_50",
                           amounts=amounts, attenuation=MATRIX @ amounts)
    for stage, count in (("match", 48), ("fit", 18), ("cutoff", 120), ("predict", 260)):
        for index in range(count):
            session = f"{stage}-{index:02d}"
            for label in rng.permutation(CLASSES):
                calibration.preparation(stage, session, f"{session}-{label}", label)
    calibration.save()

    blind = Generator(root / "blinded", "blind", rng, scenario)
    key = {}
    for index in range(2):
        for label in rng.permutation(CLASSES):
            prep = f"opaque-{len(key)+1:02d}"
            key[prep] = str(label)
            blind.preparation("blind", f"blind-{index}", prep, label)
    blind.save()
    (root / "synthetic_decode_key.json").write_text(json.dumps(key, indent=2) + "\n", encoding="utf-8")
