#!/usr/bin/env python3
"""
Validate the MPIT Empirical Physical Parameter Evidence Library (evidence_library.json)
and compute the quantitative Active Falsification Error Budget against Core's B2 benchmarks
(0.003 low-SD and 0.015 high-SD in natural-log attenuation units).
"""

import json
import math
from pathlib import Path

LIB_PATH = Path(__file__).resolve().parent / "evidence_library.json"
REQUIRED_CATEGORIES = [
    "material_absorption_coefficients",
    "spectral_transmission_curves",
    "detector_responsivity_and_noise",
    "illumination_spectra_and_stability",
    "calibration_and_reference_uncertainty",
    "preparation_covariance",
    "path_length_uncertainty",
    "environmental_variability",
]
REQUIRED_FIELDS = {"id", "material", "evidence_tier", "value", "conditions", "uncertainty", "limitations", "provenance"}


def validate():
    data = json.loads(LIB_PATH.read_text(encoding="utf-8"))
    cats = data["categories"]
    missing_cats = [c for c in REQUIRED_CATEGORIES if c not in cats]
    assert not missing_cats, f"Missing categories: {missing_cats}"

    total_entries = 0
    unsupported = []
    disagreements = []
    for cat in REQUIRED_CATEGORIES:
        entries = cats[cat]
        assert len(entries) >= 1, f"Empty category: {cat}"
        for e in entries:
            total_entries += 1
            missing = REQUIRED_FIELDS - set(e.keys())
            assert not missing, f"Entry {e.get('id')} missing fields: {missing}"
            assert isinstance(e["provenance"], list) and len(e["provenance"]) >= 1, f"No provenance for {e['id']}"
            if e["evidence_tier"] == "UNSUPPORTED_REQUIRES_MEASUREMENT":
                assert e["value"] is None, f"Unsupported entry {e['id']} should have value=null"
                unsupported.append((cat, e["id"]))
            if e.get("source_disagreements"):
                disagreements.append((cat, e["id"], len(e["source_disagreements"])))

    print(f"Schema validation PASSED: {len(REQUIRED_CATEGORIES)} categories, {total_entries} entries.")
    print(f"Explicitly flagged UNSUPPORTED parameters ({len(unsupported)}):")
    for cat, eid in unsupported:
        print(f"  - [{cat}] {eid}")
    print(f"Preserved source disagreements ({len(disagreements)}):")
    for cat, eid, cnt in disagreements:
        print(f"  - [{cat}] {eid} ({cnt} disagreement note(s))")

    # Active Falsification Quantitative Budget vs Core B2 (a_nat_g = 0.37467, low SD = 0.003, high SD = 0.015)
    b2_g = 0.37467
    core_low, core_high = 0.003, 0.015
    print("\n=== Active Falsification Quantitative Comparison vs Core B2 Green-Band Benchmarks ===")
    print(f"{'Source / Physical Effect':54s} | {'a_nat mag':>10s} | {'vs 0.003':>8s} | {'vs 0.015':>8s}")
    print("-" * 89)
    budget = [
        ("NIST SP 260-116 T4 within-session rescan floor", 0.00010),
        ("NBS SP 260-54 T2 within-prep repeat (235 nm ref)", 0.000297),
        ("Precision quartz cuvette +/-0.01 mm on B2 (0.10%)", b2_g * 0.001),
        ("NIST SP 260-116 T10c 19-yr visible filter SD", 0.000981),
        ("NIST SP 260-140 transfer spec stability (1 hr max)", 0.0005 * math.log(10.0)),
        ("EP 10.0 cuvette path tolerance +/-0.5% on B2", b2_g * 0.005),
        ("NIST SP 260-140 transfer spec repeatability (0.001 AU)", 0.001 * math.log(10.0)),
        ("NIST SP 260-140 transfer spec repeatability (0.002 AU)", 0.002 * math.log(10.0)),
        ("Core B2 nearest rejection-plane margin (interpolated)", 0.00829),
        ("EP 10.0 180-deg cuvette rotation ceiling (0.005 AU)", 0.005 * math.log(10.0)),
    ]
    for label, mag in budget:
        print(f"{label:54s} | {mag:10.5f} | {mag/core_low:7.2f}x | {mag/core_high:7.2f}x")


if __name__ == "__main__":
    validate()
