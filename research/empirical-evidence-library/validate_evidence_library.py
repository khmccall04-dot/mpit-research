#!/usr/bin/env python3
"""
Strict Validator for MPIT Empirical Physical Parameter Evidence Library (v2.0.0).

Enforces Review audit invariants:
  1. All 8 required categories and all required record IDs must exist (rejects deleted required IDs).
  2. Every record ID must be globally unique across all categories (rejects duplicate IDs).
  3. Named unsupported parameters (detector readout noise, installed LED thermal drift,
     and benchtop B2 preparation covariance) MUST have value=None UNCONDITIONALLY, even if
     someone alters their evidence_tier or quantity_class.
  4. Every entry must carry a valid quantity_class distinguishing measured distributions,
     component specifications, tolerances, model sensitivities, rejected candidates, and
     unsupported quantities.
  5. SP 260-116 Table 10c must separately label annual levels, raw year-to-year changes,
     and changes divided by sqrt(2), retaining descriptive correlations without unsupported
     independence-based confidence intervals.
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

ALLOWED_QUANTITY_CLASSES = {
    "measured_distribution",
    "component_specification",
    "regulatory_or_metrology_tolerance",
    "model_sensitivity",
    "unsupported_quantity",
    "rejected_candidate",
}

REQUIRED_UNSUPPORTED_IDS = {
    "det_mpit_readout_noise_unsupported",
    "led_mpit_thermal_drift_unsupported",
    "prep_mpit_b2_benchtop_unsupported",
}

REQUIRED_IDS = REQUIRED_UNSUPPORTED_IDS | {
    "abs_brilliant_blue_fcf_629nm",
    "abs_allura_red_ac_501nm",
    "abs_k2cr2o7_srm935_uv",
    "curve_schott_bg40_og515",
    "curve_lite_v1_recipe_point_screen",
    "curve_goto_2026_rejected",
    "det_vishay_bpw34",
    "led_kingbright_wp710a10_and_wp7113id",
    "cal_nist_sp260_140_transfer_spec",
    "cal_nist_sp260_116_srm930",
    "prep_nbs_sp260_54_uv_analog",
    "path_precision_quartz_10mm",
    "path_ep10_pharma_and_rotation",
    "env_metrology_temp_and_dye_stability",
}

REQUIRED_FIELDS = {
    "id", "material", "quantity_class", "evidence_tier",
    "value", "conditions", "uncertainty", "limitations", "provenance",
}


def validate_data(data):
    """Validate an in-memory evidence library dict; raises ValueError on any violation."""
    if "categories" not in data or not isinstance(data["categories"], dict):
        raise ValueError("Missing top-level 'categories' dictionary.")
    cats = data["categories"]

    missing_cats = [c for c in REQUIRED_CATEGORIES if c not in cats]
    if missing_cats:
        raise ValueError(f"Missing required categories: {missing_cats}")

    seen_ids = set()
    entries_by_id = {}
    class_counts = {}

    for cat in REQUIRED_CATEGORIES:
        entries = cats[cat]
        if not isinstance(entries, list) or len(entries) < 1:
            raise ValueError(f"Category '{cat}' must be a non-empty list.")
        for e in entries:
            missing_f = REQUIRED_FIELDS - set(e.keys())
            if missing_f:
                raise ValueError(f"Entry '{e.get('id')}' in '{cat}' missing fields: {sorted(missing_f)}")
            eid = e["id"]
            if not isinstance(eid, str) or not eid.strip():
                raise ValueError(f"Invalid empty ID in '{cat}'.")
            if eid in seen_ids:
                raise ValueError(f"Duplicate ID detected: '{eid}'.")
            seen_ids.add(eid)
            entries_by_id[eid] = e

            qclass = e["quantity_class"]
            if qclass not in ALLOWED_QUANTITY_CLASSES:
                raise ValueError(f"Entry '{eid}' has invalid quantity_class '{qclass}'.")
            class_counts[qclass] = class_counts.get(qclass, 0) + 1

            prov = e["provenance"]
            if not isinstance(prov, list) or len(prov) < 1:
                raise ValueError(f"Entry '{eid}' must list at least one provenance reference.")

            # UNCONDITIONAL guard: named unsupported IDs must remain null even if tier/class is mutated!
            if eid in REQUIRED_UNSUPPORTED_IDS:
                if e["value"] is not None:
                    raise ValueError(
                        f"Required unsupported ID '{eid}' has non-null value ({e['value']!r}) "
                        f"despite evidence_tier='{e['evidence_tier']}', quantity_class='{qclass}'."
                    )
                if qclass != "unsupported_quantity" or e["evidence_tier"] != "UNSUPPORTED_REQUIRES_MEASUREMENT":
                    raise ValueError(
                        f"Required unsupported ID '{eid}' must keep quantity_class='unsupported_quantity' "
                        f"and evidence_tier='UNSUPPORTED_REQUIRES_MEASUREMENT'."
                    )
            elif qclass == "unsupported_quantity" or e["evidence_tier"] == "UNSUPPORTED_REQUIRES_MEASUREMENT":
                if e["value"] is not None:
                    raise ValueError(f"Unsupported entry '{eid}' must have value=null.")

    missing_ids = sorted(REQUIRED_IDS - seen_ids)
    if missing_ids:
        raise ValueError(f"Deleted or missing required ID(s): {missing_ids}")

    # Verify SP 260-116 glass-filter record separates annual levels, raw changes, and changes/sqrt(2)
    g = entries_by_id["cal_nist_sp260_116_srm930"]["value"]
    for req_key in ("annual_levels_n19", "raw_year_to_year_changes_n18_overlapping", "year_to_year_changes_div_sqrt2_n18_overlapping"):
        if req_key not in g:
            raise ValueError(f"cal_nist_sp260_116_srm930 missing required sub-block '{req_key}'.")
        for forbidden_ci in ("corr_r_ci95", "sd_546p1_ci95", "sd_635_ci95", "detrended_corr_ci95"):
            if forbidden_ci in g[req_key]:
                raise ValueError(f"Unsupported independence-based CI '{forbidden_ci}' found in '{req_key}'.")

    return {"total_entries": len(seen_ids), "class_counts": class_counts, "entries_by_id": entries_by_id}


def validate_file(path=LIB_PATH):
    data = json.loads(Path(path).read_text(encoding="utf-8"))
    summary = validate_data(data)
    print(f"Schema & invariant validation PASSED: {len(REQUIRED_CATEGORIES)} categories, {summary['total_entries']} entries.")
    print("Quantity class breakdown:")
    for k in sorted(summary["class_counts"]):
        print(f"  - {k}: {summary['class_counts'][k]}")

    # Quantitative comparison table clearly tagged by quantity_class
    b2_g = 0.37467
    core_low, core_high = 0.003, 0.015
    print("\n=== Reference Magnitude Comparison vs Core B2 Green-Band Benchmarks (0.003 / 0.015 a_nat) ===")
    print(f"{'Quantity Class':32s} | {'Source / Physical Effect':46s} | {'a_nat':>8s} | {'vs .003':>7s} | {'vs .015':>7s}")
    print("-" * 111)
    rows = [
        ("measured_distribution", "NIST SP 260-116 T4 within-session rescan floor", 0.00010),
        ("measured_distribution", "NBS SP 260-54 T2 within-prep repeat (235 nm)", 0.000297),
        ("component_specification", "Starna/Hellma quartz +/-0.01 mm on B2 (0.10%)", b2_g * 0.001),
        ("measured_distribution", "SP 260-116 T10c diff/sqrt(2) (546.1 nm, n=18)", 0.000632),
        ("measured_distribution", "SP 260-116 T10c raw annual diff (546.1 nm)", 0.000894),
        ("measured_distribution", "SP 260-116 T10c annual level SD (546.1 nm)", 0.000981),
        ("regulatory_or_metrology_tolerance", "NIST SP 260-140 transfer stability (1 hr max)", 0.0005 * math.log(10.0)),
        ("regulatory_or_metrology_tolerance", "EP 10.0 quartz/glass path tol +/-0.5% on B2", b2_g * 0.005),
        ("regulatory_or_metrology_tolerance", "NIST SP 260-140 transfer repeatability (.001 AU)", 0.001 * math.log(10.0)),
        ("regulatory_or_metrology_tolerance", "NIST SP 260-140 transfer repeatability (.002 AU)", 0.002 * math.log(10.0)),
        ("model_sensitivity", "Core 0965766 nearest B2 rejection margin", 0.00829),
        ("regulatory_or_metrology_tolerance", "EP 10.0 180-deg rotation ceiling (0.005 AU)", 0.005 * math.log(10.0)),
    ]
    for qcls, label, mag in rows:
        print(f"{qcls:32s} | {label:46s} | {mag:8.5f} | {mag/core_low:6.2f}x | {mag/core_high:6.2f}x")
    return summary


if __name__ == "__main__":
    validate_file()
