# Timed direct-transmission pilot

This software implements the [Issue #1 review lock](https://github.com/khmccall04-dot/mpit-research/blob/6fa14e9dab2b40846cfde23ac9bc6b635a21fd5c/research/issue1-review/PILOT_LOCK.md). Its bundled workloads are generated synthetic data. They exercise the time budget, blank and equivalence stops, calibration lock, and blind score on a single transmission path.

## Replay

Run from the repository root with the dependencies in `requirements.txt`. Each output file and fixture directory must be new.

```sh
python -m research.timed_transmission generate --scenario passing --out runs/pilot-pass
python -m research.timed_transmission blank-qc --input runs/pilot-pass/calibration --out runs/pilot-pass/qc.json
python -m research.timed_transmission lock --input runs/pilot-pass/calibration --out runs/pilot-pass/lock.json
python -m research.timed_transmission score --input runs/pilot-pass/blinded --lock runs/pilot-pass/lock.json --out runs/pilot-pass/scores.json
python -m research.timed_transmission decode --scores runs/pilot-pass/scores.json --lock runs/pilot-pass/lock.json --key runs/pilot-pass/synthetic_decode_key.json --out runs/pilot-pass/decoded.json
python -m research.timed_transmission generate --scenario excess-drift --out runs/pilot-drift
python -m research.timed_transmission lock --input runs/pilot-drift/calibration --out runs/pilot-drift/lock.json
python -m research.timed_transmission generate --scenario failed-equivalence --out runs/pilot-equivalence
python -m research.timed_transmission lock --input runs/pilot-equivalence/calibration --out runs/pilot-equivalence/lock.json
python -m unittest discover -v
```

The last two `lock` invocations are expected to exit 2 and write `stopped` JSON. A stopped lock cannot score blind data. `blank-qc` works on just the engineering blank packet and returns `awaiting_withheld_blanks`; include withheld blanks to reach `ready_for_calibration`. The synthetic feasibility workload uses 12.8 simulated seconds per arm, eight independent evaluation preparations, and 24 arm windows. Its larger, labeled calibration prediction block tests the statistical gate. The eight-specimen workload cannot confirm that gate even with perfect scores.

## Packet format v1

Each input directory has four files. Use UTF-8 for JSON and CSV, comma delimiters, the exact column order below, and one seconds clock per session. Clocks may reset between sessions. Each timestamp is on its session clock, with integration measured in seconds on the same scale. IDs are case sensitive and nonempty. Use opaque preparation, window, and session IDs for the blind packet. Numeric fields must be finite.

### `manifest.json`

```json
{
  "schema": "mpit-timed-transmission-v1",
  "kind": "calibration",
  "evidence": "synthetic",
  "rig": {
    "id": "example",
    "clock": "monotonic-seconds",
    "detector": {
      "model": "example model",
      "settings": {"adc_range": "fixed range"},
      "gain": "fixed gain identifier",
      "raw_unit": "native counts",
      "mode": "integrated",
      "clip_low": 0,
      "clip_high": 10000000
    },
    "bands": {
      "band_1": {"id": "band source or filter 1", "center_nm": 510},
      "band_2": {"id": "band source or filter 2", "center_nm": 630}
    },
    "recipe": {
      "constituents": ["constituent 1", "constituent 2"],
      "amount_unit": "concentration unit",
      "path_length_mm": 10
    },
    "policy": {
      "elapsed_s": 12.8,
      "clock_tolerance_s": 0.00001,
      "linearity_rel_tol": 0.02,
      "min_sample_integration_s_per_band": 3,
      "max_abs_blank_log_residual": 0.004
    }
  }
}
```

Set `kind` to `calibration` or `blind`. Set `evidence` to `synthetic` or `measured` according to provenance. The `rig` object, including the full `settings` object and evidence type, must agree across calibration and blind packets. The numbers above describe a simulated detector and a prespecified engineering blank limit for the fixture. The limit is a policy input and has no general physical interpretation. Choose and document tolerances before examining outcome data. Detector mode `integrated` represents counts or other exposure-integrated native readings. Mode `mean` represents average voltage or another dwell-average signal. Both modes use dwell-matched darks and exposure weighting. Rails are inclusive failures. Record the relevant ADC, analog gain, and fixed acquisition controls in `settings`. The model uses one fixed detector channel or a predeclared scalar reduction.

### `windows.csv`

```csv
window_id,stage,session_id,preparation_id,arm,start_s,end_s,label,amount_1,amount_2
```

| Stage | Window design |
| --- | --- |
| `dark`, `linearity` | Single-band characterization windows. Include each distinct band/dwell combination that occurs anywhere in the timed experiment. |
| `blank_check` | Three handled blank preparations, each acquired independently in all three arms. This gives exactly nine windows. |
| `blank_verify` | At least three handled blank preparations with all three arms. Use separate sessions from `blank_check` and all labeled stages. |
| `standards` | One `split_50_50` window per preparation. Keep the label empty. Give both numerical amounts, with at least one solvent standard `0,0` and three distinct positive levels for each pure constituent. |
| `match`, `fit`, `cutoff`, `predict` | Independent sessions and preparations in every stage. Each session has all four classes with balanced counts. Each preparation gets all three independently acquired arms. Give one label `A`, `B1`, `B2`, or `blank` and both numerical material amounts. The blank uses `0,0`. |
| `blind` | Only stage allowed in a blind packet. At least four opaque preparations per session, across at least two sessions, with all three arms per preparation. The label and both amounts must be empty. |

Arm values are `band_1`, `band_2`, and `split_50_50`. Keep unlisted label/amount fields empty. Session IDs identify independent acquisition blocks. Preparation IDs identify physical preparations and are global to one study across the packets. A preparation is reused only for its paired arms. Give randomized specimen and arm order and counterbalance split band order. The software checks both split orders occurred in each relevant stage. For engineering-only QC, omit the other stages. Adding held-out blanks lets `blank-qc` check independent drift without fitting the classifier.

### `events.csv` and `raw.npz`

```csv
window_id,event,band,start_s,end_s,integration_s,raw_index,status,input_level
```

Read events are `dark`, `linearity`, `open_before`, `sample`, and `open_after`. They carry `band_1` or `band_2`, positive integration time, and `ok`, `clipped`, or `missing` status. `raw_index` is a unique zero-based index into `raw.npz` array `values`, a finite, one-dimensional real numeric array. Use `numpy.savez(path, values=array)`. Each array item is referenced once. A missing read has an empty raw index and keeps its charged integration and readout. Explicitly clipped reads retain the faulty value. `linearity` reads alone have a positive `input_level`, a known relative light level. Use at least three levels per dwell and at least two reads per level, plus at least two dark reads per dwell.

Overhead events are `insert`, `remove`, `switch`, `settle`, `readout`, and `idle`. Their integration, raw, status, and light fields are empty. All overhead except `idle` carries a band. `switch` and `settle` identify the incoming band. Each read is followed by its own readout. Within a band, optional darks precede `open_before` reads, then `insert`, `sample` reads, `remove`, and `open_after` reads. Charge one switch and one settling interval between the two bands of the split. A handled blank occupies the sample position for the same accounting. All event rows form a non-overlapping wall-clock ledger from start to end of each window. Mark any elapsed slack as `idle`. For a device with physically concurrent phases, export an exclusive wall-clock allocation so elapsed time is charged once. Keep the original hardware event traces alongside the normalized packet for provenance.

### Freeze, score, and decode

1. **QC.** Check the timed arms against one elapsed budget, the timestamp/dwell consistency, trial sequence, clipping, measured linear range per band/dwell, and minimum sample integration. Compare equal sample integration across the two bands of the split. Freeze the per-arm dwell and subread schedule across stages. Report the dark-subtracted ladder residual and the paired, signed log-transmission departures in handled blanks. The blank report keeps two-band samples together in their original session, reports their covariance and per-arm maxima, and stops on the prespecified absolute residual limit.
2. **Lock.** Estimate within-class preparation SDs on the independent match stage and pool them into one repeatability SD per matched band. Use a two-sided paired-session Student t interval at 90% for A minus B1 in band 1 and A minus B2 in band 2. Both intervals must lie strictly inside their equivalence margins. Keep the constituent matrix, singular values, units, and amounts in the report. Fit the existing Core discriminator on `fit` only. On `cutoff`, take each control's worst score per session and use Core's 99% order statistic, capped at the largest observed score for small samples. The `predict` sessions remain held aside from both operations. Publish all per-arm predictions and paired split differences with a reproducible session-block bootstrap. When clustering exists, the Wilson gate uses the stricter session-level endpoint of all A preparations detected or any control adverse. The engineering stops also reject more than 5% split A calls in held-out QC blanks and a split whose paired advantage is unresolved in prediction.
3. **Blind.** Keep the raw packets and decode key separate. Record the lock hash before blind scoring and record the score hash before opening the key. The scorer uses only the passing lock and unlabeled packet and verifies compatible inputs, source digest, elapsed time, and disjoint session and preparation IDs. Missing or clipped sample readings under an intact time ledger are scored as failures. A broken timing ledger invalidates the blind run. The decode key is a JSON object mapping every opaque preparation ID to exactly one class. Decode checks the hash linkage and computes observed per-class counts and paired differences. Failed reads count as target misses and as adverse control outcomes. SHA-256 checks detect accidental edits. To establish time ordering or protect against deliberate rewriting, record the hashes separately before each reveal.

The evidence label distinguishes software fixtures from measured acquisitions. The outcome summary covers one acquisition condition, so a failed split is inconclusive for a drift crossover.

The [software sensitivity study](STRESS.md) replays the frozen synthetic rule under time-varying gain and correlated preparation errors, with both single-band controls and the same elapsed budget.

The [equal-time bookend comparison](BOOKENDS.md) checks the symmetric bracket and compares pooled and time-interpolated rates on the same asymmetric simulated readings.

The [preregistered B2 recalibration comparison](B2_RESULTS.md) tests the frozen rule, threshold-only recalibration, and full refitting across matched and transferred preparation models.

The [collaborator workflow](COLLABORATION.md) and [capture template v1](capture-v1/README.md) cover a fixed-path blank-only packet, a one-command QC report, and the separate path from specimen calibration to blind scoring.
