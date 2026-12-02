# Fixed-path transmission collaboration workflow

Start with a blank-only acquisition on an existing fixed-gain photodiode or colorimeter bench. The [capture template v1](capture-v1/README.md) is a CSV front end to the existing `mpit-timed-transmission-v1` packet format. It also accepts the existing CSV/NPZ packet directly. Core owns the timing policy, lock, and scoring. MPIT Lite can use the optional [capture version](capture-v1/manifest.json) or export canonical native units and put run metadata under `device/`.

## Receive and return the blank report

```sh
python -B -m research.timed_transmission.collaborator --input path/to/received --out runs/packet-review
```

- Put the three filled capture files at the input root. Put untampered instrument exports, timestamp logs and calibration supporting files in `device/`. Keep any blind decode key outside these folders. Start a new output directory on every attempt. Originals and SHA-256 receipts are retained independently from the normalized files.
- `report.md` is the response to review before sharing. `report.json` stores input hashes, software hashes, detector data, stop causes and per-window durations. `paired-blank-residuals.csv` records pooled and midpoint-based interpolated residuals on the same acquisition, along with failed pairs. The established pooled estimator governs the pilot lock. A successful interpolated diagnostic can motivate a distinct, locked comparison.
- Exit 0 means the requested stage completed. Exit 2 reports invalid input, a stop, or an engineering acquisition still awaiting withheld blanks. The reports identify the last step. A coherent blank packet can rule out some detector or timing settings and estimate reference repeatability. It supplies no A/B2 decision data.
- For a first physical run, record the overhead on the actual bench and derive a feasible elapsed window containing integration and all recorded overhead. Supply the budget derivation in the manifest. The simulated 12.8 s is useful for replay. Equal-time comparison on a real bench starts from its own measured duration and one frozen ledger per arm.

| Stable rig metadata | Run or event metadata |
| --- | --- |
| LED part and band definition, nominal center and reference to measured spectrum if available | On/off, switch and settle timestamps, incoming band, clock provenance or synchronization record |
| Detector model, photodiode/TIA fixed gain, ADC range and sampling rate, units, integration mode | Conversion and exposure start/end, dwell, native counts or voltage, readout interval, failure status |
| Fixture and firmware revisions, path length, cuvette or holder identification | Preparation and session IDs, open/reference readings, insertion/removal timestamps, sidecar file provenance |

Store free-form stable rig details in `rig.detector.settings` or the manifest's band objects. Place raw conversion traces, filter or LED characterization, notes, and timing checks in `device/`. Use `open_before` and `open_after` around each handled blank. Reserve a separate-session `blank_verify` packet with the same settings and arm schedule. No physical wavelength pair is required for blank characterization. Record what is installed and wait for measured match data before locking A/B1/B2.

The [fixed-angle knife-edge protocol](KNIFE_EDGE.md) addresses spatial alignment separately. Stage selection needs under-load, sample-plane return error and settling measurements.

## Carry the B2 result into specimen calibration

The [locked B2 study](B2_RESULTS.md) supports a threshold-only first candidate when the classifier geometry is established for the actual rig and specimen design. The later synthetic 4% post-calibration B2 mean shift exposes sensitivity to moving batches. Treat 4% as a stress case. Estimate the actual mean and scatter of both B2 bands, and project each preparation onto the relevant frozen B2 rejection direction. Report within-batch repeatability, between-batch mean shift, tails and cross-band covariance. Repeated reads of one preparation estimate read noise. Fresh preparations across sessions and stock or coupon batches identify preparation and transfer variation.

1. Lock instrument settings, the measured elapsed budget, the intended A/B1/B2 design and both single-band matches using independently prepared samples. Record explicitly whether B1 and B2 use one B composition at different amounts. The provisional synthetic B2 direction depends on this choice.
2. Fit initial directions and offsets on a designated physical calibration fit partition, using the ordinary `--phase calibrate` pass to produce the geometry record. For the transfer candidate, retain those directions and use `--geometry-lock path/to/geometry-lock.json`. Use a compatible lock from this revision, the same rig/settings and schedule, and disjoint threshold and prediction sessions and preparation IDs. A geometry lock with completed fitting can supply directions even if its original split prediction did not qualify. A source stopped before fitting cannot supply directions. Measured inputs cannot import synthetic geometry.
3. Add `b2-batches.csv` with `preparation_id,batch_id` for each measured B2 cutoff and prediction preparation. Include at least two batches in each partition and hold prediction batches apart from cutoff batches. The command checks the IDs. The operator must attest that each independently prepared set, batch, and session is actually distinct and representative. Review batch summaries before approving blind acquisition. Retain both control classes, a blank and both single-band arms.
4. Use the existing session-level endpoints. The sensitivity gate is a lower two-sided 95% Wilson bound of at least 80% for all A preparations detected. The bound on any adverse result in a session must be at most 5% for each of B1, B2 and blank. An invalid A misses and an invalid control is adverse. Lock before scoring. Decode only after recording the score hash.

```sh
python -B -m research.timed_transmission.collaborator --input path/to/calibration --phase calibrate --out runs/geometry-fit
python -B -m research.timed_transmission.collaborator --input path/to/fresh-calibration --phase calibrate --geometry-lock runs/geometry-fit/calibration-lock.json --out runs/cutoff-lock
python -B -m research.timed_transmission.collaborator --input path/to/blind --phase score --lock runs/cutoff-lock/calibration-lock.json --out runs/blind-review
python -B -m research.timed_transmission decode --scores runs/blind-review/blind-scores.json --lock runs/cutoff-lock/calibration-lock.json --key path/to/held-back-key.json --out runs/blind-review/decoded.json
```

The companion CLI uses the original packet and lock stages. [Packet schema and stages](README.md) document complete inputs. A new revision changes the implementation hash captured in locks. Replay old locks from their pinned checkout or generate new locks from their original calibration packets.

## Independent review once a measured packet exists

**Prompt for the reviewer.** Independently replay receipt validation, detector linearity, the per-arm time ledger, and pooled and interpolated residuals from the raw blank packet. Recompute at least one valid and one failed or deliberately invalid case from the raw rows. Check that both separately timed single-band arms and the split have the same elapsed budget, all event costs are present, and withheld sessions and preparation IDs are independent. Identify what the measurement establishes and which claims need A/B2 preparation or blinded data. Point to exact rows and explain discrepancies. If physical calibration rows are present, check the batch split, preservation of directions, and all-A/any-adverse gates.

**Sanitized ZIP file list.** Include the frozen software revision and run command, this guide and capture schema, consented and scrubbed originals plus native trace under `device/`, safe instrument settings, normalized packet, SHA-256 receipts, `report.md`, `report.json`, the paired residual CSV, and the blank-QC JSON. Include an explicitly labeled passing and failing synthetic replay or fixture generator, and `b2-batches.csv` and calibration locks when relevant. Keep the blind decode key, personal identifiers, credentials, and private instrument paths outside the package. Document any redaction and recompute sanitized file hashes. Return the reviewed findings to the collaborator after user approval.
