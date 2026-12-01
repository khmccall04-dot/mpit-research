# MPIT v0.1.6 review acceptance

This record follows the November 30, 2026 independent review of v0.1.5. The material and photon checks use synthetic data. The optical replay uses a single acquisition of red-band detector voltages. The gold input check uses published electron-backscatter tables.

## 1. Complete study audit

The original audit already verified the raw-count digest and recomputed the overall RMSE and ridge ranking independently. It returned exit 0 for both an empty manifest and the complete legacy manifest with the same counts. With the patch, the empty archive, an omitted condition, a duplicate trial, and a changed material RMSE each return exit 1. The complete legacy archive returns exit 0 with 1,296 development and 864 holdout scores. The largest difference is `3.09e-14`, versus `2.18e-14` before the update. The counts digest remains `6038bf204b43d60513da04e186ecf8b784aab549174f50c944869f014c3a71aa`.

The independent definition in `regularization_design.py:3` fixes the spectra, budgets, error offsets, phantom geometries, seeds, ridge candidates and arms. `audit_regularization_study.py:74` checks the design and recomputes overall and individual material errors. A full forced zero-signal design records 1,944 failures and 216 skips. It passes the audit as a complete record of failed trials, with zero scored results and null aggregates. Missing trials fail the audit.

```text
python -B mpit.py --regularization-study
python -B audit_regularization_study.py <study-run-directory>
python -B -m unittest test_regularization_audit -v
```

## 2. Material bias and conditioning

The existing path already checked valid rays and matrix rank and supported SVD-based ridge regularization. `material_reconstruction.py:69` now reports singular values, weak contrast gain, and an uncertainty-based recovery status. It compares the sign of the determinant with the nominal calibration using fixed band and material labels. At line 100 it reports region bias, blank leakage and integrated pixel sums separately for signed and clipped maps. The default 0.1% relative calibration uncertainty is illustrative. Truth-dependent quantities are emitted where truth is available.

The 0.1% band perturbation stress test produces a full-rank fit with a peak of 4,193.77 and marks the result indeterminate. Consistently permuting the spectral rows leaves recovered material maps invariant to the `1e-12` tolerance. The asymmetric production-path gate in `mpit.py:66` rejects zero maps and swapped material labels. On the noiseless analytic disks, integrated signed material is 2.37% above rasterized truth and the clipped total is 15.65% above. The default 20,000-photon demo has the same clipped map RMSE of `0.04526741401874354` as its November 27 baseline. Their shared arrays match exactly.

```text
python -B mpit.py --validate
python -B mpit.py --demo
python -B -m unittest test_review_regressions -v
```

## 3. Same-scan optical comparisons

The published Hamming replay and v0.1.5 benchmark folds were already present. `optical_view_benchmark.py:35` adds one SART iteration and both angle-interpolation controls on identical training and held-out indices, and archives per-trial predictions and scores. All 65 selections use five folds. The table shows mean held-out voltage relative RMSE.

| Training views | Hamming FBP | One SART pass | Ordinary interpolation | Same-parity interpolation |
| --- | ---: | ---: | ---: | ---: |
| 18 spread | 17.19% | 16.72% | 13.78% | 11.29% |
| 18 clustered | 67.39% | 28.51% | 38.08% | 37.18% |
| 36 spread | 15.35% | 15.19% | 14.05% | 9.10% |
| 36 clustered | 44.01% | 22.77% | 38.38% | 35.94% |
| 72 spread | 14.84% | 14.77% | 19.23% | 6.38% |

For 18 views the cluster penalty drops from 50.20 to 11.79 percentage points with SART. A four-nearest interpolation control without parity labels averages 11.09% at 72 views and stays below 13.4% in every fold. SART uses degrees and its forward projection uses the review's `circle=True` setting. scikit-image warns about SART's nonzero image extent outside that circle. The benchmark keeps the reviewed convention and scores one scan. An independent acquisition is needed to test the geometry explanations or choose a default. [Published scan v2.3](https://doi.org/10.5281/zenodo.23484086)

```text
python -B mpit.py --published-optical-pilot Modular_LowCost_CT_Platform_v2.3.zip
python -B mpit.py --optical-view-benchmark <optical-replay-directory>
```

## 4. Input provenance, photon models and completed runs

| Check | Existing behavior credited | Expected and observed result |
| --- | --- | --- |
| Photon and saturation model | Measured inputs required finite saturation thresholds and already flagged transmission above one. | `projection_calibration.py:20` and `spectral_sweep.py:30` add explicit ideal mode. Fixed runs enforce realized incident bounds. Poisson incident values are means. The Poisson run retains 553,539 above-one transmissions, with zero saturations and zero failed reconstructions. The isolated control flags a genuinely saturated ray and reports a zero-signal ray. The fixed and Poisson 500-photon well-separated split-arm RMSEs are 0.06912 and 0.11046. |
| Gold provenance | The genuine archive's header discrepancy was documented and corrected to 79. | `electron_backscatter.py:20` restricts the exception to the verified gold member digest. The genuine archive yields 33 observations and the original 1.29025-point MAE. Replacing `Au.txt` with the genuine tungsten table exits 2 with an atomic-number error. |
| Staged demo and CLI settings | The staged writer already protected other run modes. | `mpit.py` now uses `run_archive.py:17` for demo arrays and records effective settings and source hashes. Injecting a failure between array and manifest writes leaves the existing complete run and its checksum intact. `--spectral-sweep --photons 100` exits 2 before creating a run, and the default sweep records the executed 500, 2,000 and 20,000 budgets. The legacy arrays and hash-field semantics are preserved. |

```text
python -B mpit.py --spectral-sweep
python -B mpit.py --spectral-sweep --photon-model poisson
python -B mpit.py --spectral-sweep --photons 100
python -B mpit.py --electron-backscatter <extracted-tables-directory>
python -B -m unittest discover -v
```

The source suite passed 20 unit tests and eight analytical and application checks. Calibration intake can archive a full turn. Material reconstruction still requires uniformly spaced half-turn views.

## Ranks 5–8 remain experiments

| Rank | Available evidence | Observation that would support a decision |
| --- | --- | --- |
| 5. Detector statistics and budget | The v2.3 data provide one red-band scan. OpenFlexure dark data characterize a separate rig. Fixed and known-flat Poisson simulations show model sensitivity. | Repeated dark and flat frames at several signal levels on the CT setup, with exposure, repeat, shared-reference and elapsed-time records. |
| 6. Blind material recovery | Synthetic held-out phantoms and manufacturer filter data are available. The selected near-parallel ridge retains 1.57% of weak contrast, and the independent review's pure-class comparator has lower RMSE in that case. | Separately calibrated, blind pure and mixed specimens with measured geometry, coefficient uncertainty, matched resource budgets and a credible frozen single-band comparator. |
| 7. Optical parity | The v2.3 replay verifies the same-scan effect and method sensitivity. | A second acquisition with measured geometry, registered references and reversed or independently verified scan order. |
| 8. Reference independence | Published glass midpoint 19.838% versus 19.5451% predicted. The equivalent −14.27 µm shift is a hypothesis. The Akbari benchmark preserves its source IDs and all 33 observations. | Original specimen thickness or uncertainty records for the glass, and a source-level overlap check between the electron observations and empirical fit. |

The Geant4 restart is a separate previously paused validation task.
