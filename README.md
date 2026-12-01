# MPIT Research - v0.1.5

MPIT is a Python desktop research scaffold for optical transmission and reconstruction. The synthetic two-dimensional model compares one- and two-band measurements at matched incident photon counts using illustrative material coefficients. Published-data benchmarks cover glass transmission, optical scan geometry, and bulk electron backscatter.

## Windows quick start
Install Python from https://www.python.org/downloads/ with the Python launcher and Tcl/Tk enabled. The current app checks were run on Windows with Python 3.14.10. Open the project in a writable folder and double-click `launch_windows.bat`. The launcher creates a private virtual environment and installs the dependencies from PyPI (internet required). Alternatively use the commands below in a terminal.

```
py -3 -m venv .venv
.venv\Scripts\python.exe -m pip install -r requirements.txt
.venv\Scripts\python.exe mpit.py --validate
.venv\Scripts\python.exe mpit.py --demo
.venv\Scripts\python.exe mpit.py --glass-benchmark
.venv\Scripts\python.exe mpit.py
```

macOS/Linux: use `python3 -m venv .venv`, `.venv/bin/python -m pip install -r requirements.txt`, then `.venv/bin/python mpit.py --demo` or omit the flag for the desktop GUI. Tk may need installation through your OS package manager. The launcher is not an installer or compiled executable. Keep this folder and back it up; nothing is synchronized automatically to a cloud account.

## What it does
- Analytical continuous circular-inclusion line integrals generate synthetic photon counts with binomial counting noise, independently of the reconstruction's pixel grid.
- Two known, invented attenuation spectra; one-band reconstruction uses minimum-norm material decomposition (underdetermined), two bands solve two linear mixtures, followed by filtered backprojection and nonnegativity clipping.
- Compare material-map RMSE and held-out projection error against synthetic ground truth; save raw counts, incident counts, truth, reconstructions, projection geometry, coefficients, code/data hashes, seed, dependency versions and validation report in a new run directory.
- The GUI runs validation asynchronously in a worker at startup and after each run, and the simulation itself validates before execution. Failed analytical tests block simulation. No always-running system service is installed. These checks do not establish physical accuracy or detect every bug.

## Published glass-transmission benchmark

Click **Run 440 nm glass benchmark** in the desktop app or pass `--glass-benchmark` on the command line. The model fits `T(d) = S * exp(-mu * d)` to the 1.0 mm and 2.0 mm normal-incidence observations, then predicts transmission for the held-out 1.5 mm specimen. The source table and all four incidence-angle rows are in `benchmarks/nbs_neutral_glass_440nm.json`. [Mavrodineanu (1972), Table 6](https://doi.org/10.6028/jres.076A.037)

Each run saves a new `runs/*_glass_440nm_*.json` report with the input data, source and code hashes, fitted parameters, residual, and uncertainty requirements. The comparison has exploratory status. Judging the residual requires specimen-level thickness and transmittance uncertainties and a prespecified acceptance criterion. The published table supports a single-wavelength attenuation comparison. A reconstruction benchmark requires calibrated image projections.

Run `python -m unittest discover` to check the fit, held-out result, and report persistence.

## Calibrate optical projections

Use `python mpit.py --calibrate-projections scan.npz` to prepare a measured scan bundle. Supply linear detector readings acquired with matched gain and exposure for the sample and its calibration references. Keep the original scan and record its acquisition geometry and material batches with it.

| NPZ array | Shape and meaning |
| --- | --- |
| `sample` | `(band, repeat, detector, angle)` with the same ordered detector and angle grid in each band |
| `dark` | `(band, repeat, detector, angle)` with the source blocked. A final dimension of `1` applies the same reference to every angle. |
| `open_beam` | Same shape rules as `dark`, with the source on and the specimen absent |
| `angles_deg` | `(angle,)` with distinct values in `[0, 360)` |
| `wavelength_nm` | `(band,)` with one distinct positive band wavelength per entry |
| `saturation_level` | `(band,)` with one positive detector saturation threshold per band in the raw intensity units |

Reference stacks may have different repeat counts. MPIT averages the repeats and calculates `T = (sample - dark) / (open_beam - dark)` and the attenuation line integral `-ln(T)`. A reading at or above saturation, an invalid reference, or a nonpositive corrected sample signal is masked. Values of `T > 1` remain in the output and are flagged for review. Each run archives the calibrated arrays and masks with a manifest in `runs/projection_calibration/`. The original scan bundle stays in place and is identified by its SHA-256 hash. Material decomposition also requires independent calibration of the material batches and the acquisition geometry.

## Reconstruct calibrated material projections

Run `python mpit.py --reconstruct-projections calibration.npz --material-calibration materials.json` with the NPZ from projection calibration and a JSON file recording independent measurements of the actual material batches at the scan bands.

| JSON field | Meaning |
| --- | --- |
| `geometry` | `"centered_parallel_beam"` |
| `materials` | Two distinct names in coefficient-column order |
| `wavelength_nm` | One or two wavelengths in the exact scan band order |
| `attenuation_per_mm` | One row per wavelength and two material columns, in mm⁻¹ |
| `detector_pitch_mm` | Detector-bin spacing in the sample plane, in mm |
| `source` | Reference to the material-coefficient measurements and provenance |

The linear model assumes narrow illumination bands, a centered rotation axis, and negligible scattering and refraction. Ramp filtered backprojection requires a complete, evenly spaced 180° sinogram. Invalid rays stop reconstruction. The archive stores the signed reconstruction as `signed_material_maps` and the clipped display maps as `material_maps`. The manifest reports singular values, weak-mode gain, and a recovery screen. Optional `relative_calibration_uncertainty` gives a relative operator-norm bound. The default 0.1% screen is illustrative. Optional `nominal_attenuation_per_mm` lets the screen detect a change in determinant sign with the wavelength and material order fixed. A single band provides a minimum-norm estimate and leaves two-material recovery indeterminate.

Two-band reconstruction accepts an optional `--ridge-strength` to damp noise from the spectral inversion. The dimensionless strength is multiplied by the largest singular value of the calibration matrix. The default remains zero. A strong penalty suppresses some material contrast along with noise, so record the setting and assess it on independent specimens.

## Matched-photon synthetic sweep

Run `python mpit.py --spectral-sweep` to compare a full-budget scan in either band against a split-budget scan in both bands. The default uses 60 views, eight seeds, 500, 2,000 and 20,000 incident photons per ray, two spectral separations, and three coefficient perturbations. The perturbations alternate signs across the 2×2 matrix with magnitudes of 0% or 5%. The sweep reuses each band's split draw as part of that band's full draw, and compares the three outputs at the same total incident count. The analytic forward projections and pixel-based reconstruction use different operators.

The run records all draws, coefficients, trial metrics, and invalid-ray failures in `runs/spectral_sweep/`. The summary reports mean material-map RMSE for each arm and the difference between the two-band error and the lower of the two single-band means. This experiment examines sensitivity to noise and calibration in the synthetic model. A physical comparison requires independently measured material calibrations, known geometry, and a documented resource budget for the experimental scans.

The sweep defaults to realized fixed counts with an ideal detector. `--photon-model poisson` interprets the budgets as expected counts with a known flat reference. `--detector-saturation LEVEL` sets a finite detector threshold independently of those budgets. Ideal simulation disables saturation explicitly. The outputs report zero signals, true saturation and valid transmission above one. Use `--photons` with `--demo` to change that run's realized count. The sweep and regularization study retain their versioned budget grid.

## Time-matched reference exposure study

Run `python mpit.py --reference-exposure-study` to compare either band alone and an equal-time split across both bands. Each arm gets the same 60 elapsed-time units. The ledger charges for sample and flat integration, readout, band switching, angle repositioning and sample-out/reference cycles. It compares pooled start/end flats, five flat groups interpolated in time, and one adjacent flat per band and angle.

The fixed design uses 60 views, two existing held-out geometries and eight seeds. It varies illustrative open-beam count rates, band throughput, flat integration, read noise, drift and acquisition overhead. The existing Poisson sweep remains the known-flat baseline. This study adds noise to the references and scales the measured flat rates to the sample integration time before calling the existing calibrator. Measured NPZ intake still requires exposure-matched frames.

Each run stores the raw synthetic readings, timings, seeds, per-material errors, invalid-ray failures and code hashes under `runs/reference_exposure_study/`. The result is a sensitivity study for choosing a calibration experiment. The count rates and time units still require measurements on the selected instrument. See [design and results](REFERENCE_EXPOSURE_STUDY.md).

Use `python flat_field_benchmark.py RUN_DIRECTORY` to compare pooling and interpolation using the same archived frames within each cadence, then simulate the extra reads under illustrative detector ceilings. Use `python noisy_flat_solver_benchmark.py RUN_DIRECTORY` to compare native FBP with nonnegative and flat-covariance iterative methods. Both studies keep the two single-band controls and score all arms against the two material regions. See [the v0.1.8 decision record](OPTICAL_DECISION_STUDY.md) for the conditions that change the choice.

## Held-out regularization study

Run `python mpit.py --regularization-study`. For each spectrum and photon budget, MPIT selects one strength from six candidates on two development phantoms across the three calibration offsets. It freezes that strength before scoring two different phantoms with disjoint noise seeds. The holdout includes the better single-band reference, the other single band, the unregularized split, and the regularized split. Study outputs include every raw count partition and trial metric in `runs/regularization_study/`.

Run `python audit_regularization_study.py RUN_DIR` to reproduce and check the required design, development selection, overall and per-material RMSE, and the treatment of failed reconstructions. The audit supports complete original schema-1 archives and new archives with the explicit `mpit-regularization-v1` identifier. It shares scikit-image's filtered backprojection with MPIT. Both procedures use synthetic input and analytically defined truth.

## Published optical reconstruction pilot

Run `python mpit.py --published-optical-pilot Modular_LowCost_CT_Platform_v2.3.zip` with the published v2.3 archive. MPIT verifies the archive checksum and reproduces the authors’ baseline Hamming-filtered backprojection on the measured 36- and 90-view sinograms. The pilot saves the original recorded signals and reconstructed arrays in `runs/published_optical_pilot/`. The output is a relative one-band image. Quantitative material maps require independent calibration, and a spectral comparison requires a second matched band. [Published optical CT archive](https://doi.org/10.5281/zenodo.23484086)

Pass the resulting run directory to `python mpit.py --optical-view-benchmark REPLAY_DIRECTORY` to compare Hamming FBP, one native SART iteration, ordinary angle interpolation and same-parity interpolation. Each method uses the same 65 selections across five folds and predicts the 18 withheld views. The original Hamming scores keep their field names. The comparator scores, predictions, and exact training and held-out indices are archived alongside them. The experiment measures same-scan voltage prediction with nominal angles. Independent scan-order and geometry checks are still needed to interpret the even/odd effect.

The benchmark also estimates an odd-to-even translation from training brackets, reverses the translation on held-out predictions, and scores both native Hamming FBP and angular interpolation on the same original detector bins `[25:665]`. It preserves legacy prediction arrays and marks aligned entries unavailable when training has too few brackets. The measured cause of the shift remains open.

The separate [unknown-location spatial search](research/spatial-search/DECISION.md) tests equal-time detection and localization with material and blank controls. Its pinned solver snapshot, trial-level results and scoring scripts are preserved with the study.

The [timed direct-transmission pilot](research/timed_transmission/README.md) validates raw acquisition ledgers, freezes a calibration-only decision rule, and scores two single-band controls and the split on equal elapsed time. The CLI can replay passing and failing synthetic studies.

## Published electron backscatter benchmark

Download and extract `Energy dependence (txt).rar` from [Akbari's reference dataset](https://doi.org/10.5281/zenodo.7810951). Run `python mpit.py --electron-backscatter "Energy dependence (txt)"` with the path to the extracted folder. MPIT compares Reuter's empirical 20 keV prediction with published normal-incidence bulk measurements for C, Al, Si, Ti, Fe, Ni, Cu, W and Au. Outputs preserve source lines, reference numbers, file hashes, and errors in percentage points. The correction from 74 to 79 applies only to the verified published `Au.txt` member, whose SHA-256 and archive DOI are recorded.

These observations have heterogeneous measurement conditions and incomplete uncertainty information. Some may overlap the data used to fit the original formula. The comparison is descriptive and gives a baseline for later independent transport-engine tests. [Reuter formula and attribution](https://ntrs.nasa.gov/api/citations/19970037699/downloads/19970037699.pdf) · [NIST gold data](https://pml.nist.gov/PhysRefData/Handbook/Tables/goldtable1_a.htm)

## Project records
`RESEARCH_LOG.md` captures the project decisions and earlier discussion; `REFERENCES.md` records initial literature and verification status. Preserve original experimental files separately from processed data; record their hashes, units, calibration, instrument model, detector geometry, beam settings, preparation and provenance. Version code and model changes using Git when ready. Never overwrite raw measurements. Do not compare two configurations with unequal resources without disclosing the comparison basis.

## Research use

The current software supports small optical transmission experiments, acquisition-design studies, and reproducible teaching examples. It offers an inspectable baseline for comparing wavelength choices at the same photon budget and exercising a raw-scan pipeline before evaluating a physical instrument. Quantitative two-material measurements still require independently calibrated, paired optical scans. The separate fan-beam, polychromatic X-ray and electron-transport work requires modality-specific models. [Multienergy CT prior art](https://doi.org/10.1002/mp.14157)

## Next implementation milestones
1. Screen published paired optical projections of known two-material specimens and look for independent material measurements and calibration frames. Use the projection-calibration command to audit compatible scans. Reuse published mixture spectra for an independent spectral check when the raw workbooks are available.
2. Add independent model modules for scattering, detector acceptance, noise and optical geometry; test convergence and held-out samples. Add configurable detector placement and multi-angle scattering channels.
3. Build SEM/EDS import with instrument-specific metadata, standards, repeat measurements and registration; do not use the optical model as an electron-transport surrogate.
4. Compare CASINO or another established electron-transport engine with the published bulk backscatter measurements under matched conditions. Then connect DTSA-II and Geant4 or PENELOPE as separate adapters with modality-specific validation.
5. Add budget-aware design optimizer, Pareto fronts and blind reconstructions. Design a low-voltage LED optical test rig only after selecting useful measurements.
6. Package a Windows executable after desktop testing. PCB/CAD and firmware are later deliverables, not included yet.
