# MPIT Research - v0.1.2

MPIT is a Python desktop research scaffold for optical transmission and reconstruction. The synthetic two-dimensional model compares one- and two-band measurements at matched incident photon counts using illustrative material coefficients. The 440 nm glass benchmark compares an attenuation prediction with published spectrophotometer measurements.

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

## Project records
`RESEARCH_LOG.md` captures the project decisions and earlier discussion; `REFERENCES.md` records initial literature and verification status. Preserve original experimental files separately from processed data; record their hashes, units, calibration, instrument model, detector geometry, beam settings, preparation and provenance. Version code and model changes using Git when ready. Never overwrite raw measurements. Do not compare two configurations with unequal resources without disclosing the comparison basis.

## Next implementation milestones
1. Obtain paired optical projections of a known two-material specimen and independent measurements of the material batches. Use the new projection-calibration command to audit the available rays before testing reconstruction.
2. Add independent model modules for scattering, detector acceptance, noise and optical geometry; test convergence and held-out samples. Add configurable detector placement and multi-angle scattering channels.
3. Build SEM/EDS import with instrument-specific metadata, standards, repeat measurements and registration; do not use the optical model as an electron-transport surrogate.
4. Connect DTSA-II, CASINO, then Geant4/PENELOPE as independent adapters only after verified installations and benchmark data. Build model-specific validation gates.
5. Add budget-aware design optimizer, Pareto fronts and blind reconstructions. Design a low-voltage LED optical test rig only after selecting useful measurements.
6. Package a Windows executable after desktop testing. PCB/CAD and firmware are later deliverables, not included yet.
