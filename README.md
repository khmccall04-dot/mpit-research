# MPIT Research — v0.1.0 (2026-11-24, US Central)

This is an early runnable Python desktop research scaffold, not a calibrated electron microscope simulator or a finished instrument. It uses a synthetic two-dimensional optical transmission model and compares two measurement configurations at matched incident photon counts (not matched absorbed dose). No real material coefficients are used. The desktop interface is provided as source; command-line simulation was tested in the development environment, not the Windows GUI or hardware.

## Windows quick start
Install Python 3.11–3.13 from https://www.python.org/downloads/ (include the Python launcher), extract this ZIP into a writable folder, and double-click `launch_windows.bat`. The launcher creates a private virtual environment and installs the dependencies from PyPI (internet required). No administrator privileges should be needed. Alternatively use the commands below in a terminal.

```
py -3 -m venv .venv
.venv\Scripts\python.exe -m pip install -r requirements.txt
.venv\Scripts\python.exe mpit.py --validate
.venv\Scripts\python.exe mpit.py --demo
.venv\Scripts\python.exe mpit.py
```

macOS/Linux: use `python3 -m venv .venv`, `.venv/bin/python -m pip install -r requirements.txt`, then `.venv/bin/python mpit.py --demo` or omit the flag for the desktop GUI. Tk may need installation through your OS package manager. The launcher is not an installer or compiled executable. Keep this folder and back it up; nothing is synchronized automatically to a cloud account.

## What it does
- Analytical continuous circular-inclusion line integrals generate synthetic photon counts with binomial counting noise, independently of the reconstruction's pixel grid.
- Two known, invented attenuation spectra; one-band reconstruction uses minimum-norm material decomposition (underdetermined), two bands solve two linear mixtures, followed by filtered backprojection and nonnegativity clipping.
- Compare material-map RMSE and held-out projection error against synthetic ground truth; save raw counts, incident counts, truth, reconstructions, projection geometry, coefficients, code/data hashes, seed, dependency versions and validation report in a new run directory.
- The GUI runs validation asynchronously in a worker at startup and after each run, and the simulation itself validates before execution. Failed analytical tests block simulation. No always-running system service is installed. These checks do not establish physical accuracy or detect every bug.
- The included runs were executed here. The initial default comparison is not a claim about real instruments, electron beams or real optical materials. No experimental dataset has been ingested.

## Project records
`RESEARCH_LOG.md` captures the project decisions and earlier discussion; `REFERENCES.md` records initial literature and verification status. Preserve original experimental files separately from processed data; record their hashes, units, calibration, instrument model, detector geometry, beam settings, preparation and provenance. Version code and model changes using Git when ready. Never overwrite raw measurements. Do not compare two configurations with unequal resources without disclosing the comparison basis.

## Next implementation milestones
1. Import real optical transmission data and reference calibration phantoms; compare against Beer–Lambert measurements with uncertainty.
2. Add independent model modules for scattering, detector acceptance, noise and optical geometry; test convergence and held-out samples. Add configurable detector placement and multi-angle scattering channels.
3. Build SEM/EDS import with instrument-specific metadata, standards, repeat measurements and registration; do not use the optical model as an electron-transport surrogate.
4. Connect DTSA-II, CASINO, then Geant4/PENELOPE as independent adapters only after verified installations and benchmark data. Build model-specific validation gates.
5. Add budget-aware design optimizer, Pareto fronts and blind reconstructions. Design a low-voltage LED optical test rig only after selecting useful measurements.
6. Package a Windows executable after desktop testing. PCB/CAD and firmware are later deliverables, not included yet.
