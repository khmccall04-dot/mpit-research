# MPIT research log / project charter
## Goal and design history
- Original idea: focused particle emitter above sample; position/angle/energy-sensitive receiver behind; vary incident energies, angles, positions and potentially particle type. Use transmission, redirection, energy loss and non-detection to infer material properties.
- Expanded geometry: near-spherical detector, small source aperture or calibrated entrance window, sample rotation, secondary emissions, incoming flux and possible sample current/thermal channels. Missing counts are not proof of absorption; blind spots, efficiency and secondary production must be modeled.
- Existing research overlaps: 4D/5D STEM, SEM energy-dependent depth imaging (MEDSEM), STEM-EELS tomography, proton/ion microscopy, COLTRIMS, multimodal X-ray tomography and inverse transport. Earlier patent and paper search was not exhaustive claim-level clearance; exact novelty remains unknown. See reference register.
- Reconsidered: eliminate unnecessary entrance window in vacuum; optimize detector geometry rather than chase 4π coverage; event-by-event tracking optional; multiple particle species are separate instrument modalities by default; tilt/rotation subject to geometry; no assumption that energy improves resolution monotonically. Multiple scattering and inverse nonuniqueness are fundamental limitations. Material identification, phase identification and density are distinct objectives.
- User priority: software-first improvement of existing microscopes, accessible assembleable open hardware (PCB fabrication including PCBWay, printed parts, affordable sources), flagship research version only if warranted, reusable standalone software leveraging existing scientific libraries and transport engines. Retain data, assumptions, failures, prior art, benchmark evidence and revisions; compare to established experimental data continuously; independent validation while app runs. User can install additional software and collaborate using their computer.
- Possible application: distinguish NiTi nanoparticles from Fe or other contamination and carbon/silicon substrate contributions. Elemental detection alone does not establish alloy or crystal phase. No raw SEM/EDS data supplied to this package.

## Branches
1. Software: existing instrument multi-energy measurements and reconstruction, no hardware changes initially.
2. Lite: LED optical prototype, camera/photodiodes, motorized sample positioning, low-voltage electronics, modular printed parts; optical-scale experiments only. Budget placeholder $125–395 not supplier quotes; excludes shipping/tools/engineering.
3. Research: laboratory electron/ion/photon instrumentation with optimized detectors, energy resolution, calibration and adaptive acquisition. No DIY high voltage or ionizing radiation source construction. Final configuration based on results.

## Scientific method and validation policy
- Specify task (e.g. depth estimate vs elemental discrimination), uncertainties and resource budget before running experiments. Compare at equal incident counts, absorbed dose or acquisition time as appropriate; these are not equivalent. Test detector ablations and factorial interactions; report uncertainty, model mismatch and held-out performance.
- Analytical limits, probability/count conservation, symmetry, units, deterministic reruns, stochastic convergence, independent implementations, mesh/step convergence and reference datasets. Record all parameters and random seeds. Use separate forward and inversion models where possible; avoid inverse crime, training leakage and cherry-picking. External benchmarks must include experimental uncertainty, provenance and predeclared acceptance thresholds. A numerical pass is not physical validation.
- Evidence grades: synthetic demonstration; analytical/software verified; cross-engine agreement; benchmarked against published experimental data; independently replicated physical measurement. Do not silently upgrade evidence grades. A physics discrepancy should be logged and investigated, not automatically corrected to fit.
- A validation worker should eventually run separately from simulation engine and audit outputs, log failures and quarantine invalid runs; the initial implementation is a worker thread plus pre-run gate, not a separate independent service. Background work runs only with local program active; no remote agent or scheduled job established.

## 2026-11-24 — v0.1
Built Python source/desktop scaffold, command-line default run, data archive and analytical checks. Initial forward model is intentionally simple: 2D ideal attenuation, two synthetic material basis spectra, no scattering, refraction, spectral bandwidth, realistic detector response, beam spread, or electron physics. One- and two-band allocations use identical incident count per ray. Reconstruction uses filtered backprojection. The expected rank gain is deliberately built into the test; this verifies basic workflow, not novel physics. External physical validation is pending. Windows GUI not tested here.

## 2026-11-27 — v0.1.1

Added a repeatable 440 nm glass-slab comparison using Mavrodineanu's Table 6. The normal-incidence endpoints fit the attenuation coefficient and a common surface factor. The predicted 1.5 mm transmittance was 19.545%, compared with 19.838% measured, a residual of +0.293 percentage points. The comparison is exploratory pending specimen-level uncertainties and a prespecified criterion. The dataset preserves all four incidence-angle rows. [Published data](https://doi.org/10.6028/jres.076A.037)

The Windows desktop button and command line both save a provenance-rich JSON report. Two benchmark regression tests and all seven existing analytical checks passed. All synthetic output arrays matched the saved Windows baseline exactly.

## 2026-11-27 — v0.1.2

Added a measured-projection intake command for dark and open-beam correction, repeat averaging, and attenuation line integrals. It preserves the common angle grid, records per-band detector masks, and saves calibrated arrays with source and output hashes. Tests recovered all 7,680 rays of a noiseless two-band synthetic fixture, with maximum attenuation error of 4.49e-16. Masking and provenance tests passed. The 440 nm comparison and original synthetic reconstruction both reproduced the saved results. The new intake path has numerical verification on synthetic input.

Next action is to run intake on paired experimental transmission scans of a known two-material phantom, then fit the attenuation matrix using separate samples of the same batches. Literature screening found dual-wavelength methods and adjacent public datasets. The required paired raw scans and calibration frames remain the experimental dependency. [De Deene, optical CT](https://doi.org/10.1088/1361-6404/aaf94c)

## 2026-11-27 — v0.1.3

Added a centered parallel-beam material reconstruction mode and a matched-photon synthetic sweep. With eight seeds per setting, the split two-band reconstruction had lower mean RMSE than the better single band in all nine well-separated settings. It had higher RMSE in all nine near-parallel settings. At 20,000 photons per ray with exact calibration, the well-separated result was 0.0450 versus 0.1435, and the near-parallel result was 0.2609 versus 0.1435. These results are specific to the synthetic phantom and the minimum-norm plus filtered-backprojection estimator. The sweep archives the raw draws and every trial metric.

Replayed the published single-red-band optical baseline on two measured 690-bin sinograms with 36 and 90 views. The archive matched the Zenodo checksum. Hamming-filtered backprojection produced the documented relative-signal reconstructions. The archive provides no second optical band or independently calibrated material maps. [Published optical data](https://doi.org/10.5281/zenodo.23484086)

Next action is to evaluate the matched-budget comparison on paired optical scans with documented acquisition budgets and independently measured coefficients. The public experimental spectral X-ray phantom remains a separate target for a fan-beam, polychromatic model. [Experimental spectral X-ray data](https://doi.org/10.5281/zenodo.4482071)
