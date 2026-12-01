# MPIT reference exposure study

December 1, 2026 · v0.1.7 · versioned synthetic experiment `mpit-reference-exposure-v1`

The design decision is whether two-band material recovery can justify its acquisition cost when flats are noisy. The measured-data prerequisites are open-beam count rates, read noise, usable dynamic range, drift across time and detector position, and the overhead of switching bands or acquiring a blank.

## Available evidence

The v0.1.6 Poisson sweep used known open-beam references and an equal expected-count budget. At 500 counts, its separated two-band arm had RMSE 0.11046, versus 0.14972 for the better single band. The source manifest and existing data remain identified by SHA-256 `b2c73abb05f29a05b1a7e024cecb1449155bfd7ecb10101e46104de38dcac88e`. That sweep uses a different phantom and accounting basis from this study, so its absolute RMSE values are historical controls.

Local inspection of the v2.3 optical archive found the 36- and 90-view red-band voltage scans with no repeated dark or flat series or matched dual-band exposures. The local OpenFlexure replay has 2.01 and 2.07 digital numbers of successive-dark temporal RMS on a separate camera with two gain settings. That observation demonstrates a usable measurement method. The CT detector lacks a conversion gain and instrument-specific repeat data. All count-rate, read-noise, time, drift and throughput values below are sensitivity assumptions. [Optical archive](https://doi.org/10.5281/zenodo.23484086) · [OpenFlexure data](https://researchdata.bath.ac.uk/734/) · [Photon-transfer method](https://www.emva.org/wp-content/uploads/EMVA1288Linear_4.0Release.pdf)

## Design

- Use two previously held-out synthetic disk phantoms, 64 detector bins, 60 evenly spaced views, and eight fresh seeds. Forward projections use analytic chord lengths. All arms recover both material maps with the same ramp-filtered backprojection and v0.1.6 minimum-norm spectral inversion. The spectra are exact in the synthetic model. The unregularized near-parallel pair is a negative control.
- Compare each single band and a two-band arm with equal specimen integration time in each band. Every arm, including its reference exposures, has 60 elapsed-time units. Charge for angle moves, one read per frame, sequential band switching, and one blank cycle per band/reference frame. The nominal overheads are 0.05 units per angle move, 0.02 per frame, 0.05 per switch, and 0.05 per blank cycle. Flats use 20% of the time left after overhead. Dark calibration is assumed stable and amortized outside the timed scans.
- Compare two pooled bookend flats, five periodic flat groups at views 0, 15, 30, 45 and 59, and a flat adjacent to every sample exposure. Each group has one frame per active band. The periodic model interpolates per-detector rates over the actual acquisition times. The simulated gain has one- and three-cycle components across the scan, with independent random phases per band and an optional spatial pattern. A log-gain bound of 0.08 allows up to 8.3% relative gain change in one direction. The actual gain excursion can be smaller.
- Use mean open-beam rates of 500, 2,000 or 20,000 detected electrons per detector bin per nominal time unit and Poisson counting. Nominal read noise is 3 electrons RMS, doubled in a sensitivity case. Other sensitivities include half throughput in band 2, shorter and longer flat integration, higher overhead, and spatially uniform drift with the same harmonic structure. The simulated frames use an ideal saturation model. Frames are one whole projection in the cost accounting.
- The primary endpoint is mean clipped two-material map RMSE. Report each material, failed reconstructions, and the lowest single-band mean across both bands and all cadences. Means require every trial in the arm to complete. The phantom shapes, drift replicate and seed labels are paired across arms. Shot noise and read noise are drawn independently by arm. Near ties between policies are descriptive.

## Results

Selected results show mean map RMSE across the 16 trials in each arm. Drift values are bounds in log-gain units. Lower error is better.

| Scenario | Best single band | Two bands, shared | Two bands, periodic | Two bands, per angle |
| --- | ---: | ---: | ---: | ---: |
| 500, 0.08 patterned gain | 0.2017 | **0.1613** | 0.1677 | 0.3138 |
| 2,000, 0.08 patterned gain | 0.1947 | **0.0931** | 0.0934 | 0.1510 |
| 20,000, stationary | 0.1921 | **0.0552** | 0.0557 | 0.0671 |
| 20,000, 0.08 patterned gain | 0.1925 | 0.0624 | **0.0586** | 0.0674 |
| 20,000, 0.16 patterned gain | 0.1927 | 0.0807 | **0.0666** | 0.0668 |
| 500, 0.08, half band 2 throughput | 0.2016 | **0.1979** | 0.2064 | 9 of 16 trials failed |
| 500, 0.08, high overhead only | 0.2024 | **0.1890** | 0.2000 | All 16 trials failed |
| 500, 0.08, 6 e⁻ read noise only | 0.2028 | **0.1802** | 0.1865 | 0.3960 |
| 500, 0.08, high overhead and 6 e⁻ read noise | **0.2036** | 2 of 16 trials failed | 0.2348 | All 16 trials failed |

The best complete two-band option beats the best single-band option by 20.0% at nominal 500 and 0.08 drift, and by 69.6% at 20,000. At 500 the two-band pooled result gives material errors of 0.1668 and 0.1555. The better single band gives 0.1313 and 0.2531. The net gain benefits material 2 and comes with a higher error for material 1. The near-parallel unregularized pair loses to single-band minimum norm at both tested rates and patterned drift settings. Near-parallel ridge or class priors are outside this study.

The low-light overhead and read-noise ablations each narrow the advantage. The joint stress reverses it and generates failed two-band fits. High overhead alone nearly erases the periodic advantage and makes the per-angle arm fail in all 16 trials. At 20,000 and 0.16 patterned drift, the periodic and per-angle means differ by 0.00016 with a paired Monte Carlo standard error of 0.00112 across seed blocks. Periodic keeps more of the budget for specimen exposure in that case.

Under nominal overhead, all rows below have 60 elapsed units. The last column gives the elapsed time needed to retain 60 units of integrated specimen exposure, with the same 20% flat-time rule and fixed overheads.

| Policy | Sample integration | Flat integration | Readout, switching, blank cycles and angle moves | Elapsed time for 60 units of sample integration |
| --- | ---: | ---: | ---: | ---: |
| Single band, shared | 44.53 | 11.13 | 4.34 | 79.34 |
| Two bands, shared | 41.06 | 10.26 | 8.68 | 83.68 |
| Two bands, periodic | 40.72 | 10.18 | 9.10 | 84.10 |
| Two bands, per angle | 34.56 | 8.64 | 16.80 | 91.80 |

The two-band periodic plan costs 0.42 additional units over shared if specimen exposure is held fixed. Per-angle flats cost 8.12 additional units over shared. At 500, allocating 10% or 35% of available integration to flats moves the two-band shared error to 0.1571 or 0.1762 at 0.08 drift. Per-angle reference failures also increase when the short flats are noisy. The ideal bright shared flats in the stationary nominal case reach 52,305 detected electrons per two-band flat frame and per detector bin. Check whether the actual detector can integrate that signal within its linear range, or model splitting the exposure across reads and charging the additional overhead.

## MPIT decision and measurement

Carry both shared and periodic flats into the optical acquisition pilot. Use pooled bookends as the first time-matched baseline when signal is weak and the channels are sufficiently separated. At higher signal, drift structure determines whether five periodic groups justify their small incremental cost. Dense per-angle flats stay an experimental comparator. At low light, poor band throughput or acquisition overhead can erase the benefit of splitting the specimen exposure. Keep the single-band control and freeze the material-specific error target before the physical comparison.

Acquire timestamped blank and dark measurements on the actual optical rig with fixed gains in both bands. Record at least 20 dark frames and 20 flat pairs at several nonsaturating exposure levels, plus one scan-length blank sequence under the normal angle and band-switch schedule. Keep raw intensities, the exposure and temperature log, and measured times for readout, band switching and blank positioning. Estimate each band's signal rate, temporal variance, linear range, and common and spatially varying drift from the same rig. Score pooled and periodic models on withheld blank frames before committing any sample time. Feed those estimates and timing measurements into the same time budget and preserve both band policies for the subsequent blind phantom test. [Flat drift in tomography](https://pubmed.ncbi.nlm.nih.gov/28009561/)

## Reproduction

```text
python -B mpit.py --reference-exposure-study
python -B runs/tools/check_reference_exposure_study.py <run-directory>
python -B -m unittest discover -v
python -B mpit.py --validate
```

The raw archive contains the sample and flat readings, the actual scheduled times, analytic paths, maps used as truth, and per-trial material scores. The independent replay uses rates, explicit interpolation brackets, and direct inverse or one-row algebra before applying scikit-image's FBP. It verified 4,320 trial records, including 4,251 scores and 69 explicitly failed reconstructions, with a maximum score difference of 3.55 × 10⁻¹⁴. All 24 unit tests and eight application checks passed. The final run reproduces the initial 28 scenarios and their raw readings exactly, adding the two targeted ablations. The published data and the v0.1.6 synthetic baseline retain their original run records.

For independent review, use `reference_exposure_study.py`, `test_reference_exposure_study.py`, and the accepted manifest, audit and raw readings. Recompute the 60-unit ledgers, verify exposure scaling and the invalid-ray treatment, and challenge whether realistic detector capacity and reference-cycle timings could change the low-light result. Report the settings and reproducible evidence for any disagreement. The baseline manifest in `accepted/known-flat-v0.1.6` documents the prior fixed-reference comparison.
