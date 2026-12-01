# MPIT optical decisions from the v0.1.7 archive

December 1, 2026 · v0.1.8

The research inputs are the checked v0.1.7 noisy-flat archive, the published v2.3 single-red-band scan, and the independent Gemini package. The Gemini ZIP has SHA-256 `de9fdb2707804d4547ae73d3988d7f1e468d21f6a8fd628b9d87a09eaa1a2b2c`. Its glass-coupon model puts the 510/630 nm equal-count, 25 nm FWHM example at 0.173 mm mean reconstruction RMSE with two one-point linear calibrations and 0.044 mm with the matched polychromatic forward model. The latter uses known simulated spectra. Its uncalibrated cutoff-shift trials and unknown filter throughput leave a different decision for the real hardware. The package supplies a training-only alignment estimator, previously frozen 40-iteration solver settings, and an example where small whole-map gains coexist with larger interior-region errors.

## Flat field

Replay 30 archived conditions, two phantoms by eight seeds, three spectral arms and two acquisition schedules. Inside each schedule, pooling and interpolation use identical frames and exposures. Use the original mid-exposure timestamps and a piecewise-linear rate interpolation. Report interpolation minus pooling within schedule and five minus two for selected cross-schedule comparisons. Cross-schedule comparisons pair the phase and phantom by seed and use separately simulated frames, as in the source archive. Standard errors use eight seed-block means when both phantoms are available. Complete means require all 16 fits. A failed or partial arm is retained.

| Nominal two-band case | Two groups pooled | Two groups interpolated | Five groups pooled | Five groups interpolated |
| --- | ---: | ---: | ---: | ---: |
| 500, log-gain bound 0.08 | 0.16134 | 0.16230 | 0.16091 | 0.16774 |
| 2,000, log-gain bound 0.16 | 0.10646 | 0.10657 | 0.09822 | 0.09880 |
| 20,000, stationary | 0.05525 | 0.05530 | 0.05518 | 0.05568 |
| 20,000, log-gain bound 0.08 | 0.06242 | 0.06237 | 0.05906 | 0.05862 |
| 20,000, log-gain bound 0.16 | 0.08068 | 0.08034 | 0.06949 | 0.06661 |

Mean whole-map RMSE. All table entries have 16 complete fits. At 500 and 0.08, interpolating five instead of pooling the same five increases RMSE by 0.00683 ± 0.00034 SE. The material-region RMSE changes are +0.00996 and +0.01120. Switching from two pooled to five pooled changes whole-map RMSE by −0.00043 ± 0.00111 SE. The corresponding material-region changes are +0.00689 and −0.00734. The two-group design is the economical baseline in this regime.

At 2,000 and 0.16 patterned drift, five pooled versus two pooled reduces whole-map RMSE by 0.00824 ± 0.00157. The region errors fall by 0.01301 and 0.01277. Pooling five more frequent groups can therefore pay off without relying on temporal interpolation. At 20,000 and 0.16, interpolating five instead of pooling the same five changes whole-map RMSE by −0.00288 ± 0.00062 and material-region RMSE by −0.00070 and −0.00854. Five interpolated versus two pooled changes whole-map RMSE by −0.01407 ± 0.00222, and both material regions improve. At the same bound with spatially uniform drift, the whole-map benefit is smaller and the region differences are uncertain. The appropriate trigger is measured drift structure and magnitude relative to flat noise.

The same two high-overhead, high-read-noise two-band bookend fits fail under both estimators because of nonpositive specimen readings. Five-group pooling completes those 16 trials and gives 0.22705, compared with 0.23481 for interpolation and 0.20361 for the best archived single band. The archive contains all single-band scores, both measures of per-material error and every failed fit. At nominal cost, five versus two groups adds 0.42 time units when preserving the same 60 units of specimen integration.

### Detector capacity and split exposure

The published scanner's v2.3 bill of materials identifies a PDB-C171SM silicon photodiode and LMH6644 amplifier. Its firmware digitizes a voltage with a nominal 12-bit, 3.3 V conversion. This evidence gives a voltage-side limit. An electron budget per simulated detector bin requires integration time, gain and bin mapping for the intended rig. The camera evidence is a separate case. Combining the previously archived 64-DN native dark pedestal with the published 0.33 DN/e⁻ ISO 100 photon-transfer slope yields an illustrative ADC ceiling of about 2,906 electrons per pixel. Using 80% of the code span gives 2,324 electrons for the conservative scenario. These values combine different camera sessions and assume one pixel per simulated bin. The usable linear range may be smaller than an ADC ceiling or full well. [Published scanner and firmware](https://doi.org/10.5281/zenodo.23484086) · [Photodiode datasheet](https://www.advancedphotonix.com/wp-content/uploads/2022/03/DS-PDB-C171SM.pdf) · [Camera calibration study](https://doi.org/10.1117/1.JEI.26.1.013014) · [EMVA 1288](https://www.emva.org/wp-content/uploads/EMVA1288General_4.0Release.pdf)

The v0.1.7 stationary two-band bookend flat reaches 52,305 electrons in a simulated bin. At 2,324 e⁻ per read, preserving that signal would need at least 23 reads before a shot-noise margin. The equal-time simulation instead budgets 60 units, shortens integrations, and chooses the smallest read count meeting a conservative five-sigma cap under the assumed maximum rate. Multiple reads at a group share a blank cycle. Each read adds time and independent read noise. Above-cap reads invalidate their group. Split reads are simulated afresh because the archived original exposures could not have observed chopped frame timings.

At 20,000 and 0.08 drift, the 2,324-e⁻ plan uses 4 specimen reads per exposure and 22 versus 9 flat reads per group for two versus five reference groups. Total read overhead becomes 11.36 versus 11.40 units and specimen integration falls to 33.95 versus 33.68. The five-group interpolated error is 0.05964, versus 0.06354 for two pooled. At assumed 10,000 and 20,000 e⁻ limits, bookends take six and three flat reads, and periodic takes three and two. Five retains the bright-drift advantage under all three modeled ceilings. The bin mapping, linear range, and whether a blank cycle can be shared across repeats are instrument dependencies.

## Native alignment

Fit odd-to-even shift from training views using opposite-parity brackets no wider than 16 degrees and at least three supported brackets. Use unaltered training coordinates for the archived legacy methods. For the two alignment variants, translate the odd training profiles, predict in the aligned frame, then reverse the shift for the odd withheld predictions. Compare both predictions against the original measured voltages on bins `[25:665]`. Failure to fit a shift produces an unavailable aligned score and `NaN` in the corresponding prediction array.

| Training selection | Fitted selections | Hamming FBP before → after | Interpolation before → after |
| --- | ---: | ---: | ---: |
| 72 spread | 5/5 | 14.81% → 9.80% | 19.23% → 5.50% |
| 36 spread | 10/10 | 15.32% → 10.27% | 14.05% → 5.62% |
| 36 clustered | 10/10 | 43.54% → 42.86% | 38.38% → 35.97% |
| 18 spread | 0/20 | Alignment unavailable | Alignment unavailable |
| 18 clustered | 20/20 | 66.75% → 67.03% | 38.08% → 36.62% |

The 72-view fitted shifts lie between −13.61 and −13.29 bins. The 18-view spread designs have no supported brackets. With 18 clustered views, alignment cannot recover the missing angular coverage. The demonstrated improvement concerns one scan's withheld voltages. Backlash, timing lag, and positional error remain live explanations and may coexist. Preserve the original data and benchmark controls.

## Solver choice on archived noisy flats

Prioritize the solver comparison. It can change recovery of low-signal and partially masked readings immediately, and the raw data and timing are already fixed. The filter decision depends on actual band throughput and independently calibrated coupons. The alignment finding supports checking detector geometry before interpreting a physically acquired filter comparison.

The native benchmark applies clipped FBP, joint nonnegative FISTA, and a covariance-weighted FISTA variant to seven archived conditions. Both schedules retain their v0.1.7 calibrations for this comparison. The single bands use each method on their own time-matched readings. Nonnegative FISTA uses an explicit discrete adjoint, quadratic spatial smoothing, masked rays, and a verified objective step bound. The covariance arm estimates sample variance and covariance across views that reuse a reference, then uses the Gemini PWLS penalty as a transferred setting. Penalties differ between the iterative arms and were not tuned on these noisy flats. Their comparison covers the complete method settings. It leaves a matched-penalty test for any future claim about covariance weighting alone.

| Condition and policy | Reconstruction | Whole-map RMSE | Material 1 region RMSE | Material 2 region RMSE |
| --- | --- | ---: | ---: | ---: |
| 500, shared | Two-band FBP | 0.1613 | 0.3055 | 0.2954 |
| 500, shared | Two-band nonnegative FISTA | 0.0765 | 0.2386 | 0.2152 |
| 500, shared | Two-band covariance FISTA | 0.0889 | 0.2789 | 0.2482 |
| 500, shared | Best single band, nonnegative FISTA | 0.1954 | 0.2347 | 0.9088 |
| 500, high overhead/noise, shared | Two-band nonnegative FISTA | 0.0942 | 0.2905 | 0.2788 |
| 500, high overhead/noise, shared | Best single band, nonnegative FISTA | 0.1960 | 0.2403 | 0.9101 |
| 2,000, periodic | Two-band FBP | 0.0934 | 0.1995 | 0.1769 |
| 2,000, periodic | Two-band nonnegative FISTA | 0.0639 | 0.2085 | 0.1824 |
| 20,000, periodic | Two-band FBP | 0.0586 | 0.1531 | 0.1141 |
| 20,000, periodic | Two-band nonnegative FISTA | 0.0511 | 0.1761 | 0.1321 |
| 20,000, periodic | Best single band, FBP | 0.1925 | 0.1910 | 0.9031 |

All rows use patterned drift bounded at 0.08. A material region is the support of that material in the held-out truth map. The best single band refers to the lowest whole-map mean within the displayed cadence. In the stressed shared condition, two FBP fits fail with one invalid ray apiece. Both iterative methods complete all 16 fits. In the same stressed condition on the five-group schedule, two-band FBP gives 0.2348 overall and nonnegative FISTA gives 0.0967 using the same inputs. The bright periodic row also has worse eroded interiors with nonnegative FISTA, 0.0704 and 0.0732 versus 0.0558 and 0.0515 for FBP. At the near-parallel control, nonnegative FISTA curbs the FBP instability but has whole-map RMSE 0.1960 versus 0.1955 for the best single band on the shared schedule. Its material 2 region RMSE remains 0.8946.

Keep unweighted nonnegative FISTA as an experimental low-signal and isolated-missing-ray option. The region criterion prevents promoting it as the bright-scan default. Use clipped FBP as the bright reference and keep the single-band control. Freeze whole-map, region and interior criteria before an experimental comparison. Covariance weighting remains exploratory under the transferred penalty and delta-method noise approximation.

## Smallest rig measurement

Record one scan-length blank on the intended rig in both bands, with dark repeats, a short ladder through the unsaturated intensity range, exposure and timestamps, and measured readout, band-switch, and blank positioning times. Compare pooled and interpolated rates on withheld blank views. Add forward/reverse passes past one fixed high-contrast edge at two speeds, logging encoder and detector timestamps and a stationary edge position. Speed dependence can test a timing-lag hypothesis. Direction dependence at a fixed registered position tests backlash or position offsets. This supplies evidence for the flat cadence and geometry decisions before spending sample time or choosing an LED filter.

## Reproduction

```text
python -B flat_field_benchmark.py REFERENCE_RUN
python -B mpit.py --optical-view-benchmark PUBLISHED_REPLAY
python -B noisy_flat_solver_benchmark.py REFERENCE_RUN
python -B research/optical-replay/check_optical_v018.py REFERENCE_RUN FLAT_RUN OPTICAL_RUN SOLVER_RUN
python -B -m unittest discover -v
python -B mpit.py --validate
```

`REFERENCE_RUN` is the v0.1.7 archive with raw data SHA-256 `65abb1d9e6403f75fe48a7e5b32c48e477d9e98e03d8312b5ad9a861b628e655`. `PUBLISHED_REPLAY` is the verified red-band optical pilot.

Verification passed 30 unit tests and eight analytical/application checks. The archive audit checks all 2,880 matched frame comparisons, 572 independently recalculated flat scores, 54 capacity arms, all 350 optical interior prediction scores, and all 2,016 solver outcomes. The old optical arrays reproduce exactly. The solver projector has a relative adjoint error of 5.57 × 10⁻¹⁶. Both FISTA methods score 672 out of 672 trials, and FBP scores 670 out of 672. The archived maps reproduce the reported whole-map and material-region errors. The optical SART control retains the library's circular-support warning.

For independent review, use this report, `reference_exposure_study.py`, `flat_field_benchmark.py`, `optical_view_benchmark.py`, `iterative_material_reconstruction.py`, and the checksummed outputs. Try to falsify the matched-frame estimator result, test sparse and withheld alignment cases, and examine the solver's bright-region loss and penalty confound. Document whether alternative assumptions about detector capacity or geometry change the rig measurement priority.
