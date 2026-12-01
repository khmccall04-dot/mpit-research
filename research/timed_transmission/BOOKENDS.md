# Equal-time comparison of pooled and interpolated bookends

**Decision.** Keep pooled bookends for the existing symmetric schedule. Consider time interpolation when the reference exposures or timing become asymmetric. Require both the blank QC and the specimen/control gates before using it to advance the split.

## Symmetric schedule

Pooled correction weights each open-beam group by its integration. Linear interpolation weights the two groups by the position of the sample exposure centroid in time. The pilot's symmetric bracket places the sample centroid halfway between the two equal-duration bookends. The weights therefore agree. Replaying simulated detector draws from the original templates showed a maximum weight difference of 1.3e-14 and a maximum log-attenuation difference of 1.8e-15, with identical failure flags. The prior pooled stress grid also replayed byte for byte.

For linear drift in intensity, the interpolated reference for the integrated specimen is the interpolated rate at the specimen's exposure-weighted time centroid. This keeps the estimator as a ratio of integrated signals. Interpolating rates and then averaging individually corrected specimen ratios would change the estimator and its noise weighting.

## Asymmetric schedule

To create an identifiable comparison, the synthetic model allocates 0.5 s to the first bookend and 1.5 s to the last. It keeps the number of reads, total reference exposure, specimen integration by band, handling and switching intervals, band end times, and the **12.8 s arm budget**. The detector extension assumes linear count response across those dwells and a constant per-read dark offset. Both reference methods see the exact same detector draws, timing, and preparation realizations inside a cell.

Each method separately fits the same Core classifier using 256 synthetic calibration sessions, then freezes its threshold using 768 separate cutoff sessions under stationary gain. Both stages use the same raw readings across methods. The saved [method lock](bookend_results/method-lock.json) precedes scoring. Evaluation uses independent seeds 967702 and 967803 over 26 cells each, with 768 sessions per cell and two preparations of each class per session. Preparation SDs are 0.003 and 0.015, with 75% session-shared variance. The paired analysis resamples whole sessions. It uses the stricter all-A/any-adverse session endpoints from the pilot. Separate blank-only QC uses 128 batches of two sessions with three handled blanks each and the original 0.004 log-residual limit. A batch stops if any arm exceeds the limit or has an invalid read.

| Asymmetric model at SD 0.003 unless noted | Pooled | Interpolated |
| --- | ---: | ---: |
| Slow common drift at 0.012, blank QC stops | 108/128 in both seeds | 0/128 in both seeds |
| Fast opposed drift at 0.004, split blank upper 95% bound | 10.9–12.9% | 0.5% |
| Fast opposed drift at 0.004, blank QC stops | 126–128/128 | 125–126/128 |
| No drift and SD 0.015, split B2 upper 95% bound | 42.0–42.2% | 40.8–41.6% |

In both seeds the split cleared the classifier gate in 4 of 26 cells with pooling and 7 of 26 with interpolation. Requiring zero observed blank QC stops as an additional descriptive robustness check leaves 2 cells for pooling and 3 for interpolation. The extra cell was slow common drift at 0.012, where both classifiers cleared the gate and only interpolation cleared all modeled QC batches. In the fast opposed 0.004 case the paired split blank-call rate fell by 8.7–10.5 percentage points across seeds, but blank QC still stopped most runs. Neither single band qualified under either estimator. The higher preparation error retained a B2 failure with both estimators. These results are conditional on the modeled gain, timing, detector, and fixed calibration.

## Replay

Use the passing calibration folder and lock from the [timed pilot](README.md). With the repository dependencies installed, run from the repository root.

```sh
python -m research.timed_transmission.bookends --calibration runs/pilot-pass/calibration --lock runs/pilot-pass/lock.json --out runs/bookends-primary
python -m research.timed_transmission.bookends --calibration runs/pilot-pass/calibration --lock runs/pilot-pass/lock.json --seed 967803 --out runs/bookends-repeat
```

The [primary grid](bookend_results/seed-967702.csv) and [independent replay](bookend_results/seed-967803.csv) retain all cells and both single-band controls. Each replay writes the frozen method lock, per-class counts, paired intervals, and blank QC summaries. The next software test is whether calibration with realistic preparation variation can control the B2 errors while retaining A sensitivity at the same acquisition budget.
