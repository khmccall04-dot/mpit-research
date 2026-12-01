# Frozen pilot sensitivity to drift and preparation variation

## Decision

Keep the split as the leading candidate in the stable, well-matched model. A control failure stops that decision even when target detections remain high. Carry independent matched B preparations through future software verification alongside blank QC. Within the tested grid neither single band qualified, so there was no demonstrated reversal.

## Model and checks

- Used the passing synthetic packet and its frozen rule from the timed pilot. The input packet hashes, source hashes, and review commit must agree. The sensitivity sweep does not refit thresholds or redo the original 90% equivalence step after injecting errors.
- Reused the timestamped subread templates for both split orders and the two single-band controls. Every arm retains the same **12.8 simulated seconds** and the same number and length of exposures as its original template. Specimen and arm acquisition slots are separately assigned within each session. The same specimen perturbation is carried into all its arms.
- Applied sinusoidal log gain to each exposure, integrating over its actual dwell. Tested 12 s common-phase and opposed-phase profiles and a 60 s common-phase profile. The amplitudes are 0, 0.004, 0.012, 0.030, and 0.060 in log-gain units. Zero drift appears once in the grid. Used exposure-weighted pooled bookends and the locked dark correction and linear range. The high-count synthetic rig uses a normal approximation to shot noise plus the fixture's read noise.
- Added zero-mean attenuation variation to the material preparations with SD 0.003, 0.015, or 0.040 per band. Either zero or 75% of that variance is shared among preparations in a session. The two bands have independent preparation terms. True blank attenuation is unchanged by preparation variation. These parameters model changes after locking and are illustrative.
- Ran 78 cells with 768 simulated independent sessions per cell for each of two seeds. Each session contains two preparations per class and all three arms. The one-preparation endpoint uses the first preparation in each same simulated session. The two-preparation endpoint requires all A preparations detected and flags a control session when either preparation is adverse. Wilson bounds use session counts. Paired differences resample whole sessions. Separate modeled blank QC uses 128 synthetic batches per gain profile, with two withheld sessions of three handled blanks each and a 0.004 absolute log-residual limit.

## Two-preparation result

Ranges are across the two simulation seeds. The low-variation rows use SD 0.003 and 75% session variance. Percentages in the fourth column are upper 95% Wilson bounds on the split's adverse control rate, using the all/any session endpoint. The decision gate is 5% on each control.

| Modeled condition | Gain amplitude | Independent QC batches stopped | Limiting split control bound |
| --- | ---: | ---: | --- |
| No drift, low variation | 0 | 0/128 | Blank 3.2–4.8% |
| 12 s common drift, low variation | 0.004 | 124–128/128 | Blank 13.9–15.3% |
| 12 s opposed drift, low variation | 0.004 | 123–127/128 | Blank 54.7–57.7% |
| 60 s common drift, low variation | 0.004 | 0/128 | Blank 3.0–4.3% |
| 60 s common drift, low variation | 0.012 | 0/128 | Blank 3.7–5.1% |
| No drift, SD 0.015 and 75% session variance | 0 | 0/128 | B2 15.2–15.3% |

The split's lower sensitivity bound was 99.5% in every tested cell. At the slow 0.012 setting the two-preparation gate passed in one seed and failed in the other, while every simulated blank QC batch passed. At SD 0.015 the B2 control failed with and without the shared session component. Correlation changed the probability of any false call in a session. The results depend on the frozen rule and this specific model, and the two seeds share the same calibration. The amplitude grid brackets failures in the tested conditions. It does not determine a universal drift limit.

## Replay

Use the passing packet and its `lock.json` from the [pilot replay](README.md).

```sh
python -m research.timed_transmission.stress --calibration runs/pilot-pass/calibration --lock runs/pilot-pass/lock.json --out runs/pilot-stress-primary
python -m research.timed_transmission.stress --calibration runs/pilot-pass/calibration --lock runs/pilot-pass/lock.json --seed 967803 --out runs/pilot-stress-repeat
```

The run directories contain per-arm counts, Wilson bounds, paired session intervals, stop results, and input hashes in `summary.json`. The archived [primary grid](stress_results/seed-967702.csv) and [independent simulation replay](stress_results/seed-967803.csv) retain every tested outcome including those that fail. The next software experiment is to compare pooled and time-interpolated bookends on the same readings under matched drift patterns, with each reference policy frozen on separate calibration data before scoring.
