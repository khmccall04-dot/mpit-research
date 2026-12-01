# Equal-time three-specimen transmission screen

Core implementation for [issue #1](https://github.com/khmccall04-dot/mpit-research/issues/1). This is a synthetic, known-path transmission screen based on MPIT v0.1.8. Rotational geometry, scatter, LED spectra, and measured material calibration are outside the simulated input.

[Held-out results and decision](RESULTS.md)

## Locked protocol

| Specimen | Band 1 line attenuation | Band 2 line attenuation |
| --- | ---: | ---: |
| A at relative amount 0.30 | 0.0135 | 0.0060 |
| B at relative amount 0.90 | 0.0135 | 0.0450 |
| B at relative amount 0.12 | 0.0018 | 0.0060 |
| Blank | 0 | 0 |

The target is correctly calling A. Report false A separately for each B and the blank. Each acquisition is charged 60 modeled time units. A single band uses its full arm, and the two-band arm splits specimen and flat integration time equally between bands. A band run begins and ends with a blank. The ledger charges every subread, insertion/removal and the switch. It budgets flats at 20% of each arm's remaining integration. Within an arm use common subread durations across bands and the conservative brighter-band ceiling. Alternate band order at random per simulated session. Fit in attenuation space using the native calibrator with pooled exposure-scaled flats. The stable dark offset is assumed known and amortized. Synthetic reads have Poisson detected electrons, Gaussian read noise rounded to integer electron units, and an illustrative linear ceiling of 10,000 electrons per read. Index specimen batches and session variation independently of shot/read noise.

The primary rate grid uses 500, 2,000, 8,000, 20,000 and 40,000 open-beam electrons per modeled time unit per band, nominal event costs and stationary gain. Sensitivities cover drift at 20,000 and 40,000, one quarter throughput in band 2, 5% per-specimen amount CV, and a 12-unit switch at 40,000. The last case tests whether the decision holds when the switch consumes a fifth of the budget. The common timing parameters and sensitivity levels are fixed in `study.py`. These rates and durations are instrument assumptions.

For each scenario and arm, fit class mean vectors and a pooled within-class covariance on 384 simulated calibration specimens per class. The score is the minimum standardized A-vs-control linear margin across both B controls and the blank. A second independent calibration stream has 512 specimens per class. Set a single threshold to the largest of the three control order statistics at `ceil(0.99*(512+1))`. Call A only when the score strictly exceeds that frozen threshold and the reading is valid. Any failed calibration record makes that arm unavailable. Neither evaluation trial counts nor labels are used to build the rule.

Generate 1,024 held-out synthetic trials per class on a disjoint seed stream after recording the calibration artifact. The three arms share underlying specimen amounts, drift phases and order indicators with independent shot/read draws. A fit failure on A counts as a miss. Report observed false A separately from failed control readings and also report a conservative control interval treating failures as adverse events. Prespecified screening criteria are a pointwise 95% Wilson lower bound of at least 80% for A and upper bounds of at most 5% for each control's adverse event rate. Wilson intervals quantify simulation sampling uncertainty for each rate. Physical sessions and multiplicity across scenarios require separate consideration.

Under exact spectral matches with identical noise and time for A and its matching B within each single arm, the two classes have identical single-band population distributions. A low false-A rate on that B necessarily constrains A power. The alternate scenarios test available split signal and generalization to drifting and variable specimens.

## Reproduce from the repository root

Use the directory printed by each command for the next one. `audit` checks the time ledger and independently recovers counts, calibration cutoffs, outcomes and intervals from the archived readings.

```text
python -B -m research.three_specimen.study calibrate runs/three_specimen
python -B -m research.three_specimen.study evaluate CALIBRATION_RUN runs/three_specimen --summary results.csv
python -B -m research.three_specimen.study audit CALIBRATION_RUN EVALUATION_RUN
```

## Physical measurement dependency

First measure independent transmission of A and both B amounts at the actual bands, along with the dark and timed blank references. Compare the two matching gaps to repeatability across separately prepared specimens and sessions. Record raw linear readings, per-read limits, exposures, specimen identifiers, switch/readout and handling durations. Freeze the fit and control thresholds on calibration runs before decoding a blinded set. Record detector geometry and acquisition type so a point-scanning reader is not costed as a simultaneous camera. Run the direct test before committing to a rotating phantom.
