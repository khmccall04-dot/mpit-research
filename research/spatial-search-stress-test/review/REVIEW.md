# Independent review of the spatial stress study

**Decision.** Test calibration-only subpixel registration next. Evaluate nonlinear spectral calibration after establishing that spectral model mismatch limits performance on the same glass system. Keep hardware choices open. All seven studies are simulated. Core's timed direct-transmission software is a separate, single-path experiment.

## What reproduced

The original Git bundle passed integrity checks. Its commit was `cc42366519215fc8b58cf30abb0486cbca1726e8`, based on MPIT v0.1.8. The public evidence commit has the identical full Git tree `1db394c89ccc8c4c2eec59a49bfa1b8aebf074b8`. The evidence package includes a chart; the separately supplied PNG has a different file hash. The calculations here use the source and archived numbers. The independent replay instrumented the submitted simulator to retain each positive specimen's decision. Every archived per-arm field reproduced for all fourteen arm-condition combinations. This establishes reproducibility within Gemini's simulator. Its projector centering, background population, noise treatment and threshold differ from the earlier native MPIT study.

| Stress | Correct localization, band 1 / split (of 72) | Specimens found only by band 1 / only by split | Paired exact p |
|---|---:|---:|---:|
| C0 baseline | 48 / 63 | 8 / 23 | .011 |
| C1 half-bin shift | 48 / 56 | 8 / 16 | .152 |
| C2 1.5-bin shift | 48 / 49 | 16 / 17 | 1.000 |
| C3 one-bin blur | 27 / 46 | 10 / 29 | .003 |
| C4 broadband glass | 72 / 69 | 3 / 0 | .250 |
| C5 traversing detector assumption | 0 / 0 | 0 / 0 | 1.000 |
| C6 added drift | 48 / 45 | 17 / 14 | .720 |

Two-sided exact McNemar tests are exploratory, pair the same simulated specimen locations, and condition on the calibration thresholds. They do not account for selecting comparisons or for recalibrating on a different session. **None of the fourteen combinations clears the original joint decision rule** (Wilson lower localization bound ≥80% and upper false-alarm bounds ≤5% separately on blanks and wrong-material specimens). C0 split reached 87.5% with lower bound 77.9%. C4 split reached 95.8%, but its blank upper bound was 5.87%; C4 band 1 missed both false-alarm gates. C6 split's wrong-material upper bound was 10.48%. A negative three-hit difference in C4 or C6 leaves the ranking unresolved.

## Which mechanisms are isolated?

- **Registration.** Increasing the band-2 offset reduced split hits from 63 to 56 to 49. A half-bin interpolating shift also blurs the data. Simulate offset directly in the forward ray coordinates, estimate it on a separate calibration edge, then compare uncorrected, estimated-shift and true-shift reconstructions of identical held-out observations. The true-shift result bounds the recoverable gain. Use several independently calibrated batches.
- **Spectral calibration.** C4 swaps materials and slopes as well as introducing broadband transmission. I added a matched linear control using C4's own one-point glass matrix in both data generation and reconstruction, with otherwise unchanged conditions. Band 1 found 72/72 in both experiments. The split found **35/72 in the matched linear control and 69/72 in the broadband experiment**. Each used its own null calibration, as in the submitted design. This result challenges the proposed attribution to a broadband penalty. A direct test of correction should reconstruct the *same* broadband readings with both inverse models. Include mixed-material paths to check interpolation between pure calibration coupons. Two pure points alone cannot identify a general two-material response surface.
- **Drift.** C6 adds a 4% Gaussian standard deviation in quadrature with a 0.8% baseline, approximately 4.08% per band. Each error is constant within its specimen scan. The arm-specific random seeds repeat across conditions, but changing Poisson means can change how many random draws are consumed. The geometry pairs exactly; identical noise realizations for affected arms cannot be assumed. The unchanged single arm in C0/C1/C2/C6 did reproduce. Use seed streams keyed by specimen, frame and noise source to separate the stochastic effects. This experiment cannot set a measured 4% reversal threshold.
- **Traversing detector.** C5 divides specimen and reference counts by 28.8. It does not integrate a trajectory, measure dwell/readout costs or separate read noise from shot noise and clipping. Both arms failed at that modeled budget. A hardware requirement would need an explicit timing ledger and counts from a realistic reader.
- **Elapsed time.** The rounded split constants allocate 2 × (20.75 + 5.18) = 51.86 units of integration. Adding the native split overhead of 8.68 gives **60.54** versus the declared 60. Use the native plan (41.056 specimen, 10.264 reference, 8.68 overhead) for both baseline and follow-up. The 0.54 difference is a bookkeeping discrepancy; its effect on localization requires a rerun.
- **New seeds.** The position sampler can hang on a new seed. Both centers must lie within radius five, but their minimum separation is 5.25. Once a distractor is drawn within 0.25 of the origin, every target proposal fails. Define a joint placement distribution with feasible pairs, document any change it makes to the distractor population, and use it for both wrong-material controls and positives.

## Incorporating the December 1 literature brief

**Core:** Its published pilot implements detector and blank checks, the equivalence lock and blind scoring. Its current examples use synthetic data. Nine targeted pilot tests passed in this review. For Core's scheduled offline drift/cluster stress, add an outer loop generating independent calibration and evaluation sessions. Under known-truth matched and deliberately mismatched gain, drift and preparation models, measure how often the nominal 90% equivalence intervals cover the actual mean gap and how often a false equivalence clears the gate. Compare predictive fit on withheld readings with sensitivity, false-A rates and failures. Use a noise-appropriate predictive score for Poisson-plus-read data. The 4D-TEMPO preprint distinguishes matched-model coordinate coverage from measured predictive fit; its numerical position errors cannot be transferred to transmission measurements. [4D-TEMPO](https://arxiv.org/abs/2611.24776) · [Core pilot](https://github.com/khmccall04-dot/mpit-research/tree/cc3ec56410e95c5f3257a764907743fd999b7304/research/timed_transmission)

**Gemini:** Keep the next 2D experiment focused on registration at a verified elapsed time. Include each single band, paired corrected-versus-uncorrected observations, fresh holdouts, null bounds, localization intervals, and one score for prediction on unseen views. Publish correction failures. The common-photon rebinning experiment proposed in the brief can later separate information loss from switching cost; the current sequential acquisition study answers a different question. [Projection-domain decomposition preprint](https://arxiv.org/abs/2610.30440)

Geometry-dependent flats are a worthwhile extension if residuals track detector or stage position; the earlier MPIT study already compared pooling and interpolation on identical frames. Defer an orientation/sector-mask sweep until angular coverage is the decision being made. [Geometry-dependent gain correction](https://doi.org/10.1002/mp.70560) · [Serial electron diffraction study](https://doi.org/10.1002/smtd.71224)

## Reproduce the independent check

Run `python review/replay.py` from the spatial stress study directory with its scientific dependencies installed. The script reproduces the seven submitted conditions, adds the matched linear control and writes individual paired localization outcomes. [Replay code](replay.py) · [Paired results](paired_replay.json) · [Submitted study](../STRESS_TEST.md)
