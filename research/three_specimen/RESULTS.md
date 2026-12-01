# Issue #1 decision and held-out results

Core tested the frozen three-specimen direct-transmission design on the integrated [MPIT v0.1.8 source](https://github.com/khmccall04-dot/mpit-research/commit/3c632681b8be5d58256e2d1754bc4b0e31c21ea0). The calibration values and scoring rules had been saved locally before generating the held-out stream. The [public calibration revision](https://github.com/khmccall04-dot/mpit-research/commit/c7ff068483a6f47126a44b529c0625881ba61124) contains the same source tree and calibration values with Git-normalized line endings. The raw archive preserves the exact bytes used by the audit. The results are synthetic, with three illustrative line attenuation profiles and a blank.

**Decision.** Advance the equal-time two-band split to a direct, blinded coupon pilot if the instrument can reach the necessary signal and stability. The split is the only policy that clears the screen in any tested condition. At low modeled signal none clears it. Collect direct measurements before deciding whether an extra band is worth the time in a rotating phantom.

## Equal-time comparison

Counts below use 1,024 independent simulated specimens per class and arm. All rows use the same prespecified elapsed-time and false-call rule. The two B columns name the band that confuses each control with A. The A interval is pointwise Wilson 95%. A pass requires the lower A bound to reach 80% and all three adverse control upper bounds to stay at or below 5%.

| Setting | Policy | Correct A | A interval | False A, B matches band 1 | False A, B matches band 2 | False A, blank | Failed readings, all classes | Pass |
| --- | --- | ---: | --- | ---: | ---: | ---: | ---: | --- |
| 500, stable | Best single band, band 2 | 12 | 0.67–2.04% | 1 | 11 | 5 | 0 | No |
| 500, stable | 50/50 split | 12 | 0.67–2.04% | 1 | 3 | 1 | 0 | No |
| 8,000, stable | 50/50 split | 482 | 44.03–50.13% | 0 | 12 | 1 | 0 | No |
| 20,000, stable | Band 1 | 7 | 0.33–1.40% | 7 | 0 | 0 | 0 | No |
| 20,000, stable | Band 2 | 10 | 0.53–1.79% | 0 | 7 | 2 | 0 | No |
| 20,000, stable | 50/50 split | 921 | 87.95–91.64% | 0 | 9 | 3 | 0 | Yes |
| 20,000, drifting | 50/50 split | 698 | 65.25–70.95% | 0 | 9 | 2 | 0 | No |
| 40,000, stable | 50/50 split | 1,020 | 99.00–99.85% | 0 | 4 | 0 | 0 | Yes |
| 40,000, drifting | 50/50 split | 903 | 86.06–90.02% | 0 | 4 | 1 | 0 | Yes |

Signal rates are simulated open-beam electrons per modeled time unit per band. `Drifting` uses a 0.008 log-gain bound with band-specific random phases. The strongest single-band comparator at the first passing stable setting is band 2 with 10 correct A calls. In the split arm at that setting, control upper bounds are 0.37%, 1.66%, and 0.86%, respectively. Identical single-band population distributions for A and the matching B are built into the illustrative samples. The observed single-band weakness follows that task design. At 40,000 the split also passes the separate quarter-throughput, 5% preparation CV, and long-switch sensitivities. The tests do not locate a continuous physical crossover.

The time ledger counts only normalized model units. At 40,000 with the 12-unit switch the split has 35.20 units of specimen integration, 8.80 of flat integration, 3.80 of readout and 0.20 of handling. Each total is 60. The two single-band arms each have 44.144 units of specimen integration in that setting. The artifact contains all matched single-band and split plans, not only the rows above.

## Verification and next measurement

The independent replay checks 107,520 calibration records and 122,880 held-out trials, recomputes the locked control cutoffs, and recovers the classification and uncertainty tables using independently normalized raw exposure rates. There were zero failed readings or unavailable fits across the evaluated simulation. Test coverage includes exact matched line attenuations, plan time, per-read ceilings, blinded score logic, and conservative treatment of failed controls.

The smallest instrument measurement is a timed set of dark, open reference, and direct attenuation reads on separate preparations of A and both B amounts at the actual bands. Check both matched gaps against across-session repeatability and measure the open counts and elapsed time with the specimen and reference reads included. Keep both single-band runs. Freeze the thresholds and ask the independent workspace to record its expected ranking before decoding new specimens. A rotating scan is justified only after the direct physical comparison clears the controls under its measured budget.

[Class-by-class counts and intervals](results/metrics.csv) · [Calibration and timing lock](results/calibration_lock.json) · [Held-out machine-readable results](results/heldout.json) · [Audit hashes and counts](results/audit.json)
