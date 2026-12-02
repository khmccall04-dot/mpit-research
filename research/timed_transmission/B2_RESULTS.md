# B2 recalibration decision

**Use a preparation-aware cutoff with the existing classifier directions for the next timed pilot.** The zero-drift synthetic comparison selected threshold-only recalibration in all ten calibration replicates for both bookend estimators, every matched model, and every prespecified independent-to-other-model transfer. Both single-band controls stayed below the full decision gate. The study supports retaining the band pair at this stage. [Public preregistration](https://github.com/khmccall04-dot/mpit-research/commit/24738ef57a0f38ecf5d6668b98716d381f590883) · [Independent protocol and audit](MPIT_B2_audit_and_followup_0965766.md)

## Locked results

Readings, specimen order, and the 12.8-second arm budget are shared across the frozen rule (F), threshold-only recalibration (T), and full refitting (R). The two estimation policies use the same detector readings with 0.5 s and 1.5 s bookends. The nominal recipes are fixed. High-SD fit sessions and independent high-SD cutoff sessions are disjoint from both evaluation cohorts. The decision uses the lower 95% Wilson bound on detecting both A preparations and the upper 95% bound on any adverse preparation per control, with cutoffs of 80% and 5% respectively. Rates and intervals below use the primary interpolated estimator unless specified.

| High-SD independent model, calibration replicate 0 | Cohort 1240301 | Cohort 1240302 |
| --- | ---: | ---: |
| F, individual B2 false calls | 432/1,536 (28.13%) | 474/1,536 (30.86%) |
| F, upper 95% B2 adverse-session bound | 40.32% | 44.79% |
| T or R, individual B2 false calls | 12/1,536 (0.78%) | 9/1,536 (0.59%) |
| T or R, upper 95% B2 adverse-session bound | 2.38% | 1.87% |
| T or R, lower 95% A all-detected bound | 99.50% | 99.50% |
| Paired T minus F B2 adverse-session rate, percentage points | −35.55 [−38.93, −32.03] | −40.36 [−43.75, −36.85] |

T passed all gates in 320/320 matched evaluations across estimators, seeds, SDs, and replicates. At high SD, independent-calibrated T passed all 120 transfer evaluations spanning both estimators, both held-out cohorts, ten calibration replicates, and three recipient models. Across them its B2 upper bound was **1.51–4.76%**. Independently calibrated R passed 117/120 transfers. Its three failures were B2, all in the positive-correlation additive models. R fit within a known correlated or shared-thickness model often further improved B2, so the covariance structure matters when choosing fitted directions. All low-SD split runs passed. Neither single-band arm qualified, and the two-band T advantage over both singles had a positive paired lower bound throughout the study. There were zero invalid readings and zero stopped blank QC batches. The repeated calibration fits share the same two evaluation cohorts. Counts such as 120/120 describe consistency across the locked grid.

## Assumption that can change the recommendation

The locked error models center the preparation distributions on the same nominal specimens after calibration. As a separate **exploratory synthetic transfer** after the locked analysis, hold the fitted rules fixed and use fresh seeds 1270801 and 1270802. Scale both B2 bands down together by the specified percent while leaving all other specimens at their previous means. This models a B2-specific mean decline after calibration. The [transfer table](b2_results/exploratory-shift.csv) also exercises larger variance at zero mean shift. An external preparation evidence handoff was held aside from the preregistered comparison.

At the original high SD 0.015, independently calibrated T passed the primary gate at 2% modeled decline, with a B2 upper bound of 3.99–4.91%. At a 4% decline its B2 upper bound rose to 10.21–12.21%, and the independently calibrated full refit also failed. R calibrated within the shared-thickness model passed at that shift. At zero shift and an illustrative SD of 0.0224 before scaling, independent T also failed B2 (8.48–9.64% upper bound). These outcomes identify **representative B2 means and tails between calibration and evaluation** as a key assumption. A future measured transfer study should establish whether the B2 errors follow a shared scale and whether the mean moves along the critical boundary. This determines when matching the covariance during refitting merits consideration.

## Reproduce and inspect

Run from the repository root with the usual pilot dependencies. Use new output directories or change the names on replay.

```sh
python -B -m research.timed_transmission generate --scenario passing --out runs/b2-passing
python -B -m research.timed_transmission lock --input runs/b2-passing/calibration --out runs/b2-passing/lock.json
python -B -m research.timed_transmission.b2_recalibration --calibration runs/b2-passing/calibration --lock runs/b2-passing/lock.json --out runs/b2-locked
python -B -m research.timed_transmission.b2_shift_transfer --calibration runs/b2-passing/calibration --lock runs/b2-passing/lock.json --b2-lock runs/b2-locked/frozen-rules.json --out runs/b2-shift-transfer
```

The [complete archive](b2_results/locked-run.zip) stores every rule and threshold, per-class Wilson counts, paired contrasts, diagnostic held-out threshold frontiers, and all per-session events. In the locked folder, `events.npz` has array `events` with shape `(3960, 2, 768)`. Its row order matches `events-index.csv`. Channel 0 contains A-call masks and channel 1 contains invalid-read masks. Each session byte packs two preparation bits per class in A, B1, B2, blank order, high bit first. The [categorical decision table](b2_results/decisions.csv) lists all calibrations. The archived rule documents include input hashes, including the generated passing lock whose creation time changes on a fresh replay.
