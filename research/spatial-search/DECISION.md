# Main MPIT decision brief — finding the correct material at an unknown location

**Decision for Core.** Keep band 1 alone as a first-class baseline. For the next physical phantom, make the hard comparison a four-pitch target at half the calibrated reference density, with a separate wrong-material insert. Six pitches at half density and four pitches at full density are useful positive controls. Add a two-pitch, half-density insert to expose the failure region. First measure detector pitch in the specimen plane. The simulation gives relative sizes, so a builder should convert to millimetres only after that measurement.

## What the simulation changed

This is a main MPIT v0.1.8 reconstruction experiment. It extends the previous known-path study to a search across an image. The target was material A. Every positive specimen also contained material B elsewhere. A correct result had to clear a threshold set on whole control images and put the strongest peak within two detector pitches of A. Each acquisition arm had 60 modeled time units. The two reconstruction methods saw identical readings within each arm.

| Acquisition and reconstruction | Four pitches, half density | Six pitches, half density | Four pitches, full density | False alarms, blank / wrong material |
| --- | ---: | ---: | ---: | ---: |
| Band 1, native FBP | 28/72 | 66/72 | 72/72 | 0/192 · 2/192 |
| Band 1, native nonnegative FISTA | 29/72 | 66/72 | 72/72 | 0/192 · 2/192 |
| Band 2, either solver | 0/72 | 0/72 | 0/72 | 0/192 · 1/192 per solver |
| 50/50, native FBP | 26/72 | 55/72 | 72/72 | 2/192 · 1/192 |
| 50/50, native nonnegative FISTA | 47/72 | 70/72 | 72/72 | 1/192 · 5/192 |

At four pitches and half density the split iterative solver found 21 targets missed by split FBP, with zero reversals. Its 47/72 success rate has a 95% Wilson interval of 53.8–75.2%. Its wrong-material false-alarm rate was 2.6%, with a 95% interval of 1.1–6.0%. That upper limit exceeds the predeclared 5% ceiling. At six pitches and half density, band-1 FBP met both control criteria and its localization lower bound was 83.0%. At two pitches and half density the best observed result across all six combinations was 3/72. Peak position is an algorithmic outcome and cannot establish a physical resolution limit.

The previous known-path experiment asked whether a change could be measured at a predetermined point across paired scans. This experiment asked whether one target could be correctly identified and located from a single scan containing a distractor. The targets, specimen population and decisions differ. Both experiments belong in the project record.

![Correct localization by scan allocation, solver, diameter and contrast](results/diameter_contrast.png)

## Where the innovation could be

| Prior work already demonstrated | What MPIT could contribute and what would establish it |
| --- | --- |
| A modular educational optical CT platform already supplies measured projections, build documentation and reconstruction examples. [Published platform](https://pmc.ncbi.nlm.nih.gov/articles/PMC13722072/) · [Authors’ archive](https://zenodo.org/records/23484086) | A blinded, independently characterized two-material reference set with blank, wrong-material and threshold cases, raw timestamps, exposures and control readings. Another group should be able to score an unfamiliar solver on the same raw acquisitions. |
| Richard and Siewerdsen tested energy allocation and decomposition methods with phantom targets and human observers in dual-energy X-ray imaging. Swensson formalized joint detection and localization. [Dual-energy study](https://doi.org/10.1118/1.2988161) · [Localization study](https://pubmed.ncbi.nlm.nih.gov/8946368/) | Predict **before acquisition** which allocation improves correctly localized detections at a stated false-alarm ceiling when switching and calibration consume scan time. The main test is whether the predicted ranking survives a new acquisition session and a different instrument. |
| Optical researchers have already measured position and composition in two-colorant phantoms using multispectral time-resolved diffuse tomography, with different light transport and collection geometry. [Chromophore decomposition study](https://pmc.ncbi.nlm.nih.gov/articles/PMC5654816/) | Test the decision rule in inexpensive straight-through transmission on weakly scattering specimens. Publish the measured boundary where an extra band ceases to pay, including negative cases and crossover uncertainty. |
| Open-source optical projection tomography and RGB brightfield projection acquisition exist. [OPTImAL](https://pmc.ncbi.nlm.nih.gov/articles/PMC11448604/) · [zOPT](https://pmc.ncbi.nlm.nih.gov/articles/PMC7449731/) | A portable teaching exercise can expose the same central question. Students choose one acquisition using a fixed budget, file their prediction and score it on a concealed specimen. Evaluate learning separately before claiming an educational effect. |

This targeted search establishes substantial prior art. Priority for the exact end-to-end protocol remains open. Today MPIT has a reproducible computational result and replays of existing measurements. A validated physical prediction, independent replication, and a demonstrated teaching outcome are separate milestones. A hardware invention claim would require its own evidence.

## Fastest path to reusable science

1. **Use a cheap falsification before another large sweep.** Keep the known-location comparison with Core. Use existing compatible measurements first. If a timed two-band blank and material coupon series are available, estimate band throughput, variability across sessions and cross-talk. If throughput or spectral separation collapses, a simple transmission comparison can settle the question before any rotating scan.
2. **Charge the instrument for what it does.** Our screen assumes all 24 detector bins are acquired together. A traversing photodiode has dwell and motion costs at each lateral position. Use hardware timestamps for the actual reader. Calibrate pitch, blur, band registration, material coefficients and dark/flat drift. Determine a realizable concentration or thickness for each target density with a separate measurement. A cuvette with a known path length could test separability before locating an insert.
3. **Use one blinded phantom family.** Acquire blanks, B-only controls and A-plus-B trials with randomized positions. Add the reciprocal B-target/A-distractor on a later test to challenge the current directional result. Separate calibration and evaluation by physical specimen preparation and session. Repeated views of one insert share its geometry, so count independent specimens or sessions when estimating generalization. A first small pilot checks feasibility. Size any confirmatory study for the false-alarm bound and anticipated between-session variability.
4. **Make a result others can use even if the split loses.** Release a measured challenge dataset, the locked scoring script, a plain baseline and a worked example predicting the winning acquisition. A second lab or instrument should predict and run a withheld condition before using its answer for tuning. Share a small replay-only activity that lets a class participate with existing computers. Add hardware or another solver when evidence identifies the problem it would solve.

## How the three workspaces fit

| Owner | Deliverable this round | Handoff |
| --- | --- | --- |
| Personal Core | Native v0.1.8+ implementation, blinded known-location comparison, and a measured-data intake that distinguishes simultaneous and traversing detectors. Own production integration, release and research decisions. | Pin the source revision, acquisition type, timing fields, and the specific decision that requires evidence. |
| Gemini | Find and actually inspect existing measured two-material transmission data. Prioritize spectra, angles, dark/open frames, timing and independently prepared material truth. Run a measured benchmark if supported. | Supply source and license, native file and field inventory, runnable conversion, checksums, what was measured, and a table of which MPIT claims the data can answer. A one-band scan can test geometry; missing channels or truth limit material claims. |
| This review workspace | Independent forward simulation, blind unknown-location scoring, prior-art challenge and cross-workspace reconciliation. | Publish replayable research to a separate branch. Record predictions before Core opens the withheld measurements, then report their agreement or failure on the same decision metric. |

For each round, use one repository link pinned to a commit and a one-sentence decision. Core can record accepted, tested and deferred items in its existing research log. Keep raw measured data in their appropriate licensed archive with file hashes and store the small replay and outcome tables in Git. Check private-repository access from each receiving account once. This workspace confirmed authenticated repository access and an anonymous HTTP 404. Gemini's permissions require a check from Gemini. A link plus a pasted compact table is sufficient for a workspace that can discuss the result but cannot open the private repository.

## Boundaries and evidence

Only one low-light setting, one well-separated coefficient matrix, one target material and a uniform circular background were tested. Positions are subpixel within a central search field and the inserts do not overlap. Realistic textured backgrounds, spectral uncertainty, misregistration, scatter, blur, different dark offsets and a scanning point detector could change the ranking. Finite detector aperture is approximated by averaging five line integrals before exponentiation. Single-band reconstruction cannot identify two arbitrary materials independently; its performance here relies on the specific target and distractor distributions. Intervals are pointwise and do not cover variation between labs.

[Locked design and replay](README.md) · [Trial-level evidence](results/trials.csv.gz) · [Null controls](results/nulls.csv) · [All 54 positive conditions](results/power.csv) · [Paired method outcomes](results/paired.csv)
