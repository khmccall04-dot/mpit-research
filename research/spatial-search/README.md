# Unknown-location phantom search

[Read the main-project findings, phantom design and workspace assignments](DECISION.md).

## Frozen design

The task is to find one material-A inclusion at an unknown position in one low-light scan. Success requires a peak above the whole-image threshold and a center error of at most two detector pitches. The decision is automatic. Human observer performance would require a separate experiment.

Run three schedules at 60 modeled time units each, including two bookend flats, all readouts, blank changes, band switches and angle moves. Use 60 uniform parallel views, 24 detector bins, the v0.1.8 separated two-material coefficient matrix, 500 open electrons per unit, patterned drift bound 0.08, three-electron read noise, a 10,000-electron cap, and pooled reference estimation. Compare band 1, band 2 and a 50/50 split. Each band integrates all bins simultaneously. Scanning photodiodes would need a separate time ledger. Give the native clipped ramp FBP and native nonnegative FISTA identical readings within an arm. Use the existing 40 iterations and low-light penalty 0.04.

Use continuous disks with five sub-rays per detector bin and uniform weakly attenuating background. The circular search region has radius seven pitches. Blanks have no insert. Wrong-material controls contain a four-pitch material-B insert at 0.75 relative density. All positive specimens also contain this distractor. Their material-A inclusions span diameters of 2, 4 and 6 pitches at added relative densities of 0.25, 0.50 and 1.00. Centers are off-grid and separated by at least 5.25 pitches. Ground truth is used only for scoring. Holding A as the target makes B-only controls a direct test of material confusion. It leaves the reciprocal task open.

For each method and acquisition arm, smooth the recovered A map at one-pitch Gaussian sigma, search its entire defined field, and record the highest value and its location. Set one threshold to the larger of the blank and wrong-material calibration thresholds, each the order statistic at ceil(0.99 × (192 + 1)), with one-based indexing. Strictly exceed the threshold for a call. Freeze it across all diameters and contrasts. Both null classes have 192 independent calibration and 192 independent holdout specimens apiece. Each positive cell has 72 holdout specimens. Arms and solvers share specimen geometry. Each arm has independent counting noise. Positive cells reuse locations and phases across levels. Score invalid reconstructions as false alarms on nulls and misses on positives. Any invalid calibration record invalidates its method/arm threshold.

Report false alarms separately on each held-out control group, detection alone, and detection with correct localization. Use pointwise 95% Wilson intervals. A cell meets the exploratory decision rule only if the upper confidence limit is at most 5% on both nulls and the lower confidence limit is at least 80% on correctly localized positives. These intervals describe simulation sampling uncertainty and do not correct for comparisons across the grid. Keep individual records for paired method comparisons. The first phantom should probe a passing size and a failing or borderline size, if present.

## Reproduce

The accompanying archive holds the seven unmodified native source files used in this experiment. Their hashes appear in the design record. In an environment with NumPy, SciPy, scikit-image and Matplotlib, run from this directory:

```sh
python -m zipfile -e native-v018.zip native-replay
python spatial_search.py --core native-replay --out replay --workers 6
python score_search.py --results replay
```

To rescore the archived trials directly, run `python score_search.py --results results`. The generator records native source hashes, dependency versions, acquisition timetables and noise seeds in the design record. Intermediate reconstruction maps can be regenerated from the specimen IDs.
