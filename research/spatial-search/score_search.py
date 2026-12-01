"""Score the frozen whole-image search and render a diameter–contrast figure."""
import argparse
import csv
import gzip
from collections import defaultdict
from pathlib import Path
import math

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

def read(path):
    archive = path.with_suffix(path.suffix+".gz")
    opener = path.open(newline="") if path.exists() else gzip.open(archive, "rt", newline="")
    with opener as stream:
        return list(csv.DictReader(stream))

def write(path, records):
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(records[0]))
        writer.writeheader()
        writer.writerows(records)

def wilson(hits, n):
    z = 1.959963984540054
    p = hits/n
    divisor = 1+z*z/n
    half = z*math.sqrt(p*(1-p)/n + z*z/(4*n*n))/divisor
    center = (p + z*z/(2*n))/divisor
    return max(0., center-half), min(1., center+half)

def score(results):
    groups = defaultdict(list)
    rows = read(results/"trials.csv")
    for row in rows:
        key = tuple(row[name] for name in ("arm", "method", "stage", "kind", "diameter", "contrast"))
        groups[key].append(row)
    if len(rows) != (4*192 + 9*72)*6 or len(groups) != 13*6:
        raise ValueError("Unexpected set of trial conditions")
    nulls, positives, pair_stats = [], [], []
    hits_by_cell = {}
    for arm in ("A", "B", "split"):
        for method in ("fbp", "nn_fista"):
            def get(stage, kind, d=0, c=0.):
                group = groups[arm, method, stage, kind, str(d), str(c)]
                n_expected = 72 if kind=="target" else 192
                if sorted(int(r["trial"]) for r in group) != list(range(n_expected)):
                    raise ValueError("Trial ID missing or duplicated")
                return sorted(group, key=lambda r:int(r["trial"]))
            threshold = -np.inf
            for kind in ("blank", "wrong"):
                cal = get("cal", kind)
                if any(r["error"] for r in cal):
                    raise ValueError("Failed calibration reconstruction")
                threshold = max(threshold, sorted(float(r["score"]) for r in cal)[math.ceil(.99*(len(cal)+1))-1])
            control_pass = True
            for kind in ("blank", "wrong"):
                group = get("holdout", kind)
                n = len(group)
                count = sum(bool(r["error"]) or float(r["score"]) > threshold for r in group)
                lo, hi = wilson(count, n)
                control_pass &= hi <= .05
                nulls.append(dict(arm=arm, method=method, kind=kind, threshold=threshold,
                                  false_alarms=count, n=n, rate=count/n, lo95=lo, hi95=hi))
            for d in (2, 4, 6):
                for c in (.25, .5, 1.):
                    group = get("holdout", "target", d, c)
                    calls = [not r["error"] and float(r["score"])>threshold for r in group]
                    success = np.array([call and math.hypot(float(r["peak_x"])-float(r["true_x"]),
                                                          float(r["peak_y"])-float(r["true_y"]))<=2.
                                        for r, call in zip(group, calls)])
                    hits_by_cell[arm, method, d, c] = success
                    n = len(group)
                    hits = int(success.sum())
                    lo, hi = wilson(hits, n)
                    positives.append(dict(arm=arm, method=method, diameter=d, contrast=c,
                                          n=n, detected=sum(calls), localized=hits, localized_rate=hits/n,
                                          lo95=lo, hi95=hi, nulls_pass=control_pass, passes=control_pass and lo>=.8))
    # Preserve discordant counts. Counts refer to paired specimens, not independent groups.
    for arm in ("A", "B", "split"):
        for d in (2, 4, 6):
            for c in (.25, .5, 1.):
                fbp = hits_by_cell[arm, "fbp", d, c]
                fista = hits_by_cell[arm, "nn_fista", d, c]
                pair_stats.append(dict(arm=arm, diameter=d, contrast=c, both=int(sum(fbp & fista)),
                                       only_fbp=int(sum(fbp & ~fista)), only_fista=int(sum(~fbp & fista)),
                                       neither=int(sum(~fbp & ~fista))))
    write(results/"nulls.csv", nulls)
    write(results/"power.csv", positives)
    write(results/"paired.csv", pair_stats)
    return positives

def plot(rows, path):
    fig, ax = plt.subplots(2, 3, figsize=(9, 6.3), sharex=True, sharey=True)
    for y, method in enumerate(("fbp", "nn_fista")):
        for x, arm in enumerate(("A", "B", "split")):
            selected = [r for r in rows if r["arm"]==arm and r["method"]==method]
            array = np.array([r["localized_rate"] for r in selected]).reshape(3, 3)
            im = ax[y,x].imshow(array.T, vmin=0, vmax=1, cmap="Blues", origin="lower")
            for i, r in enumerate(selected):
                val = r["localized_rate"]
                ax[y,x].text(i//3, i%3, f"{val:.0%}"+("*" if r["passes"] else ""),
                             ha="center", va="center", color="white" if val>.55 else "#132b42")
            ax[y,x].set_xticks(range(3), ["2", "4", "6"])
            ax[y,x].set_yticks(range(3), ["0.25", "0.50", "1.00"])
            if not x:
                ax[y,x].set_ylabel(("FBP" if y==0 else "NN-FISTA")+"\nAdded target density")
            if y==0:
                ax[y,x].set_title({"A":"Band 1 only","B":"Band 2 only","split":"50/50 split"}[arm])
            if y==1:
                ax[y,x].set_xlabel("Diameter (pitches)")
    fig.subplots_adjust(top=.84, bottom=.19, left=.12, right=.94, wspace=.22, hspace=.19)
    fig.suptitle("Finding the correct material at an unknown position", y=.966, fontsize=16)
    fig.text(.5,.902,"Low-light simulation  |  72 held-out specimens per cell  |  equal scan time", ha="center")
    fig.text(.08,.066,"* Both false-alarm upper bounds ≤5% and localization lower bound ≥80%.", fontsize=9)
    fig.text(.08,.034,"A hit requires the strongest peak to be within two detector pitches of the target.", fontsize=9)
    fig.savefig(path, dpi=160, facecolor="white")
    plt.close(fig)

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--results", required=True, type=Path)
    args = parser.parse_args()
    plot(score(args.results), args.results/"diameter_contrast.png")
