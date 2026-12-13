"""Check the new analyses from the compact per-example artifacts, independently of their scoring code.

Requires NumPy, pandas and SciPy. The reported uncertainty uses the same units
and confidence levels as the corresponding study. This script does not fit a model.
"""
import argparse
from pathlib import Path
import json
import math

import numpy as np
import pandas as pd
from scipy import stats


def read(p):
    return json.loads(p.read_bytes())


def require(condition, label):
    if not condition:
        raise ValueError(label)


def same(a, b):
    np.testing.assert_allclose(a, b, rtol=0, atol=2e-9)


def interval(values):
    x = np.asarray(values, dtype=float)
    require(len(x) > 1 and np.isfinite(x).all(), "nonfinite contrast")
    m = np.mean(x)
    margin = stats.t.isf(0.025, len(x) - 1) * stats.sem(x)
    return dict(units=len(x), estimate=float(m), lower=float(m - margin), upper=float(m + margin))


def paired(values, stored):
    out = interval(values)
    same([out["estimate"], out["lower"], out["upper"]], [stored[x] for x in ("mean", "lo", "hi")])
    return out


def pie(base, phase):
    scores = pd.read_csv(base / f"results/scores_{phase}.csv", dtype={"unit": str})
    panel = pd.read_csv(base / f"results/prospective_{phase}.csv", dtype={"unit": str})
    stored = read(base / f"evidence/decision_{phase}.json")
    require(not scores.duplicated(["unit", "line"]).any(), "duplicate PIE score")
    grouped = scores.loc[scores.n_donor >= 2].groupby("unit")[["pie", "mean"]].mean()
    panel = panel.set_index("unit")
    require(panel.index.is_unique and set(panel.index) == set(grouped.index), "PIE panel coverage")
    grouped = grouped.loc[panel.index]
    parts = {}
    for axis in ("agreement", "basal"):
        if axis not in stored:
            continue
        level = panel[axis + "5"]
        result = {}
        for col, receipt, tail in [("pie", stored[axis]["gap"], .05 / 8),
                                   ("mean", stored[axis]["secondary"]["mean"], .025)]:
            lo = grouped.loc[level == 1, col].dropna()
            hi = grouped.loc[level == 5, col].dropna()
            gap = float(np.mean(hi) - np.mean(lo))
            err = math.hypot(stats.sem(hi), stats.sem(lo)) * stats.norm.isf(tail)
            same([gap, gap - err, gap + err], [receipt[k] for k in ("estimate", "lower", "upper")])
            result[col] = dict(low_n=len(lo), high_n=len(hi), low=float(lo.mean()), high=float(hi.mean()),
                               estimate=gap, lower=gap - err, upper=gap + err)
        result["eligible"] = int(level.notna().sum())
        result["decision"] = stored[axis]["decision"]
        parts[axis] = result
    return dict(scores=len(scores), units=len(grouped), comparisons=parts)


def ag2(base, phase):
    table = pd.read_csv(base / f"results/{phase}_scores.csv.gz")
    receipt = read(base / f"results/{phase}_metrics.json")
    require(not table.duplicated(["d", "k", "si"]).any(), "duplicate reference")
    require((table.groupby(["d", "k"]).size() == 20).all(), "reference set incomplete")
    # Average references within one donor and target before averaging target types.
    by_donor = []
    for _, one in table.groupby("d"):
        cells = []
        for _, group in one.groupby("k"):
            lev = group.groupby("level").r.mean()
            require(set(lev.index) == set(range(1, 6)), "missing reference quintile")
            cells.append([lev[i] for i in range(1, 6)])
        by_donor.append(np.mean(cells, axis=0))
    levels = np.array(by_donor)
    diff = levels[:, 0] - levels[:, -1]
    check = paired(diff, receipt["primary"])
    require(int(np.sum(diff > 0)) == receipt["positive"] and len(diff) == receipt["donors"], "donor coverage")
    return dict(reference_scores=len(table), targets_by_donor=len(table) // 20,
                levels=levels.mean(axis=0).tolist(), positive=int(np.sum(diff > 0)),
                contrast=check, decision=receipt["decision"])


def balanced(pred, truth):
    """Recalculate balanced accuracy. A predicted tie receives half credit."""
    out = []
    for label in (-1, 1):
        members = truth == label
        require(np.all(members.sum(axis=1) > 0), "empty direction")
        hits = (pred == label) + 0.5 * (pred == 0)
        out.append((hits * members).sum(axis=1) / members.sum(axis=1))
    return np.mean(out, axis=0)


def cell(base, phase):
    receipt = read(base / f"results/{phase}_stats.json")
    signs = np.load(base / f"results/{phase}_direction.npz", allow_pickle=False)
    features = pd.read_csv(base / f"design/{phase}-features.csv.gz")
    stored = pd.read_csv(base / f"results/{phase}_scores.csv.gz", dtype={"case": str})
    truth = signs["truth"]
    ids = list(signs["cases"])
    require(truth.shape == (len(ids), len(features)) and len(set(ids)) == len(ids), "matrix keys")
    require(features.readout.is_unique and set(np.unique(truth)) <= {-1, 0, 1}, "readouts")
    results = {}
    for label, name in [("CellGemma", "model"), ("Archive mean", "archive"), ("Packaged prior", "prior"),
                        ("Rotated", "rotated"), ("Zero", "zero")]:
        if name == "rotated":
            pred = np.roll(signs["model"], 1, axis=0)
        elif name == "zero":
            pred = np.zeros_like(truth)
        else:
            pred = np.broadcast_to(signs[name], truth.shape)
        use = stored[(stored["method"] == label) & (stored.grid == 5)]
        target = use.pivot(index="case", columns="level", values="BA").loc[ids]
        curve = []
        for level in range(1, 6):
            mask = features.eligible.to_numpy() & (features.level5.to_numpy() == level)
            score = balanced(pred[:, mask], truth[:, mask])
            same(score, target[level])
            curve.append(score)
        diff = curve[0] - curve[-1]
        results[label] = dict(levels=np.mean(curve, axis=1).tolist(),
                              contrast=paired(diff, receipt["contrasts"][label]))
    same(results["CellGemma"]["contrast"]["estimate"], receipt["main"]["mean"])
    mask = features.eligible.to_numpy()
    concordance = (signs["model"][:, mask] == signs["prior"][None, mask])
    return dict(signs_equal_to_packaged_prior=int(concordance.sum()), eligible_entries=int(concordance.size),
                prior_concordance=float(concordance.mean()), conditions=len(ids), readouts=int(features.eligible.sum()), comparisons=results,
                decision=receipt["decision"])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("model", choices=["pie", "alphagenome2", "cellgemma"])
    parser.add_argument("audit", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    fun, glob, pattern = {
        "pie": (pie, "scores_*.csv", "scores_"),
        "alphagenome2": (ag2, "?_scores.csv.gz", "_scores"),
        "cellgemma": (cell, "?_scores.csv.gz", "_scores")}[args.model]
    phases = [p.name.split(".")[0].replace(pattern, "") for p in sorted((args.audit / "results").glob(glob))]
    require(phases and len(set(phases)) == len(phases), "missing or duplicate stage")
    result = {phase: fun(args.audit, phase) for phase in phases}
    args.output.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    print(args.model, "verified", sorted(result))
