import hashlib
import json
import os
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
from scipy.stats import rankdata

ROOT = Path(__file__).resolve().parents[1]
SOURCE = Path(os.environ.get("AUDIT_SOURCE", ROOT.parent / ".local" / "source"))
WORK = Path(os.environ.get("AUDIT_WORK", ROOT.parent / ".local" / "work"))
DATA = ROOT / "data"
PROV = ROOT / "provenance"
RESULT = ROOT / "results"
for path in [WORK, DATA, PROV, RESULT]:
    path.mkdir(parents=True, exist_ok=True)
STUDIES = {"A": ("k562", 12142), "B": ("vcc", 52343)}
AXES = ["R", "H", "V", "K", "E"]
NAMES = dict(R="Matched reference recurrence", H="H1 training recurrence",
             V="H1 source expression", K="Training neighborhood similarity",
             E="Basal target visibility")


def digest(v):
    return hashlib.sha256(str(v).encode()).hexdigest()


def filehash(path):
    with open(path, "rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def record(path, info):
    Path(path).write_text(json.dumps(info, indent=2, allow_nan=False, sort_keys=True) + "\n")


def cond_key(symbol):
    return digest("cg-retro-condition-v1/" + symbol)[:16]


def readout_key(symbol):
    return digest("cg-retro-readout-v1/" + symbol)[:16]


def masks(ids):
    return np.array([int(digest("cg-retro-control-v1/" + str(s))[:8], 16) % 5 for s in ids])


def arc_split(split):
    return pd.read_csv(SOURCE / f"pert_counts_{split}.csv").target_gene.str.upper().to_list()


def column(group, name):
    v = group[name]
    if isinstance(v, h5py.Group):
        cat = v["categories"].asstr()[:]
        codes = v["codes"][:]
        return np.where(codes < 0, "", cat[np.maximum(codes, 0)])
    if v.dtype.kind in "SUO":
        return v.asstr()[:]
    if "__categories" in group and name in group["__categories"]:
        return group["__categories"][name].asstr()[:][v[:]]
    return v[:]


def normalized(row, depth):
    x = np.asarray(row, dtype=np.float64)
    sums = x.sum(-1, keepdims=True)
    if (sums <= 0).any():
        raise ValueError("Empty count profile")
    return np.log1p(depth * x / sums)


def levels(values, n, resolution):
    x = np.array(values, dtype=float)
    good = np.isfinite(x)
    q = np.zeros(len(x), dtype=int)
    rounded = np.round(x[good] / resolution) * resolution
    p = (rankdata(rounded, method="average") - .5) / len(rounded)
    q[good] = np.minimum(n, np.floor(n*p).astype(int) + 1)
    return q


def rank01(x):
    return (rankdata(x, method="average") - .5) / len(x)
