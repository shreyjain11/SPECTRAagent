"""Compare a fresh replay directory against its published December 9 input package.

Run with the numerical requirements of the audit under comparison. The program
only reads the two packages. It emits aggregate differences, including negative
results and any missing or duplicated keys. It never lists individual cases.
"""
from __future__ import annotations

import argparse
import gzip
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd


def digest(path):
    with path.open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def payload_digest(path):
    if path.suffix != ".gz":
        return digest(path)
    with gzip.open(path, "rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def table(old, new, filename, keys):
    paths = (old / filename, new / filename)
    frames = [pd.read_csv(f, sep="\t" if ".tsv" in filename else ",") for f in paths]
    a, b = frames
    if set(a.columns) != set(b.columns):
        raise ValueError(f"Different columns in {filename}")
    result = dict(original_rows=len(a), replay_rows=len(b),
                  original_sha256=digest(paths[0]), replay_sha256=digest(paths[1]),
                  equal_decompressed_bytes=payload_digest(paths[0]) == payload_digest(paths[1]))
    if len(a) == 0 or len(b) == 0:
        raise ValueError(f"Empty table in {filename}")
    key = keys.split()
    a, b = (df.set_index(key).sort_index() for df in frames)
    if not a.index.is_unique or not b.index.is_unique:
        raise ValueError(f"Duplicated keys in {filename}")
    if not a.index.equals(b.index):
        raise ValueError(f"Panel or key mismatch in {filename}")
    result["keys"] = key
    changes, numeric = {}, {}
    for col in a.columns:
        x, y = a[col], b[col]
        same = x.eq(y).fillna(False) | (x.isna() & y.isna())
        if not same.all():
            changes[col] = int((~same).sum())
        if pd.api.types.is_numeric_dtype(x.dtype) and pd.api.types.is_numeric_dtype(y.dtype):
            if not x.isna().equals(y.isna()):
                raise ValueError(f"Different missingness in {filename}, {col}")
            vals = (x.astype(float) - y.astype(float)).abs().dropna()
            numeric[col] = float(vals.max()) if len(vals) else None
    result["changed_cells_by_column"] = changes
    result["max_absolute_numeric_error"] = numeric
    return result


def selected(slug, base):
    def load(filename):
        return json.loads((base / "results" / filename).read_bytes())
    summary = {}
    for s in ("A", "B"):
        if slug == "pie":
            r = load("summary.json")["studies"][s]
            summary[s] = dict(profiles=r["profiles"], selected_views=r["selected_views"])
        if slug == "cellgemma":
            r = load(f"{s}-S2-decision.json")
            summary[s] = {k: r[k] for k in ("difference", "interval", "status", "baseline_endpoint_gaps")}
        if slug == "alphagenome2":
            r = load(f"expression_{s}.json")
            summary[s] = {k: r[k] for k in ("supported", "contrast", "lower", "upper", "targets",
                                          "genes", "blocks", "donors", "pairs", "criteria")}
    if slug == "cellgemma":
        r = load("A-publisher-length.json")
        summary["length"] = {k: r[k] for k in ("budget_or_baseline_means", "conditions", "end_markers")}
    if slug == "alphagenome2":
        summary["variant"] = load("variant_summary.json")
    return summary


def compare(slug, old, new):
    tests = {}
    for s in ("A", "B"):
        if slug == "pie":
            tests[f"results/profiles_{s}.csv.gz"] = "profile"
            tests[f"results/coordinate_check_{s}.csv.gz"] = "profile coordinate"
            tests[f"results/curves_{s}.csv"] = "study axis view metric levels level"
        if slug == "alphagenome2":
            tests[f"results/expression_{s}_pair_scores.tsv.gz"] = "panel donor target source"
            tests[f"results/expression_{s}_deletions.tsv"] = "panel unit omitted"
            tests["results/variant_pair_scores.tsv.gz"] = "unit"
        if slug == "cellgemma":
            for cap in ([256, 1024, 8192] if s == "A" else [256, 1024]):
                tests[f"data/{s}-prediction-receipts-{cap}.tsv"] = "key"
            tests[f"data/{s}-condition-scores.tsv.gz"] = "study condition_key method metric"
            tests[f"data/{s}-S-scores.tsv.gz"] = "study n_levels level_rule level method analysis unit_key"
            tests[f"data/{s}-S-curves.tsv"] = "study n_levels level_rule level method analysis"
    details = {f: table(old, new, f, k) for f, k in tests.items()}
    original, replay = (selected(slug, base) for base in (old, new))
    return dict(model=slug, original=original, replay=replay, tables=details,
                selected_summaries_equal=original == replay,
                all_table_values_equal=all(not t["changed_cells_by_column"] for t in details.values()))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("slug", choices=["pie", "cellgemma", "alphagenome2"])
    parser.add_argument("original", type=Path)
    parser.add_argument("trial", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    report = compare(args.slug, args.original, args.trial)
    args.output.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")
    print(args.slug, len(report["tables"]), "tables compared. Summary equality",
          report["selected_summaries_equal"], "table equality", report["all_table_values_equal"])
