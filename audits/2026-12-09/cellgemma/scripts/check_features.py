"""Rebuild the five original feature columns from their declared source records."""
import json
from collections import Counter

import numpy as np
import pandas as pd
from scipy.stats import rankdata

from common import DATA, PROV, SOURCE, WORK, arc_split, cond_key, levels, readout_key, record


def calibration_features(reference):
    keys = reference["keys"].tolist()
    selected = [i for i, k in enumerate(keys) if not k.startswith("@")]
    basal = reference["expression"][keys.index("@reference_control")]
    shifts = reference["expression"][selected] - basal
    directional = np.abs(((shifts >= .03).sum(0) - (shifts <= -.03).sum(0)) / len(shifts))
    basal_rank = (rankdata(basal) - .5) / len(basal)
    return directional, basal_rank


def align(values, source_names, requested_names):
    counts = Counter(source_names)
    by_name = dict(zip(source_names, values))
    return np.array([by_name[k] if counts[k] == 1 else np.nan for k in requested_names])


def verify():
    common = np.load(WORK / "B-reference.npz")
    train = set(arc_split("Training"))
    assert {k for k in common["keys"] if not k.startswith("@")} == train
    h, v = calibration_features(common)
    graph = json.loads((SOURCE / "kg.json").read_text())

    def neighborhood(symbol):
        entries = [line.split() for line in graph.get(symbol, "").splitlines()[1:]]
        return {entry[2] for entry in entries if len(entry) == 3 and entry[1] == "functional"}

    training_graph = [neighborhood(t) for t in sorted(train)]
    evidence = {}
    for study in ("A", "B"):
        panel = np.load(WORK / f"{study}-panel.npz")
        ref = np.load(WORK / f"{study}-reference.npz")
        inp = np.load(WORK / f"{study}-inputs.npz")
        genes = panel["genes"].tolist()
        targets = panel["targets"].tolist()
        r, _ = calibration_features(ref)
        basal = inp["expression"][inp["keys"].tolist().index("@input_control")]
        visibility = (rankdata(basal) - .5) / len(basal)
        nearest = []
        for t in targets:
            group = neighborhood(t)
            nearest.append(max(len(group & a) / max(1, len(group | a)) for a in training_graph))
        columns = {"R": align(r, ref["genes"], genes), "H": align(h, common["genes"], genes),
                   "V": align(v, common["genes"], genes), "K": np.array(nearest),
                   "E": align(visibility, inp["genes"], targets)}
        table = pd.read_csv(DATA / f"{study}-prospective.tsv.gz", sep="\t")
        details = {}
        resolution = {"R": .01, "H": .01, "V": .001, "K": .005, "E": .001}
        for axis, values in columns.items():
            rows = table[table.axis == axis]
            keys = list(map(cond_key, targets)) if axis in ("K", "E") else list(map(readout_key, genes))
            assert rows.unit_key.tolist() == keys
            np.testing.assert_allclose(values, panel[axis], atol=1e-12, rtol=1e-12, equal_nan=True)
            np.testing.assert_allclose(values, rows.similarity, atol=1e-8, rtol=1e-8, equal_nan=True)
            np.testing.assert_array_equal(levels(values, 5, resolution[axis]), rows.level)
            details[axis] = {"rows_checked": len(rows), "finite": int(np.isfinite(values).sum()),
                             "unknown": int((~np.isfinite(values)).sum()), "level_disagreements": 0}
        evidence[study] = details
    record(PROV / "original-feature-replay.json", {
        "five_level_source_reconstructions": evidence, "H1_training_entities": len(train),
        "graph_training_entity_entries_absent": len(train - set(graph)),
        "sources": "Measured calibration profiles and untreated inputs, fixed Arc training manifest, frozen publisher graph",
        "missingness": "Readouts without a unique source coordinate retain their unknown status."
    })


if __name__ == "__main__":
    verify()
