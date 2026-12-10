"""Check for duplicate expression vectors across the exact training pool and each evaluation panel."""
import hashlib
import numpy as np
from common import CACHE, EVIDENCE, save
from panel import axes_gene, catalog, columns, split

def check():
    meta, identifiers = catalog("A")
    eligible = split("train")
    rows = [i for i, pair in enumerate(identifiers) if pair in eligible]
    assert len(rows) == 2603
    idx = columns(axes_gene(), meta)
    source = CACHE / "A" / "preprocessed"
    raw = np.load(source / "lfc_true.npy", mmap_mode="r")[np.ix_(rows, idx)]
    tested = np.load(source / "tested.npy", mmap_mode="r")[np.ix_(rows, idx)]
    raw = np.where(tested, raw, np.nan).astype("<f4")
    hashes = {hashlib.sha256(row.tobytes()).hexdigest() for row in raw}

    def standardize(values):
        x = np.nan_to_num(values, nan=0).astype(np.float32, copy=True)
        x -= x.mean(axis=1, keepdims=True)
        return x / np.maximum(np.linalg.norm(x, axis=1, keepdims=True), 1e-10)

    reference = standardize(raw)
    results = {}
    for study in ["A", "B"]:
        with np.load(CACHE / f"fingerprints_{study}.npz") as heldout:
            queries = standardize(heldout["lfc"])
            matches = len(hashes.intersection(heldout["hash"]))
        peak = -1.
        close = 0
        for start in range(0, len(queries), 64):
            with np.errstate(all="ignore"):
                similarity = queries[start:start + 64] @ reference.T
            assert np.isfinite(similarity).all() and similarity.max() < 1.0001
            peak = max(peak, float(similarity.max()))
            close += int(np.sum(similarity > .995))
        results[study] = {"exact_matches":matches, "pairs_above_0.995":close,
                          "maximum_centered_correlation":peak,"pairs_checked":len(queries)*len(rows)}
    save(EVIDENCE / "overlap_with_training.json", {"exact_training_rows":len(rows),
         "readout_genes":len(idx), "zero_filled_untested_for_correlation":True,"panels":results})
if __name__ == "__main__":
    check()
