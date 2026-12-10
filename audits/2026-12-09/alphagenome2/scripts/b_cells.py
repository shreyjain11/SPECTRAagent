"""Read only metadata at the panel gate. Outcome extraction is a separate operation."""

import argparse
from collections import OrderedDict
import io
from pathlib import Path
import time
import h5py
import numpy as np
import pandas as pd
import requests
from scipy.sparse import csr_matrix
from common import B_URL, E, CACHE, S, dump, sha


class RemoteFile(io.RawIOBase):
    """Read-only byte ranges for remote HDF5 metadata; no expression dataset is opened."""

    unit = 256 * 1024

    def __init__(self, url, size):
        self.url, self.size, self.pos = url, size, 0
        self.session = requests.Session()
        self.blocks = OrderedDict()

    def seekable(self):
        return True

    def readable(self):
        return True

    def tell(self):
        return self.pos

    def seek(self, offset, whence=0):
        self.pos = [0, self.pos, self.size][whence] + offset
        return self.pos

    def readinto(self, buffer):
        data = self.read(len(buffer))
        buffer[: len(data)] = data
        return len(data)

    def read(self, length=-1):
        end = min(self.size, self.pos + length) if length >= 0 else self.size
        chunks = []
        while self.pos < end:
            k = self.pos // self.unit
            if k not in self.blocks:
                lo = k * self.unit
                hi = min(self.size - 1, lo + self.unit - 1)
                for attempt in range(4):
                    try:
                        with self.session.get(
                            self.url, headers={"Range": f"bytes={lo}-{hi}"}, timeout=35
                        ) as res:
                            res.raise_for_status()
                            if (
                                res.status_code != 206
                                or res.headers["Content-Range"]
                                != f"bytes {lo}-{hi}/{self.size}"
                            ):
                                raise ValueError("Invalid HDF5 byte-range reply")
                            data = res.content
                            if len(data) != hi - lo + 1:
                                raise ValueError("Short range")
                        break
                    except (requests.RequestException, ValueError):
                        if attempt == 3:
                            raise
                        time.sleep(1 + attempt)
                self.blocks[k] = data
                if len(self.blocks) > 96:
                    self.blocks.popitem(last=False)
            start = self.pos % self.unit
            chunk = self.blocks[k][start : start + end - self.pos]
            chunks.append(chunk)
            self.pos += len(chunk)
        return b"".join(chunks)


def col(group, key):
    item = group[key]
    if isinstance(item, h5py.Group):
        codes = item["codes"][:]
        labels = np.asarray(item["categories"].asstr()[:])
        return np.where(codes >= 0, labels[np.maximum(codes, 0)], "")
    if item.dtype.kind in "OS":
        return item.asstr()[:]
    return item[:]


def metadata(f):
    obs = f["obs"]
    fields = [
        "donor_id",
        "cell_type_ontology_term_id",
        "disease_ontology_term_id",
        "is_primary_data",
        "tissue_ontology_term_id",
    ]
    rows = pd.DataFrame({k: col(obs, k) for k in fields})
    # The original deidentified donor string is used only for local grouping and overlap checks.
    ids = {s: f"D{i + 1:02}" for i, s in enumerate(sorted(rows.donor_id.unique()))}
    rows["donor"] = rows.donor_id.map(ids)
    mask = (
        rows.disease_ontology_term_id.eq("PATO:0000461")
        & rows.is_primary_data.eq(True)
        & rows.tissue_ontology_term_id.eq("UBERON:0006767")
    )
    table = (
        rows[mask]
        .groupby(["donor", "cell_type_ontology_term_id"])
        .size()
        .rename("cells")
        .reset_index()
        .rename(columns={"cell_type_ontology_term_id": "target"})
    )
    vg = f["raw/var"] if "raw/var" in f else f["var"]
    genes = col(vg, vg.attrs.get("_index", "_index"))
    if len(set(genes)) != len(genes):
        raise ValueError("Non-unique B gene IDs")
    return rows, mask, table, genes


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("mode", choices=["metadata", "measure"])
    ap.add_argument("--file", type=Path)
    a = ap.parse_args()
    if a.mode == "measure" and not (S / "replication_release.json").exists():
        raise RuntimeError("Run replication preflight first")
    handle = a.file or (CACHE / "femur.h5ad")
    if not Path(handle).exists():
        if a.mode == "measure":
            raise FileNotFoundError("Supply the full H5AD to extract counts")
        handle = RemoteFile(B_URL, 3054425328)
    if a.mode == "measure" and (E / "input_manifest.json").exists():
        import json

        expected = json.loads((E / "input_manifest.json").read_text())["femur.h5ad"][
            "sha256"
        ]
        if sha(handle) != expected:
            raise ValueError("H5AD revision mismatch")
    with h5py.File(handle, "r") as f:
        rows, mask, table, genes = metadata(f)
        if a.mode == "metadata":
            table.to_csv(E / "b_cell_support.tsv", sep="\t", index=False)
            pd.Series(genes, name="gene_id").to_csv(
                CACHE / "b_features.tsv", sep="\t", index=False
            )
            dump(
                E / "b_metadata.json",
                dict(
                    dataset_version="a43d1b30-44d6-403d-b0fb-e5502d3f47cd",
                    observations=len(rows),
                    normal_primary_femoral_cells=int(mask.sum()),
                    all_donors=rows.donor.nunique(),
                    normal_donors=int(rows[mask].donor.nunique()),
                    annotated_genes=len(genes),
                    raw_slot="raw/X" if "raw/X" in f else "X",
                    donor_id_prefixes=sorted(
                        {str(s).rsplit("-", 1)[0] for s in rows.donor_id}
                    ),
                    source_url=B_URL,
                ),
            )
            return
        check = pd.read_csv(E / "b_cell_support.tsv", sep="\t")
        pd.testing.assert_frame_equal(
            table.reset_index(drop=True), check, check_dtype=False
        )
        panel = pd.read_csv(E / "expression_gene_panel.tsv.gz", sep="\t").query(
            "panel=='B' and eligible"
        )
        pairs = pd.read_csv(E / "expression_pairs.tsv", sep="\t").query(
            "panel=='B' and eligible"
        )
        gidx = pd.Index(genes).get_indexer(panel.gene_id)
        if min(gidx) < 0:
            raise ValueError("B feature missing")
        measures = table[
            (table.cells >= 40) & table.target.isin(pairs.target.unique())
        ].reset_index(drop=True)
        tab = {(s.donor, s.target): i for i, s in measures.iterrows()}
        group = np.array(
            [
                tab.get((r.donor, r.cell_type_ontology_term_id), -1) if keep else -1
                for r, keep in zip(rows.itertuples(), mask)
            ]
        )
        sums = np.zeros((len(measures), len(panel)), dtype=np.int64)
        raw = f["raw/X"] if "raw/X" in f else f["X"]
        if raw.attrs.get("encoding-type") != "csr_matrix":
            raise ValueError("Expected raw CSR counts")
        ptr = raw["indptr"][:]
        for lo in range(0, len(rows), 2048):
            hi = min(lo + 2048, len(rows))
            g = group[lo:hi]
            if (g < 0).all():
                continue
            sl = slice(ptr[lo], ptr[hi])
            vals = raw["data"][sl]
            if np.any(vals < 0) or not np.all(vals == np.floor(vals)):
                raise ValueError("Expected nonnegative integer counts")
            mat = csr_matrix(
                (vals, raw["indices"][sl], ptr[lo : hi + 1] - ptr[lo]),
                shape=(hi - lo, len(genes)),
            )[:, gidx]
            for j in np.unique(g[g >= 0]):
                sums[j] += np.asarray(mat[g == j].sum(axis=0)).ravel().astype(np.int64)
        np.savez_compressed(
            CACHE / "b_measures.npz",
            count=sums,
            donor=measures.donor.to_numpy("U"),
            target=measures.target.to_numpy("U"),
            gene=panel.gene_id.to_numpy("U"),
        )
        dump(
            E / "b_extraction.json",
            dict(
                source_sha256=sha(Path(handle)),
                bytes=Path(handle).stat().st_size,
                retained_cells=int(measures.cells.sum()),
                retained_donor_targets=len(measures),
                genes=len(panel),
                measure="raw UMI sums within normal donor and cell type",
                matrix_sha256=sha(CACHE / "b_measures.npz"),
            ),
        )


if __name__ == "__main__":
    main()
