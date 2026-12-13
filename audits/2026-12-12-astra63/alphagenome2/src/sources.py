"""Retrieve inputs under DATA. Hash every file used for analysis before deserializing."""

import os, sys, json, hashlib, requests, zipfile, time
from pathlib import Path
from cohorts import FILES
from remote_qtl import U

D = Path(os.environ.get("DATA", "data"))
P = Path("provenance")
S2 = "12b4ebb09584fb68f21821a8078b590fba14ce5b"
AG = "f7b58d65f1dca93f9050086908b505a3304945fb"
EQ = "cbbe51885ad00b7d3f77f3da480c2e6493c47d1b"
BOR = "5c9358222b5026abb733ed5fb84f3f6c77239b37"
HF = "bbd1ef1c282007ababf5bace499b1151aea8be87"
R = f"https://raw.githubusercontent.com/originalhandsanitizer/context-aware-s2f-benchmark/{S2}/"
G = f"https://raw.githubusercontent.com/google-deepmind/alphagenome/{AG}/src/alphagenome/"
H = f"https://huggingface.co/datasets/arcinstitute/bolero-data/resolve/{HF}/"
Q = f"https://raw.githubusercontent.com/eQTL-Catalogue/eQTL-Catalogue-resources/{EQ}/"
ZEN = "https://zenodo.org/records/15517072/files/training_data.zip?download=1"
urls = {
    "s2f/" + f: R + f
    for f in [
        "README.md",
        "fold4/cache/scores_rna.pkl",
        "fold4/compare_folds.py",
        "fold4/prep_fold4.py",
        "ag2_bench/celltype_map.tsv",
        "ag2_bench/ag2_common.py",
        "ag2_bench/run_ag2.py",
        "ag2_bench/compare_ag2.py",
        "ag2_bench/make_windows.py",
        "scooby_bench/score.py",
        "scooby_bench/run_scooby.py",
        "scooby_bench/prep.py",
        "scooby_bench/sets/genes.pkl",
        "bmmc_fold3/gene/rna_compare.py",
    ]
}
urls.update(
    {
        "cells.pkl": R + "bmmc_fold3/cells.pkl",
        "infer.py": R + "bmmc_fold3/infer_fold3.py",
        "ref.gz": H
        + "gene_data/NeurIPSBMMC%2BNone.cond_pseudobulk.log1pCPM.reference.joblib.gz",
        "mc.h5ad": H + "metacell/adata/gene/NeurIPSBMMC.meta_cell.gene_count.h5ad",
        "bor.gz": f"https://raw.githubusercontent.com/calico/borzoi/{BOR}/data/sequences_human.bed.gz",
        "client.py": G + "models/v2/dna_client.py",
        "intervals.py": G + "data/fold_intervals.py",
        "vs.py": G + "models/v2/variant_scorers.py",
        "paper.pdf": "https://www.biorxiv.org/content/10.64898/2026.11.11.765857v1.full.pdf",
        "v1.1.zip": "https://zenodo.org/records/24494903/files/zenodo_v1.1.0.zip?download=1",
        "qtl.tsv": Q + "data_tables/dataset_metadata_r8.tsv",
        "columns.md": Q + "tabix/Columns.md",
        "f6c5.json": "https://api.cellxgene.cziscience.com/curation/v1/collection_versions/a1f7db53-b649-4f4d-a4c5-ca506255dcb0",
        "2317.json": "https://api.cellxgene.cziscience.com/curation/v1/collection_versions/8646f499-5de5-4b21-91e0-16972932d31c",
    }
)
for v in (32, 46):
    urls[f"{v}.gtf.gz"] = (
        f"https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_{v}/gencode.v{v}.annotation.gtf.gz"
    )
for i in U:
    urls[i + ".tbi"] = U[i] + ".tbi"


def sha(f):
    with open(f, "rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def dump(path, obj):
    Path(path).write_text(
        json.dumps(
            obj, indent=2, sort_keys=True, allow_nan=False, default=lambda x: x.item()
        )
        + "\n"
    )


def get(url, fn, limits=None):
    fn.parent.mkdir(exist_ok=True, parents=True)
    for attempt in range(4):
        try:
            with requests.get(
                url,
                timeout=180,
                stream=True,
                headers={} if limits is None else {"Range": "bytes=%s-%s" % limits},
            ) as r:
                r.raise_for_status()
                if limits:
                    assert (
                        r.status_code == 206
                        and r.headers["Content-Range"]
                        == f"bytes {limits[0]}-{limits[1]}/49746574762"
                    )
                with open(str(fn) + ".part", "wb") as f:
                    for b in r.iter_content(2**20):
                        f.write(b)
                os.replace(str(fn) + ".part", fn)
                return
        except requests.RequestException:
            if attempt == 3:
                raise
            time.sleep(2**attempt)


def fetch():
    for name, url in urls.items():
        if not (D / name).exists():
            get(url, D / name)
    if (
        not (D / "val_gene_sequences.csv").exists()
        or not (D / "celltype_fixed.pq").exists()
    ):
        # Sparse local file. Only central directory and three adjacent entries are transferred.
        with open(D / "sparse.zip", "wb") as f:
            for lim in [(49746509184, 49746574761), (20823026833, 20823536000)]:
                get(ZEN, D / "zenpart", lim)
                f.seek(lim[0])
                f.write((D / "zenpart").read_bytes())
        with zipfile.ZipFile(D / "sparse.zip") as z:
            for n in ["val_gene_sequences.csv", "val_peaks.csv", "celltype_fixed.pq"]:
                (D / n).write_bytes(z.read("training_data/scooby_training_data/" + n))


def verify(names=None):
    db = json.loads((P / "inputs.json").read_text())
    for n in db if names is None else names:
        assert db[n]["sha256"] == sha(D / n), n


if __name__ == "__main__":
    fetch()
    if "register" in sys.argv:
        urls["celltype_fixed.pq"] = (
            ZEN + "#training_data/scooby_training_data/celltype_fixed.pq"
        )
        urls["val_gene_sequences.csv"] = (
            ZEN + "#training_data/scooby_training_data/val_gene_sequences.csv"
        )
        for p, (uid, size) in FILES.items():
            if (D / (p + ".h5ad")).exists() and (
                D / (p + ".h5ad")
            ).stat().st_size == size:
                urls[p + ".h5ad"] = (
                    f"https://datasets.cellxgene.cziscience.com/{uid}.h5ad"
                )
        record = {
            f: dict(url=url, sha256=sha(D / f), bytes=(D / f).stat().st_size)
            for f, url in urls.items()
        }
        dump(P / "inputs.json", record)
    else:
        verify([n for n in urls] + ["val_gene_sequences.csv", "celltype_fixed.pq"])
