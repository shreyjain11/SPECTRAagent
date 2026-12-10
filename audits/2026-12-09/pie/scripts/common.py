"""Paths, immutable public inputs and deterministic identifiers for the PIE audit."""
import hashlib
import json
import os
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
CACHE = Path(os.environ.get("PIE_AUDIT_CACHE", ROOT.parent / ".local" / "cache"))
EVIDENCE = ROOT / "evidence"
RESULTS = ROOT / "results"
SPECS = ROOT / "specs"
CODE = "e6eae9f78a05961edd6e090183e3bccb15950e8c"
PINS = {
    "A": ("datasets/arcinstitute/PIE_replogle_nadig_essential", "20c9faef76fc96fdc809871340bd93499413dfe7"),
    "B": ("datasets/arcinstitute/PIE_x_atlas_orion", "0950c8aa5ce5b33dc9d6f0c5eade3ae445ca0ffb"),
    "split": ("datasets/arcinstitute/PIE_splits", "396ab9563175ee887750c9eed7ccaea6f5fdbf50"),
    "model": ("arcinstitute/PIE_replogle_wdataset", "055c7a2cabdaff5659121c64fa2b609c231fc5be"),
    "source": ("datasets/arcinstitute/PIE_sources", "cb1aaa4e7655605bdc70a9bd77bbd62016b8c7d7"),
}
SPLIT = "replogle_wdataset/unseen_ctx/k562"
SOURCES = ["esm2", "ncbi_text", "string_space", "depmap_gene_effect", "context_text", "perturbation_text", "gene_text"]
META = ["meta.json", "ctx_ids.npy", "pert_ids.npy", "ctrl_means.npy"]
ARRAYS = ["lfc_true.npy", "fold_changes.npy", "fdr.npy", "tested.npy", "delta_p.npy"]

def sha(path):
    with open(path, "rb") as file:
        return hashlib.file_digest(file, "sha256").hexdigest()

def url(repo, relative):
    name, rev = PINS[repo]
    return f"https://huggingface.co/{name}/resolve/{rev}/{relative}"

def read(path):
    return json.loads(Path(path).read_text())

def save(path, obj):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(obj, indent=2, sort_keys=True, allow_nan=False) + "\n")

def hashed(prefix, key):
    return int.from_bytes(hashlib.sha256((prefix + key).encode()).digest()[:8], "big")

def row_id(study, ctx, gene):
    return hashlib.sha256(f"pie-row-v1|{study}|{ctx}|{gene}".encode()).hexdigest()[:20]

def gene_id(gene):
    return hashlib.sha256(("pie-cluster-v1|" + gene).encode()).hexdigest()[:16]

def prediction_dir(stage):
    return Path(os.environ.get("PIE_AUDIT_PREDICTIONS",CACHE/"predictions"))/stage
