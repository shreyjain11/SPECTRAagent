"""Paths and immutable public input locations. Callers may place the cache elsewhere."""

from __future__ import annotations
import hashlib
import json
import os
from pathlib import Path
import subprocess

ROOT = Path(__file__).resolve().parents[1]
CACHE = Path(os.environ.get("SPECTRA_CACHE", ROOT.parent / ".local/cache"))
CACHE.mkdir(parents=True, exist_ok=True)
E, S, R, F = (ROOT / n for n in ("evidence", "specs", "results", "figures"))
for path in (E, S, R, F):
    path.mkdir(exist_ok=True)
BENCH = "https://raw.githubusercontent.com/originalhandsanitizer/context-aware-s2f-benchmark/12b4ebb09584fb68f21821a8078b590fba14ce5b/"
CLIENT = "https://raw.githubusercontent.com/google-deepmind/alphagenome/7ab2cb17cf3af6b1db7fe690ca233bb5461808a7/"
IBD = "https://raw.githubusercontent.com/wzp24k/IBD-AlphaGenome2-Macrophage-Prioritization/ac460fc8686dacd08c4dc10eec681f8a6de35cb8/"
HF = "https://huggingface.co/datasets/arcinstitute/bolero-data/resolve/c0ef0b29454c59f0524145f74fb27aeeb5913619/"
B_URL = "https://datasets.cellxgene.cziscience.com/a43d1b30-44d6-403d-b0fb-e5502d3f47cd.h5ad"
PAPER = "https://storage.googleapis.com/deepmind-media/DeepMind.com/Blog/alphagenome-2-deciphering-how-cells-read-dna-to-better-understand-disease/alphagenome-2.pdf"
SOURCES = {
    "scores_rna.pkl": BENCH + "fold4/cache/scores_rna.pkl",
    "genes.pkl": BENCH + "scooby_bench/sets/genes.pkl",
    "ag_regions.bed.gz": "https://raw.githubusercontent.com/calico/borzoi/5c9358222b5026abb733ed5fb84f3f6c77239b37/data/sequences_human.bed.gz",
    "val_genes.tsv": "https://raw.githubusercontent.com/gagneurlab/scooby/061b7a2275a5f8f5ffb53ae6f7f2d34e3622a7ee/docs/notebooks/val_gene_sequences.csv",
    "attrs32.gz": "https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/wgEncodeGencodeAttrsV32.txt.gz",
    "pbref.gz": HF
    + "gene_data/NeurIPSBMMC%2BNone.cond_pseudobulk.log1pCPM.reference.joblib.gz",
    "gencode.feather": "https://storage.googleapis.com/alphagenome/reference/gencode/hg38/gencode.v46.annotation.gtf.gz.feather",
    "cl.obo": "https://raw.githubusercontent.com/obophenotype/cell-ontology/4c1a0bbd79dd148c85dbaf261c22f2a53be0d6fb/cl.obo",
    "gtex.gct.gz": "https://storage.googleapis.com/adult-gtex/bulk-gex/v8/rna-seq/GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_median_tpm.gct.gz",
    "qtl.tbi": "https://ftp.ebi.ac.uk/pub/databases/spot/eQTL/sumstats/QTS000015/QTD000231/QTD000231.all.tsv.gz.tbi",
    "variants.parquet": IBD + "results/tables/live_condition_gene_scores.parquet",
    "eqtl_catalogue.tsv": "https://raw.githubusercontent.com/eQTL-Catalogue/eQTL-Catalogue-resources/cbbe51885ad00b7d3f77f3da480c2e6493c47d1b/data_tables/dataset_metadata_r8.tsv",
    "ag2.pdf": PAPER,
    "femur.h5ad": B_URL,
    "reference_conditions.tsv": BENCH + "ag2_bench/celltype_map.tsv",
    "client_folds.py": CLIENT + "src/alphagenome/data/fold_intervals.py",
    "client_v2.py": CLIENT + "src/alphagenome/models/v2/dna_client.py",
    "faq.md": CLIENT + "docs/source/faqs.md",
    "model_access.py": BENCH + "ag2_bench/ag2_common.py",
    "predict_ref.py": BENCH + "ag2_bench/run_ag2.py",
    "assemble.py": BENCH + "ag2_bench/compare_ag2.py",
    "pack.py": BENCH + "fold4/compare_folds.py",
    "reference_linkage.py": BENCH + "fold4/prep_fold4.py",
    "metrics_upstream.py": BENCH + "scooby_bench/score.py",
    "truth_upstream.py": BENCH + "bmmc_fold3/gene/rna_compare.py",
    "conditions_upstream.py": BENCH + "ag2_bench/ag2_conditions.py",
    "variant_call.py": IBD + "scripts/04_score_live_conditions.py",
    "variant_run.json": IBD + "results/tables/live_score_run_metadata.json",
}
SOURCES.update(
    {
        "client2.whl": "https://files.pythonhosted.org/packages/b3/b8/5bd5ac7f79dfc71f3f99597ed8225d7e64a6ff44b3c8c1c0e06a712388e2/alphagenome-2.0.0-py3-none-any.whl",
        "GSE194122.txt": "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE194122&targ=self&form=text&view=brief",
        "GSE308956.txt": "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE308956&targ=self&form=text&view=brief",
        "bmmc_samples.txt": "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE194122&targ=gsm&form=text&view=brief",
        "femur_samples.txt": "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE308956&targ=gsm&form=text&view=brief",
    }
)


def dump(path, data):
    path.write_text(json.dumps(data, indent=2, sort_keys=True, allow_nan=False) + "\n")


def sha(path):
    with Path(path).open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def get(name):
    p = CACHE / name
    if not p.exists():
        q = p.with_suffix(p.suffix + ".tmp")
        subprocess.run(
            [
                "curl",
                "--fail",
                "--location",
                "--silent",
                "--show-error",
                "--retry",
                "2",
                "--max-time",
                "1200",
                "-o",
                str(q),
                SOURCES[name],
            ],
            check=True,
        )
        q.replace(p)
    pinned = E / "input_manifest.json"
    if pinned.exists():
        record = json.loads(pinned.read_text()).get(name, {})
        if record.get("sha256") and sha(p) != record["sha256"]:
            raise ValueError(f"Checksum mismatch for {name}")
    return p
