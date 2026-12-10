"""Retrieve public, pinned sources into an external cache."""
import argparse
import hashlib
import json
from pathlib import Path
import shutil
import subprocess
import urllib.request

from download import ARC, HF, MODEL, fetch

HASH={
    "k562-bulk.h5ad":"7cec96b3b76169abbf6b6ab9d10bf00d71d942d89e63292351f745e130b154db",
    "arc-test.h5ad":"ba5ce66729e4c8e50b6f147c7d73d3f9f28f76c91fa43ff33e3f6bc2ed831f03",
    "arc-train.h5ad":"a09977104fefb622368ca74b50c9d3c1e891733e6c83db07acfca49b0219c02b",
    "k562-ref.h5ad":"80de95e54fcbca0e0537d569b43ec92fde6bd0482801505504baebe3118dcadf",
}
SMALL={
    "paper.pdf":"https://storage.googleapis.com/deepmind-media/gemma/cellgemma-report.pdf",
    "model-card.md":f"https://huggingface.co/google/cellgemma-e4b/raw/{MODEL}/README.md",
    "kg.json":HF+"kg_sentences.json",
    "model-tree.json":f"https://huggingface.co/api/models/google/cellgemma-e4b/tree/{MODEL}?recursive=true&expand=false",
    "figshare.json":"https://api.figshare.com/v2/articles/20029387/versions/1",
}
for part,stem,generation in [("train","Training","1765906581937013"),("validation","Validation","1765906468730692"),
                             ("test","Test","1765906557881304")]:
    file=f"pert_counts_{stem}.csv"
    SMALL[file]=ARC+f"{part}/{file}?generation={generation}"
for name in ("k562","vcc"):
    for file in ("model.safetensors","config.json","mean_delta_global.json"):
        SMALL[f"{name}-{file}"]=HF+f"decoders/{name}/{file}"


def small(url,path):
    if not path.exists():
        with urllib.request.urlopen(url,timeout=90) as r:
            data=r.read()
        tmp=path.with_suffix(path.suffix+".tmp")
        tmp.write_bytes(data)
        tmp.replace(path)


def verify_small_sources(source):
    manifest = Path(__file__).resolve().parents[1] / "provenance/provenance.json"
    records = json.loads(manifest.read_text())["source_files"]
    for row in records:
        name = row["cache_name"]
        # The archive description can acquire new usage metadata independently of its data version.
        if name not in SMALL or name == "figshare.json":
            continue
        with (source / name).open("rb") as stream:
            if hashlib.file_digest(stream, "sha256").hexdigest() != row["sha256"]:
                raise ValueError(f"Publisher file differs from the audited revision: {name}")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--source",type=Path,required=True)
    p.add_argument("--weights",type=Path)
    p.add_argument("--workers",type=int,default=6)
    a=p.parse_args();a.source.mkdir(parents=True,exist_ok=True)
    for key in ["k562","k562-ref","arc-train","arc-test"]:
        fetch(key,a.source,a.workers)
    for name,url in SMALL.items():
        small(url,a.source/name)
    verify_small_sources(a.source)
    for name,expected in HASH.items():
        with (a.source/name).open("rb") as f:
            assert hashlib.file_digest(f,"sha256").hexdigest()==expected
    subprocess.run(["pdftotext","-layout",str(a.source/"paper.pdf"),str(a.source/"paper.txt")],check=True)
    if a.weights:
        a.weights.mkdir(parents=True,exist_ok=True)
        for key in ("weights-1","weights-2","weights-3"):
            fetch(key,a.weights,a.workers)
        for file in ("config.json","tokenizer_config.json","tokenizer.json","generation_config.json","model.safetensors.index.json"):
            small(HF+file,a.weights/file)
        if not (a.weights/"kg_sentences.json").exists():
            shutil.copyfile(a.source/"kg.json",a.weights/"kg_sentences.json")
