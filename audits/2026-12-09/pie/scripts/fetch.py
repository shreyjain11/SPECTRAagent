"""Retrieve only a named input stage. Replication response arrays have a separate gate."""
import argparse
import concurrent.futures
import hashlib
import os
import time

import requests
from common import *

def tree(repo):
    dest = CACHE / "trees" / (repo + ".json")
    if dest.exists():
        return read(dest)
    repo_name, rev = PINS[repo]
    if repo == "model":
        repo_name = "models/" + repo_name
    response = requests.get(f"https://huggingface.co/api/{repo_name}/tree/{rev}",
                            params={"recursive": "true", "limit": 1000}, timeout=40)
    response.raise_for_status()
    entries = {e["path"]: e for e in response.json() if e["type"] == "file"}
    save(dest, entries)
    return entries

def fetch_one(job):
    repo, name = job
    entry = tree(repo)[name]
    dest = CACHE / repo / name
    dest.parent.mkdir(parents=True, exist_ok=True)
    record = CACHE / "receipts" / repo / (name + ".json")
    if dest.exists() and record.exists() and dest.stat().st_size == entry["size"]:
        return
    tmp = dest.with_suffix(dest.suffix + ".partial")
    for attempt in range(3):
        try:
            with requests.get(url(repo, name), stream=True, timeout=(20, 150)) as response:
                response.raise_for_status()
                h = hashlib.sha256()
                git = hashlib.sha1(f"blob {entry['size']}\0".encode())
                with tmp.open("wb") as f:
                    for chunk in response.iter_content(2**20):
                        f.write(chunk)
                        h.update(chunk)
                        git.update(chunk)
            assert tmp.stat().st_size == entry["size"], name
            if "lfs" in entry:
                assert h.hexdigest() == entry["lfs"]["oid"], name
            else:
                assert git.hexdigest() == entry["oid"], name
            tmp.replace(dest)
            save(record, {"repo":repo,"path":name, "url":url(repo,name),"bytes":entry["size"],
                          "sha256":h.hexdigest(),"verified_against":"HF LFS SHA-256" if "lfs" in entry else "Git blob SHA-1"})
            return
        except (requests.RequestException, OSError, AssertionError):
            if attempt == 2: raise
            time.sleep(1 + attempt)

def jobs(stage):
    if stage == "metadata":
        return ([(s, "preprocessed/" + n) for s in ["A","B"] for n in META]
                + [("split", SPLIT+"/"+n+".json") for n in ["train","val","test"]]
                + [("split","replogle_wdataset/unseen_ctx_pert/k562/test.json")]
                + [("model","k562/"+n) for n in ["config.yaml","data_stats.json"]]
                + [("source", n+"/meta.json") for n in SOURCES]
                + [("source","string_space/embeddings.npy"),("source","ncbi_text/offsets.npy")])
    if stage == "training":
        return [("A","preprocessed/"+n) for n in ARRAYS] # mixed file, index only eligible train rows at construction
    if stage == "inference":
        return ([("source",n+"/embeddings.npy") for n in SOURCES if n != "ncbi_text"]
                + [("model","k562/best_auprc.ckpt")])
    if stage == "A_score":
        return [("A","de/K562.parquet")] + [("model",f"k562/eval/{s}/granular_best_auprc.csv") for s in ["unseen_ctx","unseen_ctx_pert"]]
    if stage == "B_score":
        assert (EVIDENCE/"release_B.json").exists(), "run the frozen release gate first"
        return [("B","preprocessed/"+n) for n in ["lfc_true.npy","fdr.npy","tested.npy"]]
    raise ValueError(stage)

if __name__ == "__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("stage",choices=["metadata","training","inference","A_score","B_score"])
    args=p.parse_args()
    requested=jobs(args.stage)
    for repo in sorted({r for r,n in requested}): tree(repo)
    with concurrent.futures.ThreadPoolExecutor(5) as pool:
        list(pool.map(fetch_one,requested))
    print(args.stage, len(requested), "pinned files verified")
