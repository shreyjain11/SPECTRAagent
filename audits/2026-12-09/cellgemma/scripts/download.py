"""Fetch pinned public inputs. Use bounded byte ranges for large immutable objects."""
import argparse
import concurrent.futures
import hashlib
import json
import os
import pathlib
import time
import urllib.parse
import urllib.request

MODEL = "6212145e0131d3744171739ea5232afc6aaa7c76"
HF = f"https://huggingface.co/google/cellgemma-e4b/resolve/{MODEL}/"
ARC = "https://storage.googleapis.com/arc-institute-virtual-cell-atlas/virtual-cell-challenge/2025/"
OBJECT = {
    "arc-test": ("arc-test.h5ad", ARC + "test/adata_Test.h5ad?generation=1765905295402700", 11950739168, None),
    "arc-train": ("arc-train.h5ad", ARC + "train/adata_Training.h5ad?generation=1765904883947296", 15482497461, None),
    "k562-ref": ("k562-ref.h5ad", "https://api.figshare.com/v2/file/download/35773070", 79766954, None),
    "k562": ("k562-bulk.h5ad", "https://api.figshare.com/v2/file/download/35774443", 374587922, None),
}
for i, size, digest in [
    (1, 4953075430, "d32c67754e1bf17fe98d5905fe069f31e4d713dd22851bb8e45ee54ff8bbe5b9"),
    (2, 6069289112, "1169c1e380b2058920ef491f7d2ce07349d29ff0d7e8b7d628b65a287eeed088"),
    (3, 4438775486, "8ca25d2f8050af10a6837ff7b281f2e7a890b800f39284ec2c50687eeb5bae37"),
]:
    file = f"model-{i:05d}-of-00003.safetensors"
    OBJECT[f"weights-{i}"] = (file, HF + file, size, digest)


def fetch(key, dest, workers):
    name, url, size, expected = OBJECT[key]
    target = dest / name
    if target.exists() and target.stat().st_size == size:
        if expected:
            with target.open("rb") as existing:
                if hashlib.file_digest(existing,"sha256").hexdigest() != expected:
                    raise ValueError(f"Cached source SHA-256 mismatch for {name}")
        print("Already present", name, flush=True)
        return
    dest.mkdir(parents=True, exist_ok=True)
    part = target.with_suffix(target.suffix + ".ranges")
    resumable = part.is_file() and part.stat().st_size == size
    fd = os.open(part, os.O_RDWR | os.O_CREAT, 0o644)
    os.ftruncate(fd, size)
    block = 16 << 20
    donefile = part.with_suffix(".blocks")
    if not resumable:
        donefile.unlink(missing_ok=True)
    done = set(map(int, donefile.read_text().split())) if donefile.exists() else set()

    def read(start):
        end = min(size, start + block) - 1
        for attempt in range(5):
            try:
                sep = "&" if "?" in url else "?"
                # Query key prevents upstream caches from replaying another byte range.
                u = f"{url}{sep}part={start}&try={attempt}"
                req = urllib.request.Request(u, headers={"Range": f"bytes={start}-{end}"})
                with urllib.request.urlopen(req, timeout=90) as resp:
                    if resp.headers.get("Content-Range", "").lower() != f"bytes {start}-{end}/{size}":
                        raise ValueError(f"Server returned a different range for {start}")
                    cursor = start
                    while buf := resp.read(1 << 20):
                        if cursor + len(buf) > end + 1:
                            raise ValueError("Oversized range")
                        os.pwrite(fd, buf, cursor)
                        cursor += len(buf)
                    if cursor != end + 1:
                        raise ValueError("Short range")
                return start
            except Exception:
                if attempt == 4:
                    raise
                time.sleep(1 + attempt)
    with concurrent.futures.ThreadPoolExecutor(workers) as pool, donefile.open("a") as log:
        jobs = [pool.submit(read, i) for i in range(0, size, block) if i not in done]
        for job in concurrent.futures.as_completed(jobs):
            start = job.result()
            log.write(f"{start}\n")
            log.flush()
    os.close(fd)
    with part.open("rb") as f:
        digest = hashlib.file_digest(f, "sha256").hexdigest()
    if expected and digest != expected:
        donefile.unlink(missing_ok=True)
        raise ValueError("Source SHA-256 mismatch")
    part.replace(target)
    donefile.unlink(missing_ok=True)
    print(json.dumps({"name": name, "size": size, "sha256": digest}), flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("keys", nargs="+", choices=OBJECT)
    p.add_argument("--dest", type=pathlib.Path, required=True)
    p.add_argument("--workers", type=int, default=6)
    opt = p.parse_args()
    for key in opt.keys:
        fetch(key, opt.dest, opt.workers)
