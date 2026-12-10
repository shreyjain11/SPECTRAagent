"""Resume a public byte-range download into run-local scratch, bounded to six streams."""

import argparse
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import os
import time
import urllib.request


def fetch(url, path, size):
    part = path.with_suffix(path.suffix + ".partial")
    path.parent.mkdir(parents=True, exist_ok=True)
    if path.exists() and path.stat().st_size == size:
        return
    start = part.stat().st_size if part.exists() else 0
    chunk = 8 << 20
    pieces = list(range(start, size, chunk))

    def download(lo):
        hi = min(size, lo + chunk) - 1
        dst = path.with_name(path.name + ".range." + str(lo))
        if dst.exists() and dst.stat().st_size == hi - lo + 1:
            return dst
        for n in range(4):
            try:
                with urllib.request.urlopen(
                    urllib.request.Request(url, headers={"Range": f"bytes={lo}-{hi}"}),
                    timeout=75,
                ) as r:
                    if (
                        r.status != 206
                        or r.headers.get("content-range") != f"bytes {lo}-{hi}/{size}"
                    ):
                        raise ValueError("Invalid Content-Range")
                    data = r.read()
                if len(data) != hi - lo + 1:
                    raise IOError("Incomplete range")
                dst.write_bytes(data)
                return dst
            except Exception:
                if n == 3:
                    raise
                time.sleep(2**n)

    with ThreadPoolExecutor(max_workers=6) as pool, part.open("ab") as result:
        for dst in pool.map(download, pieces):
            result.write(dst.read_bytes())
            dst.unlink()
    if part.stat().st_size != size:
        raise IOError("Incomplete source file")
    os.replace(part, path)


if __name__ == "__main__":
    a = argparse.ArgumentParser()
    a.add_argument("url")
    a.add_argument("file", type=Path)
    a.add_argument("size", type=int)
    ns = a.parse_args()
    fetch(ns.url, ns.file, ns.size)
