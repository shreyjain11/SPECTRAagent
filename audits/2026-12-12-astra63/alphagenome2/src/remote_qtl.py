"""Fetch indexed chunks, without inspecting effect estimates. GRCh38."""

import gzip, zipfile, struct, zlib, os, time, sys
from pathlib import Path
import numpy as np
import pandas as pd
import requests
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry

D = Path(os.getenv("DATA", "data"))
Q = {"609": "038", "021": "002"}
U = {
    i: f"https://ftp.ebi.ac.uk/pub/databases/spot/eQTL/sumstats/QTS000{s}/QTD000{i}/QTD000{i}.all.tsv.gz"
    for i, s in Q.items()
}
FILES = ["data/fairfax_v2_1113_231901.csv", "data/fairfax_v2b_1114_004003.csv"]
TEST = [3, 6, 9, 12, 16, 18, 19, 21]


def archive(scores=False):
    z = zipfile.ZipFile(D / "v1.1.zip")
    names = ["variant", "gene", "cond_role"] + (["dn_lfc"] if scores else [])
    v = pd.concat(
        [
            pd.read_csv(z.open(f), usecols=names)
            .query('cond_role=="ctrl"')
            .assign(source=f)
            for f in FILES
        ],
        ignore_index=True,
    )
    assert len(v) == 930 and not v.duplicated(["variant", "gene"]).any()
    v["rid"] = v.index
    v[["c", "pos", "ref", "alt"]] = v.variant.str.split("_", expand=True)
    v["chrom"] = pd.to_numeric(v.c.str.removeprefix("chr"), errors="coerce")
    v["pos"] = v.pos.astype(int)
    v["eligible"] = (
        v.chrom.isin(TEST)
        & v.ref.str.fullmatch("[ACGT]")
        & v.alt.str.fullmatch("[ACGT]")
        & (v.ref != v.alt)
    )
    return v


def readindex(i):
    f = gzip.open(D / f"{i}.tbi")
    assert f.read(4) == b"TBI\x01"

    def number():
        return struct.unpack("<i", f.read(4))[0]

    n, *meta, width = struct.unpack("<8i", f.read(32))
    assert meta == [0, 2, 3, 3, 35, 1]
    chroms = f.read(width).decode().strip("\0").split("\0")
    assert len(chroms) == n
    table = {}
    for c in chroms:
        for _ in range(number()):
            number()
            f.read(number() * 16)
        table[c] = np.frombuffer(f.read(number() * 8), dtype="<u8") >> 16
    return table


def ranges(i):
    idx = readindex(i)
    intervals = []
    for r in archive().query("eligible").itertuples():
        j = (r.pos - 1) >> 14
        a = idx[str(int(r.chrom))]
        if j >= len(a):
            continue
        left = int(a[j])
        if left == 0 and j > 0 and not a[j:].any():
            continue
        tail = np.flatnonzero(a[j + 1 :] > left)
        right = int(a[j + 1 + tail[0]]) if len(tail) else left + 2000000
        intervals.append([max(0, left), right + 65535])
    merged = []
    for x, y in sorted(intervals):
        if merged and x - merged[-1][1] < 50000:
            merged[-1][1] = max(y, merged[-1][1])
        else:
            merged.append([x, y])
    return merged


def blocks(i, download=False):
    client = requests.Session()
    client.mount(
        "https://",
        HTTPAdapter(
            max_retries=Retry(
                total=5, backoff_factor=1, status_forcelist=[429, 500, 502, 503, 504]
            )
        ),
    )
    directory = D / ("chunks" + i)
    directory.mkdir(exist_ok=True)
    for start, end in ranges(i):
        path = directory / f"{start}_{end}"
        if download and not path.exists():
            for attempt in range(6):
                try:
                    r = client.get(
                        U[i], headers={"Range": f"bytes={start}-{end}"}, timeout=18
                    )
                    assert r.status_code == 206 and r.headers[
                        "Content-Range"
                    ].startswith(f"bytes {start}-")
                    assert (
                        len(r.content)
                        == min(end + 1, int(r.headers["Content-Range"].split("/")[-1]))
                        - start
                    )
                    path.write_bytes(r.content)
                    break
                except (requests.RequestException, AssertionError):
                    client.close()
                    if attempt == 5:
                        raise
                    time.sleep(1 + attempt)
            time.sleep(0.6)
        yield start, end, path.read_bytes()


def rows(i, score=False):
    """Yield allele and gene identity before score access. Emit beta only on request."""
    wanted = set(archive().query("eligible").variant)
    out = []
    for start, end, b in blocks(i):
        buf = []
        while b[:2] == b"\x1f\x8b":
            obj = zlib.decompressobj(31)
            d = obj.decompress(b)
            if not obj.eof:
                break
            buf.append(d)
            b = obj.unused_data
        # Boundary lines may be split between BGZF blocks. Discard incomplete fragments.
        data = b"".join(buf)
        for ln in data.split(b"\n")[:-1]:
            if ln.count(b"\t") != 18:
                continue
            fields = ln.split(b"\t")
            key = fields[5].decode()
            if key not in wanted:
                continue
            assert ("chr" + b"_".join(fields[1:5]).decode()) == key
            gene = fields[16].decode().split(".")[0]
            out.append([key, gene] + ([float(fields[9])] if score else []))
    return pd.DataFrame(out, columns=["variant", "gene"] + (["beta"] if score else []))


if __name__ == "__main__":
    for i in Q:
        g = ranges(i)
        print(
            i,
            len(g),
            sum(y - x + 1 for x, y in g),
            max(y - x + 1 for x, y in g),
            flush=True,
        )
        if "get" in sys.argv:
            assert sum(y - x + 1 for x, y in g) < 400000000
            for k, (x, y, d) in enumerate(blocks(i, True)):
                if k % 75 == 0:
                    print(i, k, len(d), flush=True)
