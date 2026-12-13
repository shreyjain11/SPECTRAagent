"""Cache immutable H5AD releases. No table reads."""

from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import os, requests, hashlib, time, sys

ROOT = Path(os.environ.get("DATA", "data"))
FILES = {
    "A": ("2cf4ad28-177f-4326-ab49-c4cb012c295d", 2829047593),
    "B": ("a43d1b30-44d6-403d-b0fb-e5502d3f47cd", 3054425328),
}


def fetch(panel):
    ROOT.mkdir(exist_ok=True)
    id_, size = FILES[panel]
    url = f"https://datasets.cellxgene.cziscience.com/{id_}.h5ad"
    dest = ROOT / f"{panel}.h5ad"
    step = 16000000
    chunks = ROOT / (panel + "_parts")
    chunks.mkdir(exist_ok=True)

    def part(start):
        fn = chunks / str(start)
        end = min(start + step, size) - 1
        if fn.exists() and fn.stat().st_size == end - start + 1:
            return fn
        for i in range(4):
            try:
                r = requests.get(
                    url, headers={"Range": f"bytes={start}-{end}"}, timeout=120
                )
                r.raise_for_status()
                assert (
                    r.status_code == 206
                    and r.headers["Content-Range"] == f"bytes {start}-{end}/{size}"
                )
                assert len(r.content) == end - start + 1
                fn.write_bytes(r.content)
                return fn
            except (requests.RequestException, AssertionError):
                if i == 3:
                    raise
                time.sleep(2**i)

    if not dest.exists() or dest.stat().st_size != size:
        with ThreadPoolExecutor(5) as p, open(dest.with_suffix(".part"), "wb") as out:
            for fn in p.map(part, range(0, size, step)):
                out.write(fn.read_bytes())
        assert dest.with_suffix(".part").stat().st_size == size
        dest.with_suffix(".part").replace(dest)
    with dest.open("rb") as f:
        print(panel, size, hashlib.file_digest(f, "sha256").hexdigest(), flush=True)


if __name__ == "__main__":
    for panel in sys.argv[1:]:
        fetch(panel)
