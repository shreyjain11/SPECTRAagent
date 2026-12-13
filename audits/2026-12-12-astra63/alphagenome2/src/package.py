"""Build a compact, integrity-checked archive of this directory without credentials or caches."""

import csv, gzip, hashlib, json, zipfile
from pathlib import Path
import nbformat
from xml.etree import ElementTree
from validate import public


def main():
    public()
    items = []
    for f in sorted(Path(".").rglob("*")):
        if (
            not f.is_file()
            or f.name == "inventory.json"
            or any(p.startswith(".") or p == "__pycache__" for p in f.parts)
        ):
            continue
        assert not f.is_symlink()
        assert f.suffix in [
            ".py",
            ".md",
            ".ipynb",
            ".txt",
            ".json",
            ".csv",
            ".gz",
            ".png",
            ".svg",
        ], f
        b = f.read_bytes()
        if f.suffix == ".svg":
            ElementTree.fromstring(b)
        if f.suffix == ".ipynb":
            nb = nbformat.reads(b.decode(), as_version=4)
            nbformat.validate(nb)
            code = [c for c in nb.cells if c.cell_type == "code"]
            assert all(c.execution_count and c.outputs for c in code)
            assert all(o.output_type != "error" for c in code for o in c.outputs)
            assert any(
                "image/png" in o.get("data", {}) for c in code for o in c.outputs
            )
        rec = dict(path=str(f), bytes=len(b), sha256=hashlib.sha256(b).hexdigest())
        if ".csv" in f.name:
            reader = gzip.open if f.suffix == ".gz" else open
            with reader(f, "rt") as stream:
                rec["data_rows"] = sum(1 for _ in csv.reader(stream)) - 1
        items.append(rec)
    manifest = Path("inventory.json")
    manifest.write_text(json.dumps(items, indent=2) + "\n")
    zpath = Path("../alphagenome2-audit.zip")
    with zipfile.ZipFile(
        zpath, "w", compression=zipfile.ZIP_DEFLATED, compresslevel=9
    ) as z:
        for rec in items:
            z.write(rec["path"], "audit/" + rec["path"])
        z.write(manifest, "audit/inventory.json")
    with zipfile.ZipFile(zpath) as z:
        assert z.testzip() is None
        for rec in items:
            assert (
                hashlib.sha256(z.read("audit/" + rec["path"])).hexdigest()
                == rec["sha256"]
            )
    digest = hashlib.sha256(zpath.read_bytes()).hexdigest()
    Path("../alphagenome2-audit.zip.sha256").write_text(
        digest + "  " + zpath.name + "\n"
    )
    print(len(items) + 1, "files", zpath.stat().st_size, "bytes", digest)


if __name__ == "__main__":
    main()
