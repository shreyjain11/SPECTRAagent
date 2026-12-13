"""Validate this audit release from the repository checkout with Python 3.11+.

With --numerical, independently reconstruct the reported primary contrasts from
the compact model-specific tables. This option needs NumPy, pandas and SciPy.
"""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import subprocess
import sys
import tempfile

base = Path(__file__).resolve().parent
records = base / "run-records"
models = ("pie", "cellgemma", "alphagenome2")


def require(flag, message):
    if not flag:
        raise ValueError(message)


def sha(f):
    return hashlib.sha256(f.read_bytes()).hexdigest()


def read(p):
    return json.loads(p.read_bytes())


def inventory(folder, manifest):
    path = folder / manifest
    if manifest == "MANIFEST.csv":
        with path.open(newline="") as handle:
            rows = list(csv.DictReader(handle))
        digests = {row["file"]: row["sha256"] for row in rows}
    elif manifest == "inventory.json":
        rows = read(path)
        digests = {row["path"]: row["sha256"] for row in rows}
    elif manifest == "checksums.json":
        rows = read(path)
        digests = {k: v["sha256"] for k, v in rows.items()}
    else:
        raise ValueError(manifest)
    require(len(rows) == len(digests), "Duplicate inventory path")
    return digests


def verify_model(slug, numerical):
    folder = base / slug
    record = read(records / f"{slug}-verification.json")
    manifest = record["package_manifest"]
    require(sha(folder / manifest) == record["manifest_sha256"], f"{slug} inventory changed")
    digests = inventory(folder, manifest)
    require(len(digests) == record["verified_payloads"], f"{slug} inventory count")
    for name, value in digests.items():
        p = folder / name
        require(p.resolve().is_relative_to(folder) and not p.is_symlink() and sha(p) == value, name)
    check = record["rerun_on_separate_copy"]
    for row in check["notebooks"]:
        files = list(folder.rglob(row["file"]))
        require(len(files) == 1, row["file"])
        code = [c for c in read(files[0])["cells"] if c["cell_type"] == "code"]
        require(len(code) == row["cells"] and all(c["execution_count"] is not None for c in code), row["file"])
        outputs = [o for c in code for o in c["outputs"]]
        require(all(o["output_type"] != "error" for o in outputs), row["file"])
        require(sum("image/png" in o.get("data", {}) for o in outputs) > 0, row["file"])
    for row in check["plots"]:
        image = folder / row["path"]
        require(sha(image) == row["original_sha256"] and image.with_suffix(".svg").is_file(), row["path"])
        require(row["pixels_equal"], row["path"])
    if numerical:
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp) / "checks.json"
            subprocess.run([sys.executable, str(records / "check_fresh.py"), slug, str(folder), str(out)], check=True)
            recalculated = read(out)
            require(recalculated.keys() == record["independent_calculation"].keys(), f"{slug} panels")
    print(slug, len(digests), "payloads verified", flush=True)


def run(numerical):
    current = read(records / "launch.json")
    earlier = read(base.parent / "2026-12-09/run-records/launch.json")
    require(current["published_protocol"] == earlier["published_protocol"], "Protocol mismatch")
    require(len(current["runs"]) == 3, "Expected three sessions")
    for slug, row in zip(models, current["runs"], strict=True):
        require(row["auditing_agent"] == "gpt-6.3-astra" and row["reasoning_effort"] == "max", "Model")
        require(row["requested_service_tier"] == "default" and not row["fast_mode"] and not row["ultrafast_mode"], "Speed")
        require(row["exit_code"] == 0 and row["started_turns"] == row["completed_turns"] == 1, "Completion")
        require(sha(records / row["prompt_file"]) == row["prompt_sha256"] ==
                sha(base.parent / f"2026-12-09/run-records/{slug}-prompt.md"), "Prompt changed")
        require(sha(records / row["compute_notes_file"]) == row["compute_notes_sha256"], "Compute notes")
        verify_model(slug, numerical)
    subprocess.run([sys.executable, str(base / "replay/verify_replay.py")], check=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--numerical", action="store_true")
    run(parser.parse_args().numerical)
