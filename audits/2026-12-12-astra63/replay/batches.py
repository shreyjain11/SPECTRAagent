"""Print the exact model invocation schedule in a prepared copy of the December 9 audit.

Run one stage at a time from the prepared copy. Add --execute to invoke that
stage. All scripts are shipped in the original package and all batch boundaries
are taken from its original receipts. Use a new prediction cache for each replay.
"""
import argparse
import json
import os
from pathlib import Path
import shlex
import subprocess
import sys


def pie(stage):
    inventory = json.loads(Path("evidence/provenance.json").read_bytes())["prediction_batches"]
    rows = [r for r in inventory if r["stage"] == stage]
    spans = sorted((*(int(x) for x in Path(r["artifact"]).stem.split("-")), r) for r in rows)
    if not spans or spans[0][0] != 0 or spans[-1][1] != {"A": 998, "B": 1332, "calibration": 16}[stage]:
        raise ValueError("PIE stage coverage")
    last = 0
    for start, end, r in spans:
        if start != last or end - start != r["rows"]:
            raise ValueError("PIE coverage gap")
        yield ["scripts/inference.py", stage, "--device", r["device"], "--batch", r["batch_size"],
               "--start", start, "--stop", end]
        last = end


def cell(stage, weights):
    if weights is None or not os.getenv("AUDIT_WORK") or not os.getenv("AUDIT_SOURCE"):
        raise ValueError("Set AUDIT_WORK, AUDIT_SOURCE and --weights")
    data = json.loads(Path("provenance/runtime.json").read_bytes())
    source, work = os.environ["AUDIT_SOURCE"], os.environ["AUDIT_WORK"]
    study, cap = stage.split("-")
    rows = data["batch_history"][stage]
    n = {"A-256": 97, "B-256": 100}.get(stage, 12)
    last = 0
    for row in rows:
        if row["code"] != 0:
            continue
        start, end = row["offset"], row["end"]
        if start != last or end <= start:
            raise ValueError("CellGemma coverage gap")
        common = ["--weights", weights, "--work", work, "--source", source, "--offset", start]
        if cap == "8192":
            yield ["scripts/publisher_length.py", "generate", *common]
        else:
            yield ["scripts/model.py", study, "--device", "cuda", "--tokens", cap, "--limit", end,
                   "--batch", end - start, *common]
        last = end
    if last != n:
        raise ValueError("CellGemma stage coverage")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=["calibration", "A", "B", "A-256", "A-1024", "B-256", "B-1024", "A-8192"])
    parser.add_argument("--weights", type=Path)
    parser.add_argument("--execute", action="store_true")
    args = parser.parse_args()
    jobs = list(cell(args.stage, args.weights) if "-" in args.stage else pie(args.stage))
    for job in jobs:
        cmd = [sys.executable, *map(str, job)]
        print(shlex.join(cmd), flush=True)
        if args.execute:
            subprocess.run(cmd, check=True)
