"""Repeat the source analysis in a new output directory, never overwriting the evidence."""

import os, sys, subprocess, shutil, json
from pathlib import Path
import numpy as np, pandas as pd

source = Path(__file__).resolve().parents[1]


def compare(x, y, field=""):
    if isinstance(x, dict):
        assert x.keys() == y.keys(), field
        for k in x:
            compare(x[k], y[k], field + "." + str(k))
    elif isinstance(x, list):
        assert len(x) == len(y)
        for a, b in zip(x, y):
            compare(a, b, field)
    elif isinstance(x, float):
        assert np.isclose(x, y, atol=1e-9, rtol=1e-8), field
    else:
        assert x == y, field


def replay(work, data):
    work.mkdir(parents=True, exist_ok=False)
    data.mkdir(parents=True, exist_ok=True)
    for name in ["results", "provenance", "figures", "notebooks"]:
        (work / name).mkdir()
    for name in ["src", "spec"]:
        shutil.copytree(
            source / name, work / name, ignore=shutil.ignore_patterns("__pycache__")
        )
    shutil.copy(source / "provenance/inputs.json", work / "provenance")
    env = dict(
        os.environ,
        DATA=str(data),
        OPENBLAS_NUM_THREADS="1",
        OMP_NUM_THREADS="1",
        MKL_NUM_THREADS="1",
        PYTHONDONTWRITEBYTECODE="1",
    )
    for line in [
        "sources.py",
        "cohorts.py A B",
        "remote_qtl.py get",
        "linkage.py",
        "panel.py A",
        "score.py A",
        "panel.py B",
        "score.py B",
        "variants.py 609 gate",
        "variants.py 609 score",
        "variants.py 021 gate",
        "variants.py 021 score",
        "diagnostics.py",
        "robustness.py",
        "validate.py full",
        "review.py",
        "figures.py",
        "notebooks.py",
    ]:
        print("Replay", line, flush=True)
        subprocess.run(
            [sys.executable, *("src/" + line).split()], cwd=work, check=True, env=env
        )
    for panel in ("609", "021"):
        name = Path("provenance") / (panel + "_ranges.csv")
        assert (source / name).read_bytes() == (work / name).read_bytes(), name
    print("Both sets of original range checksums matched")
    count = 0
    for result in sorted((source / "results").glob("*")):
        actual = work / "results" / result.name
        if result.suffix == ".json":
            compare(
                json.loads(result.read_text()),
                json.loads(actual.read_text()),
                result.name,
            )
        elif ".csv" in result.name:
            pd.testing.assert_frame_equal(
                pd.read_csv(result), pd.read_csv(actual), rtol=1e-8, atol=1e-9
            )
        else:
            continue
        count += 1
    print("Matched tables and metric files", count)


if __name__ == "__main__":
    if len(sys.argv) != 3:
        raise SystemExit("python src/replay.py NEW_OUTPUT_DIRECTORY CACHE_DIRECTORY")
    replay(Path(sys.argv[1]).resolve(), Path(sys.argv[2]).resolve())
