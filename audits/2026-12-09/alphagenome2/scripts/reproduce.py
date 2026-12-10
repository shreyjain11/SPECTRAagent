"""Rebuild the analysis from public sources, or replay compact numerical evidence."""

import argparse
import os
import subprocess
import sys
from common import ROOT, CACHE, B_URL


def run(script, *args):
    env = dict(os.environ)
    env.setdefault("MPLCONFIGDIR", str(CACHE / "mpl"))
    env.setdefault("OPENBLAS_NUM_THREADS", "1")
    env.setdefault("VECLIB_MAXIMUM_THREADS", "1")
    subprocess.run(
        [sys.executable, str(ROOT / "scripts" / script), *map(str, args)],
        cwd=ROOT,
        env=env,
        check=True,
    )


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("mode", choices=["compact", "full"])
    a = parser.parse_args()
    if a.mode == "full":
        # Stage metadata and the original source-linkage fingerprints without reading B's expression values.
        run("b_cells.py", "metadata")
        run("panel.py")
        run("expression.py", "A")
        run("expression.py", "release")
        run("get_large.py", B_URL, CACHE / "femur.h5ad", 3054425328)
        run("b_cells.py", "measure", "--file", CACHE / "femur.h5ad")
        run("expression.py", "B")
        run("variants.py", "retrieve")
        run("variants.py", "gate")
        run("variants.py", "score")
        run("verify.py", "--sources")
        run("review_diagnostics.py")
    else:
        run("verify.py")
    run("figures.py")


if __name__ == "__main__":
    main()
