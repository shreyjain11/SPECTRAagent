"""Run both shipped notebooks with an isolated kernel and retain embedded outputs."""

import os
from pathlib import Path
import sys
import tempfile
import nbformat
from nbclient import NotebookClient
from common import ROOT, CACHE


def main():
    for name in ("01_expression", "02_variants"):
        path = ROOT / "notebooks" / (name + ".ipynb")
        notebook = nbformat.read(path, as_version=4)
        with tempfile.TemporaryDirectory(prefix="ag2-kernel-") as tmp:
            tmp = Path(tmp)
            # Register this interpreter in a temporary kernelspec. No machine path is saved in the notebook.
            import json

            kernel = tmp / "kernels" / "ag2audit"
            kernel.mkdir(parents=True)
            (kernel / "kernel.json").write_text(
                json.dumps(
                    dict(
                        argv=[
                            sys.executable,
                            "-m",
                            "ipykernel_launcher",
                            "-f",
                            "{connection_file}",
                        ],
                        display_name="Python 3",
                        language="python",
                    )
                )
            )
            os.environ["JUPYTER_PATH"] = str(tmp)
            os.environ["JUPYTER_RUNTIME_DIR"] = str(tmp / "runtime")
            os.environ["IPYTHONDIR"] = str(tmp / "ipython")
            os.environ["MPLCONFIGDIR"] = str(CACHE / "mpl")
            os.environ["PYDEVD_DISABLE_FILE_VALIDATION"] = "1"
            client = NotebookClient(
                notebook,
                timeout=240,
                kernel_name="ag2audit",
                resources={"metadata": {"path": str(ROOT)}},
                record_timing=False,
            )
            client.execute()
        notebook.metadata.kernelspec = dict(
            name="python3", display_name="Python 3", language="python"
        )
        nbformat.write(notebook, path)
        print(
            name,
            "executed",
            sum(c.cell_type == "code" for c in notebook.cells),
            "code cells",
        )


if __name__ == "__main__":
    main()
