"""Re-execute figures and notebooks in an extracted bundle with empty source caches."""
import argparse
from datetime import datetime, timezone
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
from zipfile import ZipFile


def utc():
    return datetime.now(timezone.utc).isoformat()


def checksum(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream,"sha256").hexdigest()


def payload(root):
    directories = ("data","figures","frozen","notebooks","results","scripts")
    paths = sorted(p for d in directories for p in (root/d).rglob("*") if p.is_file() and "__pycache__" not in p.parts)
    digest = hashlib.sha256()
    for p in paths:
        digest.update((str(p.relative_to(root))+"\t"+checksum(p)+"\n").encode())
    return digest.hexdigest()


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--archive",type=Path,required=True)
    cli.add_argument("--output",type=Path,required=True)
    args=cli.parse_args()
    result={"start_utc":utc(),"commands":[]}
    with tempfile.TemporaryDirectory(prefix="cellgemma-redistribution-") as tmp:
        work=Path(tmp)
        env={**os.environ,"AUDIT_SOURCE":str(work/"empty-source"),"AUDIT_WORK":str(work/"empty-work"),
             "PYTHONDONTWRITEBYTECODE":"1"}
        for key in ("AUDIT_SOURCE","AUDIT_WORK"):
            Path(env[key]).mkdir()
        with ZipFile(args.archive) as archive:
            assert archive.testzip() is None
            for entry in archive.namelist():
                parts=Path(entry).parts
                assert parts and parts[0]=="audit" and ".." not in parts
            archive.extractall(work)
        root=work/"audit"
        result["scientific_payload_sha256"]=payload(root)
        previous={p.name:checksum(p) for p in (root/"figures").iterdir() if p.suffix in (".svg",".png")}
        assert len(previous)==12
        for argv in (["scripts/verify_package.py"],["scripts/figures.py"],
                     ["scripts/notebooks.py","panels"],["scripts/notebooks.py","accuracy"]):
            begin=utc()
            subprocess.run([sys.executable,*argv],cwd=root,env=env,check=True)
            result["commands"].append({"command":"python "+" ".join(argv),"start_utc":begin,"end_utc":utc(),"returncode":0})
        for name,expected in previous.items():
            assert checksum(root/"figures"/name)==expected,name
        outputs={}
        for p in sorted((root/"notebooks").glob("*.ipynb")):
            cells=[c for c in json.loads(p.read_text())["cells"] if c["cell_type"]=="code"]
            assert [c["execution_count"] for c in cells]==list(range(1,len(cells)+1))
            outs=[o for c in cells for o in c["outputs"]]
            assert all(o["output_type"]!="error" for o in outs)
            images=sum("image/png" in o.get("data",{}) for o in outs)
            assert images>0
            outputs[p.name]={"executed_code_cells":len(cells),"embedded_png_outputs":images}
        result.update(end_utc=utc(),source_inputs_needed=bool(list(Path(env["AUDIT_SOURCE"]).iterdir())),
                      byte_identical_regenerated_figures=sorted(previous),notebooks=outputs,
                      scope="Fingerprint covers the original data, figures, frozen specifications, notebooks, results and scripts in the archive.")
        assert not result["source_inputs_needed"]
    args.output.write_text(json.dumps(result,indent=2)+"\n")
