"""Fingerprint the complete Python source and configuration tree used for inference."""
import hashlib
import importlib.metadata
import json
import os
import platform
from pathlib import Path
from common import CODE, sha
def record():
    src=Path(os.environ["PIE_CODE"])/"src/pie"
    files=sorted(p for p in src.rglob("*") if p.is_file() and "__pycache__" not in p.parts and p.suffix!=".pyc")
    assert any(p.name=="predict.py" for p in files)
    h=hashlib.sha256()
    for p in files:
        h.update(str(p.relative_to(src)).encode()+b"\0"+bytes.fromhex(sha(p)))
    out={"code_revision":CODE,"tree_sha256":h.hexdigest(),"file_count":len(files),
       "algorithm":"SHA-256 of sorted UTF-8 relative names, NUL and binary SHA-256 of each file under src/pie; Python bytecode excluded.",
       "python":platform.python_version(),"platform":platform.system(),"architecture":platform.machine(),
       "packages":{p:importlib.metadata.version(p) for p in ["torch","numpy","scipy","lightning","pydantic","pyarrow"]}}
    print(json.dumps(out,sort_keys=True,indent=2))
if __name__=="__main__":record()
