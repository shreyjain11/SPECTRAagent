"""Independently check the inference host's full model against the pinned Hub tree."""
import argparse
import hashlib
import json
from pathlib import Path

from download import MODEL


def verify(folder, tree):
    entries={x["path"]:x for x in json.loads(tree.read_text())}
    files=["config.json","generation_config.json","tokenizer.json","tokenizer_config.json",
           "model.safetensors.index.json","kg_sentences.json"]
    files.extend(f"model-{i:05d}-of-00003.safetensors" for i in (1,2,3))
    evidence={}
    for name in files:
        p=folder/name
        size=p.stat().st_size
        data=entries[name]
        assert size==data["size"]
        with p.open("rb") as f:
            sha=hashlib.file_digest(f,"sha256").hexdigest()
        if "lfs" in data:
            assert sha==data["lfs"]["oid"]
            binding="LFS SHA-256"
        else:
            checksum=hashlib.sha1(b"blob "+str(size).encode()+b"\0"+p.read_bytes()).hexdigest()
            assert checksum==data["oid"]
            binding="Git blob SHA-1 and file size"
        evidence[name]={"bytes":size,"sha256":sha,"publisher_binding":binding}
    return {"model":"google/cellgemma-e4b","commit":MODEL,"inventory":f"https://huggingface.co/api/models/google/cellgemma-e4b/tree/{MODEL}?recursive=true&expand=false",
            "full_weight_shards_verified":3,"all_requested_files_match":True,"files":evidence}


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--weights",type=Path,required=True)
    cli.add_argument("--tree",type=Path,required=True)
    cli.add_argument("--output",type=Path,required=True)
    a=cli.parse_args()
    a.output.write_text(json.dumps(verify(a.weights,a.tree),indent=2)+"\n")
