"""Verify each serialized model parameter against the pinned source tensors."""
import argparse
import hashlib
import json
import struct
from pathlib import Path

import gguf
import numpy as np


def verify(weights,model,path):
    r=gguf.GGUFReader(model)
    byname={t.name:t for t in r.tensors}
    m=gguf.get_tensor_name_map(gguf.MODEL_ARCH.GEMMA4,42)
    idx=json.loads((weights/"model.safetensors.index.json").read_text())["weight_map"]
    offset={}
    for name in set(idx.values()):
        with (weights/name).open("rb") as f:
            n=struct.unpack("<Q",f.read(8))[0]
            d=json.loads(f.read(n))
        offset[name]=(8+n,d)
    checked=[];mismatch=[]
    for k,part in idx.items():
        key=k+".weight" if k.endswith(("per_dim_scale","layer_scalar")) else k
        native=m.get_name(key,try_suffixes=(".weight",".bias",".scale"))
        t=byname[native]
        start,header=offset[part]; meta=header[k]
        assert meta["dtype"] in ("BF16","F32")
        dtype="<u2" if meta["dtype"]=="BF16" else "<f4"
        size=np.prod(meta["shape"],dtype=np.int64)
        src=np.memmap(weights/part,dtype=dtype,mode="r",offset=start+meta["data_offsets"][0],shape=(size,))
        got=t.data.ravel()
        success=True
        if t.tensor_type==gguf.GGMLQuantizationType.BF16:
            got=got.view("<u2")
        for off in range(0,size,1<<20):
            s=src[off:off+(1<<20)]
            if t.tensor_type==gguf.GGMLQuantizationType.F32 and meta["dtype"]=="BF16":
                s=(s.astype(np.uint32)<<16).view(np.float32)
            if not np.array_equal(s,got[off:off+len(s)]):
                success=False;break
        checked.append(native)
        if not success:mismatch.append([k,native])
    extra=sorted(set(byname)-set(checked))
    with model.open("rb") as f:sha=hashlib.file_digest(f,"sha256").hexdigest()
    doc={"source_revision":"6212145e0131d3744171739ea5232afc6aaa7c76","source_tensors":len(idx),
         "parameters_checked_in_full":len(checked),"numeric_mismatches":mismatch,
         "additional_derived_tensors":extra,"gguf_sha256":sha,
         "runtime":"https://github.com/ggml-org/llama.cpp/tree/756aea708","precision":"BF16 matrices, lossless F32 upcast for vectors"}
    path.write_text(json.dumps(doc,indent=2)+"\n")
    assert not mismatch and extra==["rope_freqs.weight"]


if __name__=="__main__":
    a=argparse.ArgumentParser(description=__doc__)
    for key in ("weights","model","output"):a.add_argument(key,type=Path)
    args=a.parse_args();verify(args.weights,args.model,args.output)
