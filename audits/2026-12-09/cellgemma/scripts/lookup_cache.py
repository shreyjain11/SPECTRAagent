"""Verified on-demand reads of the checkpoint's large, row-indexed embedding table.

The complete canonical file is hashed once when producing the chunk manifest.
Every row consumed by the model is asserted available and verified. All other
parameters are complete canonical files. This optional path reduces network I/O.
"""
import argparse
import concurrent.futures
import hashlib
import json
import os
import struct
import time
import urllib.request
from pathlib import Path

NAME="model-00002-of-00003.safetensors"
DIGEST="1169c1e380b2058920ef491f7d2ce07349d29ff0d7e8b7d628b65a287eeed088"
URL="https://huggingface.co/google/cellgemma-e4b/resolve/6212145e0131d3744171739ea5232afc6aaa7c76/"+NAME
ROWS=64
BYTES=2*10752


def manifest(weights,dest):
    path=weights/NAME
    with path.open("rb") as f:
        head=f.read(8); n=struct.unpack("<Q",head)[0]; head+=f.read(n)
        obj=json.loads(head[8:]); assert obj["model.embed_tokens_per_layer.weight"]["shape"]==[282240,10752]
        hasher=hashlib.sha256(head); hashes=[]
        while data:=f.read(ROWS*BYTES):
            hashes.append(hashlib.sha256(data).hexdigest());hasher.update(data)
    assert hasher.hexdigest()==DIGEST
    dest.write_text(json.dumps(dict(header=head.hex(),row_bytes=BYTES,rows_per_block=ROWS,
               source_sha256=DIGEST,size=path.stat().st_size,hashes=hashes)))
    

class Lookup:
    def __init__(self,folder,proof):
        self.folder=folder; folder.mkdir(parents=True,exist_ok=True)
        meta=json.loads(proof.read_text())
        assert meta["source_sha256"]==DIGEST and meta["row_bytes"]==BYTES
        self.head=bytes.fromhex(meta["header"]);self.total=meta["size"];self.hashes=meta["hashes"]
        self.path=folder/NAME
        self.ready=folder/"verified-blocks.txt"
        self.known=set()
        if not self.path.exists():
            fd=os.open(self.path,os.O_RDWR|os.O_CREAT|os.O_EXCL,0o644)
            os.ftruncate(fd,self.total);os.pwrite(fd,self.head,0);os.close(fd)
        with self.path.open("rb") as f:
            assert f.read(len(self.head))==self.head
            if self.ready.exists():
                for k in map(int,self.ready.read_text().split()):
                    off,size=self.bounds(k);f.seek(off)
                    assert hashlib.sha256(f.read(size)).hexdigest()==self.hashes[k];self.known.add(k)
        self.seen=set()
        
    def bounds(self,k):
        off=len(self.head)+k*ROWS*BYTES
        return off,min(ROWS*BYTES,self.total-off)
    
    def get(self,k):
        off,n=self.bounds(k);end=off+n-1
        for i in range(4):
            try:
                req=urllib.request.Request(f"{URL}?lookup_block={k}&attempt={i}",headers={"Range":f"bytes={off}-{end}"})
                with urllib.request.urlopen(req,timeout=60) as r:
                    assert r.headers.get("Content-Range")==f"bytes {off}-{end}/{self.total}"
                    data=r.read()
                assert len(data)==n and hashlib.sha256(data).hexdigest()==self.hashes[k]
                fd=os.open(self.path,os.O_RDWR)
                try:
                    assert os.pwrite(fd,data,off)==n
                finally:os.close(fd)
                return k
            except Exception:
                if i==3:raise
                time.sleep(i+1)
    
    def ensure(self,blocked):
        missing=set(blocked)-self.known
        if missing:
            with concurrent.futures.ThreadPoolExecutor(8) as pool,self.ready.open("a") as f:
                for k in pool.map(self.get,sorted(missing)):
                    f.write(f"{k}\n");f.flush();self.known.add(k)
        return missing

    def hook(self,module,inputs):
        import numpy as np
        import torch
        ids=inputs[0].detach().unique().cpu().tolist()
        blocks={i//ROWS for i in ids}
        newly=self.ensure(blocks)
        if newly:
            with self.path.open("rb") as f,torch.no_grad():
                for b in newly:
                    off,n=self.bounds(b);f.seek(off)
                    bits=np.frombuffer(f.read(n),dtype="<u2").copy().reshape(-1,10752)
                    rows=torch.from_numpy(bits).view(torch.bfloat16)
                    module.weight[b*ROWS:b*ROWS+len(rows)].copy_(rows.to(module.weight.device))
        assert blocks<=self.known
        self.seen.update(ids)


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__);cli.add_argument("action",choices=["manifest","prime"])
    cli.add_argument("weights",type=Path);cli.add_argument("proof",type=Path)
    cli.add_argument("--prompt-ids",type=Path);args=cli.parse_args()
    if args.action=="manifest":manifest(args.weights,args.proof)
    else:
        c=Lookup(args.weights,args.proof)
        ids=set(json.loads(args.prompt_ids.read_text()))
        ids.update(range(262144,282240))
        c.ensure({i//ROWS for i in ids})
        print("verified blocks",len(c.known))
