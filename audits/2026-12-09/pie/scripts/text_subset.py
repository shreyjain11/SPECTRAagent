"""Lossless byte-range retrieval of the frozen candidates' original NCBI text tokens."""
import argparse, concurrent.futures, hashlib, io, time
import numpy as np
import pandas as pd
import requests
import yaml
from common import *
from fetch import tree

def get_range(start, end):
    base=url("source","ncbi_text/embeddings.npy")
    for i in range(4):
        try:
            with requests.get(base+f"?audit_range={start}-{end}",headers={"Range":f"bytes={start}-{end}","Accept-Encoding":"identity"},timeout=(12,75),stream=True) as r:
                r.raise_for_status()
                assert r.status_code==206 and r.headers["Content-Range"].startswith(f"bytes {start}-{end}/")
                out=r.content
                assert len(out)==end-start+1
                return out
        except (requests.RequestException,AssertionError):
            if i==3: raise
            time.sleep(1+i)

def run(study):
    data=pd.read_csv(CACHE/"panel_private.csv",keep_default_na=False)
    query=set(data.loc[data.study==study,"gene"])
    original=CACHE/"source/ncbi_text"; out=CACHE/("text_"+study)
    out.mkdir(exist_ok=True)
    m=read(original/"meta.json"); ids={g:i for i,g in enumerate(m["keys"])}
    code=Path(os.environ["PIE_CODE"])
    aliases=yaml.safe_load((code/"src/pie/sources/curated_aliases.yaml").read_text())["ncbi_text"]
    keys={g if g in ids else aliases.get(g) for g in query}
    idx=sorted(ids[g] for g in keys if g in ids)
    offsets=np.load(original/"offsets.npy")
    header=io.BytesIO(get_range(0,255)); ver=np.lib.format.read_magic(header)
    shape,fort,dtype=np.lib.format.read_array_header_1_0(header)
    assert ver==(1,0) and not fort and shape==(int(offsets[-1]),m["dim"]) and dtype==np.dtype("float16")
    rowbytes=m["dim"]*dtype.itemsize; offset=header.tell()
    bounds=[(offset+int(offsets[i])*rowbytes,offset+int(offsets[i+1])*rowbytes) for i in idx]
    cum=np.r_[0,np.cumsum([offsets[i+1]-offsets[i] for i in idx])]
    tmp=out/"embeddings.partial.npy"
    arr=np.lib.format.open_memmap(tmp,mode="w+",dtype=dtype,shape=(int(cum[-1]),m["dim"]))
    groups=[]
    for j,(a,b) in enumerate(bounds):
        if groups and a-bounds[groups[-1][-1]][1]<512000 and b-bounds[groups[-1][0]][0]<16*2**20:
            groups[-1].append(j)
        else: groups.append([j])
    def fill(group):
        a=bounds[group[0]][0];b=bounds[group[-1]][1]
        data=get_range(a,b-1)
        checks=[]
        for j in group:
            start,end=bounds[j]
            part=memoryview(data)[start-a:end-a]
            arr[cum[j]:cum[j+1]]=np.frombuffer(part,dtype=dtype).reshape(-1,m["dim"])
            checks.append((idx[j],hashlib.sha256(part).hexdigest()))
        return checks
    with concurrent.futures.ThreadPoolExecutor(12) as ex:
        chunks=[it for one in ex.map(fill,groups) for it in one]
    arr.flush();del arr
    tmp.replace(out/"embeddings.npy")
    m["keys"]=[m["keys"][i] for i in idx]
    save(out/"meta.json",m);np.save(out/"offsets.npy",cum)
    save(EVIDENCE/("tokens_"+study+".json"),{"original_url":url("source","ncbi_text/embeddings.npy"),
        "lfs_sha256":tree("source")["ncbi_text/embeddings.npy"]["lfs"]["oid"],"range_read":True,
        "query_identities":len(query),"resolved_unique_keys":len(idx),"missing_identities":sum(g not in ids and aliases.get(g) not in ids for g in query),
        "subset_bytes":(out/"embeddings.npy").stat().st_size,"subset_sha256":sha(out/"embeddings.npy"),
        "ordered_input_row_and_sha256":chunks})
    print(study,len(idx),len(groups),(out/"embeddings.npy").stat().st_size,flush=True)
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("study",choices=["A","B"]);run(p.parse_args().study)
