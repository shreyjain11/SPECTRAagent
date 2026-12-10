"""Download large pinned releases by HTTP range, assemble complete originals and verify their LFS digests."""
from concurrent.futures import ThreadPoolExecutor
from argparse import ArgumentParser
import os
import time
import requests
from common import CACHE, save, sha, url
from fetch import jobs, tree

def acquire(repo, name, workers=12, tag="range-part"):
    entry=tree(repo)[name];size=entry["size"];expected=entry["lfs"]["oid"]
    path=CACHE/repo/name
    path.parent.mkdir(exist_ok=True,parents=True)
    record=CACHE/"receipts"/repo/(name+".json")
    if path.is_file() and path.stat().st_size==size and sha(path)==expected:
        save(record,{"repo":repo,"path":name,"url":url(repo,name),"bytes":size,"sha256":expected,"verified_against":"HF LFS SHA-256"})
        return
    work=path.with_suffix("."+tag)
    block=8*1024**2
    with work.open("w+b") as dest:
        dest.truncate(size)
        def part(start):
            end=min(start+block,size)-1
            for attempt in range(5):
                try:
                    with requests.get(url(repo,name)+f"?pie_verify={start}-{end}",headers={"Range":f"bytes={start}-{end}","Accept-Encoding":"identity"},timeout=(15,120)) as r:
                        r.raise_for_status()
                        assert r.status_code==206 and r.headers["Content-Range"]==f"bytes {start}-{end}/{size}"
                        data=r.content
                    assert len(data)==end-start+1 and os.pwrite(dest.fileno(),data,start)==len(data)
                    return
                except (requests.RequestException,AssertionError,OSError):
                    if attempt==4:raise
                    time.sleep(attempt+1)
        with ThreadPoolExecutor(workers) as pool:
            for n,_ in enumerate(pool.map(part,range(0,size,block)),1):
                if n%50==0:print(name,n,"verified-size ranges received",flush=True)
    assert sha(work)==expected
    work.replace(path)
    save(record,{"repo":repo,"path":name,"url":url(repo,name),"bytes":size,"sha256":expected,"verified_against":"HF LFS SHA-256","retrieval":"complete file via bounded HTTP ranges"})
    print(name,size,"SHA-256 verified",flush=True)
if __name__=="__main__":
    args=ArgumentParser();args.add_argument("stage",choices=["B_score","K562_counts"])
    args.add_argument("--only",choices=["lfc_true.npy","fdr.npy","tested.npy"]);args.add_argument("--workers",type=int,default=12)
    options=args.parse_args();stage=options.stage
    requested=jobs("B_score") if stage=="B_score" else [("A","de/K562.parquet")]
    for repo,name in sorted(requested,key=lambda it:tree(it[0])[it[1]]["size"]):
        if options.only and not name.endswith("/"+options.only):continue
        acquire(repo,name,workers=options.workers,tag="individual-range-part" if options.only else "range-part")
