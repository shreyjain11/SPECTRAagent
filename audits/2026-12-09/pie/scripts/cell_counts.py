"""Read only two metadata columns of the large, immutable Orion DE parquet files."""
from concurrent.futures import ThreadPoolExecutor
import hashlib,os,struct,time
import pyarrow.parquet as pq
import requests
from common import *
from fetch import tree

def fetch_counts(ctx):
    assert (EVIDENCE/"release_B.json").exists()
    path="de/"+ctx+".parquet"
    base=url("B",path); meta=tree("B")[path];size=meta["size"]
    dest=CACHE/"cell_counts";dest.mkdir(exist_ok=True)
    if (dest/(ctx+".json")).exists():return
    def read_slice(a,b):
        for attempt in range(3):
            try:
                with requests.get(base+f"?count_slice={a}-{b}",headers={"Range":f"bytes={a}-{b}"},timeout=(12,75)) as r:
                    r.raise_for_status()
                    assert r.status_code==206 and r.headers["Content-Range"].startswith(f"bytes {a}-{b}/{size}")
                    data=r.content;assert len(data)==b-a+1
                    return data
            except (requests.RequestException,AssertionError):
                if attempt==2:raise
                time.sleep(attempt+1)
    last=read_slice(size-8,size-1);assert last[4:]==b"PAR1"
    start=size-8-struct.unpack("<I",last[:4])[0]
    foot=read_slice(start,size-9)+last
    sparse=dest/(ctx+".metadata-projection.partial")
    with sparse.open("w+b") as f:
        f.write(b"PAR1");f.seek(start);f.write(foot);f.flush()
        pf=pq.ParquetFile(sparse);pages=set();cols=["target","target_ncells"]
        for g in range(pf.num_row_groups):
            r=pf.metadata.row_group(g)
            for name in cols:
                col=r.column(pf.schema.names.index(name))
                loc=col.dictionary_page_offset if col.has_dictionary_page else col.data_page_offset
                pages.add((loc,loc+col.total_compressed_size-1))
        # Each requested region covers exact compressed pages of a permitted column.
        def fill(p):
            a,b=p;raw=read_slice(a,b);assert os.pwrite(f.fileno(),raw,a)==len(raw)
            return hashlib.sha256(raw).digest()
        cap=hashlib.sha256()
        with ThreadPoolExecutor(12) as ex:
            for h in ex.map(fill,sorted(pages)):cap.update(h)
        counts={}
        for batch in pf.iter_batches(batch_size=262144,columns=cols):
            for g,n in batch.to_pandas().drop_duplicates().itertuples(index=False,name=None):
                if g in counts:assert counts[g]==n
                counts[g]=int(n)
        pf.close()
    save(dest/(ctx+".json"),counts)
    save(EVIDENCE/("cell_count_projection_"+ctx+".json"),{"original":base,"bytes_upstream":size,"lfs_sha256":meta["lfs"]["oid"],
        "footer_sha256":hashlib.sha256(foot).hexdigest(),"columns":cols,"identities":len(counts),"compressed_ranges":len(pages),
        "bytes_read":len(foot)+sum(b-a+1 for a,b in pages),"ordered_range_digest":cap.hexdigest(),"counts_sha256":sha(dest/(ctx+".json"))})
    sparse.unlink()
if __name__=="__main__":
    for context in ["hct116","hek293t"]:fetch_counts(context)
