"""Project K562 cell-count metadata from the pinned, checksum-verified DE file for portable scoring."""
import pyarrow.parquet as pq
from common import *

def project():
    path=CACHE/"A/de/K562.parquet"
    assert sha(path)==read(CACHE/"receipts/A/de/K562.parquet.json")["sha256"]
    answer={}
    for batch in pq.ParquetFile(path).iter_batches(batch_size=262144,columns=["target","target_ncells"]):
        for g,n in batch.to_pandas().drop_duplicates().itertuples(index=False,name=None):
            assert answer.get(g,n)==n;answer[g]=int(n)
    target=CACHE/"cell_counts/k562.json";save(target,answer)
    save(EVIDENCE/"cell_count_projection_k562.json",{"url":url("A","de/K562.parquet"),
        "source_sha256":sha(path),"rows_with_count":len(answer),"counts_sha256":sha(target),"columns":["target","target_ncells"]})
if __name__=="__main__":project()
