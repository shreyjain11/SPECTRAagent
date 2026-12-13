"""Retrieve sample-size covariates only, by column chunk. No DE values."""
from fetch import *
import pyarrow.parquet as pq
import struct
def gather(n,k):
    info=index(n)[k]
    z=info['size']
    u=url(n,k)
    path=work/n/(Path(k).stem+'-depth')
    path.mkdir(exist_ok=True)
    def portion(a,b):
        dest=path/f'{a}_{b}'
        if not dest.exists():
            buf=get(u,a,b)
            assert len(buf)==b-a
            dest.write_bytes(buf)
        return dest.read_bytes()
    end=portion(z-65536,z)
    size=struct.unpack('<I',end[-8:-4])[0]+8
    foot=end[-size:] if size<=len(end) else portion(z-size,z)
    meta=pq.read_metadata(io.BytesIO(b'PAR1'+foot))
    names=['target','target_ncells','ref_ncells']
    spans=[]
    for i in range(meta.num_row_groups):
        rg=meta.row_group(i)
        for col in names:
            c=rg.column(meta.schema.names.index(col))
            start=c.dictionary_page_offset if c.has_dictionary_page else c.data_page_offset
            if spans and spans[-1][1]==start:spans.pop(); start0=previous
            else:start0=start
            previous=start0
            spans.append((start0,start+c.total_compressed_size))
    print(k,'byte ranges',len(spans),'bytes',sum(b-a for a,b in spans),flush=True)
    dest=path/'partial'
    with dest.open('wb') as f:
        f.write(b'PAR1')
        f.seek(z-size)
        f.write(foot)
        with futures.ThreadPoolExecutor(5) as pool:
            for (a,b),buf in zip(spans,pool.map(lambda ab:portion(*ab),spans),strict=True):
                f.seek(a)
                f.write(buf)
    # Chunked, unique counts per target, no experimental expression columns.
    import pandas as pd
    pqf=pq.ParquetFile(dest)
    df=pd.concat([b.to_pandas().drop_duplicates() for b in pqf.iter_batches(262144,columns=names)]).drop_duplicates()
    assert not df.target.duplicated().any() and df.target_ncells.min()>0
    df.to_csv(path/'counts.csv',index=False)
    return dict(url=u,columns=names,rows=meta.num_rows,unique=len(df),groups=meta.num_row_groups,
        control_sizes=list(map(int,df.ref_ncells.unique())),counts_sha=digest(path/'counts.csv'),
        footer_sha=sha(foot),slices_sha=sha(json.dumps([(a,b,digest(path/f'{a}_{b}')) for a,b in spans]).encode()))
if __name__=='__main__':
    panel=sys.argv[1]
    files=['K562'] if panel=='A' else ['hct116','hek293t']
    save(ev/f'depth_{panel}.json',{k:gather(datasets[panel],f'de/{k}.parquet') for k in files})
