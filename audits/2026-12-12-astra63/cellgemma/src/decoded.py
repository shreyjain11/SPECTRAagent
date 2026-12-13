"""Archive exact decoded forecasts in anonymous feature order, never raw cell profiles."""
from recheck import *
def check(k):
    out=np.load(R/f'{k}_decoded.npz',allow_pickle=False)
    signs=np.load(R/f'{k}_direction.npz',allow_pickle=False)
    f=pd.read_csv(D/f'{k}-features.csv.gz')
    use=f.eligible.to_numpy()
    assert np.array_equal(out['cases'],signs['cases'])
    rec=[]
    for cap,t,key in [(256,'generation','model'),(1024,'long','long')]:
        df=pd.read_csv(E/f'{k}_{t}.csv',dtype={'case':str})
        x=out[key].T
        assert np.array_equal(df.case,signs['cases'][:len(x)])
        assert x.shape==(len(df),len(f)) and np.array_equal(np.sign(x),signs[key])
        assert list(df.output_sha256)==[hashlib.sha256(r.tobytes()).hexdigest() for r in x]
        v=(np.sign(x[:,use])==signs['prior'][use])
        rec.append(dict(panel=k,cap=cap,n=len(df),compared=v.size,equal=int(v.sum()),
                        same_fraction=float(v.mean()),all_output_digests_matched=True))
    return rec
def export(k):
    from sources import W
    opts={'cases':np.load(R/f'{k}_direction.npz')['cases']}
    for cap,key in [(256,'model'),(1024,'long')]:
        opts[key]=np.ascontiguousarray(np.load(W/f'{k}_model_{cap}.npz')['pred'].T)
    np.savez_compressed(R/f'{k}_decoded.npz',**opts)
    return check(k)
if __name__=='__main__':
    import sys
    rows=[]
    for k in 'AB':
        rows+=export(k) if 'export' in sys.argv else check(k)
    frame=pd.DataFrame(rows)
    if 'export' in sys.argv:frame.to_csv(R/'decoding.csv',index=False)
    print(frame.to_string(index=False))
