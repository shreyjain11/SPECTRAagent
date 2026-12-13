"""Freeze the external mean and verify its inputs directly from the measurement cache."""
from gate import *
def freeze(k):
    p=eligible(k)
    inputs=np.load(W/f'{k}_reference_used.npz')
    for name in phase_names(p,'reference'):
        assert np.array_equal(inputs[role_id(name)],p['roles'][name]) and len(inputs[role_id(name)])
    keys,ref,genes,basal,keep,ok=data(k)
    assert p['history']==keys['history']
    assert np.array_equal(p['genes'],genes)
    assert len(ref['history'])==len(keys['history'])
    assert np.array_equal(inputs['columns'],p['cols'])
    v=ref['history'].mean(axis=0)
    # Independent calculation of coherence with unchanged tie resolution.
    d=ref['history']
    n=len(d)
    energy=np.linalg.norm(d,axis=0)
    alt=np.abs(d.sum(axis=0))/np.maximum(energy*np.sqrt(n),1e-30)
    series=pd.read_csv(D/f'{k}-features.csv.gz')
    assert np.allclose(series.C,np.round(alt,3))
    name=E/f'{k}_baseline.json'
    receipt=dict(archive_rows=n,readouts=len(v),C_checked=len(alt),zero_energy=int((energy==0).sum()),
                 reference_members_sha256=wordhash(keys['history']),baseline_sha256=arrayhash(v),
                 controls=['c:0','c:1'],historical_array=arrayhash(d),
                 formula='Arithmetic mean of one delta per public history condition, before restricting readouts')
    if name.exists():
        assert {a:b for a,b in load(name).items() if a!='utc'}==receipt
        signed=np.load(R/f'{k}_direction.npz')['archive']
        assert np.array_equal(np.sign(v),signed)
    else:
        assert not (W/f'{k}_truth.npz').exists()
        dump(name,dict(utc=now(),**receipt))
    print(k,n,len(v),'archive checks complete')
if __name__=='__main__':freeze(sys.argv[1])
