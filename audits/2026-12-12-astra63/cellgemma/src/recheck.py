"""Portable score recomputation without a model, raw data, private paths or network."""
from pathlib import Path
import hashlib,json
import numpy as np
import pandas as pd
from scipy import stats
ROOT=Path(__file__).resolve().parents[1]
D,R,E=ROOT/'design',ROOT/'results',ROOT/'evidence'
def read(path):return json.loads(path.read_text())
def sh(path):return hashlib.sha256(path.read_bytes()).hexdigest()
def balanced(pred,truth):
    arr=[]
    for s in (1,-1):
        mask=truth==s
        # True positives receive 1 and abstentions receive half.
        arr.append((((pred==s)+.5*(pred==0))*mask).sum(-1)/mask.sum(-1))
    return (arr[0]+arr[1])/2
def interval(v):
    margin=stats.t.ppf(.975,len(v)-1)*np.std(v,ddof=1)/np.sqrt(len(v))
    return [v.mean(),v.mean()-margin,v.mean()+margin]
def recompute(k,verbose=False):
    stat=read(R/f'{k}_stats.json')
    gate=read(D/f'{k}-gate.json')
    lock=read(D/f'{k}-lock.json')
    assert gate['eligible'] and sh(D/f'{k}-lock.json')==gate['lock_sha256']
    assert sh(D/f'{k}-features.csv.gz')==gate['features_sha256']
    for doc,h in lock['documents'].items():assert sh(D/doc)==h
    assert sh(E/f'{k}_membership.json')==gate['membership_sha256']
    ids=pd.read_csv(E/f'{k}_generation.csv',dtype={'case':str})
    f=pd.read_csv(D/f'{k}-features.csv.gz')
    sub=f.eligible.to_numpy()
    scores=pd.read_csv(R/f'{k}_scores.csv.gz',dtype={'case':str})
    saved=pd.read_csv(R/f'{k}_curve.csv')
    compact=np.load(R/f'{k}_direction.npz',allow_pickle=False)
    assert np.array_equal(compact['cases'],ids.case)
    y=compact['truth'][:,sub]
    p=compact['model'][:,sub]
    verify=[]
    methods={'CellGemma':p,'Archive mean':compact['archive'][sub],
             'Packaged prior':compact['prior'][sub],'Zero':np.zeros(y.shape[1]),
             'Rotated':np.roll(p,1,axis=0)}
    for grid in [5,10]:
        x=f.C.to_numpy()[sub]
        lv=1+np.floor((stats.rankdata(-x)-.5)*grid/len(x)).astype(int)
        assert (lv==f.loc[sub,'level'+str(grid)].to_numpy()).all()
        for name,a in methods.items():
            arr=[]
            vals=scores[(scores.method==name)&(scores.grid==grid)]
            for j in range(1,grid+1):
                hit=balanced(a[...,lv==j],y[:,lv==j])
                tab=vals[vals.level==j]
                assert np.array_equal(ids.case,tab.case)
                np.testing.assert_allclose(hit,tab.BA,atol=2e-14)
                row=saved[(saved.method==name)&(saved.level==j)&(saved.metric=='BA')&(saved.grid==grid)]
                np.testing.assert_allclose(interval(hit),row[['mean','lo','hi']].iloc[0],atol=2e-14)
                arr.append(hit)
            if grid==5:
                v=interval(arr[0]-arr[-1])
                np.testing.assert_allclose(v,[stat['contrasts'][name][t] for t in ['mean','lo','hi']],atol=1e-13)
                verify.append(dict(panel=k,method=name,conditions=len(y),readouts=int(sub.sum()),difference=v[0],lower=v[1],upper=v[2]))
    for label,aa,yy in [('long',compact['long'][:,sub],y[:12]),('half1',p,compact['halves'][0,:,sub].T),
                        ('half2',p,compact['halves'][1,:,sub].T),('median_offset',p,compact['median'])]:
        v=f.loc[sub,'level5'].to_numpy()
        d=balanced(aa[:,v==1],yy[:,v==1])-balanced(aa[:,v==5],yy[:,v==5])
        np.testing.assert_allclose(interval(d),[stat['controls'][label][t] for t in ['mean','lo','hi']],atol=2e-14)
    if verbose:print(f"{k}  Verified {len(scores):,} condition × method × level rows plus longer generations and both halves.")
    return pd.DataFrame(verify)
def check_files():
    manifest=ROOT/'checksums.json'
    if manifest.exists():
        for name,item in read(manifest).items():
            assert sh(ROOT/name)==item['sha256'],name
if __name__=='__main__':
    check_files()
    for k in 'AB':
        if (R/f'{k}_stats.json').exists():print(recompute(k,True).round(4).to_string(index=False))
