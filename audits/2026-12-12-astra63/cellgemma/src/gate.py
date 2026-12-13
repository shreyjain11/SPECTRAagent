"""Build prospective coverage on the archive; no evaluated outcomes or forecasts."""
from membership import *
from scipy import stats
def levels(x,m):
    return np.minimum(m-1,np.floor((stats.rankdata(-x)-.5)*m/len(x)).astype(int))
def cosine(d):
    rms=np.sqrt(np.mean(d*d,axis=0))
    return np.round(np.abs(d.mean(axis=0))/np.maximum(1e-20,rms),3)
def ba(pred,truth):
    yy=np.sign(truth)
    pp=np.sign(pred)
    hit=.5+.5*pp*yy
    recall=[]
    for sign in [1,-1]:
        sel=(yy==sign)
        recall.append((hit*sel).sum(axis=-1)/np.maximum(1,sel.sum(axis=-1)))
    return (recall[0]+recall[1])*.5
def pilot(ref):
    d=ref['history']
    ctrl=ref['ctrl']
    rc=ref['rc']
    ans=[]
    # Held-out historical records, alternating controls, five blocks.
    for j in range(5):
        held=np.arange(len(d))%5==j
        tr=d[~held]+ctrl-rc[0]
        truth=d[held]+ctrl-rc[1]
        v=levels(cosine(tr),5)
        pred=tr.mean(axis=0)
        ans.extend(ba(pred[v==0],truth[:,v==0])-ba(pred[v==4],truth[:,v==4]))
    return float(np.std(ans,ddof=1))
def data(k):
    keys=load(W/f'{k}_keys.json')
    ref=dict(np.load(W/f'{k}_reference.npz'))
    assert all(arrayhash(a)==load(E/f'{k}_reference.json')['derived'][name] for name,a in ref.items())
    genes=np.array(keys['genes'])
    excluded=set().union(*assignments().values())
    keep=~np.isin(genes,list(excluded))
    basal=np.expm1(ref['ctrl'])
    ok=keep&(basal>=.25)
    return keys,ref,genes,basal,keep,ok
def summary(x,m):
    lv=levels(x,m)
    ans=[]
    for j in range(m):
        y=x[lv==j]
        ans.append(dict(level=j+1,n=len(y),min=float(y.min()),mean=float(y.mean()),median=float(np.median(y)),
            max=float(y.max()),distinct=len(set(y)),ties=len(y)-len(set(y))))
    return ans
def gate(k):
    assert (D/f'{k}-lock.json').exists()
    keys,ref,genes,basal,keep,ok=data(k)
    n=len(keys['test'])
    x=cosine(ref['history'])
    assert np.isfinite(x).all()
    assert len(set(genes))==len(genes)
    info=pd.DataFrame(dict(readout=[short(g) for g in genes],excluded_identity=~keep,basal=basal,eligible=ok,C=x))
    for m in [5,10]:
        info.loc[ok,f'level{m}']=levels(x[ok],m)+1
    info.loc[ok,'basal_level']=levels(basal[ok],10)+1
    info.loc[keep,'inclusive']=levels(x[keep],5)+1
    path=D/f'{k}-features.csv.gz'
    info.to_csv(path,index=False,float_format='%.9g',compression={'method':'gzip','mtime':0})
    primary=x[ok]
    fifths=summary(primary,5)
    tenths=summary(primary,10)
    sd=pilot({s:t[...,ok] for s,t in ref.items()})
    sda=0 if k=='A' else load(R/'A_stats.json')['main']['sd']
    plan=max(.105,sd,sda)
    critical=float(stats.t.ppf(.975,n-1))
    hw=critical*plan/np.sqrt(n)
    vals,counts=np.unique(primary,return_counts=True)
    def gaps(arr):return float(np.min(-np.diff([a['mean'] for a in arr])))
    criteria=dict(n=n>=80,history=len(keys['history'])>=100,distinct=len(vals)>=100,
                  range=bool(np.ptp(vals)>=.15),separation=gaps(fifths)>=.01 and gaps(tenths)>0,
                  size5=min(v['n'] for v in fifths)>=300,size10=min(v['n'] for v in tenths)>=120,
                  precision=bool(hw<=.025))
    out=dict(panel=k,utc=now(),eligible=all(criteria.values()),criteria=criteria,
           membership_sha256=sha(E/f'{k}_membership.json'),features_sha256=sha(path),lock_sha256=sha(D/f'{k}-lock.json'),
           measured=len(genes),readouts=int(ok.sum()),all_abundance=int(keep.sum()),resolution=.001,distinct=len(vals),
           tied_rows=int(counts[counts>1].sum()),max_tie=int(counts.max()),min=vals[0],max=vals[-1],gap5=gaps(fifths),gap10=gaps(tenths),
           independent_conditions_every_level=n,context=config(k)[0],history=len(keys['history']),
           reference_proxy_sd=sd,A_sd=sda,plan_sd=plan,planned_half_width=hw,approx_80pct=(critical+.842)*plan/np.sqrt(n),
           fifths=fifths,tenths=tenths,exposure='Reference and input only. All test conditions crossed with the same fixed readout groups. No test expression or target inference.')
    dump(D/f'{k}-gate.json',out)
    print(k,n,ok.sum(),sd,hw,gaps(fifths),criteria,flush=True)
    assert out['eligible'],criteria
def lock(k):
    assert k in ('A','B')
    assert not (W/f'{k}_truth.npz').exists()
    if k=='B':
        assert load(R/'A_stats.json')['supported']
        assert (D/'02-replication.md').exists()
    docs=['00-scout.md','01-contract.md']+(['02-replication.md'] if k=='B' else [])
    lockfile=D/f'{k}-lock.json'
    assert not lockfile.exists()
    dump(lockfile,dict(utc=now(),panel=k,documents={f:sha(D/f) for f in docs},
        implementation={f.name:sha(f) for f in sorted((ROOT/'src').glob('*.py'))},
        release_sha256=sha(E/'release.json'),exposure='Only public aggregates and screening metadata for this study, no scored cases or matrix outcomes.',
        **({'development':sha(R/'A_stats.json')} if k=='B' else {})))
if __name__=='__main__':
    if 'lock' in sys.argv:lock(sys.argv[1])
    else:gate(sys.argv[1])
