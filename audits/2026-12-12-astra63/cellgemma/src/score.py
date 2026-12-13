"""Evaluate complete locked panels; no target ranking outputs."""
from gate import *
from generate import verify_outputs

SEED=20261209
def interval(v):
    v=np.asarray(v,float)
    v=v[np.isfinite(v)]
    assert len(v)>1
    mu=float(v.mean())
    sd=float(v.std(ddof=1))
    w=float(stats.t.ppf(.975,len(v)-1)*sd/np.sqrt(len(v)))
    return dict(n=len(v),mean=mu,lo=mu-w,hi=mu+w,half_width=w,sd=sd)
def paired(v):
    out=interval(v)
    rng=np.random.default_rng(SEED)
    q=np.quantile(np.mean(rng.choice(v,(10000,len(v))),axis=1),[.025,.975])
    out.update(bootstrap95=q.tolist(),leave_one_range=[float((v.sum()-u)/(len(v)-1)) for u in (v.max(),v.min())])
    return out
def corr(a,b):
    a=a-a.mean(axis=-1,keepdims=True)
    b=b-b.mean(axis=-1,keepdims=True)
    den=np.sqrt((a*a).sum(axis=-1)*(b*b).sum(axis=-1))
    return np.divide((a*b).sum(axis=-1),den,out=np.full(b.shape[0],np.nan),where=den>0)
def direction(pred,y):
    return (.5+.5*np.sign(pred)*np.sign(y)).mean(axis=-1)
def recall(pred,y,s):
    ok=np.sign(y)==s
    return ((.5+.5*np.sign(pred)*s)*ok).sum(axis=1)/np.maximum(1,ok.sum(axis=1))
def contrast(pred,y,lv,fn=ba,extra=None):
    lo,hi=lv==0,lv==4
    if extra is not None:
        lo=lo&extra
        hi=hi&extra
    return fn(pred[...,lo],y[...,lo])-fn(pred[...,hi],y[...,hi])
def gradient(P):
    m=P.shape[1]
    x=np.linspace(.5,-.5,m)
    return P@x/(x@x)
def bylevel(pred,y,lv,m,fun=ba):
    return np.column_stack([fun(pred[...,lv==j],y[...,lv==j]) for j in range(m)])
def maskcheck(p,y,mask):
    s=np.sign(p)
    t=np.sign(y)
    out=[]
    for sign in [-1,1]:
        ok=mask&(t==sign)
        assert ok.sum(axis=1).min()>0
        out.append(((.5+.5*s*sign)*ok).sum(axis=1)/ok.sum(axis=1))
    return .5*(out[0]+out[1])
def score(k):
    audit(k,True)
    gate=load(D/f'{k}-gate.json')
    assert gate['eligible'] and gate['features_sha256']==sha(D/f'{k}-features.csv.gz')
    for doc,h in load(D/f'{k}-lock.json')['documents'].items():assert sha(D/doc)==h
    keys,ref,genes,basal,keep,ok=data(k)
    info=pd.read_csv(D/f'{k}-features.csv.gz')
    assert list(info.readout)==[short(g) for g in genes]
    assert np.array_equal(info.eligible,ok) and np.allclose(info.C,cosine(ref['history']))
    C=info.C.to_numpy()[ok]
    def lv(col,which=ok):
        return info.loc[which,col].to_numpy().astype(int)-1
    l5,l10,dec=lv('level5'),lv('level10'),lv('basal_level')
    assert np.array_equal(l5,levels(C,5)) and np.array_equal(l10,levels(C,10))
    cases=[short(g) for g in keys['test']]
    n=len(cases)
    truth=np.load(W/f'{k}_truth.npz')
    Y=truth['truth']
    halves=truth['half']
    null=truth['null']
    output=np.load(W/f'{k}_model_256.npz')
    P=output['pred'].astype(float)
    prior=output['prior'].astype(float)
    external=ref['history'].mean(axis=0)
    same=np.roll(P,1,axis=0)
    long=np.load(W/f'{k}_model_1024.npz')['pred'].astype(float)
    assert P.shape==Y.shape==(n,len(genes))
    y=Y[:,ok]
    p=P[:,ok]
    h=halves[:,:,ok]
    methods={'CellGemma':P,'Archive mean':external,'Packaged prior':prior,'Rotated':same,'Zero':np.zeros_like(external)}
    rows=[]
    curves=[]
    contrasts={}
    tables={}
    overall={}
    summary=[]
    for name,A in methods.items():
        a=A[...,ok]
        total=dict(BA=ba(A,Y),direction=direction(A,Y),MAE=np.abs(A-Y).mean(axis=1),
                   eligible_BA=ba(a,y),eligible_MAE=np.abs(a-y).mean(axis=1))
        if name!='Zero':
            total.update(pearson=corr(A,Y),eligible_pearson=corr(a,y))
        overall[name]={s:interval(b) for s,b in total.items()}
        for j,c in enumerate(cases):
            summary.append(dict(case=c,method=name,**{s:b[j] for s,b in total.items()}))
        for m,lev in [(5,l5),(10,l10)]:
            mats=dict(BA=bylevel(a,y,lev,m),direction=bylevel(a,y,lev,m,direction),
                      up=bylevel(a,y,lev,m,lambda v,u:recall(v,u,1)),
                      down=bylevel(a,y,lev,m,lambda v,u:recall(v,u,-1)))
            if name!='Zero':mats['pearson']=bylevel(a,y,lev,m,corr)
            if name=='CellGemma':
                mats['half_agreement']=bylevel(h[0],h[1],lev,m,direction)
                mats['half_pearson']=bylevel(h[0],h[1],lev,m,corr)
                mats['truth_up_rate']=bylevel(a,y,lev,m,lambda v,u:(u>0).mean(axis=1))
                mats['pred_up_rate']=bylevel(a,y,lev,m,lambda v,u:(v>0).mean(axis=1))
                mats['changed_rate']=np.column_stack([(a[:,lev==j]!=prior[ok][None,lev==j]).mean(1) for j in range(m)])
            tables[name,m]=mats
            for j in range(m):
                z=lev==j
                common=dict(panel=k,method=name,grid=m,level=j+1,readouts=int(z.sum()),proximity=C[z].mean())
                for s,vs in mats.items():
                    t=vs[:,j]
                    if np.isfinite(t).sum()>=2:curves.append(dict(**common,metric=s,**interval(t)))
                for u,c in enumerate(cases):
                    rows.append(dict(**common,case=c,positive=int((y[u,z]>0).sum()),negative=int((y[u,z]<0).sum()),
                                     **{s:v[u,j] for s,v in mats.items()}))
        d=tables[name,5]['BA']
        contrasts[name]=paired(d[:,0]-d[:,-1])
    tt=tables['CellGemma',5]
    m=tt['BA']
    d=m[:,0]-m[:,-1]
    main=paired(d)
    slope=interval(gradient(m))
    rhos={str(grid):float(stats.spearmanr(tables['CellGemma',grid]['BA'].mean(axis=0),-np.arange(grid)).statistic) for grid in (5,10)}
    min_sign=min(int((y[:,l5==j]*sign>0).sum(1).min()) for j in range(5) for sign in (1,-1))
    diag={}
    for s in ['direction','up','down','pearson','half_agreement','half_pearson','truth_up_rate','pred_up_rate','changed_rate']:
        diag[s]=tt[s][:,0]-tt[s][:,-1]
    for j in range(2):diag[f'half{j+1}']=contrast(p,h[j],l5)
    diag['median_offset']=contrast(p,y-np.median(y,axis=1)[:,None],l5)
    diag['all_abundance']=contrast(P[:,keep],Y[:,keep],lv('inclusive',keep))
    diag['long']=contrast(long[:,ok],y[:12],l5)
    diag['paired_short']=d[:12]
    diag['length_change']=diag['long']-d[:12]
    diag['expanded_from']=d[:int(.75*n)]
    ac=[]
    strata=[]
    for j in range(10):
        z=dec==j
        if min(int(((l5==v)&z).sum()) for v in [0,4])<10:continue
        if any(np.min(((y[:,(l5==v)&z]*s)>0).sum(axis=1))==0 for v in [0,4] for s in [-1,1]):continue
        delta=contrast(p,y,l5,extra=z)
        ac.append(delta)
        strata.append(dict(decile=j+1,near=int(((l5==0)&z).sum()),far=int(((l5==4)&z).sum()),**interval(delta)))
    if ac:diag['abundance']=np.mean(ac,axis=0)
    consistent=np.sign(h[0])==np.sign(h[1])
    diag['concordant_halves']=maskcheck(p,y,consistent&(l5==0))-maskcheck(p,y,consistent&(l5==4))
    # Reread sensitivity to the same held-out shifts under a fixed equal-class scoring definition.
    for label,alt in [('archive',external),('prior',prior),('rotated',same)]:
        q=tables[{'archive':'Archive mean','prior':'Packaged prior','rotated':'Rotated'}[label],5]['BA']
        diag['gradient_vs_'+label]=d-(q[:,0]-q[:,-1])
        diag['mean_BA_vs_'+label]=ba(p,y)-ba(alt[...,ok],y)
        diag['global_Pearson_vs_'+label]=corr(P,Y)-corr(alt,Y)
    # Each placebo pairs two unique, batch-balanced control subpools.
    placebo=np.array([contrast(p,z[None,ok],l5).mean() for z in null])
    # Robustness to readout composition, considered fixed in primary intervals.
    block=np.array([int(short(g),16)%20 for g in genes[ok]])
    drops=np.array([contrast(p,y,l5,extra=block!=j).mean() for j in range(20)])
    # Preserve the scoring table for independent auditing and figure regeneration.
    longrows=[]
    for test,values in {**diag,'placebo':placebo,'readout_jackknife':drops}.items():
        for j,value in enumerate(values):
            longrows.append(dict(diagnostic=test,unit=(str(j+1) if test in ['placebo','readout_jackknife'] else cases[j]),delta=value))
    pd.DataFrame(longrows).to_csv(R/f'{k}_checks.csv',index=False)
    pd.DataFrame(summary).to_csv(R/f'{k}_overall.csv',index=False)
    pd.DataFrame(rows).to_csv(R/f'{k}_scores.csv.gz',index=False,compression={'method':'gzip','mtime':0})
    pd.DataFrame(curves).to_csv(R/f'{k}_curve.csv',index=False)
    # Binned hits and signed matrices are sufficient for external recalculation without raw cells.
    signs=dict(truth=Y,model=P,long=long,halves=halves,null=null,archive=external,prior=prior,median=y-np.median(y,axis=1)[:,None])
    np.savez_compressed(R/f'{k}_direction.npz',**{z:np.sign(v).astype('i1') for z,v in signs.items()},cases=np.array(cases))
    vals={s:interval(b) for s,b in diag.items()}
    safeguards=['direction','half1','half2','expanded_from','long','median_offset','abundance']
    gates=dict(effect=main['mean']>=.020,lower=main['lo']>0,precision=main['half_width']<=.025,
           slope=slope['lo']>0,fifths=rhos['5']>=.70,tenths=rhos['10']>=.60,
           counts=min_sign>=10,strata=len(ac)>=5,placebo=bool(abs(placebo.mean())<main['mean']/2),
           **{s:s in vals and vals[s]['mean']>0 for s in safeguards})
    supported=all(gates.values()) and gate['eligible']
    verdict='discovery-supported' if k=='A' else 'replication statistical gates passed'
    if not supported:verdict='meaningful effect excluded' if main['hi']<.02 and gates['precision'] and gates['counts'] else 'inconclusive or failed conjunction'
    out=dict(utc=now(),panel=k,units=n,main=main,slope=slope,order=rhos,minimum_per_sign=min_sign,methods=overall,
             contrasts=contrasts,controls=vals,placebo=interval(placebo),abundance_strata=strata,
             delete_readout_5pct_range=[float(drops.min()),float(drops.max())],gates=gates,supported=supported,
             decision=verdict,coverage=dict(total=len(genes),eligible=int(ok.sum()),including_rare=int(keep.sum())),
             conditional='Fixed readouts, archive, context and controls. All intervals t 95% across conditions except stated paired bootstrap and placebo over control splits.')
    dump(R/f'{k}_stats.json',out)
    print(verdict,main,gates,rhos,flush=True)
if __name__=='__main__':score(sys.argv[1])
