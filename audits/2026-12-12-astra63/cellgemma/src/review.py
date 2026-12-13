"""Finish review. Re-evaluate the registered conjunction from compact tables and signed arrays."""
from recheck import *
from decoded import check
from datetime import datetime,timezone
import csv
def review(k):
    results=read(R/f'{k}_stats.json')
    metadata=read(D/f'{k}-gate.json')
    lock=read(D/f'{k}-lock.json')
    for name,h in lock['implementation'].items():
        assert sh(ROOT/'src'/name)==h or sh(D/f'{k}-{name}.txt')==h
    assert lock['utc']<read(E/f'{k}_reference.json')['utc']<=metadata['utc']<read(E/f'{k}_pilot_runtime.json')['utc']<read(E/f'{k}_truth.json')['utc']
    assert read(E/f'{k}_baseline.json')['utc']<read(E/f'{k}_pilot_runtime.json')['utc']
    if k=='B':
        assert read(R/'A_stats.json')['utc']<lock['utc'] and sh(R/'A_stats.json')==lock['development']
    assert read(E/'split_audit.json')['bindings'][k]==read(E/f'{k}_recheck.json')
    recompute(k)
    check(k)
    f=pd.read_csv(D/f'{k}-features.csv.gz')
    x=f.loc[f.eligible,'C'].values
    assert len(np.unique(x))>=100 and np.ptp(x)>=.15
    g=f.loc[f.eligible]
    x5=g.groupby('level5').C
    x10=g.groupby('level10').C
    assert x5.size().min()>=300 and x10.size().min()>=120
    assert x5.mean().diff().max()<=-.01 and x10.mean().diff().max()<0
    assert x5.ngroups==5 and x10.ngroups==10 and g.groupby('C').level10.nunique().max()==1
    sig=np.load(R/f'{k}_direction.npz')
    z=f.eligible.values
    y=sig['truth'][:,z]
    p=sig['model'][:,z]
    m=g.level5.values
    n=len(y)
    assert n>=80 and metadata['history']>=100
    sd=max(.105,metadata['reference_proxy_sd'],read(R/'A_stats.json')['main']['sd'] if k=='B' else 0)
    projected=stats.t.ppf(.975,n-1)*sd/np.sqrt(n)
    assert projected<=.025 and np.isclose(projected,metadata['planned_half_width'])
    def gap(a,t,selection=None):
        if selection is None:selection=np.ones(len(m),bool)
        values=[]
        for i in (1,5):
            h=(m==i)&selection
            values.append(balanced(a[...,h],t[...,h]))
        return values[0]-values[1]
    models=np.column_stack([balanced(p[:,m==j],y[:,m==j]) for j in range(1,6)])
    mindir=min(int((y[:,m==i]==s).sum(1).min()) for i in range(1,6) for s in (-1,1))
    assert mindir>=10
    slopes=(models@np.array([.8,.4,0,-.4,-.8]))
    sl=interval(slopes)
    b=gap(p,y)
    Dhat=interval(b)
    assert Dhat[0]>=.02 and Dhat[1]>0 and (Dhat[2]-Dhat[1])/2<=.025 and sl[1]>0
    freqs={}
    for size,threshold in [(5,.7),(10,.6)]:
        labs=g['level'+str(size)].values
        qs=[balanced(p[:,labs==i],y[:,labs==i]).mean() for i in range(1,1+size)]
        freqs[size]=float(stats.spearmanr(-np.arange(size),qs).statistic)
        assert freqs[size]>=threshold
    matched=np.mean([gap(p,y,g.basal_level.values==i) for i in range(1,11)])
    null=np.mean([gap(p,a[None,z]).mean() for a in sig['null']])
    assert abs(null)<.5*Dhat[0]
    positive=dict(abundance=matched,expanded_from=b[:int(n*.75)].mean(),
             direction=np.mean(p[:,m==1]*y[:,m==1])/2-np.mean(p[:,m==5]*y[:,m==5])/2,
             half1=gap(p,sig['halves'][0][:,z]).mean(),half2=gap(p,sig['halves'][1][:,z]).mean(),
             long=gap(sig['long'][:,z],y[:12]).mean(),median_offset=gap(p,sig['median']).mean())
    for s,v in positive.items():assert v>0 and abs(v-results['controls'][s]['mean'])<1e-12
    assert abs(null-results['placebo']['mean'])<1e-12
    return dict(unit_count=n,effective_values=len(set(x)),fifth_min=int(x5.size().min()),tenth_min=int(x10.size().min()),
                planned_half_width=projected,D_and_95CI=Dhat,slopes=sl,rhos=freqs,nuisance=positive,null=null,min_each_sign=mindir,
                independently_recomputed='all compact balanced accuracy rows, external baseline and prior, original thresholds, time ordering, generation hashes, nuisance conditions')
def run():
    stamp=lambda:datetime.now(timezone.utc).isoformat(timespec='seconds')
    summary=dict(started=stamp())
    with open(ROOT/'ledger.csv') as f:
        ledger=list(csv.reader(f))
        assert all(len(row)==len(ledger[0]) for row in ledger)
    for k in 'AB':summary[k]=review(k)
    summary['completed']=stamp()
    import sys
    if "--record" in sys.argv: (E/'recomputed.json').write_text(json.dumps(summary,indent=2,allow_nan=False)+'\n')
    print(summary)
if __name__=='__main__':run()
