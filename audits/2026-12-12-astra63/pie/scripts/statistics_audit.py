"""Post-score statistics. This component only needs the compact bundle."""
from common import *
from panel import z,axes,bins
from scipy.stats import spearmanr
import pandas as pd, sys

outcomes=['pie','mean','advantage','continuous','zero','active','wrong','excess','demeaned','low90',
          'rho','rmse','mean_rmse','ap','ap_freq','ap_all','prevalence','ncells','truth_rms','train_rms']
def ci(mu,se,k=1.959963984540054):
    return dict(estimate=mu,lower=mu-k*se,upper=mu+k*se,se=se)
def mean(y):
    y=y.dropna()
    if len(y)<2:return {'n':len(y),**dict.fromkeys(['estimate','se','lower','upper'])}
    return {'n':len(y),**ci(y.mean(),y.sem())}
def gap(data,field='pie',k=1.959963984540054):
    h=data.loc[data.level==5,field].dropna()
    l=data.loc[data.level==1,field].dropna()
    if min(len(h),len(l))<2:return {'high':len(h),'low':len(l),**dict.fromkeys(['estimate','se','lower','upper'])}
    return dict(high=len(h),low=len(l),**ci(h.mean()-l.mean(),np.hypot(h.sem(),l.sem()),k))
def boot(sub):
    rng=np.random.default_rng(20261212)
    def resample(i):
        v=sub.loc[sub.level==i,'pie'].to_numpy()
        return rng.choice(v,(10000,len(v))).mean(1)
    diff=resample(5)-resample(1)
    return dict(zip(['lower','upper'],np.quantile(diff,[.00625,.99375])))
def block(sub):
    # Influence-function sandwich for two means with shared perturbation clusters.
    low=(sub.level==1);high=(sub.level==5)
    x=sub.pie
    infl=(x-x[high].mean())*high/high.sum()-(x-x[low].mean())*low/low.sum()
    b=infl.groupby(sub.block).sum()
    se=np.sqrt((b**2).sum()*len(b)/(len(b)-1))
    return dict(blocks=len(b),largest=int(sub.block.value_counts().max()),**ci(x[high].mean()-x[low].mean(),se))
def regression(d,extra=0):
    # Unit-level source-set, line composition and depth-adjusted contrast. Reference = lowest fifth.
    columns=[np.ones(len(d))]
    for v in range(2,6):columns.append((d.level==v).astype(float))
    for name in ['source_set','context_mix']:
        for k in sorted(d[name].unique())[1:]:columns.append((d[name]==k).astype(float))
    depth=np.log(d.ncells);depth-=depth.mean()
    columns.extend([depth,depth**2,np.log(d.own_control+.01).fillna(0)])
    if d.own_control.isna().any():columns.append(d.own_control.isna().astype(float))
    if extra>=1:columns.append(np.log(d.train_rms.clip(lower=1e-9)))
    if extra>=2:columns.append(np.log(d.truth_rms.clip(lower=1e-9)))
    X=np.column_stack(columns)
    assert np.linalg.matrix_rank(X)==X.shape[1]
    y=d.pie.to_numpy()
    a=np.linalg.pinv(X)
    coef=a@y
    h=(X*a.T).sum(1)
    assert max(h)<.99999
    se=np.linalg.norm(a[4]*(y-X@coef)/(1-h))
    return dict(max_leverage=h.max(),**ci(coef[4],se))
def by_line(s,axis):
    res={}
    for c,d in s.dropna(subset=[axis]).groupby('line'):
        level,_=bins(d[axis].round(3),5)
        df=d.assign(level=level)
        res[c]=dict(n=len(d),gap=gap(df),mean_gap=gap(df,'mean'),
            levels=[dict(level=int(i),similarity=h[axis].mean(),pie=mean(h.pie),baseline=mean(h['mean'])) for i,h in df.groupby('level')])
    return res
def judge(panel,data,s,axis,curve,meta):
    ds=data.dropna(subset=[axis]).copy()
    ds['level']=ds[axis+'5']
    vals={}
    for n in [5,10]:
        vals[n]=[]
        for i,h in ds.groupby(axis+str(n),sort=False):
            vals[n].append((i,h.pie.mean()))
            for measure in [v for v in outcomes+['fixed30','mean_fixed30','repeat','half1','half2'] if v in ds]:
                curve.append(dict(panel=panel,axis=axis,resolution=n,level=int(i),measure=measure,conditions=int(h.nlines.sum()),
                    similarity=h[axis].round(3).mean(),unit_count=len(h),**mean(h[measure])))
    corr=spearmanr(*zip(*sorted(vals[10]))).statistic
    g=gap(ds,'pie',z)
    diag={field:gap(ds,field) for field in outcomes+['fixed30','mean_fixed30','repeat','half1','half2'] if field!='pie' and field in ds}
    nonzero=gap(ds[ds.zero==0])
    b=boot(ds)
    halves=[gap(half) for _,half in ds.groupby('half')]
    lines=by_line(s,axis)
    ctl=[regression(ds,j) for j in range(3)]
    stable=block(ds)
    checks=dict(panel=meta[axis]['adequate'],precision=z*g['se']<=.09,
        primary_lower=g['lower']>.08,bootstrap_lower=b['lower']>.08,
        positive_lines=all(t['gap']['estimate']>0 for t in lines.values()),
        dense=corr>=.7,halves=all(c['estimate']>0 for c in halves),nuisance=ctl[0]['lower']>0,
        specificity=diag['excess']['lower']>0,demeaned=diag['demeaned']['estimate']>0,
        continuous=diag['continuous']['estimate']>0)
    if not checks['panel']:decision='inadequate'
    elif not checks['precision']:decision='inconclusive precision'
    elif all(checks.values()):decision='discovery-supported' if panel=='A' else 'passes replication statistics'
    elif g['upper']<.08:decision='meaningful positive gap excluded'
    else:decision='joint rule not met'
    if panel!='A' and read(ev/'decision_A.json')[axis]['decision']!='discovery-supported':
        decision='descriptive only'
    print(panel,axis,decision,'gap',g,'checks',checks,'adjusted',ctl,'mean',diag['mean'])
    return dict(decision=decision,units=len(ds),gap=g,halfwidth=z*g['se'],bootstrap=b,checks=checks,decile_spearman=corr,
        adjusted=ctl[0],adjusted_donor=ctl[1],adjusted_donor_outcome=ctl[2],nonzero_only=nonzero,block=stable,
        half_gaps=halves,lines=lines,secondary=diag,baseline_shared=diag['mean']['lower']>0,
        unscaled_rank_corr=spearmanr(ds.agreement,ds.unscaled).statistic,
        similarity_y_rank_corr=spearmanr(ds[axis],ds.pie).statistic)
def analyze(panel):
    meta=read(ev/f'panel_{panel}.json')
    raw=pd.read_csv(res/f'scores_{panel}.csv',dtype={'unit':str})
    prospect=pd.read_csv(res/f'prospective_{panel}.csv',dtype={'unit':str}).set_index('unit')
    s=raw[raw.n_donor>=2].copy()
    g=s.groupby('unit')
    assert set(g.groups)==set(prospect.index)
    d=prospect.copy()
    d['context_mix']=g.line.agg(lambda x:'+'.join(sorted(x)))
    measures=[v for v in outcomes+['fixed30','mean_fixed30','repeat','half1','half2','signal_cross','noise_half'] if v in raw]
    for col in measures:d[col]=g[col].mean()
    for col in axes:assert np.allclose(d[col],g[col].mean(),equal_nan=True)
    overall={'eligible':d,'all_scored':raw.groupby('unit')[measures].mean()}
    if panel=='A':overall['single']=raw[raw.n_donor==1]
    for k,sub in raw.groupby('line'):overall[k]=sub
    curve=[]
    dec={axis:judge(panel,d,s,axis,curve,meta) for axis in axes}
    dec['overall']={name:{v:mean(group[v]) for v in measures} for name,group in overall.items()}
    if panel=='C':
        other=pd.read_csv(res/'scores_A.csv',dtype={'unit':str})
        x=d.assign(level=d.agreement5)
        subsets={'outside_A_scores':x[~x.index.isin(other.unit)],
                 'both_non_RPE':x[x.source_set.str.contains('hepg2')&x.source_set.str.contains('jurkat')],
                 'no_RPE':x[~x.source_set.str.contains('rpe1')]}
        dec['transport_check']={name:{'n':len(h),'gap':gap(h)} for name,h in subsets.items()}
        # Stronger measurement check. Restrict neither primary sample nor comparison.
        # Across a group of units the cross product of independent noisy halves
        # estimates mean squared signal. Divide mean model-aligned signal by its RMS.
        # The result weights strong signals and is not an individual corrected cosine.
        dec['repeatability']=[]
        for level,h in x.groupby('level'):
            n=len(h)
            signal=h.signal_cross.mean()
            adjusted=(h.pie*h.truth_rms).mean()/np.sqrt(signal) if signal>0 else None
            dec['repeatability'].append(dict(level=int(level),n=n,repeatability=mean(h.repeat),
                split_cross=mean(h.signal_cross),noise=mean(h.noise_half),rms_alignment=adjusted))
        dec['further_adjusted']=regression(x.assign(truth_rms=np.exp(x.repeat)),2)
    out=pd.DataFrame(curve).sort_values(['axis','resolution','measure','level'],ascending=[True,True,True,False])
    out.to_csv(res/f'curves_{panel}.csv',index=False,float_format='%.12g')
    save(ev/f'decision_{panel}.json',dec)
    return dec,out
if __name__=='__main__':analyze(sys.argv[1])
