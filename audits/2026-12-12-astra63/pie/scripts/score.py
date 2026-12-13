"""Retrospective alignment metrics. No named perturbation scores in distribution."""
from common import *
from panel import cos,colmap
from fetch import url,index,get
import pandas as pd, sys
from scipy.stats import rankdata
from pie.metrics import _binary_average_precision
def unit_vectors(x):
    return x/np.maximum(1e-30,np.linalg.norm(x,axis=1,keepdims=True))
def ap(pred,y,test):
    t=y[test]
    return _binary_average_precision(pred[test],t) if t.any() and not t.all() else 0.
def compare_arc(frame):
    k='k562/eval/unseen_ctx/granular_best_auprc.csv'
    path=work/'arc.csv'
    if not path.exists():path.write_bytes(get(url(models,k)))
    assert gitblob(path.read_bytes())==index(models)[k]['blobId']
    arc=pd.read_csv(path)
    assert set(arc.context)=={'k562'} and set(arc.n_rows)=={1}
    arc['unit']=arc.perturbation.map(sid)
    m=frame.merge(arc[['unit','binary_auprc']],validate='1:1')
    assert len(m)==len(frame)==len(arc)
    d=(m.ap_all-m.binary_auprc).abs()
    report=dict(url=url(models,k),sha256=digest(path),rows=len(d),fresh_average=m.ap_all.mean(),
        arc_average=m.binary_auprc.mean(),mean_abs_difference=d.mean(),max_abs_difference=d.max(),
        median_abs_difference=d.median(),within_001=int((d<=.01).sum()),
        correlation=m.ap_all.corr(m.binary_auprc),scope='A tested-gene AP, self included. Official file used for QA only.')
    save(ev/'authors_check.json',report)
    print(report)
def score(panel):
    assert (ev/f'frozen_{panel}.json').exists()
    for f,h in read(ev/f'frozen_{panel}.json')['sha256'].items():assert digest(root/f)==h,f
    f=work/f'prediction_{panel}.npz'
    assert digest(f)==read(ev/f'inference_{panel}.json')['sha256']
    pred=np.load(f);G=list(pred['genes'])
    q=keys(panel);m=read(dirs[panel]/'meta.json')
    if panel=='A':
        for k in ['delta_p.npy','fdr.npy','tested.npy']:
            assert digest(dirs[panel]/k)==m['array_sha256'][k]
    else:assert panel=='C'
    frame=pd.read_csv(res/f'prospective_rows_{panel}.csv',dtype={'unit':str})
    join=read(ev/f'join_{panel}.json')
    assert list(zip(frame.line,frame.unit))==list(zip(pred['line'],pred['unit']))==[(e['line'],e['unit']) for e in join]
    I=colmap(m['genes'],G)
    J=colmap(read(dirs['A']/'meta.json')['genes'],G)
    trows=[e['row'] for e in join]
    ti=load('A','tested');tf=load('A','fdr')
    def take(k):return np.stack([loaders[k][i,I] for i in trows])
    if panel=='A':
        loaders={k:load(panel,k) for k in ['tested','fdr','delta_p']}
        Y=take('delta_p').astype(float)
        T=take('tested')
        DE=(take('fdr')<.05)&T
    else:
        assert read(ev/'C_measurements.json')['file_sha']==digest(work/'day8_outcomes.npz')
        raw=np.load(work/'day8_outcomes.npz')
        assert list(raw['unit'])==list(frame.unit)
        Y=raw['delta'].copy()
        H=raw['half'].copy()
        fixed=raw['fixed30'].copy()
        frame['ncells']=raw['count']
        overlap(Y,G)
    assert np.isfinite(Y).all()
    P=pred['delta'].astype(float);L=pred['lfc'].astype(float)
    B=np.load(work/f'mean_{panel}.npy')
    assert digest(work/f'mean_{panel}.npy')==read(ev/f'panel_{panel}.json')['baseline_sha']
    C=load(panel,'ctrl_means')[:,I]
    prob=pred['probability']
    counts={}
    for c,entry in (read(ev/'depth_A.json') if panel=='A' else {}).items():
        p=work/datasets[panel]/(c+'-depth')/'counts.csv'
        assert digest(p)==entry['counts_sha']
        df=pd.read_csv(p,keep_default_na=False)
        assert df.target.is_unique
        counts[c.lower()]=df.set_index('target').target_ncells
    for i,e in enumerate(join):
        c,p=q[e['row']]
        assert sid(p)==e['unit'] and c==e['line']
        if panel=='A':
            frame.loc[i,'ncells']=int(counts[c.lower()].loc[p])
            frame.loc[i,'ap_all']=ap(prob[i],DE[i],T[i])
        if p in G:
            j=G.index(p)
            P[i,j]=L[i,j]=Y[i,j]=0
            if panel=='A':T[i,j]=False
            else:
                H[:,i,j]=0
                fixed[i,j]=0
            assert B[i,j]==0
        if panel=='A':
            freq=((tf[e['sources']][:,J]<.05)&ti[e['sources']][:,J]).mean(0)
            frame.loc[i,'ap']=ap(prob[i],DE[i],T[i])
            frame.loc[i,'ap_freq']=ap(freq,DE[i],T[i])
            frame.loc[i,'prevalence']=DE[i,T[i]].mean()
    if panel=='C':
        frame['fixed30']=cos(P,fixed)
        frame['mean_fixed30']=cos(B,fixed)
        frame['repeat']=cos(H[0],H[1])
        frame['half1']=cos(P,H[0])
        frame['half2']=cos(P,H[1])
        frame['signal_cross']=(H[0]*H[1]).mean(1)
        frame['noise_half']=((H[0]-H[1])**2).mean(1)/2
    frame['pie']=cos(P,Y)
    frame['mean']=cos(B,Y)
    frame['advantage']=frame.pie-frame['mean']
    frame['continuous']=cos(L,Y)
    frame['zero']=(np.linalg.norm(P,axis=1)==0).astype(int)
    frame['active']=frame.pie.where(frame.zero==0)
    frame['truth_rms']=np.sqrt(np.mean(Y**2,axis=1))
    frame['rmse']=np.sqrt(np.mean((P-Y)**2,axis=1))
    frame['mean_rmse']=np.sqrt(np.mean((B-Y)**2,axis=1))
    frame['rho']=cos(rankdata(P,axis=1)-(len(G)+1)/2,rankdata(Y,axis=1)-(len(G)+1)/2)
    for line,part in frame.groupby('line'):
        v=C[m['context_to_id'][line]]
        cols=v<np.quantile(v,.9)
        for use in [part[part.n_donor>=2],part[part.n_donor==1]]:
            if not len(use):continue
            idx=use.index
            pe=P[idx];meas=Y[idx]
            s=unit_vectors(meas)
            # Mean of all other unit profiles, without re-normalizing the mean.
            wrong=(unit_vectors(pe)*(s.sum(0)-s)).sum(1)/(len(s)-1)
            frame.loc[idx,'wrong']=wrong
            frame.loc[idx,'excess']=cos(pe,meas)-wrong
            frame.loc[idx,'demeaned']=cos(pe-pe.mean(0),meas-meas.mean(0))
            frame.loc[idx,'low90']=cos(pe[:,cols],meas[:,cols])
    assert frame.drop(columns=['basal','agreement','unscaled','own_control','active']).notna().all().all()
    frame.to_csv(res/f'scores_{panel}.csv',index=False,float_format='%.12g')
    if panel=='A':compare_arc(frame)
    print(panel,len(frame),frame[['pie','mean','zero']].mean().to_dict())
def overlap(Y,G):
    """All pairs measured in the two releases, plus validation and training rows."""
    a=read(dirs['A']/'meta.json')
    X=load('A','delta_p')
    I=colmap(a['genes'],G)
    report={}
    labels=keys('A')
    for name in ['k562','rpe1','hepg2','jurkat']:
        idx=[i for i,(c,p) in enumerate(labels) if c==name]
        ref=X[idx][:,I].astype(float)
        hashes={sha(row.tobytes()) for row in ref}
        exact=sum(sha(row.tobytes()) in hashes for row in Y)
        report[name]={'exact':exact,'pairs':len(Y)*len(ref)}
        for key,u,v in [('raw',ref,Y),('centered',ref-ref.mean(0),Y-Y.mean(0))]:
            scores=unit_vectors(u)@unit_vectors(v).T
            report[name][key]={'max_cosine':scores.max(),'near':int((scores>=.9999).sum())}
    save(ev/'measurement_overlap.json',report)
    assert not any(a['exact'] or a['raw']['near'] or a['centered']['near'] for a in report.values())
if __name__=='__main__':score(sys.argv[1])
