"""Descriptive sensitivity checks only. No additional acceptance paths."""
from score import *
def extra(k):
    keys,ref,genes,basal,keep,ok=data(k)
    cases=keys['test']
    y=np.load(W/f'{k}_truth.npz')['truth'][:,ok]
    data256=np.load(W/f'{k}_model_256.npz')
    prior=data256['prior'][ok]
    p=data256['pred'][:,ok]
    archive=ref['history'].mean(0)[ok]
    lv=levels(cosine(ref['history'])[ok],5)
    n=len(p)
    d=contrast(p,y,lv)
    # Same historical arm, non-overlapping halves and two different control pools.
    splits=[]
    for j in [0,1]:
        part=ref['history'][j::2,ok]+ref['ctrl'][ok]-ref['rc'][j,ok]
        splits.append(cosine(part))
    r=float(stats.spearmanr(*splits).statistic)
    c_shifts=[interval(contrast(p,y,levels(v,5))) for v in splits]
    # Grouping by sample size only, to test sensitivity to shallow measurements.
    sources=pd.read_csv(E/f'{k}_sources.csv')
    t=sources[sources.membership=='test_response']
    counts=t.groupby(t.source.str.split(':').str[-1]).n.sum()
    count=np.array([counts[short(g)] for g in cases])
    strata=levels(count,3)
    support=[dict(conditions=int((strata==j).sum()),low=int(count[strata==j].min()),high=int(count[strata==j].max()),
                  estimate=interval(d[strata==j])) for j in range(3)]
    # Prediction differences and target-matching diagnostic over a complete cycle.
    # Hold y and C fixed. Do not use rotated assignments as independent replicates.
    m=[]
    for j in range(n):
        rotated=np.roll(p,j,axis=0)
        m.append(dict(shift=j,BA=float(ba(rotated,y).mean()),contrast=float(contrast(rotated,y,lv).mean()),
                      pearson=float(corr(rotated,y).mean())))
    rotations=pd.DataFrame(m)
    rotations.to_csv(R/f'{k}_rotations.csv',index=False)
    hist=np.sign(archive)
    bylevel_rows=[]
    for j in range(5):
        z=lv==j
        bylevel_rows.append(dict(level=j+1,readouts=int(z.sum()),model_prior_sign_match=float((np.sign(p[:,z])==np.sign(prior[z])).mean()),
                        model_archive_sign_match=float((np.sign(p[:,z])==hist[z]).mean()),
                        numerical_departures=float((p[:,z]!=prior[z]).mean()),median_basal=float(np.median(basal[ok][z]))))
    out=dict(history_half_rank_correlation=r,using_half_reference=c_shifts,by_cell_support=support,
             rotation_original=m[0],mean_of_wrong_pairings=rotations.iloc[1:].mean().drop('shift').to_dict(),
             level_agreement=bylevel_rows,
             note='Descriptive, no multiplicity-adjusted tests. Query counts are ancillary. Rotation changes the specificity question. Historical sensitivity uses two disjoint subsets of conditions and controls.')
    dump(R/f'{k}_supplement.json',out)
    print(k,'historical halves rank correlation',round(r,4))
if __name__=='__main__':extra(sys.argv[1])
