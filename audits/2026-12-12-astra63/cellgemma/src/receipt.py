"""Summarize batch provenance and verify exact short / extended prefixes."""
from sources import *
import pandas as pd
def summarize(k):
    subset=[]
    for a in [0,8]:
        s=load(W/f'{k}_gen_256_{a}.json')
        t=load(W/f'{k}_gen_1024_{a}.json')
        assert len(s)==len(t)
        for v,w in zip(s,t):
            assert v['case']==w['case'] and v['prompt_sha256']==w['prompt_sha256']
            subset.append(v['ids']==w['ids'][:len(v['ids'])])
    out=dict(matched_prompts=len(subset),identical_prefix=sum(subset),max_new_tokens=[256,1024])
    for t in ['generation','long']:
        df=pd.read_csv(E/f'{k}_{t}.csv')
        assert (df.revision==REV).all() and df.case.is_unique
        out[t]=dict(generation_seconds=round(df.groupby('start').elapsed.mean().sum(),3),
                    peak_allocated_GB=float(df.peak_GB.max()),hit_cap=int(df.hit_cap.sum()),conditions=len(df),
                    median_reconstructed=float(df.unique.median()),empty=int((df.unique==0).sum()),
                    inputs=[int(df.prompt_tokens.min()),int(df.prompt_tokens.max())])
    return out
if __name__=='__main__':
    out={k:summarize(k) for k in 'AB'}
    dump(E/'sampling.json',out)
    print(out)
