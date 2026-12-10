"""Secondary calibration-stability and condition-specificity checks."""
import argparse
from scipy.stats import spearmanr
from common import *
from score import load_data, within_boot


def run(study):
    p,obs,pred=load_data(study,False)
    estimate=pred["CellGemma"]
    direct=p["targets"][:,None]==p["genes"][None,:]
    matched=[];other=[]
    for i,y in enumerate(obs):
        select=~direct[i]
        xx=estimate[:,select];yy=y[select]
        xx=xx-xx.mean(axis=1,keepdims=True); yy=yy-yy.mean()
        cor=(xx@yy)/(np.linalg.norm(xx,axis=1)*np.linalg.norm(yy))
        matched.append(cor[i]);other.append(np.delete(cor,i).mean())
    differences=np.asarray(matched)-other
    ref=np.load(WORK/f"{study}-reference.npz"); keys=ref["keys"].tolist()
    indices={v:i for i,v in enumerate(ref["genes"])}
    g=[indices[k] for k in p["genes"]]
    base=ref["expression"][keys.index("@reference_control"),g]
    rows=sorted([i for i,k in enumerate(keys) if not k.startswith("@")],key=lambda i:cond_key(keys[i]))
    hit=np.where(~direct,(np.abs(estimate-obs)<=.10).astype(float),np.nan)
    features=[];halves=[]
    for j in [0,1]:
        idx=rows[j::2]
        x=(np.abs(ref["expression"][np.ix_(idx,g)]-base)<=.10).mean(0);features.append(x)
        l=levels(x,5,.01)
        nums=[int((l==k).sum()) for k in range(1,6)]
        gap=None
        if min(nums)>0:
            gap=float(np.mean(np.nanmean(hit[:,l==5],axis=1)-np.nanmean(hit[:,l==1],axis=1)))
        halves.append({"reference_conditions":len(idx),"counts":nums,"observed_gap":gap})
    record(RESULT/f"{study}-secondary.json",{"study":study,
        "matched_pearson":float(np.mean(matched)),"other_condition_pearson":float(np.mean(other)),
        "paired_difference":float(differences.mean()),"conditional_99_interval":within_boot(differences),
        "wrong_condition_comparisons":len(other)*(len(other)-1),"calibration_halves":halves,
        "calibration_half_rank_correlation":float(spearmanr(features[0],features[1]).statistic)})


if __name__=="__main__":
    a=argparse.ArgumentParser(description=__doc__);a.add_argument("study",choices=["A","B"])
    run(a.parse_args().study)
