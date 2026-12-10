"""Compare paired, predetermined CPU/GPU native-output witnesses when both are available."""
import os
import numpy as np
from common import *
from score import load_predictions
from panel import catalog,ranksim
def check():
    original=os.environ.get("PIE_AUDIT_PREDICTIONS")
    try:
        os.environ["PIE_AUDIT_PREDICTIONS"]=os.environ.get("PIE_CPU_REFERENCE",str(CACHE/"predictions"));ag,a=load_predictions("calibration")
        os.environ["PIE_AUDIT_PREDICTIONS"]=os.environ.get("PIE_ACCEL_REFERENCE",str(CACHE/"gpu_full"));bg,b=load_predictions("calibration")
    finally:
        if original is None:os.environ.pop("PIE_AUDIT_PREDICTIONS",None)
        else:os.environ["PIE_AUDIT_PREDICTIONS"]=original
    assert ag==bg and a.keys()==b.keys() and len(a)==16
    out={"profiles":16,"coordinates_per_profile":len(ag)}
    for i,name in enumerate(["p_de","lfc"]):
        d=np.stack([a[k][i]-b[k][i] for k in sorted(a)])
        out[name]={"median_absolute_difference":float(np.median(abs(d))),"p99_absolute_difference":float(np.quantile(abs(d),.99)),
            "max_absolute_difference":float(np.max(abs(d)))}
    origin,keys=catalog("A")
    positions={row_id("A",c,g):(i,g) for i,(c,g) in enumerate(keys)}
    f=CACHE/"A/preprocessed"
    truth=np.load(f/"lfc_true.npy",mmap_mode="r");mask=np.load(f/"tested.npy",mmap_mode="r")
    rank_match=[];accuracy_diff=[]
    for uid in sorted(a):
        i,g=positions[uid]
        selected=mask[i].copy() & np.isfinite(truth[i])
        if g in ag:selected[ag.index(g)]=False
        x=a[uid][1][selected];y=b[uid][1][selected];obs=truth[i][selected]
        rank_match.append(ranksim(x,y))
        accuracy_diff.append(abs(ranksim(obs,x)-ranksim(obs,y)))
    out["native_nonself_lfc_rank"]={"min_CPU_GPU_prediction_correlation":min(rank_match),
        "median_CPU_GPU_prediction_correlation":float(np.median(rank_match)),
        "max_absolute_difference_in_measured_accuracy":max(accuracy_diff)}
    save(EVIDENCE/"backend_comparison.json",out)
if __name__=="__main__":check()
