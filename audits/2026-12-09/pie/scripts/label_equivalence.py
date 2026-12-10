"""Check that the historical measured LFC is recoverable from the actual training label channel."""
import numpy as np
from common import *
from panel import catalog,split
def run():
    _,keys=catalog("A");training=split("train");idx=[i for i,k in enumerate(keys) if k in training]
    root=CACHE/"A/preprocessed"
    fc,lf,tm=[np.load(root/(n+".npy"),mmap_mode="r") for n in ["fold_changes","lfc_true","tested"]]
    worst=0.;checked=0;bad=0;maskdiff=0
    for i in range(0,len(idx),64):
        rows=idx[i:i+64];values=fc[rows].astype("float64");ref=lf[rows];tested=tm[rows]
        recover=tested & (values>0) & np.isfinite(values);truth=tested & np.isfinite(ref)
        maskdiff+=int((recover!=truth).sum());ix=recover & truth
        diff=abs(np.log2(values[ix])-ref[ix]);worst=max(worst,float(diff.max()))
        bad+=int((diff>1e-5).sum());checked+=int(ix.sum())
    result={"training_profiles":len(idx),"tested_train_labels_compared":checked,"max_abs_log2_difference":worst,
        "numerical_tolerance":1e-5,"above_tolerance":bad,"finite_mask_disagreements":maskdiff,
        "basis":"The official training dataset serves linear fold_changes and tested. All historical labels used by the audit can be compared with their log2 transform. The metric below covers every tested readout in every actual training row."}
    save(EVIDENCE/"training_label_equivalence.json",result);print(result)
    assert bad==0 and maskdiff==0
if __name__=="__main__":run()
