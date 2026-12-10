"""Compare prospective ranges and reuse A's numerical boundaries unchanged in B."""
import numpy as np
import pandas as pd
from analyze import ClusterDraws, bounds
from common import *
def run(scored=False):
    panel=pd.read_csv(EVIDENCE/"panel_levels.csv.gz")
    panel=panel[panel.primary]
    ranges=[];metrics=[]
    for axis,d in panel.groupby("axis"):
        a,b=[d[d.study==s].copy() for s in ["A","B"]]
        cuts=a.groupby("five").similarity.max().to_numpy()[:4]
        b["A_level"]=np.searchsorted(cuts,b.similarity,side="left")+1
        ranges.append({"axis":axis,"A_min":a.similarity.min(),"A_max":a.similarity.max(),"B_min":b.similarity.min(),"B_max":b.similarity.max(),
            "A_boundaries":cuts.tolist(),"B_identity_counts_at_A_boundaries":b.groupby("A_level").cluster.nunique().reindex(range(1,6),fill_value=0).to_dict(),
            "B_fraction_inside_A_range":float(b.similarity.between(a.similarity.min(),a.similarity.max()).mean())})
        if scored:
            sc=pd.read_csv(RESULTS/"profiles_B.csv.gz")
            b=b.merge(sc[["profile","pie","transfer"]],on="profile",validate="one_to_one")
            boot=ClusterDraws(b)
            for k,t in b.groupby("A_level"):
                row={"axis":axis,"level":k,"clusters":t.cluster.nunique(),"profiles":len(t)}
                mask=(b.A_level==k).to_numpy()
                for metric in ["pie","transfer"]:
                    point,draw=boot.means(b,mask,metric)
                    row[metric]=point
                    row[metric+"_ci_low"],row[metric+"_ci_high"]=bounds(draw,.05)
                metrics.append(row)
    if scored:pd.DataFrame(metrics).to_csv(RESULTS/"same_boundaries_B.csv",index=False)
    else:save(EVIDENCE/"range_transport.json",ranges)
if __name__=="__main__":
    import sys
    run("--score" in sys.argv)
