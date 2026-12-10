"""Exploratory endpoint decomposition motivated by the official K562 AP curve."""
import pandas as pd
from common import *
from analyze import ClusterDraws,bounds
def run():
    p=pd.read_csv(EVIDENCE/"panel_levels.csv.gz")
    scores=pd.concat([pd.read_csv(RESULTS/f"profiles_{s}.csv.gz") for s in "AB"])
    p=p[(p.axis=="agreement")&p.primary].merge(scores,on=["study","context","cluster","profile"])
    out=p.groupby(["study","five"]).agg(profiles=("profile","size"),incl_self_ap=("ap_including_self","mean"),
        excl_self_ap=("pie_ap","mean"),self_only_fraction=("self_only_positive","mean"),
        no_nonself_de_fraction=("n_de",lambda v:(v==0).mean()),nonself_prevalence=("prevalence","mean"),
        rank_accuracy=("pie","mean"))
    for study,d in p.groupby("study"):
        boot=ClusterDraws(d)
        for k in sorted(d.five.unique()):
            mask=(d.five==k).to_numpy()
            for name,field in [("incl_self","ap_including_self"),("excl_self","pie_ap")]:
                _,draw=boot.means(d,mask,field)
                lo,hi=bounds(draw,.05)
                out.loc[(study,k),name+"_ci_low"]=lo;out.loc[(study,k),name+"_ci_high"]=hi
    out.to_csv(RESULTS/"de_endpoint_diagnostic.csv",float_format="%.8g")
if __name__=="__main__":run()
