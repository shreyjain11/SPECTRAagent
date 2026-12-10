"""Build a compact reader-facing index of completed tests and per-study coverage."""
import pandas as pd
from common import EVIDENCE, RESULTS, read, save
from analyze import cast
def summarize():
    levels=pd.read_csv(EVIDENCE/"prospective_panel.csv.gz")
    index={}
    for study in "AB":
        d=pd.read_csv(RESULTS/f"profiles_{study}.csv.gz")
        tests=read(RESULTS/f"tests_{study}.json")
        selected=read(EVIDENCE/"qualified_panels.json")
        panels={}
        for k,v in tests.items():
            if not selected[k]["selected"]:continue
            panels[v["axis"]]={"view":v["view"],"identities":v["n_clusters"],"profiles":v["n"],
                "disposition":v["disposition"],"estimated_accuracy_gap":v["endpoints"]["pie"],
                "baseline_accuracy_gap":v["endpoints"]["transfer"],"adjusted_accuracy_gap":v["adjusted_contrast"],
                "top_abs_20pct_gap":v["endpoints"]["pie_strong"]["contrast"],
                "realized_similarity_gap":v["endpoints"]["truth_source_similarity"]["contrast"]}
        cover={}
        for c,p in d.groupby("context"):
            known=levels[levels.context.eq(c)&levels.study.eq(study)]
            cover[c]={"profiles":len(p),"identities":p.cluster.nunique(),"defined_primary":p.pie.notna().sum(),
                "min_tested_nonself":p.n_tested.min(),"max_tested_nonself":p.n_tested.max(),
                "gene_readouts_median":p.n_tested.median(),"defined_transfer":p.transfer.notna().sum(),
                "eligible_per_axis":{a:known[a].notna().sum() for a in ["agreement","network","basal"]}}
        index[study]={"unique_identities":d.cluster.nunique(),"profiles":len(d),"by_context":cover,"selected_views":panels}
    save(RESULTS/"summary.json",cast({"endpoint":"Within-profile Spearman correlation of predicted and measured signed log2 fold changes on finite tested non-self common genes.",
        "contrast":"Mean in top two prospective quintiles minus mean in bottom two; equal context weights.",
        "uncertainty":"3,999 perturbation-identity cluster resamples, two-sided 98.333% intervals for primary contrasts, fixed three-axis family.",
        "studies":index,"independent_check":"evidence/numeric_overlap.json","freeze":"evidence/release_B.json"}))
if __name__=="__main__":summarize()
