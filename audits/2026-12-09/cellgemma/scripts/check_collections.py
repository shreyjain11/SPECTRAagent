"""Check full source record identities and K562/H1 collection overlap using metadata alone."""
from common import *
from sources import label_metadata


def run():
    train = set(arc_split("Training"))
    test = set(arc_split("Test"))
    sets = {}
    details = {}
    summaries = []
    for s in ("A","B"):
        _, ri, rt, _ = label_metadata(s,True)
        _, ei, et, _ = label_metadata(s,False)
        r_ctrl = set(ri[rt=="NON-TARGETING"])
        e_ctrl = set(ei[et=="NON-TARGETING"])
        r_pert = set(ri[np.isin(rt,list(train))])
        e_pert = set(ei[np.isin(et,list(test))])
        common_ids = set(ri)&set(ei)
        rf, ef = masks(np.array(sorted(r_ctrl))), masks(np.array(sorted(e_ctrl)))
        actual_ref = {k for k,f in zip(sorted(r_ctrl),rf) if f==0}
        actual_input = {k for k,f in zip(sorted(e_ctrl),ef) if f==1}
        actual_outcome = {k for k,f in zip(sorted(e_ctrl),ef) if f in (2,3,4)}
        detail = {"row_id_definition":"promoter-construct aggregate within an archive" if s=="A" else "single-cell barcode with collection suffix",
                  "reference_evaluation_files_individually_unique":bool(len(set(ri))==len(ri) and len(set(ei))==len(ei)),
                  "reference_test_perturbed_row_keys":len(r_pert&e_pert),
                  "evaluation_perturbed_rows_sharing_reference_control_keys":len(e_pert&r_ctrl),
                  "reference_perturbed_rows_sharing_evaluation_control_keys":len(r_pert&e_ctrl),
                  "all_reference_evaluation_row_key_intersection":len(common_ids),
                  "control_key_intersection_across_files":len(r_ctrl&e_ctrl),
                  "overlap_between_assigned_control_roles":len(actual_ref&(actual_input|actual_outcome))+len(actual_input&actual_outcome),
                  "source_collections":"Replogle essential day 6 and genome-wide day 8, different libraries" if s=="A" else "Arc fixed training and test files, common non-targeting cells identified by barcode"}
        assert detail["reference_evaluation_files_individually_unique"]
        assert not (r_pert&e_pert or e_pert&r_ctrl or r_pert&e_ctrl or actual_ref&(actual_input|actual_outcome))
        if s=="B":
            assert common_ids==(r_ctrl&e_ctrl)
        sets[s]=e_pert
        details[s]=detail
        p=np.load(WORK/f"{s}-panel.npz")
        sizes=[int((et==t).sum()) for t in p["targets"]]
        direct=int(np.isin(p["targets"],p["genes"]).sum())
        summaries.append({"study":s,"conditions":len(sizes),"assay_unit":"promoter pseudobulk" if s=="A" else "cell",
                          "condition_measurement_units":sum(sizes),"min_units_per_condition":min(sizes),
                          "median_units_per_condition":float(np.median(sizes)),"max_units_per_condition":max(sizes),
                          "calibration_conditions":len(set(rt)&train),"readouts":len(p["genes"]),
                          "direct_coordinates_omitted":direct,"scored_condition_readout_pairs":len(sizes)*len(p["genes"])-direct,
                          "reference_control_units":len(actual_ref),"input_control_units":len(actual_input),
                          "outcome_control_units":len(actual_outcome)})
    cross=sets["A"]&sets["B"]
    assert not cross
    record(PROV/"collection-check.json",{"metadata_only":True,"studies":details,
           "cross_study_intersection_of_evaluated_source_record_ids":len(cross),
           "interpretation":"Different units and independently collected human K562 and H1 experiments. Cross-archive construct labels do not identify physical K562 cells. Matched target identities recur across the two studies."})
    pd.DataFrame(summaries).to_csv(DATA/"panel-counts.tsv",sep="\t",index=False)


if __name__=="__main__":
    run()
