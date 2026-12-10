"""Independently reproduce aggregate PIE endpoints and confidence intervals from the released tables."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd


def check_one_panel(panel, tests, curves):
    identities = sorted(panel.cluster.unique())
    index = {label: i for i, label in enumerate(identities)}
    size = len(index)
    weights = np.random.default_rng(71021).multinomial(size, np.full(size, 1 / size), size=3999)
    endpoints = {}
    for metric in ("pie", "transfer", "pie_minus_transfer"):
        means, bootstraps = [], []
        for subset in (panel.five <= 2, panel.five >= 4):
            cell_means, cell_draws = [], []
            for _, context in panel[subset].dropna(subset=[metric]).groupby("context"):
                positions = [index[g] for g in context.cluster]
                observed = context[metric].to_numpy()
                selected = weights[:, positions]
                denominator = selected.sum(axis=1)
                boot = np.divide(selected @ observed, denominator, where=denominator > 0,
                                 out=np.full(len(denominator), np.nan))
                cell_draws.append(boot)
                cell_means.append(observed.mean())
            means.append(np.mean(cell_means))
            bootstraps.append(np.mean(cell_draws, axis=0))
        difference = means[1] - means[0]
        ci = np.nanquantile(bootstraps[1] - bootstraps[0], [.05/6, 1-.05/6])
        endpoint = tests["endpoints"][metric]
        observed_values = [*means, difference, *ci]
        published = [endpoint["low"], endpoint["high"], endpoint["contrast"], *endpoint["ci"]]
        error = float(np.max(np.abs(np.asarray(published) - observed_values)))
        if error > 2e-6:
            raise ValueError(f"{metric}: endpoint discrepancy {error}")
        endpoints[metric] = {"low": means[0], "high": means[1], "difference": difference,
                             "interval": ci.tolist(), "max_absolute_discrepancy": error}
    curve_errors = []
    for row in curves.itertuples(index=False):
        level_col = {5:"five", 10:"ten"}[row.levels]
        data = panel.loc[panel[level_col] == row.level]
        data = data.dropna(subset=[row.metric])
        if len(data) != row.n_profiles or data.cluster.nunique() != row.n_clusters:
            raise ValueError("Curve support counts differ")
        if len(data):
            estimate = data.groupby("context")[row.metric].mean().mean()
            curve_errors.append(abs(estimate - row.estimate))
    max_curve_error = max(curve_errors, default=0)
    if max_curve_error > 2e-6:
        raise ValueError(f"Level mean discrepancy {max_curve_error}")
    if len(panel) != tests["n"] or size != tests["n_clusters"]:
        raise ValueError("Panel support differs")
    return {"profiles":len(panel), "unique_clusters":size, "contexts":panel.context.nunique(),
            "eligible_for_decision":tests["eligible_for_decision"], "supported":tests["supported"],
            "recalculated_endpoints":endpoints, "curve_points_checked":len(curve_errors),
            "max_absolute_curve_discrepancy":max_curve_error}


def main(root, destination):
    receipt = json.loads((root / "evidence/release_B.json").read_text())
    for name, expected in receipt["frozen_artifact_sha256"].items():
        if hashlib.sha256((root / name).read_bytes()).hexdigest() != expected:
            raise ValueError(f"Replication receipt mismatch in {name}")
    levels = pd.read_csv(root / "evidence/panel_levels.csv.gz")
    out = {"method":"Independent implementation using fixed panel, per-profile ranks, equal context means, and 3,999 fixed-seed cluster-bootstrap draws. Endpoint intervals use the prespecified three-test adjustment.",
           "replication_release_utc":receipt["timestamp_utc"], "frozen_files_verified":len(receipt["frozen_artifact_sha256"]),
           "model_predictions":"Original study outputs from released PIE weights; this check recalculates the reported performance contrasts.", "cohorts":{}, "panels":{}}
    used = {}
    for stage in ("A", "B"):
        profiles = pd.read_csv(root / f"results/profiles_{stage}.csv.gz")
        curves = pd.read_csv(root / f"results/curves_{stage}.csv")
        tests = json.loads((root / f"results/tests_{stage}.json").read_text())
        out["cohorts"][stage] = {"profiles_scored":len(profiles),"unique_clusters":profiles.cluster.nunique()}
        for (axis, view), sliced in levels.loc[levels.study == stage].groupby(["axis","view"]):
            panel = sliced.merge(profiles, on=["study","context","profile","cluster"], validate="one_to_one")
            if len(panel) != len(sliced):
                raise ValueError("Missing scored profiles")
            panel["pie_minus_transfer"] = panel.pie - panel.transfer
            key = f"{stage}_{axis}_{view}"
            level_curve = curves[(curves["axis"] == axis) & (curves["view"] == view)]
            out["panels"][key] = check_one_panel(panel, tests[key], level_curve)
            if tests[key]["eligible_for_decision"]:
                used[stage,axis] = set(panel.cluster)
    out["shared_cluster_counts_by_confirmed_axis"] = {axis:len(used["A",axis] & used["B",axis])
                                                     for axis in receipt["confirm_axes"]}
    destination.parent.mkdir(parents=True, exist_ok=True)
    destination.write_text(json.dumps(out, indent=2, allow_nan=False)+"\n")
    print(json.dumps({k:v for k,v in out.items() if k in ("cohorts","shared_cluster_counts_by_confirmed_axis","frozen_files_verified")}))


if __name__ == "__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("audit", type=Path)
    parser.add_argument("output", type=Path)
    options=parser.parse_args()
    main(options.audit, options.output)
