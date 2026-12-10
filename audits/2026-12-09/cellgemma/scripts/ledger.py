"""Build the readout and condition hypothesis ledger from retained decision records."""
import csv
import json
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
NAMES = {
    "R": "Matched reference directional recurrence",
    "H": "Directional recurrence in H1 training",
    "V": "Basal source expression in H1 training",
    "K": "Nearest Arc training target by graph-neighbor Jaccard",
    "E": "Basal target expression rank",
    "S": "Frequency of prior shifts within 0.10 of baseline",
    "S2": "Same S feature and five-level endpoint, with a tie-preserving eight-level sensitivity",
    "M": "Historical dispersion about the perturbed median and continuous absolute error",
}


def load(*path):
    return json.loads(ROOT.joinpath(*path).read_text())


def decisions(study):
    rows = {d["axis"]: d for d in load("results", f"{study}-decisions.json")}
    for axis in ("S", "S2", "M"):
        rows[axis] = load("results", f"{study}-{axis}-decision.json")
    return rows


def write():
    confirmation = load("frozen", "confirmation.json")
    selected = set(confirmation["confirmatory_candidates"])
    rows = []
    for study in ("A", "B"):
        original = load("provenance", f"{study}-panel.json")
        stability = load("provenance", f"{study}-S-panel.json")
        summary = load("results", f"{study}-summary.json")
        intervals = summary["additional_family_intervals"]
        for axis, decision in decisions(study).items():
            is_s = axis in ("S", "S2")
            is_m = axis=="M"
            is_target = axis in ("K", "E")
            threshold = .10 if is_s else decision["meaningful"]
            gate = load("provenance", f"{study}-M-panel.json") if is_m else (stability if is_s else original["gates"][axis])
            lower, upper = decision["interval"] if is_s or is_m else decision["ci99"]
            half_goal = .020 if is_m else (.06 if is_s else (.17 if is_target else .04))
            family = intervals.get(axis, [lower, upper])
            fully = summary["final_eight_candidate_intervals"][axis]
            failed = [name for name, passed in decision["conditions"].items() if not passed]
            if fully[0] <= 0 or (fully[1] - fully[0]) / 2 > half_goal:
                failed.append("final eight-candidate interval")
            if study == "A":
                if axis in selected:
                    disposition = "discovery supported, sent to frozen independent test"
                elif decision["status"] == "supported":
                    disposition = "discovery supported, independent pre-scoring requirement failed"
                else:
                    disposition = decision["status"]
                if axis in selected:
                    action = "Execute the already reserved H1 confirmation once"
                elif axis == "S":
                    action = "Retain original inadequate H1 eight-bin check and separate pre-outcome repair"
                elif fully[1] < threshold:
                    action = "Close the prespecified effect size on the complete measured K562 panel"
                else:
                    action = "Complete K562 holdout exhausted. A separately frozen, adequately sized independent screen would be required to resolve this effect size."
            elif axis not in selected:
                disposition = "descriptive; independent original eight-bin check inadequate" if axis == "S" else "descriptive only; discovery did not qualify"
                action = "Preserve as descriptive"
            elif decision["status"] == "supported" and not failed:
                disposition = "replicated for the frozen comparison"
                action = "Report the two-study scope and controls"
            else:
                disposition = "independent " + decision["status"]
                if decision["status"] == "frozen conjunction not supported" and fully[1] < threshold:
                    disposition = "independent meaningful effect not reproduced"
                action = "Retain discovery and independent outcomes separately"
            rows.append({
                "candidate": axis, "hypothesis": NAMES[axis], "study": study,
                "role": "development" if study == "A" else ("confirmation" if axis in selected else "descriptive"),
                "frozen_specification": "frozen/dispersion.md" if is_m else ("frozen/tie_repair.md" if axis == "S2" else ("frozen/amplitude.md" if is_s else "frozen/design.md")),
                "exposure_when_defined": ("A fixed baseline and one timing case, B outcomes sealed" if is_m else ("A fixed baseline inspected, B outcomes sealed" if is_s else "both evaluation outcomes sealed")),
                "unit": "condition", "metric": "mean absolute error" if is_m else ("within-tolerance fraction" if is_s else ("Pearson delta" if is_target else "sign accuracy")),
                "direction": "farthest minus nearest of five levels" if is_m else "nearest minus farthest of five levels",
                "eligible_conditions": sum(v["units"] for v in gate["levels"]) if is_target else original["scored_candidate_counts"],
                "gate_minimum_level_units": min(v["units"] for v in gate["levels"]),
                "level_unit": "condition" if is_target else "readout",
                "meaningful_difference": threshold, "target_half_width": half_goal,
                "estimate": decision["difference"], "interval_coverage": 1-.05/8 if is_m else (1-.05/7 if axis=="S2" else (1-.05/6 if axis=="S" else .99)),
                "lower": lower, "upper": upper,
                "seven_family_lower": family[0] if axis not in ("S","M") else "", "seven_family_upper": family[1] if axis not in ("S","M") else "",
                "final_eight_family_lower": fully[0], "final_eight_family_upper": fully[1],
                "failed_checks": " | ".join(failed), "original_rule_result": decision["status"],
                "disposition": disposition, "next_action_or_closure": action,
                "curve_file": f"data/{study}-M-curves.tsv" if is_m else (f"data/{study}-S-curves.tsv" if is_s else f"data/{study}-curves.tsv.gz"),
                "controls_and_checks": f"results/{study}-{axis}-decision.json" if is_s or is_m else f"results/{study}-decisions.json",
            })
    with (ROOT/"results"/"axis-ledger.tsv").open("w",newline="") as f:
        tab = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter="\t")
        tab.writeheader()
        tab.writerows(rows)
    candidates = {}
    for axis in selected:
        panels = {}
        for r in rows:
            if r["candidate"] != axis:
                continue
            panels[r["study"]] = {"role":r["role"], "conditions":r["eligible_conditions"],
                                  "effect":r["estimate"], "interval":[r["final_eight_family_lower"],r["final_eight_family_upper"]],
                                  "failed_checks":r["failed_checks"], "disposition":r["disposition"],
                                  "curve":r["curve_file"], "decision":r["controls_and_checks"]}
        candidates[axis] = {"frozen_claim":confirmation["confirmatory_claims"][axis]["statement"],
                            "replicated":panels["B"]["disposition"]=="replicated for the frozen comparison",
                            "panels":panels}
    record = {"audit_id":"cellgemma-e4b-retrospective-k562-h1-20261209",
              "model":"google/cellgemma-e4b", "revision":load("provenance","split_audit.json")["revision"],
              "analysis":"new audit calculation", "primary_generated_tokens":256,
              "resampling_unit":"unique perturbation in each experiment", "bootstrap_resamples":12000,
              "endpoint_interval_coverage":1-.05/8, "planned_candidates":list(NAMES),
              "confirmatory_candidates":candidates, "full_attempt_ledger":"results/axis-ledger.tsv",
              "scope":"Two independently collected human screens, fixed readout populations and calibration banks, substantially shared perturbation identities, one decoding seed.",
              "independence":"provenance/independence.json","freeze":"frozen/confirmation.json",
              "overall_accuracy":"results/profile-metrics.tsv"}
    (ROOT/"results"/"audit-result.json").write_text(json.dumps(record,indent=2)+"\n")


if __name__ == "__main__":
    write()
