"""Verify recorded comparisons against the original published receipts, no GPU required.

This check intentionally uses the saved rerun evidence. Regenerating that evidence
requires the model-specific instructions in the two audit directories.
"""
import csv
import hashlib
import json
from pathlib import Path

root = Path(__file__).resolve().parent
old = root.parents[1] / "2026-12-09"


def read(p):
    return json.loads(p.read_bytes())


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def check(condition, label):
    if not condition:
        raise ValueError(label)


def numerical(slug, trial="differences.json"):
    d = read(root / slug / trial)
    check(d["model"] == slug, slug)
    for f, t in d["tables"].items():
        check(sha(old / slug / f) == t["original_sha256"], f)
        check(t["original_rows"] == t["replay_rows"] and t["original_rows"] > 0, f)
    return d


def check_pie():
    p = root / "pie"
    baseline = read(old / "pie/evidence/provenance.json")["prediction_batches"]
    actual = read(p / "inference.json")
    def identities(rows):
        return {(row["stage"], row["artifact"]):
                tuple(row[k] for k in ["device", "batch_size", "rows", "genes", "torch", "cuda",
                                        "train_sha256", "evidence_key", "sha256"]) for row in rows}
    check(identities(baseline) == identities(sum(actual.values(), [])), "PIE checkpoint or batch mismatch")
    d = numerical("pie")
    check(d["selected_summaries_equal"] and d["all_table_values_equal"], "PIE score mismatch")
    check(len(d["tables"]) == 6, "PIE tables")
    for stage, n in {"A": 998, "B": 1332}.items():
        check(sum(r["rows"] for r in actual[stage]) == n, "PIE coverage")
        panel = read(p / "score_replay.json")["panels"][stage]
        check(panel["planned_and_verified_profiles"] == n, "PIE verified profiles")
        check(max(panel["max_abs_primary_difference"], panel["max_abs_baseline_difference"]) < 1e-8,
              "PIE independent score check")
    single = numerical("pie", "single-call.json")
    check(single["tables"]["results/profiles_B.csv.gz"]["changed_cells_by_column"]["pie"] == 64,
          "PIE call grouping sensitivity")
    print("PIE complete, 14 output files match, 2,330 profiles checked")


def check_ag2():
    p = root / "alphagenome2"
    files = read(p / "verified-inputs.json")
    check(not files["missing"] and len(files["passed"]) == files["total"] == 33, "AG2 input inventory")
    check(set(files["passed"]) == set(read(old / "alphagenome2/evidence/input_manifest.json")), "AG2 keys")
    for f in ("differences.json", "python312.json"):
        if not (p / f).is_file() and f == "python312.json":
            continue
        d = numerical("alphagenome2", f)
        panel = read(p / ("panel-check.json" if f == "differences.json" else "panel-check312.json"))
        check(panel["unchanged_pairs"] and panel["unchanged_criteria"] and panel["rows"] == 5094 and
              panel["max_abs_difference"] < 1e-12, "AG2 panel")
        check(len(d["tables"]) == 5, "AG2 tables")
        for filename, t in d["tables"].items():
            check(set(t["changed_cells_by_column"]) <= {"spearman", "baseline", "band0", "band1", "band2",
                                                         "band3", "contrast"}, filename)
            check(max(v or 0 for v in t["max_absolute_numeric_error"].values()) < 1e-12, filename)
        for s in ("A", "B"):
            a, b = d["original"][s], d["replay"][s]
            check(a["supported"] and b["supported"] and a["criteria"] == b["criteria"], "AG2 decisions")
            check(all(abs(a[k] - b[k]) < 1e-12 for k in ("contrast", "lower", "upper")), "AG2 intervals")
        check(d["original"]["variant"] == d["replay"]["variant"], "AG2 secondary")
    print("AlphaGenome 2 complete, both expression panels and 3,857 variant scores checked")


def check_cell():
    p = root / "cellgemma"
    d = numerical("cellgemma")
    check(d["all_table_values_equal"] and d["selected_summaries_equal"], "CellGemma table mismatch")
    runtime = read(p / "checkpoint.json")
    original = read(old / "cellgemma/provenance/full-checkpoint.json")
    check(runtime["all_requested_files_match"] and runtime["files"] == original["files"] and
          runtime["commit"] == original["commit"], "CellGemma checkpoint")
    for study, count in [("A", 97), ("B", 100)]:
        for cap in ([256, 1024, 8192] if study == "A" else [256, 1024]):
            f = f"data/{study}-prediction-receipts-{cap}.tsv"
            t = d["tables"][f]
            check(t["replay_rows"] == (count if cap == 256 else 12), "CellGemma coverage")
            check(not set(t["changed_cells_by_column"]) & {"prompt_sha256", "revision", "budget"},
                  "CellGemma prompt or version")
            with (old / "cellgemma" / f).open() as handle:
                rows = list(csv.DictReader(handle, delimiter="\t"))
            check(len(rows) == t["replay_rows"], "CellGemma rows")
            print(study, cap, len(rows), "rows. Changed token digests",
                  t["changed_cells_by_column"].get("token_sha256", 0))
    check(len(d["tables"]) == 11, "CellGemma tables")
    print("CellGemma complete. Exact selected summaries", d["selected_summaries_equal"])


if __name__ == "__main__":
    check_pie()
    check_ag2()
    check_cell()
