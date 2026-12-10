"""Compare all decoded corrections against the pinned publisher's PyTorch example."""
import argparse
import ast
import hashlib
import json
import os
import re
from pathlib import Path

import numpy as np
import torch
from safetensors.torch import load_file
from torch import nn


ROOT = Path(__file__).resolve().parents[1]
CARD_SHA256 = "e78ea820377cfb6546257212ff3fbdad346fdb17fe35ede575d5e2573e489663"


def reference(card):
    raw = card.read_bytes()
    assert hashlib.sha256(raw).hexdigest() == CARD_SHA256
    definitions = {}
    for block in re.findall(r"```python\n(.*?)```", raw.decode(), re.S):
        # The released class docstring starts with three spaces, its methods with four.
        block = block.replace('\n   """MLP decoder', '\n    """MLP decoder')
        for node in ast.parse(block).body:
            if isinstance(node, (ast.ClassDef, ast.FunctionDef)) and node.name in (
                "ExpressionDecoder", "parse_genes", "reconstruct"
            ):
                definitions[node.name] = node
    assert len(definitions) == 3
    scope = {"nn": nn, "torch": torch, "np": np}
    # Only the three inspected definitions from the checksum-pinned example run.
    module = ast.Module(body=list(definitions.values()), type_ignores=[])
    exec(compile(module, "<pinned CellGemma decoder example>", "exec"), scope)
    return scope["ExpressionDecoder"], scope["reconstruct"]


def check(study, source, work, publisher_only=False):
    cls, reconstruct = reference(source / "model-card.md")
    decoder_name = {"A": "k562", "B": "vcc"}[study]
    config = json.loads((source / f"{decoder_name}-config.json").read_text())
    decoder = cls(config["input_dim"], config["hidden_dims"]).eval()
    decoder.load_state_dict(load_file(source / f"{decoder_name}-model.safetensors"))
    panel = np.load(work / f"{study}-panel.npz")
    base = panel["base"].astype(np.float32)
    control = panel["control"].astype(np.float32)
    genes = panel["genes"].tolist()
    outcomes = np.load(work / f"{study}-outcomes.npz")
    o_rows = {v:i for i,v in enumerate(outcomes["keys"])}
    o_cols = {v:i for i,v in enumerate(outcomes["genes"])}
    observed = outcomes["expression"][np.ix_([o_rows[t] for t in panel["targets"]], [o_cols[g] for g in genes])]
    observed = observed - panel["control_truth"]
    measures = []
    for budget in ((8192,) if publisher_only else (256, 1024)):
        path = ROOT / "data" / f"{study}-decoded-{budget}.npz"
        if not path.exists():
            continue
        compact = np.load(path)
        rows = int(compact["shape"][0])
        assert rows == (len(panel["targets"]) if budget == 256 else 12)
        ptr, idx, vals = compact["indptr"], compact["indices"], compact["data"]
        maximum = 0.0
        tolerance_disagreements = 0
        sign_disagreements = 0
        for i, target in enumerate(panel["targets"][:rows]):
            code = hashlib.sha256(("cg-retro-condition-v1/" + target).encode()).hexdigest()[:16]
            raw = json.loads((work / "generations" / f"{study}-{code}-{budget}.json").read_text())
            expr, reference_shift = reconstruct(raw["text"], genes, control, base, decoder)
            computed = base.copy()
            selected = slice(ptr[i], ptr[i + 1])
            computed[idx[selected]] += vals[selected]
            maximum = max(maximum, float(np.max(np.abs(computed - expr))))
            np.testing.assert_allclose(computed, expr, rtol=2e-6, atol=2e-6)
            audit_shift = panel["base"] - panel["control"]
            audit_shift[idx[selected]] += vals[selected]
            retained = panel["genes"] != target
            tolerance_disagreements += int(np.sum(retained & ((np.abs(audit_shift-observed[i])<=.10) !=
                                                                  (np.abs(reference_shift-observed[i])<=.10))))
            sign_disagreements += int(np.sum(retained & (np.sign(audit_shift) != np.sign(reference_shift))))
        measures.append({"budget": budget, "conditions": rows, "coordinates_compared": rows * len(genes),
                         "maximum_absolute_discrepancy": maximum,
                         "within_0_10_classification_changes_from_full_float32_reconstruction":tolerance_disagreements,
                         "shift_sign_changes_from_full_float32_reconstruction":sign_disagreements})
    assert measures
    return {"study": study, "reference": "pinned model-card PyTorch reconstruction, class docstring indentation normalized",
            "card_sha256": CARD_SHA256, "rtol": 2e-6, "atol": 2e-6, "torch": torch.__version__,
            "checks": measures}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("study", choices=["A", "B"])
    parser.add_argument("--publisher-only", action="store_true")
    parser.add_argument("--source", type=Path, default=Path(os.environ.get("AUDIT_SOURCE", ROOT.parent / ".local/source")))
    parser.add_argument("--work", type=Path, default=Path(os.environ.get("AUDIT_WORK", ROOT.parent / ".local/work")))
    args = parser.parse_args()
    torch.set_num_threads(1)
    if args.publisher_only and args.study != "A":
        parser.error("The publisher-budget development sample is K562 only")
    answer = check(args.study, args.source, args.work, args.publisher_only)
    label = "publisher-decoder" if args.publisher_only else "decoder"
    (ROOT / "provenance" / f"{args.study}-{label}-check.json").write_text(json.dumps(answer, indent=2) + "\n")
    print(answer)
