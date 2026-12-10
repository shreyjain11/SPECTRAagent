"""Create and genuinely execute both Jupyter notebooks. In-process execution needs no kernel ports."""
import argparse,os,contextlib
from pathlib import Path
import nbformat as nb
from nbformat.v4 import new_notebook, new_markdown_cell as md, new_code_cell as code
from IPython.core.interactiveshell import InteractiveShell
from IPython.utils.capture import capture_output
from common import ROOT

setup='''from pathlib import Path
import json
import numpy as np
import pandas as pd
from IPython.display import display, Image, Markdown
root = next(p for p in [Path.cwd(), Path.cwd() / "audit", *Path.cwd().parents] if (p / "evidence" / "split_audit.json").is_file())
read = lambda p: json.loads((root / p).read_text())
'''
def sources():
    return [
      md("# Which observations could PIE use?\n\nThis notebook reconstructs panel counts and precision diagnostics from the saved prospective rows. The executable checkpoint-to-source join is in `scripts/verify_split.py`. It uses pinned inputs and the embedded checkpoint configuration."),
      code(setup+'binding = read("evidence/split_audit.json")\ndisplay(pd.Series({"Checkpoint": binding["experiment"], "Training profiles": sum(binding["training_counts"].values()), "Validation profiles": binding["reference_files"]["val"]["rows"], "Source datasets": ", ".join(binding["label_evidence_dataset"]), "Training SHA-256": binding["reference_files"]["train"]["sha256"]}).to_frame("Verified value"))'),
      md("## Two independently collected screens\n\nK562 provides development measurements. X-Atlas/Orion supplies HCT116 and HEK293T. All shared perturbation identities were assigned to just one study before scoring. The common readout genes serve as coordinates."),
      code('''panel = pd.read_csv(root / "evidence/prospective_panel.csv.gz")
assert panel.profile.is_unique
assert set(panel[panel.study=="A"].cluster).isdisjoint(panel[panel.study=="B"].cluster)
display(panel.groupby(["study","context"]).agg(profiles=("profile","size"), identities=("cluster","nunique")))'''),
      md("## Precision before response access\n\nFive levels must have distinct measured similarity and adequate independent support. The projected interval half-width accounts for equal weighting of contexts and repeated identities. The design limit is 0.10."),
      code('''gates = read("evidence/qualified_panels.json")
table = pd.DataFrame([{"panel":k,"identities":v["clusters"],"distinct values":v["effective_values"],"projected half-width":v["width"],"gate passed":v["pass"],"primary view":v["selected"]} for k,v in gates.items()]).set_index("panel")
display(table.round(3))'''),
      code('''import matplotlib.pyplot as plt, io
levels = pd.read_csv(root / "evidence/panel_levels.csv.gz")
p = levels[(levels.axis=="agreement") & levels.primary]
fig, ax = plt.subplots(figsize=(7.5,2.8))
edges = np.linspace(p.similarity.min()-.001,p.similarity.max()+.001,23)
for study, label, color in [("A","K562","#124b68"),("B","HCT116","#b14c19")]:
    x = p.loc[p.study==study,"similarity"]
    ax.hist(x, bins=edges, weights=np.repeat(1/len(x),len(x)), histtype="step", lw=2, label=f"{label} (n={len(x)})",color=color)
ax.set(xlabel="Agreement between training response profiles (Spearman ρ)", ylabel="Fraction of identities")
ax.spines[["top","right"]].set_visible(False)
ax.legend(frameon=False)
fig.tight_layout()
buf=io.BytesIO()
fig.savefig(buf,format="png",dpi=130)
plt.close(fig)
display(Image(data=buf.getvalue()))'''),
      md("All perturbation-response sources have executable row maps. Target controls are permitted inference inputs. The baseline uses eligible training records. Its construction never reads an evaluation response.")
    ]
def accuracy():
    return [
      md("# PIE accuracy on held-out expression profiles\n\nFresh checkpoint outputs are evaluated against measured log₂ fold changes. Each dot in a curve aggregates independent perturbation identities at a predetermined similarity level. Results apply to the fixed checkpoint and measured contexts."),
      code(setup+'''tests = {k:v for s in ["A","B"] for k,v in read(f"results/tests_{s}.json").items()}
report = pd.DataFrame([{"panel": k, "profiles": v["n"], "identities": v["n_clusters"], "high − low":v["endpoints"]["pie"]["contrast"],"lower":v["endpoints"]["pie"]["ci"][0],"upper":v["endpoints"]["pie"]["ci"][1],"disposition":v["disposition"]} for k,v in tests.items()]).set_index("panel")
display(report.round(3))'''),
      md("## Training-response agreement\n\nSpearman correlation compares predicted and measured expression ranks within each profile after removing the directly targeted readout. Shading gives pointwise uncertainty. The horizontal axis runs from greater to lesser training agreement in both panels."),
      code('display(Image(filename=str(root / "figures/training-agreement.png"),width=820))'),
      md("## Recompute the contrasts\n\nEach context has equal weight. Perturbations, including all their measured contexts, form the bootstrap clusters. The tested contrast uses the two upper and two lower quintiles."),
      code('''levels=pd.read_csv(root/"evidence/panel_levels.csv.gz")
profiles=pd.concat([pd.read_csv(root/f"results/profiles_{s}.csv.gz") for s in "AB"])
rows=levels.merge(profiles[["profile","pie","transfer"]],on="profile",validate="many_to_one")
recomputed=[]
for (s,a,v),d in rows.groupby(["study","axis","view"]):
    gap=d[d.five>=4].groupby("context").pie.mean().mean()-d[d.five<=2].groupby("context").pie.mean().mean()
    recorded=tests[f"{s}_{a}_{v}"]["endpoints"]["pie"]["contrast"]
    assert abs(gap-recorded)<1e-8
    recomputed.append((s,a,v,gap,len(d)))
display(pd.DataFrame(recomputed,columns=["study","axis","view","recomputed gap","profiles"]).round(3))'''),
      md("## Recompute the primary intervals\n\nResample whole perturbation identities 3,999 times. On the two single-context agreement panels, each identity contributes one profile. The interval quantiles preserve the three-axis Bonferroni family."),
      code('''checked=[]
for study in ["A","B"]:
    panel=rows[(rows.study==study)&(rows.axis=="agreement")&rows.primary].sort_values(["context","profile"])
    assert panel.cluster.is_unique and panel.context.nunique()==1
    ids,index=np.unique(panel.cluster,return_inverse=True)
    draws=np.random.default_rng(71021).multinomial(len(ids),np.full(len(ids),1/len(ids)),size=3999).astype(np.float32)
    draws_by_profile=draws[:,index]
    def means(mask):
        weights=draws_by_profile[:,mask]
        values=panel.loc[mask,"pie"].to_numpy(dtype=np.float32)
        return np.einsum("ij,j->i",weights,values,optimize=False)/weights.sum(axis=1)
    gap=means((panel.five>=4).to_numpy())-means((panel.five<=2).to_numpy())
    interval=np.quantile(gap,[.05/6,1-.05/6])
    declared=tests[f"{study}_agreement_{panel['view'].iloc[0]}"]["endpoints"]["pie"]["ci"]
    np.testing.assert_allclose(interval,declared,atol=2e-6)
    checked.append([study,len(ids),*interval])
display(pd.DataFrame(checked,columns=["study","identities","adjusted lower","adjusted upper"]).round(3))'''),
      code('display(Image(filename=str(root / "figures/axis-contrasts.png"),width=820))'),
      md("## Controls and calibration\n\nThe transfer comparator uses historical responses only. The assay adjustment accounts for measured response spread, cell count, target basal abundance, source count and cell context. Secondary comparisons use the A/B outcome-access record."),
      code('''display(pd.DataFrame([{"panel":k,"PIE":v["endpoints"]["pie"]["contrast"],"fixed transfer":v["endpoints"]["transfer"]["contrast"],"adjusted":v["adjusted_contrast"],"top 20% rank":v["endpoints"]["pie_strong"]["contrast"],"realized training similarity":v["endpoints"]["truth_source_similarity"]["contrast"]} for k,v in tests.items()]).set_index("panel").round(3))
display(pd.Series(read("evidence/calibration.json")).to_frame("Native-axis calibration"))'''),
      md("## Exploratory DE endpoint\n\nThe official self-inclusive K562 scores motivated this check after the primary metric was frozen. It compares average precision with and without the directly targeted readout on the same measured profiles."),
      code('display(Image(filename=str(root / "figures/de-target-definition.png"),width=820))'),
      md("Attribution: Verma et al. (2026), *PIE: Generalizing perturbation effects across unseen perturbations, contexts and datasets*. The report distinguishes the paper's results from the calculations above. [Paper](https://doi.org/10.64898/2026.10.02.756297)")
    ]
def execute(name,cells):
    n=new_notebook(cells=cells,metadata={"kernelspec":{"display_name":"Python 3","language":"python","name":"python3"},"language_info":{"name":"python","version":__import__("platform").python_version()}})
    where=ROOT/"notebooks";where.mkdir(exist_ok=True)
    shell=InteractiveShell.instance();count=0
    with contextlib.chdir(where):
        for c in n.cells:
            if c.cell_type!="code":continue
            count+=1
            with capture_output() as capture:
                result=shell.run_cell(c.source,store_history=False,silent=False)
            if result.error_before_exec or result.error_in_exec:raise RuntimeError(capture.stdout) from (result.error_in_exec or result.error_before_exec)
            c.execution_count=count;c.outputs=[]
            if capture.stdout:c.outputs.append(nb.v4.new_output("stream",name="stdout",text=capture.stdout))
            if capture.stderr:c.outputs.append(nb.v4.new_output("stream",name="stderr",text=capture.stderr))
            for o in capture.outputs:
                c.outputs.append(nb.v4.new_output("display_data",data=o.data,metadata=o.metadata or {}))
    nb.validate(n);nb.write(n,where/(name+".ipynb"))
    assert any("image/png" in o.get("data",{}) for c in n.cells if c.cell_type=="code" for o in c.outputs)
    print(name,count,"executed cells")
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("book",choices=["sources","accuracy"]);s=p.parse_args().book
    execute("01_source_and_panel_audit" if s=="sources" else "02_accuracy",sources() if s=="sources" else accuracy())
