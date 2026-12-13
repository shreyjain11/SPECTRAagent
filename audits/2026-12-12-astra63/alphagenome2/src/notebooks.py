"""Build, execute and save the two portable notebooks."""

from pathlib import Path
import sys
import nbformat as nb
from nbclient import NotebookClient
from jupyter_client import KernelManager
from textwrap import dedent


def run(name, blocks):
    work = nb.v4.new_notebook()
    work.metadata.kernelspec = dict(
        name="python3", display_name="Python 3", language="python"
    )
    for i, (kind, x) in enumerate(blocks):
        f = nb.v4.new_markdown_cell if kind == "md" else nb.v4.new_code_cell
        cell = f(dedent(x).strip())
        cell.id = f"{name}-{i:02}"
        work.cells.append(cell)
    import tempfile

    km = KernelManager(
        kernel_name="python3", transport="ipc", ip=str(Path(tempfile.mkdtemp()) / "nb")
    )
    km.kernel_spec.argv[0] = sys.executable
    client = NotebookClient(
        work, km=km, timeout=120, record_timing=False, allow_errors=False
    )
    client.execute(cwd=str(Path("notebooks").resolve()), cleanup_kc=True)
    for cell in work.cells:
        cell.metadata.pop("execution", None)
    nb.validate(work)
    print(
        name,
        sum(
            o.output_type == "display_data" and "image/png" in o.data
            for c in work.cells
            for o in c.get("outputs", [])
        ),
        "embedded plots",
    )
    nb.write(work, Path("notebooks") / (name + ".ipynb"))


start = """\
import os, sys, json
from pathlib import Path
import pandas as pd
import numpy as np
from scipy.stats import t
from IPython.display import Image, display
if Path.cwd().name == 'notebooks':
    os.chdir('..')
sys.path.insert(0, str(Path('src').resolve()))
import figures
from validate import public
from contextlib import redirect_stdout
from io import StringIO
with redirect_stdout(StringIO()):
    replay = public()
def read(p):
    return json.loads(Path(p).read_text())
def plot(n):
    display(Image(filename=f'figures/{n}.png', width=990))
print('Input receipts and results verified from compact evidence.')
"""
expr = [
    (
        "md",
        """# How much specificity survives a proxy cell label?

We compare the same donor and target under 20 alternative marrow labels, using the fixed AlphaGenome 2 V2 FOLD_1 reference arm on held-out genes. All numbers below are new calculations. Running this notebook needs only the compact files. The source replay is described in the README.

Development uses unsorted healthy BoneMarrowMap samples. Replication uses a separately collected normal femoral-head series. They deliberately share the tested model, genes and labels. Donors are the primary independent observations.""",
    ),
    ("code", start),
    (
        "md",
        """## Verify the prospective ordering

The upstream cached array bundles both validation and test records. Only r4 is eligible here. Its invariant reference vector allowed exact recovery of the ordered identifiers. See the independent overlap replay below. The similarity measure uses a separate reprocessing of NeurIPS marrow restricted to training genomic cores. It does not need either evaluation study's expression values.""",
    ),
    (
        "code",
        """split = read('provenance/split_audit.json')
print(split['binding']['model'])
print('Exact cache links', split['genes']['exact_float32_replay'])
print('Reproduced upstream strict count and denominator', read('provenance/lookup_audit.json')['strict_replay'])
print('External genes on training cores', split['reference']['source_genes'])
print('Excluded ambiguous or absent external annotations', split['reference']['unmapped_or_nonunique'])
gates = {p: read(f'provenance/{p}_gate.json') for p in 'AB'}
summary = ['donors', 'cells', 'classes', 'genes', 'blocks', 'donor_targets', 'pairs', 'effective', 'gate']
display(pd.DataFrame(gates).T[summary])
levels = pd.concat([pd.DataFrame(g['levels']).assign(study=p) for p,g in gates.items()])
assert all(np.all(np.diff(d['mean']) < 0) for _, d in levels.groupby('study'))
display(levels[['study','level','mean','min','median','max','distinct','sources','donors']].round(4))
print('Shared identifiers and measurements')
print(gates['B']['overlap'])
print(read('results/B_metrics.json')['overlap_counts'])""",
    ),
    (
        "md",
        """## Recompute the donor comparison

A gene’s deviation is its log₂(panel CPM + 1) minus its mean over eligible cell types in that donor. Center prediction profiles over all 21 reference types. For each pair calculate Pearson correlation across the held-out genes. Average first across references within each level, then across target types within donor. The code computes the paired closest-minus-farthest change and its 95% Student interval. It also checks all levels, including the reversal at the far end.""",
    ),
    (
        "code",
        """def donor_estimate(p):
    scores = pd.read_csv(f'results/{p}_scores.csv.gz')
    assert scores.ti.ne(scores.si).all()
    assert scores.groupby('k').size().eq(20).all()
    donors = (scores.groupby(['d','target','level']).r.mean()
              .unstack().groupby(level='d').mean())
    delta = donors[1] - donors[5]
    half = t.ppf(0.975, len(delta)-1) * delta.sem()
    assert np.isclose(delta.mean(), replay[p]['mean'])
    print(p, 'donor-averaged accuracy by group', donors.mean().round(3).to_list())
    return dict(donors=len(delta), positive=(delta > 0).sum(), gap=delta.mean(),
                lo=delta.mean()-half, hi=delta.mean()+half, half_width=half)
display(pd.DataFrame({p: donor_estimate(p) for p in 'AB'}).T.round(4))
figures.expression()
plot('reference_transfer')""",
    ),
    (
        "md",
        """The end contrast passed in both studies. The last group rebounds, so a monotone response at each step is unsupported. The independently measured lookup uses an outside atlas at the test genes. It serves as a post-analysis control for difficulty shared by moving profiles between cell types. It contributes no feature to the primary axis.""",
    ),
    (
        "code",
        """figures.profile()
plot('specificity')
rows = []
for p in 'AB':
    m = read(f'results/{p}_metrics.json')
    ex = read(f'results/{p}_extra.json')
    extra = read(f'results/{p}_robustness.json')
    assert all(m['criteria'].values())
    rows.append(dict(panel=p, matched=m['matched']['r']['mean'],
                ranked=m['sensitivity']['ranks']['mean'], depth20=m['sensitivity']['thin']['mean'],
                expanded=m['sensitivity']['expanded']['mean'], atlas=ex['external']['mean'],
                source_deletion_min=m['deletion_min']['si'], block_lo=m['genomic']['lo'],
                joint_lo=extra['joint_chromosome_donor']['lo'], permutation_p=m['permutation_p']))
print('Matched accuracy, closest-minus-farthest sensitivity estimates, lower bounds and label permutation')
display(pd.DataFrame(rows).set_index('panel').round(4))""",
    ),
    (
        "md",
        """## An exploratory geographic comparison within the genome

Correct-label performance across distance groups mixes different genes. The uncertainty below resamples genomic blocks. The relationship has an interior peak, so the test provides no clear evidence of increasing difficulty with physical distance.""",
    ),
    (
        "code",
        """for p in 'AB':
    x = pd.read_csv(f'results/{p}_distance_rows.csv')
    mean = x.groupby(['d','level']).r.mean().groupby('level').mean()
    assert np.allclose(mean, pd.read_csv(f'results/{p}_distance.csv').r)
    print(p, mean.round(3).to_list())
figures.genomic()
plot('genomic_distance')""",
    ),
]
variant = [
    (
        "md",
        """# Natural variants and marginal expression direction

This independent descriptive exercise uses V2 denoised control-condition scores from an external archive. The API default implies ALL_FOLDS. An explicit request version is absent. There is no inference about FOLD_1 variant effects. Only untreated control profiles and resting monocyte associations enter. The archive supplied an ascertained set of pairs. No biological target ranking is computed.""",
    ),
    ("code", start),
    (
        "md",
        """## Check eligibility before the estimates

The authors' variant test chromosomes, biallelic SNV form, gene identifiers, annotatable v46 distance, genomic clusters and exact reference and alternate allele matches determine the panel. We use nominal gene associations regardless of significance. The planned worst-case half-width was at most 0.14. Both the four-group comparison and the coarser split failed the prospective precision gate.""",
    ),
    (
        "code",
        """studies = {'609':'OneK1K', '021':'BLUEPRINT'}
plan = []
for sid,label in studies.items():
    g = read(f'provenance/{sid}_gate.json')
    for arm in ['band','binary']:
        s = g[arm]
        assert not s['sufficient']
        plan.append(dict(dataset=label, donors=g['metadata']['sample_size'], eligible=g['eligible'],
             linked=g['matched'], excluded=g['absent'], split=arm, levels=len(s['levels']),
             last_clusters=s['levels'][-1]['clusters'], planned_half=s['expected_half']))
display(pd.DataFrame(plan).round(3))""",
    ),
    (
        "md",
        """## Recover estimates with clustered uncertainty

One summary row per natural variant and gene is retained under a positional key. The 2 Mb clusters merge repeated genes or sites. Resample clusters with replacement. A positive label is a positive marginal ALT coefficient. The constant positive baseline estimates prevalence. Each published row reports agreement, without raw sequences, effect magnitudes or gene rankings.""",
    ),
    (
        "code",
        """from variants import estimate
panels = {}
summary = []
for sid,label in studies.items():
    z = pd.read_csv(f'results/{sid}_scores.csv')
    features = pd.read_csv(f'provenance/{sid}_panel.csv')
    z = z.merge(features[['rid', 'sim']], on='rid', validate='one_to_one')
    panels[sid] = z
    total, _ = estimate(z.assign(all=1), 'all')
    _, test = estimate(z, 'band')
    a = total[0]
    assert np.isclose(a['accuracy'], replay[sid]['correct']/len(z))
    summary.append(dict(study=label, n=len(z), correct=int(z.correct.sum()), clusters=a['clusters'],
                  accuracy=a['accuracy'], lo=a['lo'], hi=a['hi'], always_positive=z.positive.mean(),
                  near_far=test['gap'], gap_lo=test['lo'], gap_hi=test['hi']))
display(pd.DataFrame(summary).round(4))
figures.variant()
plot('variant_direction')""",
    ),
    (
        "md",
        """## How much evidence overlaps?

Donors and expression assays differ between the two studies. Shared variant–gene pairs use exactly the same archived prediction. The joint set below is only a diagnostic of cross-study label agreement. It never replaces either full sample.""",
    ),
    (
        "code",
        """both = panels['609'].merge(panels['021'], on='rid', validate='one_to_one')
print('Shared scoreable pairs', len(both))
print('Share with matching observed sign', round((both.positive_x == both.positive_y).mean(), 4))
for sid,label in studies.items():
    m = read(f'results/{sid}_metrics.json')
    print(label, 'nonfinite scores', m['nonfinite_model'], 'coarser split',
          {k:round(m['binary'][k], 3) for k in ['gap','lo','hi']})""",
    ),
    (
        "md",
        """The two overall percentages describe available pairs. Neither the directional trend nor a causal effect has been established. Selection, linkage disequilibrium, assay differences and sampling error in the betas constrain the comparison.""",
    ),
]
if __name__ == "__main__":
    Path("notebooks").mkdir(exist_ok=True)
    run("01_expression", expr)
    run("02_variants", variant)
