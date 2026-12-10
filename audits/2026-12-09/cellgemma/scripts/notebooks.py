"""Execute the figure notebooks using the Python environment running this script."""
import json
import os
import sys
import tempfile
from pathlib import Path
import nbformat as nb
from nbclient import NotebookClient
base=Path(__file__).resolve().parents[1]
out=base/'notebooks'
out.mkdir(exist_ok=True)
def make(filename,cells):
    n=nb.v4.new_notebook(cells=[nb.v4.new_markdown_cell(x) if t=='m' else nb.v4.new_code_cell(x) for t,x in cells])
    n.metadata.kernelspec={'display_name':'Python 3','language':'python','name':'python3'}
    with tempfile.TemporaryDirectory(prefix="audit-kernel-") as directory:
        spec=Path(directory)/'kernels'/'cellgemma-audit'
        spec.mkdir(parents=True)
        (spec/'kernel.json').write_text(json.dumps({'argv':[sys.executable,'-m','ipykernel_launcher','-f','{connection_file}'],
                                                   'display_name':'CellGemma analysis environment','language':'python'}))
        os.environ['JUPYTER_PATH']=directory+os.pathsep+os.environ.get('JUPYTER_PATH','')
        client=NotebookClient(n,timeout=240,kernel_name='cellgemma-audit',resources={'metadata':{'path':str(base)}})
        client.execute()
    n.metadata.kernelspec={'display_name':'Python 3','language':'python','name':'python3'}
    nb.write(n,out/filename)
common="""from pathlib import Path
import json
import numpy as np
import pandas as pd
from IPython.display import Image, display
root = Path.cwd()
if not (root / 'data').is_dir():
    root = root.parent
data = root / 'data'
provenance = root / 'provenance'
results = root / 'results'
labels = {'A': 'Replogle K562', 'B': 'Arc H1'}"""
if sys.argv[1]=='panels':
    make('01_source_and_panels.ipynb',[
        ('m','# Two independently measured panels\n\nThe input to this notebook is the frozen metadata and the executable source audit. Its figures use only calibration responses and untreated expression. Open the notebook from the package root or its notebooks directory.'),
        ('c',common),
        ('c',"""binding = json.loads((provenance / 'split_audit.json').read_text())
print('Checkpoint', binding['revision'])
print('Arc split sizes', binding['training_validation_test_counts'])
panels = {s: json.loads((provenance / f'{s}-panel.json').read_text()) for s in labels}
display(pd.DataFrame([{'Study': labels[s], 'Held-out conditions': p['scored_candidate_counts'],
                       'Matched calibration conditions': p['reference_conditions'],
                       'Scored readouts': p['readouts'], 'Training-only membership violations': binding['panels'][s]['violations']}
                      for s,p in panels.items()]).set_index('Study'))
print('Shared target identities across independent collections', binding['cross_study_shared_test_entities'])"""),
        ('m','The K562 calibration used a different day and library from the K562 evaluation. H1 used the fixed Arc training split. The public calibration bank and the untreated controls also supplied the mean-shift baseline. The source-group file contains stable record-set fingerprints for the independent join.'),
        ('c',"""rows = []
for s in labels:
    s_gate = json.loads((provenance / f'{s}-S-panel.json').read_text())
    m_gate = json.loads((provenance / f'{s}-M-panel.json').read_text())
    for axis, gate in {**panels[s]['gates'], 'S': s_gate, 'M':m_gate}.items():
        rows.append({'Study': labels[s], 'Axis': axis, 'Resolved values': gate.get('discrete_values',gate.get('distinct_values')),
                     'Smallest level': min(a['units'] for a in gate['levels']),
                     'Level unit': 'condition' if axis in ['K','E'] else 'readout',
                     'Gate passed': gate['passed']})
display(pd.DataFrame(rows).set_index(['Study','Axis']))"""),
        ('c',"""for s in labels:
    gate=json.loads((provenance/f'{s}-S-panel.json').read_text())
    original=list(gate['original_octile_counts'].values())
    fixed=gate['repaired_octile_counts']
    print(f"{labels[s]}: {sum(n>0 for n in original)} originally populated eighths; "
          f"{sum(n>0 for n in fixed)} tie-preserving eighths. Smallest repaired group: {min(fixed):,} readouts.")"""),
        ('m','R measures matched-reference directional recurrence. H uses the fixed H1 training bank. V measures basal expression in H1 training controls. K measures similarity to a training perturbation’s graph neighbors. E measures visibility in the input control. S measures how often prior shifts stayed within 0.10 of baseline.'),
        ('c',"""import matplotlib.pyplot as plt
from io import BytesIO
fig, axes = plt.subplots(1,2,figsize=(8,2.8),sharey=True)
for ax,s in zip(axes,labels):
    g = pd.read_csv(data / f'{s}-S-prospective.tsv.gz',sep='\\t')
    pct = g.groupby('level').size().div(len(g)).mul(100)
    ax.bar(pct.index, pct.values,color='#25798c',width=.7)
    ax.set_title(labels[s],loc='left')
    ax.set_xlabel('Frozen recurrence level')
    ax.set_xticks(range(1,6))
    ax.spines[['right','top']].set_visible(False)
axes[0].set_ylabel('Share of eligible readouts (%)')
fig.tight_layout()
buf=BytesIO(); fig.savefig(buf,format='png',dpi=115); plt.close(fig)
display(Image(data=buf.getvalue()))""")
    ])
elif sys.argv[1]=='accuracy':
    make('02_accuracy.ipynb',[
        ('m','# CellGemma on measured expression shifts\n\nThe executable cells recompute accuracy summaries from the saved condition scores, show the frozen uncertainty intervals, and regenerate the numerical figures. Each condition receives equal weight.'),
        ('c',common),
        ('c',"""summaries = pd.DataFrame([row for s in labels for row in json.loads((results / f'{s}-summary.json').read_text())['profile']])
display(summaries[summaries['method'].isin(['CellGemma','Calibration mean','No change'])][['study','metric','method','n','mean','interval']].round(4))
for s in labels:
    x=pd.read_csv(data/f'{s}-condition-scores.tsv.gz',sep='\\t')
    cg=x[x.method=='CellGemma'].groupby('metric').value.mean()
    tab=summaries[(summaries.study==s)&(summaries.method=='CellGemma')].set_index('metric')
    np.testing.assert_allclose(cg.sort_index(),tab['mean'].sort_index(),rtol=1e-7)
print('Condition-level means reproduced in both studies.')"""),
        ('c',"""import sys
sys.path.insert(0,str(root/'scripts'))
from figures import draw
draw()
display(Image(filename=str(root/'figures'/'profile-accuracy.png'),width=850))
display(Image(filename=str(root/'figures'/'absolute-accuracy.png'),width=850))"""),
        ('c',"""effects=[]
for s in labels:
    d=json.loads((results / f'{s}-S2-decision.json').read_text())
    original=json.loads((results / f'{s}-S-decision.json').read_text())
    obs=pd.read_csv(data/f'{s}-S-scores.tsv.gz',sep='\\t')
    scored=obs[(obs.n_levels==5)&(obs.method=='CellGemma')&(obs.analysis=='primary')]
    levels=scored.pivot(index='unit_key',columns='level',values='value')
    diff=(levels[5]-levels[1]).to_numpy()
    rng=np.random.default_rng(3921)
    draws=diff[rng.integers(len(diff),size=(12000,len(diff)))].mean(axis=1)
    np.testing.assert_allclose(np.quantile(draws,[.05/14,1-.05/14]),d['interval'],atol=1e-8)
    final_interval=json.loads((results/f'{s}-summary.json').read_text())['final_eight_candidate_intervals']['S2']
    np.testing.assert_allclose(np.quantile(draws,[.05/16,1-.05/16]),final_interval,atol=1e-8)
    np.testing.assert_allclose(diff.mean(),d['difference'],atol=1e-8)
    effects.append({'Study':labels[s],'Near minus far':d['difference'],'Final 99.375% interval':final_interval,
                    'Matched contrast':d['diagnostics']['expression and noise matched'],'Control-only contrast':d['placebo_gap'],
                    'Original eight-bin check':original['status'],'Tie-preserving check':d['status']})
display(pd.DataFrame(effects).set_index('Study'))"""),
        ('c',"""display(Image(filename=str(root/'figures'/'continuous-error.png'),width=850))
rows=[]
for s in labels:
    m=json.loads((results/f'{s}-M-decision.json').read_text())
    rows.append({'Study':labels[s],'Role':'Discovery' if s=='A' else 'Descriptive only','Far minus near MAE':m['difference'],'99.375% interval':m['interval'],
                 'Matched gap':m['diagnostics']['expression and noise matched'],
                 'Placebo gap':m['placebo_gap'],'Frozen result':m['status']})
display(pd.DataFrame(rows).set_index('Study'))"""),
        ('c',"""display(Image(filename=str(root/'figures'/'five-axes.png'),width=850))
for s in labels:
    ds=json.loads((results/f'{s}-decisions.json').read_text())
    display(pd.DataFrame([{'Study':labels[s],'Role':'Discovery' if s=='A' else 'Descriptive only',
                           'Axis':d['axis'],'Difference':d['difference'],'99% interval':d['ci99'],
                           'Original rule':d['status']} for d in ds]).round(4))
    display(Image(filename=str(root/'figures'/f'{s}-axis-curves.png'),width=850))"""),
        ('m','## Condition identity and generation length\n\nThe condition-identity test compares the correct prediction with the other predictions in the same screen. The generation-length check compares the same 12 conditions at both budgets and checks their token prefixes. Both are secondary analyses.'),
        ('c',"""checks=[]
for s in labels:
    z=json.loads((results/f'{s}-secondary.json').read_text())
    length=json.loads((results/f'{s}-summary.json').read_text())['length_sensitivity']
    checks.append({'Study':labels[s],'Matched Pearson Δ':z['matched_pearson'],'Other-condition Pearson Δ':z['other_condition_pearson'],
                   'Paired 99% interval':z['conditional_99_interval'],'Long-generation cases':length['cases'],
                   'Matching 256-token prefixes':length['identical_primary_token_prefixes'],
                   '1,024 minus 256 accuracy':length['mean_accuracy_change'],'Paired 99.17% interval':length['interval']})
display(pd.DataFrame(checks).set_index('Study'))"""),
        ('m','### Exploratory K562 check at the published token cap\n\nAfter the discovery run reached its short token cap, the same 12 K562 cases were evaluated with up to 8,192 tokens. This analysis is confined to the development sample. The independent H1 decision uses the original 256-token plan.'),
        ('c',"""long=json.loads((results/'A-publisher-length.json').read_text())
print('Complete at or before the published cap:',long['end_markers'],'of',long['conditions'])
print('Matching 256 and 1,024 token prefixes:',long['matching_primary_prefixes'],long['matching_1024_prefixes'])
display(pd.DataFrame(long['budget_or_baseline_means']).T.round(5))
display(pd.DataFrame(long['8192_minus_shorter']['256']).T)
length_curves=pd.read_csv(data/'A-publisher-length-curves.tsv',sep='\\t')
display(length_curves.pivot(index='level',columns='method_or_budget',values='mean').round(4))"""),
        ('m','Uncertainty is conditional on the measured readouts, selected calibration assays, and fixed model pipeline. The technical report used different processing and generation settings. Its published benchmark values appear separately in the report.')
    ])
