"""Build and execute two portable notebooks in the current analysis kernel."""
from pathlib import Path
import os,sys, tempfile,json
import nbformat as nb
from nbclient import NotebookClient
ROOT=Path(__file__).resolve().parents[1]

def execute(path,cells):
    doc=nb.v4.new_notebook()
    doc.metadata.kernelspec=dict(name='python3',display_name='Python 3',language='python')
    doc.cells=[]
    for i,(kind,s) in enumerate(cells):
        maker=nb.v4.new_markdown_cell if kind=='md' else nb.v4.new_code_cell
        cell=maker(s.strip())
        cell.id='section-'+str(i+1)
        doc.cells.append(cell)
    job=NotebookClient(doc,timeout=300,kernel_name='python3',resources={'metadata':{'path':str(ROOT)}})
    job.execute()
    for cell in doc.cells:
        cell.metadata.pop('execution',None)
    nb.validate(doc)
    assert any('image/png' in o.get('data',{}) for c in doc.cells if c.cell_type=='code' for o in c.outputs)
    nb.write(doc,ROOT/path)
    print(path,'executed',len(doc.cells),'cells')
INIT="""
from pathlib import Path
import sys, json, numpy as np, pandas as pd
from IPython.display import display, Image
sys.path.insert(0,'src')
from recheck import recompute, read, D, E, R, sh
studies = [k for k in 'AB' if (R/f'{k}_stats.json').exists()]
labels = {'A': 'Arc VCC · H1', 'B': 'Replogle · K562'}
pd.set_option('display.max_columns',14)
pd.set_option('display.width',100)
def figure(name):
    display(Image(filename=f'figures/{name}.png',width=920))
"""
def build():
    execute('01-evidence.ipynb',[
    ('md',"""# 1 &nbsp; What entered the audit?

These are new checks on the released CellGemma checkpoint. The scored experiments use deidentified, archived human measurements. Each opaque condition ID denotes a single benchmark condition across all its cells. No target ranking is produced.

The public release documents joint training and a genetic holdout rule. Its file inventory cannot prove which individual observations contributed to fitting. We condition on the distributed checkpoint, assay decoder and fixed prior. All extra historical measurements enter through explicit, disjoint external reference sets. See the locked protocol and source scripts for reconstruction from originals."""),
    ('code',INIT+"""
r = read(E/'release.json')
print(r['model'])
print(r['revision'])
print('Release files',len(r['api_files']))
print('Checked weight shards')
display(pd.DataFrame([dict(file=f, GB=round(a['bytes']/1e9,3), SHA256=a['sha256'][:22]+'…')
                     for f,a in r['files'].items() if 'of-00003' in f]))
for k in studies:
    lock=read(D/f'{k}-lock.json')
    gate=read(D/f'{k}-gate.json')
    assert sh(D/f'{k}-lock.json')==gate['lock_sha256']
    assert all(sh(D/n)==h for n,h in lock['documents'].items())
    print(labels[k], 'lock', lock['utc'], 'gate', gate['utc'], 'truth extraction', read(E/f'{k}_truth.json')['utc'])
"""),
    ('md',"""## Disjoint measurement roles

The public Arc train assignments define reference names. Arc test assignments define the query names. The same name lists are projected by exact symbol for the second collection. The compact source table identifies every group of contributing records by file and index digests. Full source checks rejoin observation keys using `src/membership.py`. No requirement to guess a hidden internal training partition is placed on the archive baseline."""),
    ('code',"""
audit = read(E/'split_audit.json')
frames = []
for k in studies:
    d=audit['bindings'][k]
    sources = pd.read_csv(E/f'{k}_sources.csv')
    assert sh(E/f'{k}_sources.csv') == d['sources_sha256']
    assert sources.n.sum()==d['distinct_used_cells']
    assert d['used_unmatched']==d['used_ambiguous']==d['used_violations']==0
    frames.append(sources.assign(study=labels[k]))
    print(labels[k], d['retained'], 'repeated control IDs in source files',d['controls_repeated_across_files'])
display(pd.concat(frames).groupby(['study','membership'],sort=False).n.sum().unstack())
if 'B' in studies:
    overlap=read(E/'independence.json')
    print('Shared query names',overlap['shared_test'],'shared reference names',overlap['shared_reference'])
    print('Near-duplicate aggregate shifts',overlap['near_pairs'],'of',overlap['cross_pairs'],'cross-study pairs')
    print(overlap['source_relationship'])
"""),
    ('md',"""## Frozen reference spectrum

For each eligible readout take the absolute mean historical shift divided by its root mean square. This is the cosine similarity to the closer of two constant signed response vectors. Zero energy receives zero. Round to 0.001 before assigning empirical midranks. Ties remain together. No measured test shifts enter the assignment. Every condition is crossed with the same fixed readout groups in its study."""),
    ('code',"""
rows=[]
for k in studies:
    gate=read(D/f'{k}-gate.json')
    f=pd.read_csv(D/f'{k}-features.csv.gz')
    assert gate['eligible'] and np.array_equal(f.eligible,f.level5.notna())
    a=f[f.eligible]
    assert a.C.nunique()==gate['distinct']
    rows.append([labels[k],len(f),len(a),a.C.nunique(),gate['max_tie'],gate['independent_conditions_every_level'],gate['planned_half_width']])
display(pd.DataFrame(rows,columns=['Study','Mapped','Eligible','Distinct C','Largest tie','Cases','Planned half-width']).round(4))
display(pd.concat({labels[k]:pd.DataFrame(read(D/f'{k}-gate.json')['fifths']) for k in studies}).round(4))
"""),
    ('code',"""
from matplotlib.figure import Figure
import io
fig=Figure(figsize=(9,3.1),layout='constrained')
axes=fig.subplots(1,len(studies),squeeze=False)
for ax,k in zip(axes[0],studies):
    f=pd.read_csv(D/f'{k}-features.csv.gz')
    s=f.loc[f.eligible]
    for level,g in s.groupby('level5'):
        ax.hist(g.C,bins=np.linspace(0,s.C.max()+.01,90),color=['#006960','#20897d','#60a8a0','#9cc8be','#d48d67'][int(level)-1])
    ax.set_title(labels[k],loc='left',weight='bold')
    ax.set_xlabel('Historical similarity')
    ax.set_ylabel('Readout count')
    ax.spines[['top','right']].set_visible(False)
    ax.invert_xaxis()
buf=io.BytesIO()
fig.savefig(buf,format='png',dpi=120)
display(Image(data=buf.getvalue(),width=910))
"""),
    ('md',"""## Fresh inference

The lineage receipts bind each scored condition to a prompt, raw token hash and decoded output hash. The primary and extended caps are 256 and 1,024 new tokens. Replaying every completion through the decoder definitions from the pinned card checks numerical agreement with the implementation. A single sample per condition does not integrate over generation randomness."""),
    ('code',"""
rows=[]
for k in studies:
    for tag in ['generation','long']:
        out=pd.read_csv(E/f'{k}_{tag}.csv')
        assert out.case.is_unique and (out.revision==r['revision']).all()
        parity=read(E/f'{k}_parity.json')['results'][str(out.cap.iloc[0])]
        assert parity['checked']==len(out) and parity['max_abs_difference']==0
        rows.append([labels[k],out.cap.iloc[0],len(out),out.unique.median(),out.hit_cap.sum(),(out.unique==0).sum(),parity['max_abs_difference']])
display(pd.DataFrame(rows,columns=['Study','Cap','Conditions','Median named','At cap','Empty','Max decoder difference']))
from decoded import check
print('Fraction of prediction signs equal to the packaged prior on eligible readouts')
display(pd.DataFrame([r for k in studies for r in check(k)]).round(5))
""")])
    execute('02-accuracy.ipynb',[
    ('md',"""# 2 &nbsp; Accuracy and uncertainty

All calculations here are new. This notebook checks the curve against compact signed measurements and predictions, then redraws the figures. The reported unit is the benchmark condition, with equal weight per condition. The actual readout list, historical collection, controls and contexts are fixed. Intervals describe variation across conditions within a study."""),
    ('code',INIT+"""
from plots import main
comparison=pd.concat([recompute(k,True) for k in studies])
main()
display(comparison.round(4))
"""),
    ('md',"""## Directional generalization

Separately average correctness on upward and downward measured shifts, then average the two rates. A predicted tie earns a half and a true tie has no sign. The primary contrast is the first minus the last fifth. Readouts corresponding to the public assignment names are excluded from the spectrum, as are very low basal counts. The all-readout summary below retains both."""),
    ('code',"""
figure('accuracy')
figure('resolution')
"""),
    ('md',"""## Recompute uncertainty and decisions

The paired contrast retains covariance between the nearest and farthest fifths. Descriptive percentile bootstrap intervals supplement the preregistered t intervals. The 0.020 effect threshold applies to the point estimate. The lower bound must be positive. The decision also requires the prespecified precision, order, coverage and nuisance checks."""),
    ('code',"""
from scipy.stats import t
for k in studies:
    d=read(R/f'{k}_stats.json')
    v=pd.read_csv(R/f'{k}_scores.csv.gz')
    table=v[(v.method=='CellGemma')&(v.grid==5)].pivot(index='case',columns='level',values='BA')
    delta=(table[1]-table[5]).to_numpy()
    ci=t.interval(.95,len(delta)-1,loc=delta.mean(),scale=delta.std(ddof=1)/np.sqrt(len(delta)))
    boot=np.quantile(np.random.default_rng(20261209).choice(delta,(10000,len(delta))).mean(1),[.025,.975])
    np.testing.assert_allclose(boot,d['main']['bootstrap95'],atol=1e-12)
    print(labels[k],len(delta),'conditions')
    print('Difference in percentage points', round(100*delta.mean(),2), '95% CI',np.round(100*np.array(ci),2), 'bootstrap',np.round(100*boot,2))
    print('Order correlations',d['order'])
    print('Decision',d['decision'],'failed criteria',[x for x,val in d['gates'].items() if not val])
"""),
    ('md',"""## Diagnostics and baseline comparison

The historical mean uses measured responses from the disjoint reference. The packaged prior omits all generated residuals. Rotation assigns a different query’s prediction within a study. Comparable gradients in these comparisons would indicate shared difficulty. They cannot establish that the model learns condition-specific changes."""),
    ('code',"""
figure('checks')
figure('recall')
figure('overall')
display(pd.read_csv(R/'global_figure.csv')[['study','method','metric','n','mean','lo','hi']].round(4))
"""),
    ('code',"""
checks=['direction','up','down','concordant_halves','abundance','median_offset','half_agreement','all_abundance',
        'gradient_vs_archive','gradient_vs_prior','gradient_vs_rotated','length_change']
display(pd.concat({labels[k]:pd.DataFrame(read(R/f'{k}_stats.json')['controls']).T.reindex(checks)[['n','mean','lo','hi']]
                   for k in studies}).round(4))
"""),
    ('md',"""## Exploratory check on measurement agreement

For this diagnostic use the average unbalanced accuracy across the two cell halves. On readouts where they disagree, the mean sign score is one half. On the rest, the margin above one half is agreement frequency times the conditional margin. Decompose the between-group difference in this product using averages of each factor as weights, with a separate term for ties. This is arithmetic on measured labels. It does not recover error-free biological effects or change the primary test."""),
    ('code',"""
from agreement import estimate
display(pd.concat([estimate(k) for k in studies]).round(5))
"""),
    ('md',"""These are finite-screen measurements using the released checkpoint and one pooled control profile per assay. Neither the uncertainty estimates nor replication transport across new donors, novel target sets or new protocols by themselves. The technical report uses a different evaluation pipeline. Consult REPORT.md and the axis ledger for interpretation and the disposition of every attempt.""")])
if __name__=='__main__':
    with tempfile.TemporaryDirectory() as d:
        spec=Path(d)/'kernels/python3'
        spec.mkdir(parents=True)
        (spec/'kernel.json').write_text(json.dumps(dict(argv=[sys.executable,'-m','ipykernel_launcher','-f','{connection_file}'],display_name='Python 3',language='python')))
        os.environ['JUPYTER_PATH']=d
        os.environ['IPYTHONDIR']=str(Path(d)/'ipython')
        build()
