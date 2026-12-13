"""Build and execute portable, aggregate review notebooks with embedded plots."""
import json,os,sys,tempfile
from pathlib import Path
import nbformat as nb
from nbclient import NotebookClient
root=Path(__file__).resolve().parents[1]
folder=root/'notebooks'
folder.mkdir(exist_ok=True)
start="""from pathlib import Path
import sys, json
import numpy as np
import pandas as pd
from IPython.display import display, Image, Markdown
root = Path.cwd()
if root.name == 'notebooks':
    root = root.parent
assert (root / 'scripts' / 'compact.py').exists()
sys.path.insert(0, str(root / 'scripts'))
from compact import read, verify, compute, ev, res
pd.set_option('display.precision', 4)
"""
def generate(name,cells):
    book=nb.v4.new_notebook()
    book.metadata.kernelspec={'display_name':'Python 3','name':'python3','language':'python'}
    book.cells=[(nb.v4.new_code_cell if i else nb.v4.new_markdown_cell)(s.strip()) for i,s in cells]
    with tempfile.TemporaryDirectory() as temp:
        kernels=Path(temp)/'kernels/python3'
        kernels.mkdir(parents=True)
        (kernels/'kernel.json').write_text(json.dumps({'argv':[sys.executable,'-m','ipykernel_launcher','-f','{connection_file}'],
                                    'display_name':'Python 3','language':'python'}))
        os.environ['JUPYTER_PATH']=temp
        NotebookClient(book,timeout=300,kernel_name='python3',resources={'metadata':{'path':str(folder)}}).execute()
    for j,c in enumerate(book.cells):
        c.id=f'panel-{j:02d}'
        c.metadata.pop('execution',None)
        if c.cell_type=='code':
            assert c.execution_count and all(o.output_type!='error' for o in c.outputs)
    nb.validate(book)
    nb.write(book,folder/(name+'.ipynb'))
    print(name,len(book.cells),'cells',sum(len(c.get('outputs',[])) for c in book.cells),'outputs')
def development():
    generate('01_development',[
    (0,"""# What did the held-out checkpoint see?
The K562 checkpoint of Arc PIE used three other cell lines. This notebook checks the released split and rebuilds the discovery comparison from scored rows. It needs only the compact package. To trace the index to the release, run `python scripts/compact.py --online` from the package root. The full scripts also verify the embedded split digest, sampler coverage, computed evidence key and actual arrays against the checkpoint.
    
The question is about average accuracy across known perturbations. Each perturbation contributes one statistical unit. No individual genes are listed here."""),
    (1,start+"""
binding = read(ev / 'split_audit_A_final.json')
print(binding['experiment'], '· checkpoint step', binding['step'])
print('SHA-256', binding['checkpoint'])
print('Training rows in reconstructed evidence', binding['verified_actual_evidence_donors'])
idx = pd.read_csv(ev / 'source_index.csv', dtype={'unit':str})
display(pd.crosstab(idx.context, idx.split, margins=True))
display(pd.DataFrame([verify(p) for p in ['A','B']]))"""),
    (0,"""**A** is the day-6 K562 development screen. **B** is the Orion sample considered for replication. The prespecified minimum was 80 independent perturbations in each fifth and a projected interval half-width of at most 0.09. B did not qualify. It contributes no outcomes.
    
## Fresh inference against the authors’ release
Each row was predicted from the original weights and a query containing a context and perturbation, using the context's control means and training evidence. The following check uses differential-expression average precision on tested genes, including the perturbed gene, to compare with the authors’ saved metric. The primary analysis below uses a different outcome."""),
    (1,"""a = read(ev/'authors_check.json')
print(a['rows'], 'matched examples')
display(pd.Series({k:a[k] for k in ['fresh_average','arc_average','mean_abs_difference','max_abs_difference','correlation']}).map(lambda x:f'{x:.7f}'))
raw = pd.read_csv(res/'scores_A.csv', dtype={'unit':str})
display(raw.groupby('n_donor').agg(cases=('unit','size'), cosine=('pie','mean'),
    training_mean=('mean','mean'), ap_including_self=('ap_all','mean'), ap_excluding_self=('ap','mean')))"""),
    (0,"""## Prospective agreement
For each training response to this perturbation, estimate a query profile from **the other training lines** and scale each gene by the clipped square root of the test-to-source control ratio. Average the cosines with the omitted responses. The exact formula and the separate basal-expression match are in `spec/design.md`. No measured K562 response enters either feature. The one-donor cases cannot supply two disjoint profiles, so they remain in the overall benchmark only."""),
    (1,"""v = pd.read_csv(res/'prospective_A.csv', dtype={'unit':str})
x = raw.merge(v[['unit','agreement5','agreement10','basal5']],on='unit',validate='one_to_one')
display(x.groupby('agreement5').agg(count=('unit','size'),similarity=('agreement','mean'),
    cosine=('pie','mean'),training_mean=('mean','mean'),measured_rms=('truth_rms','mean')).sort_index(ascending=False))
for axis in ['agreement','basal']:
    print(axis, read(ev/'decision_A.json')[axis]['decision'])
    display(compute('A',axis))
"""),
    (0,"""The contrast is the high-similarity fifth minus the low-similarity fifth. The PIE limits use 98.75% confidence to cover the original family. The fixed training-mean comparison uses 95%. All are perturbation-level intervals conditional on the source data and shared controls."""),
    (1,"""display(Image(filename=str(root/'figures/basal_match.png'),width=840))
d = read(ev/'decision_A.json')
display(pd.DataFrame({k:d[k]['checks'] for k in ['agreement','basal']}))"""),
    (0,"""The basal match did not clear the frozen rule. Its interval includes zero and the 0.08 meaningful margin. Only projected agreement was eligible to advance. See the second notebook for the independent experiment and measurement checks.""")])
def replication():
    generate('02_replication',[
    (0,"""# Does the accuracy gradient recur in another experiment?
The two K562 experiments were collected separately in the same study, using different cell pools and controls. Day 8 is the genome-wide screen. Orion failed the prospective support check before scoring and remains in the record. Read the original plans in `spec/` before interpreting these results. The estimand concerns differences between known perturbations on these benchmarks."""),
    (1,start+"""
display(pd.DataFrame([verify(p) for p in ['A','B','C']]))
link = read(ev/'split_audit_C_final.json')
check = read(ev/'C_controls.json')
measurement = read(ev/'C_measurements.json')
print('Symbols shared with scored day 6:', link['shared_with_A'])
print('Day-8 cells contributing to responses:', measurement['cells'])
print('Independent controls:',check['control_n'])
print('Day-6 fingerprint matches in day-8 responses and controls:',
      measurement['cross_screen_cell_matches'], check['day8_controls_duplicating_day6'])
display(pd.DataFrame({line:{'pairs':v['pairs'],'exact':v['exact'],'max raw cosine':v['raw']['max_cosine'],
               'max centered cosine':v['centered']['max_cosine']} for line,v in read(ev/'measurement_overlap.json').items()}).T)"""),
    (0,"""## Recompute the primary contrast
Both screens use the same unmodified checkpoint. Scores compare predicted and measured signed expression shifts, excluding the perturbed gene. A higher cosine means closer alignment of the two profiles. The training mean is fixed from the exact same training donors. Each interval treats perturbations as the sampling units and conditions on the particular screens. The two screens are never pooled."""),
    (1,"""display(pd.concat([compute(p) for p in ['A','C']],ignore_index=True))
display(Image(filename=str(root/'figures/accuracy.png'),width=990))"""),
    (0,"""## Precision, denser levels and diagnostics
Compare paired advantages, resampled extreme fifths, the two halves selected by deterministic identifier hash, and source- and depth-adjusted fits. Positive excess measures alignment above mismatched conditions. For all secondary gaps we use pointwise 95% intervals. The extra adjustment for measured magnitude is a stronger comparison using post-response information. It does not define the prospective axis."""),
    (1,"""D = {p:read(ev/f'decision_{p}.json')['agreement'] for p in ['A','C']}
for p,d in D.items():
    print(p, d['decision'], '· decile rank correlation', round(d['decile_spearman'],3))
    print('Bootstrap interval',np.round(list(d['bootstrap'].values()),4),
          '· halves', np.round([q['estimate'] for q in d['half_gaps']],4))
rows = []
for p,d in D.items():
    controls = {k:d[k] for k in ['adjusted','adjusted_donor','adjusted_donor_outcome','block']}
    controls.update({k:d['secondary'][k] for k in ['advantage','wrong','excess','demeaned','continuous','rho','rmse']})
    for k,v in controls.items():
        rows.append((p,k,v['estimate'],v['lower'],v['upper']))
display(pd.DataFrame(rows,columns=['screen','contrast','gap','low','high']).set_index(['contrast','screen']).unstack())"""),
    (1,"""display(Image(filename=str(root/'figures/paired_and_error.png'),width=960))
display(pd.DataFrame({p:d['checks'] for p,d in D.items()}))"""),
    (0,"""## Measurement reliability and scope
Alternate cells within each day-8 group and its control pool to create separate halves. Split-half similarity measures repeatability and can vary with effect size, noise and cell counts. The conditional check uses it as an outcome-derived diagnostic only. The comparison outside the scored development set is descriptive and still involves perturbations known to the trained model."""),
    (1,"""c = read(ev/'decision_C.json')
display(pd.DataFrame([dict(level=r['level'],units=r['n'],repeatability=r['repeatability']['estimate'],
    rms_alignment=r['rms_alignment']) for r in c['repeatability']]).sort_values('level',ascending=False))
print('After additional adjustment for repeatability', round(c['further_adjusted']['estimate'],4))
print('Day-8 gap with 30 cells per reference, using the full control pool')
display(pd.DataFrame([dict(predictor=key,**D['C']['secondary'][key]) for key in ['fixed30','mean_fixed30']]))
display(pd.DataFrame([dict(subset=k,n=v['n'],**v['gap']) for k,v in c['transport_check'].items()]))
print('Rank correlation with the unscaled proxy')
display(pd.Series({p:d['unscaled_rank_corr'] for p,d in D.items()}))"""),
    (0,"""Agreement is mostly a property of the training responses. The result does not identify a causal effect of changing the context, sensitivity to new entities or the effect of transferring to another laboratory. See `REPORT.md` for interpretation and the limits on the finding.""")])
if __name__=='__main__':
    development()
    if '--development' not in sys.argv:replication()
