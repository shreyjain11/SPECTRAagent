"""Write version, data-access and score lineage records to the bundle."""
from common import *
import platform, importlib.metadata as im
from fetch import url
def build():
    packages=['torch','lightning','numpy','scipy','pandas','matplotlib','pyarrow','h5py','nbformat',
        'ipykernel','ipython','jupyter_client','nbclient','scikit-learn','threadpoolctl','anndata',
        'requests','PyYAML','pydantic','omegaconf','torchmetrics','hydra-core','einops','huggingface_hub']
    versions={}
    for k in packages:
        try:versions[k]=im.version(k)
        except im.PackageNotFoundError:continue
    save(root/'environment.json',dict(python=platform.python_version(),versions=versions,
        cuda=read(ev/'inference_A.json')['cuda'],gpu='NVIDIA GB10',precision='bf16-mixed',batch_size=8,
        extra='nbclient installed in separate scratch overlay. No changes to original inference environment.',
        runtime='CPU statistical analysis with bounded threads. Shared GPU acquired exclusively for prediction stages.'))
    def data(n,role,nrows,files,restrictions):
        return dict(role=role,unit='context and perturbation' if n in datasets.values() else 'keyed assets',
            n=nrows,repository='https://huggingface.co/'+('' if n==models else 'datasets/')+'arcinstitute/'+n,
            revision=refs[n],cache='<PIE_WORK>/'+n if n!=models else '<PIE_ASSETS>',
            manifest=files,access=restrictions)
    sources_meta=[
        data(models,'K562 fold of replogle_wdataset, step 2384. Only the checkpoint, config and statistics used for prediction.',
             3,'evidence/files_base.json','PIE model non-commercial license and acceptable use. See evidence/terms.json.'),
        data(splits,'Train, validation and three disjoint held-out sets. One shared model for this fold.',5459,
             'evidence/files_base.json','Public repository, split file terms apply.'),
        data(sources,'External embeddings for the frozen predictor. STRING grouping sensitivity only for inference uncertainty.',
             7,['evidence/files_base.json','evidence/ranges.json'],'Check each source license. No embeddings redistributed.'),
        data(datasets['A'],'All release rows mapped. Only supplied unseen-context test split scored. Training-only input means.',
             5459,['evidence/files_base.json','evidence/depth_A.json'],'Public Arc derivative. No blanket license asserted.'),
        data(datasets['B'],'Initial replication preflight only. Both lines, all exact multi-donor symbols, metadata and control means only.',
             13284,'evidence/files_Bmeta.json','CC BY-NC-SA 4.0. No target outcomes interpreted.')]
    for tag,role in [('essential','day-6 source identity and overlap only'),('gwps','day-8 independent experimental confirmation')]:
        f=read(ev/f'{tag}_file.json')
        f.update(cache='<PIE_WORK>/'+f['file'],role=role,unit='cell aggregated by published symbol')
        sources_meta.append(f)
    runs={}
    for s in 'AC':
        i=read(ev/f'inference_{s}.json')
        runs[s]=dict(checkpoint=i['checkpoint'],code=i['code'],train=i['train'],query=i['query'],
            raw_predictions='private cache prediction_'+s+'.npz',npz=i['sha256'],examples=i['rows'],genes=i['outputs'],
            scores=f'results/scores_{s}.csv',curves=f'results/curves_{s}.csv',freeze=f'evidence/frozen_{s}.json',
            binding=f'evidence/split_audit_{s}_final.json',statistics=f'evidence/decision_{s}.json',
            joins=f'evidence/join_{s}.json',lookup=f'evidence/lookup_{s}.json',
            prospective=f'results/prospective_{s}.csv',runtime=f'evidence/inference_{s}.json')
    obj=dict(audit='pie-k562-agreement',task='Retrospective signed population expression change in K562',
        source={'repository':'https://github.com/ArcInstitute/pie','commit':code,'file_hashes':'evidence/code.json',
            'cache':'<PIE_ASSETS>/upstream','license':'CC BY-NC-SA 4.0'},
        protocol=dict(url='https://spectra.yashaektefaie.com/protocol.md',sha256='bcc1f667f326707aa3fcc45ca14ee6f6cccaf36d996ce830c9e7eddaee3a366e',version='2026-11-02.1'),
        finish_review=dict(url='https://spectra.yashaektefaie.com/finish.md',version='2026-10-29.1',
            sha256='da2c334809065c942717851988b84e008f1504b23e218218cbaf816cfd394d25',
            review='finish_review.md',checks='evidence/finish_checks.json',command='python scripts/finish_checks.py',
            reused_indices='evidence/barcodes.json',portable_reproduction='evidence/replay.json'),
        paper=dict(url='https://www.biorxiv.org/content/10.64898/2026.10.02.756297v1.full.pdf',
                   sha256='cfcfee561eed358fe4153a3cc8977eacd16f0eafca0ea4f76f37ea3bfcd6ac6e'),
        weight=url(models,'k562/best_auprc.ckpt'),fresh_inference=True,
        official_comparison='evidence/authors_check.json',reproduction=['README.md','scripts/replay.sh','METHODS.md'],
        sources=sources_meta,runs=runs,lineage='evidence/lineage.json',overlap='evidence/measurement_overlap.json',
        failed_screen=['evidence/split_audit_B.json','evidence/panel_B.json','spec/screening.md'],
        restrictions='Non-commercial research. See README for primary sources, access terms and commands. Controller handles publication.',
        gaps=['No checksum of a full local NCBI token object. Pinned byte ranges validated for all requested keys.',
              'Exact historical scPerturb export script commit unknown. Zenodo file digests verified.',
              'Underlying pretrained model corpora not audited for documentary exposure.',
              'No single-cell IDs in Arc prepared release. Compare against upstream day-6 cell counts and condition vectors.',
              'The exact upstream raw-to-Arc QC execution is not reconstructed. Published matrices and their filters define A.',
              'No independent-lab replication, no inference about unseen perturbation identities.'])
    save(root/'provenance.json',obj)
if __name__=='__main__':build()
