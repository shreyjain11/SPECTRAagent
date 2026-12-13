"""Only replay locked retrospective inputs. Adapted from the Google model card (Apache 2.0)."""
from sources import *
import numpy as np
import csv,time
from hashlib import sha256
def digest(s):return sha256(s.encode()).hexdigest()
def rawhash(x):return sha256(np.ascontiguousarray(x).tobytes()).hexdigest()
def short(g):return digest(g)[:16]
def context(k):
    assert k in ('A','B')
    assert load(D/f'{k}-gate.json')['eligible']
    keys=load(W/f'{k}_keys.json')
    dec={'A':'vcc','B':'k562'}[k]
    genes=keys['genes']
    kg=load(asset('kg_sentences.json'))
    ctrl=np.load(W/f'{k}_reference.npz')['prompt']
    assert rawhash(ctrl)==load(E/f'{k}_reference.json')['derived']['prompt']
    ctrl=ctrl.astype(np.float32)
    m={g.upper():v for g,v in load(asset(f'decoders/{dec}/mean_delta_global.json')).items()}
    base=np.maximum(0.,ctrl+np.array([m[g] for g in genes],dtype=np.float32))
    def sentence(v):
        return ' '.join([genes[i] for i in np.argsort(v)[::-1] if v[i]>0][:1000])
    pre=("Examine how the single-cell sample, captured in 'Source:', responds "
         "transcriptionally to the perturbation under the stated experimental "
         "conditions. You are given the dataset-wide average prediction in 'Mean "
         "Global prediction:' and you need to predict the residual from that mean "
         "to the true final expression.")
    tail=f"\n\nSource: {sentence(ctrl)}\n\nMean Global prediction: {sentence(base)}\nTarget: <turn|>\n<|turn>model\n"
    prompts=[f"<bos><|turn>user\n{pre}\n\nGene knockdown: {kg[t].strip()}"+tail for t in keys['test']]
    return keys,dec,ctrl,base,prompts
def batches(n):
    assert n>=12
    return [(0,8),(8,12)]+[(s,min(n,s+8)) for s in range(12,n,8)]
def decoder(dec):
    import torch
    from torch import nn
    from safetensors.torch import load_file
    class Head(nn.Module):
        def __init__(self,input_dim,hidden_dims):
            super().__init__()
            self.bn0=nn.BatchNorm1d(input_dim+1)
            layers=[self.bn0]
            d=input_dim+1
            for h in hidden_dims:
                layers.extend([nn.Linear(d,h),nn.ReLU()])
                d=h
            self.mlp=nn.Sequential(*layers,nn.Linear(d,1))
        def forward(self,v,b):
            b=b.view(-1,1)
            x=self.mlp(torch.cat([v,b],1))
            t=b-torch.where(x>=0,1e-6,-1e-6)
            return torch.where(x>0,x,t*(torch.exp((x/t).clamp(max=88.))-1.))+1e-6
    d=Head(**load(asset(f'decoders/{dec}/config.json')))
    d.load_state_dict(load_file(asset(f'decoders/{dec}/model.safetensors')))
    return d.eval()
def reconstruct(text,genes,base,ctrl,head):
    import torch
    ix={g:i for i,g in enumerate(genes)}
    up,dn=([w[1:].upper() for w in text.split() if w.startswith(sign) and w[1:].upper() in ix] for sign in '+-')
    features=[]
    ids=[]
    for positive,group in [(1.,up),(0.,dn)]:
        for j,g in enumerate(group):
            features.append([positive,float(j),float(len(up)),float(len(dn))]+[0.]*7+[1.])
            ids.append(ix[g])
    residual=np.zeros_like(base)
    if ids:
        with torch.inference_mode():
            pred=head(torch.tensor(features),torch.tensor(base[ids]))
        residual[ids]=pred.numpy().ravel()
    val=(base+residual)-ctrl
    assert np.isfinite(val).all()
    return val,len(up),len(dn),len(set(ids))
def fname(k,cap,a):return W/f'{k}_gen_{cap}_{a}.json'
def run(k,mode):
    import torch,transformers,accelerate,tokenizers
    from transformers import AutoModelForCausalLM,AutoTokenizer
    torch.set_num_threads(3)
    t0=time.monotonic()
    keys,dec,ctrl,base,prompts=context(k)
    head=decoder(dec)
    assert mode in ('pilot','full','long')
    cap=1024 if mode=='long' else 256
    todo=batches(12 if mode!='full' else len(prompts))
    if mode=='full':
        assert all(fname(k,256,x).exists() for x in [0,8])
    assert torch.cuda.is_available()
    tok=AutoTokenizer.from_pretrained(M,local_files_only=True,padding_side='left')
    lm=AutoModelForCausalLM.from_pretrained(M,local_files_only=True,dtype=torch.bfloat16,device_map={'':'cuda:0'}).eval()
    assert lm.dtype==torch.bfloat16 and lm.device.type=='cuda' and lm.config.model_type=='gemma4_text'
    info=dict(utc=now(),revision=REV,torch=str(torch.__version__),transformers=transformers.__version__,
              tokenizers=tokenizers.__version__,accelerate=accelerate.__version__,dtype=str(lm.dtype),
              parameters=sum(x.numel() for x in lm.parameters()),attention=lm.config._attn_implementation,
              temperature=.7,top_p=lm.generation_config.top_p,top_k=lm.generation_config.top_k,
              seed=20261209,decoder=dec,input_sha256=rawhash(ctrl),baseline_sha256=rawhash(base),
              load_seconds=round(time.monotonic()-t0,2))
    print(info,flush=True)
    dump(E/f'{k}_{mode}_runtime.json',info)
    for a,b in todo:
        file=fname(k,cap,a)
        if file.exists():continue
        t=time.monotonic()
        inputs=tok(prompts[a:b],padding=True,add_special_tokens=False,return_tensors='pt').to(lm.device)
        lengths=inputs.attention_mask.sum(1).tolist()
        eos=[tok.eos_token_id,tok.convert_tokens_to_ids('<turn|>')]
        torch.manual_seed(20261209)
        torch.cuda.manual_seed_all(20261209)
        with torch.inference_mode():
            out=lm.generate(**inputs,max_new_tokens=cap,do_sample=True,temperature=.7,pad_token_id=tok.pad_token_id,eos_token_id=eos)
        gen=out[:,inputs.input_ids.shape[1]:].cpu().tolist()
        dt=time.monotonic()-t
        rows=[]
        for j,z in enumerate(gen):
            i=a+j
            stop=next((m for m,val in enumerate(z) if val in eos),None)
            ids=z if stop is None else z[:stop+1]
            txt=tok.decode(ids,skip_special_tokens=True).strip()
            val,u,d,uniq=reconstruct(txt,keys['genes'],base,ctrl,head)
            rows.append(dict(case=short(keys['test'][i]),start=a,batch=b-a,slot=j,cap=cap,revision=REV,decoder=dec,
                 prompt_sha256=digest(prompts[i]),tokens_sha256=rawhash(np.array(ids,dtype='<i4')),output_sha256=rawhash(val),
                 prompt_tokens=lengths[j],generated=len(ids),hit_cap=int(stop is None),up=u,down=d,unique=uniq,
                 elapsed=round(dt,3),peak_GB=round(torch.cuda.max_memory_allocated()/1e9,3),ids=ids))
        tmp=file.with_suffix('.part')
        dump(tmp,rows)
        tmp.rename(file)
        print(k,mode,a,b,round(dt,1),float(np.mean([r['unique'] for r in rows])),rows[0]['peak_GB'],flush=True)
    if mode!='pilot':collect(k,cap,tok,head)
def collect(k,cap,tok=None,head=None):
    import torch
    torch.set_num_threads(3)
    keys,dec,ctrl,base,prompts=context(k)
    if tok is None:
        from transformers import AutoTokenizer
        tok=AutoTokenizer.from_pretrained(M,local_files_only=True,padding_side='left')
    if head is None:head=decoder(dec)
    rows=[]
    v=[]
    for a,b in batches(12 if cap>256 else len(prompts)):
        block=load(fname(k,cap,a))
        assert len(block)==b-a
        for j,row in enumerate(block):
            assert row['case']==short(keys['test'][a+j]) and row['prompt_sha256']==digest(prompts[a+j])
            ids=row.pop('ids')
            assert rawhash(np.array(ids,dtype='<i4'))==row['tokens_sha256']
            pred,u,d,unique=reconstruct(tok.decode(ids,skip_special_tokens=True).strip(),keys['genes'],base,ctrl,head)
            assert (rawhash(pred),u,d,unique)==(row['output_sha256'],row['up'],row['down'],row['unique'])
            rows.append(row)
            v.append(pred)
    path=E/f"{k}_{'long' if cap>256 else 'generation'}.csv"
    with open(path,'w') as h:
        w=csv.DictWriter(h,fieldnames=rows[0])
        w.writeheader()
        w.writerows(rows)
    np.savez(W/f'{k}_model_{cap}.npz',pred=np.stack(v),prior=base-ctrl)
def verify_outputs(k,test,genes):
    keys,dec,ctrl,base,prompts=context(k)
    assert test==keys['test'] and list(genes)==keys['genes']
    manifest={}
    for cap,tag in [(256,'generation'),(1024,'long')]:
        tbl=E/f'{k}_{tag}.csv'
        rows=list(csv.DictReader(tbl.open()))
        v=np.load(W/f'{k}_model_{cap}.npz')
        n=len(test) if cap==256 else 12
        assert len(rows)==n==len(v['pred']) and np.array_equal(v['prior'],base-ctrl)
        for a,b in batches(n):
            tokens=load(fname(k,cap,a))
            for i in range(a,b):
                r=rows[i]
                assert r['revision']==REV and r['decoder']==dec and int(r['cap'])==cap
                assert r['case']==short(test[i]) and int(r['slot'])==i-a and int(r['batch'])==b-a
                assert r['prompt_sha256']==digest(prompts[i]) and r['output_sha256']==rawhash(v['pred'][i])
                assert r['tokens_sha256']==rawhash(np.array(tokens[i-a]['ids'],dtype='<i4'))
        manifest[tag]=dict(count=n,sha256=sha(tbl),decoder=dec,receipt=tbl.name)
    return manifest
if __name__=='__main__':
    if sys.argv[2]=='replay':
        for cap in (256,1024):collect(sys.argv[1],cap)
    else:run(sys.argv[1],sys.argv[2])
