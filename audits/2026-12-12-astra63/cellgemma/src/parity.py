"""Independent replay against the exact pinned model-card snippets, on CPU."""
from generate import *
import torch
from torch import nn
import safetensors.torch
from transformers import AutoTokenizer
def published():
    # Only the manually reviewed pure decoder / prompt definitions at this hash.
    # Drop the inconsistent indentation of a leading docstring on card line 145.
    card=W/'card'
    assert sha(card)=='e78ea820377cfb6546257212ff3fbdad346fdb17fe35ede575d5e2573e489663'
    lines=card.read_text().splitlines()
    snippets='\n'.join(lines[143:144]+lines[153:173]+lines[186:194]+lines[207:220]+lines[243:275])
    env=dict(nn=nn,np=np,torch=torch)
    exec(compile(snippets,'pinned-card','exec'),env)
    return env
def replay(k):
    torch.set_num_threads(3)
    env=published()
    keys,dec,ctrl,base,prompts=context(k)
    head=env['ExpressionDecoder'](**load(asset(f'decoders/{dec}/config.json')))
    head.load_state_dict(safetensors.torch.load_file(asset(f'decoders/{dec}/model.safetensors')))
    head.eval()
    kg=load(asset('kg_sentences.json'))
    tok=AutoTokenizer.from_pretrained(M,local_files_only=True)
    report={}
    for cap in [256,1024]:
        pred=np.load(W/f'{k}_model_{cap}.npz')['pred']
        checked=0
        difference=[]
        for a,b in batches(len(pred)):
            for j,row in enumerate(load(fname(k,cap,a))):
                g=keys['test'][a+j]
                prompt=env['build_prompt']('Gene knockdown: '+kg[g].strip(),keys['genes'],ctrl,base)
                assert prompts[a+j]==f'<bos><|turn>user\n{prompt}<turn|>\n<|turn>model\n'
                out=tok.decode(row['ids'],skip_special_tokens=True).strip()
                _,shift=env['reconstruct'](out,keys['genes'],ctrl,base,head)
                difference.append(float(np.max(np.abs(shift-pred[a+j]))))
                checked+=1
        assert checked==len(pred) and max(difference)==0
        report[str(cap)]=dict(checked=checked,max_abs_difference=max(difference),prompt_matches=checked)
    dump(E/f'{k}_parity.json',dict(utc=now(),results=report,decoder=dec,card_sha256=sha(W/'card'),
           reference='Pinned model card lines 144,154–173,187–194,208–220,244–275. Omit malformed docstring. Compare prompts and every raw generation decoded through original definitions.'))
    print(report)
if __name__=='__main__':replay(sys.argv[1])
