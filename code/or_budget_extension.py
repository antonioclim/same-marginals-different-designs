
if not __debug__:
    raise SystemExit("Exact certification requires normal Python; -O and -OO are unsupported.")

import sys,json,time,signal,traceback
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(Path(sys.argv[1])/'code'))
from or_design import *
def key(a):return (-float('inf') if a['radius'][0] is None else -a['radius'][0],a['radius'][1],a['cost'],a['Q'])
def main(out):
    allout=[];b=(F(0),F(0));v=tuple(map(F,spec['ray']))
    for i,sp in enumerate(spec['variants']):
        models={};raw=json.loads((ROOT/f'results/or/or_{i}.json').read_text())
        for p in (False,True):
            tag='product' if p else 'joint';M=make_model(sp,p);R=[]
            for z in raw[tag]['radii']:R.append(dict(Q=tuple(z['Q']),cost=z['cost'],radius=(None if z['radius'][0] is None else F(z['radius'][0]),z['radius'][1])))
            for q in product((0,1),repeat=4):
                Q=tuple(i for i,j in enumerate(q) if j);cost=sum(M['cost'][j] for j in Q)
                if cost<=2 or cost>4:continue
                ans,n=ref(M,Q,b,v);assert direct_alt(M,Q,b,v)==ans;R.append(dict(Q=Q,cost=cost,radius=ans))
            models[tag]=R
        opts=[]
        for budget in (3,4):
            a=min([z for z in models['joint'] if z['cost']<=budget],key=key);b0=min([z for z in models['product'] if z['cost']<=budget],key=key);true=next(z for z in models['joint'] if z['Q']==b0['Q']);opts.append(dict(budget=budget,joint=a,product=b0,true_product=true))
        allout.append(dict(id=sp['id'],models=models,optima=opts));print(sp['id'],opts,flush=True)
    dump(out,allout)
if __name__=='__main__':main(Path(sys.argv[2]))
