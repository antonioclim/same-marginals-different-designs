
if not __debug__:
    raise SystemExit("Exact certification requires normal Python; -O and -OO are unsupported.")

import sys,time,json,signal,traceback
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(Path(sys.argv[1])/'code'))
from benchmark_core import *
from point_challenge import projected_fixed,direct_point
from master import exact_master,verify_master,milp_proposal
from model import cut_from_witness
spec=json.loads((ROOT/'docs/OR_DESIGN_SPEC.json').read_text())

def make_model(v,productised):
    d=2 if productised else 1;K=3;ws=[];cap=F(v['cap']);bc=list(map(F,v['latent_coeff']));base=list(map(F,v['base']));nc=list(map(F,v['nominal_coeff']))
    for s in spec['nominal_regimes']:
        f=[F(s),F(s),nc[2]*s,F(s)];slopes=[1,0,bc[2],1];A=[[0,a] if productised else [a] for a in slopes];B=[[a,0] if productised else [a] for a in bc]
        extra=[]
        for j in range(d):
            for k in (-1,1):extra.append(row((0,0)+tuple(k*int(i==j) for i in range(d)),cap))
        ws.append(box_world(2,d,f,A,[0]*4,[[0,1],[0,0],[0,2],[0,F(1,4)]],[a+b*s for a,b in zip(base,nc)],B,scale=[[1,0]]*d,extra=extra))
    return build(2,d,F(v['epsilon']),spec['costs'],ws)

def check_point(M,Q,r):
    G=projected_fixed(M,Q,r);W,n=direct_point(M,Q,r,G)
    a=ref(M,Q,r)[0];assert a==(W is not None)
    return W,n

def catalogue(M,r):
    rows=[];cost=M['cost']
    for q in product((0,1),repeat=len(cost)):
        Q=tuple(i for i,b in enumerate(q) if b);W,n=check_point(M,Q,r)
        rows.append(dict(Q=Q,cost=sum(cost[i] for i in Q),status='NO' if W is not None else 'YES',witness=W,tuples=n))
    opt=min(((a['cost'],a['Q']) for a in rows if a['status']=='YES'),default=None)
    return rows,opt

def cutloop(M,r,exhaustive):
    cuts=[];trace=[]
    for _ in range(17):
        z=time.perf_counter();a,cert=exact_master(M['cost'],cuts);dp=time.perf_counter()-z;z=time.perf_counter();assert verify_master(M['cost'],cuts,a,cert);ck=time.perf_counter()-z;z=time.perf_counter();p,st=milp_proposal(M['cost'],cuts);mt=time.perf_counter()-z
        if p is not None and a is not None:assert p[0]==a[0]
        elif p is not None:raise AssertionError('MILP infeasible master contradiction')
        rec=dict(cuts=list(cuts),dp=a,certificate=cert,milp=p,solver_status=st,dp_s=dp,verify_s=ck,milp_s=mt);trace.append(rec)
        if a is None:assert exhaustive is None;return None,trace
        Q=a[1];W,n=check_point(M,Q,r);rec['witness']=W
        if W is None:assert exhaustive is not None and a[0]==exhaustive[0];return a,trace
        c=cut_from_witness(M,r,W);assert c not in cuts and not set(c)&set(Q);cuts.append(c);rec['new_cut']=c
    raise AssertionError('loop did not terminate')

def radius_budget(M):
    R=[]
    for q in product((0,1),repeat=4):
        Q=tuple(i for i,b in enumerate(q) if b);c=sum(M['cost'][i] for i in Q)
        if c>spec['budget_for_radius']:continue
        b=(F(0),F(0));v=tuple(map(F,spec['ray']));D,_=dnf(M,Q);D2,_=dnf(M,Q,True);assert D==D2;ans=dnf_query(D,b,v);assert event_verify(D,b,v,ans,'dnf');z,n=ref(M,Q,b,v);assert z==ans
        R.append(dict(Q=Q,cost=c,radius=ans,terms=len(D),reference_tuples=n))
    # Prefer larger radius, open failure boundary, then cheaper and lexicographic.
    def key(a):return (-float('inf') if a['radius'][0] is None else -a['radius'][0],a['radius'][1],a['cost'],a['Q'])
    best=min(R,key=key);return R,best

def run(i,out):
    v=spec['variants'][i];r=tuple(map(F,spec['fixed_radius']));o={}
    for prod in (False,True):
        M=make_model(v,prod);validate(M);cat,opt=catalogue(M,r);a,tr=cutloop(M,r,opt);rr,best=radius_budget(M);o['product' if prod else 'joint']=dict(model=M,catalogue=cat,optimal=opt,cut_optimal=a,trace=tr,radii=rr,best=best)
    Q=o['product']['best']['Q'];true=next(a for a in o['joint']['radii'] if a['Q']==Q);o['true_radius_of_product_choice']=true
    # Verify both optimum costs and monotone conservatism of factorisation pointwise / radii.
    for a,b in zip(o['joint']['catalogue'],o['product']['catalogue']):
        assert a['Q']==b['Q'];assert not(a['status']=='NO' and b['status']=='YES')
    for a,b in zip(o['joint']['radii'],o['product']['radii']):
        assert a['Q']==b['Q'];x,c=a['radius'];y,d=b['radius'];assert x is None or (y is not None and y<=x)
        if x==y and x is not None:assert not(c and not d)
    dump(out/f'or_{i}.json',o);print(v['id'],[(k,z['optimal'],z['best']) for k,z in o.items() if k in ('joint','product')], 'true',true,flush=True)
if __name__=='__main__':
    out=Path(sys.argv[2]);out.mkdir(parents=True,exist_ok=True)
    for i in range(int(sys.argv[3]),int(sys.argv[4])):run(i,out)
