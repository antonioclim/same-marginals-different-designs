"""Adversarial extension after frozen structural challenge: complete formula checks,
parameterised clique reduction, structured master stress. Separate from the primary timing experiment.
"""

if not __debug__:
    raise SystemExit("Exact certification requires normal Python; -O and -OO are unsupported.")

from fractions import Fraction as F
from pathlib import Path
from itertools import combinations,product
import json,sys,random,time
from model import frac_model,validate,verify_witness,groups
from basis import compile_formula,atlas_query,ray,witness
from verify_formula import verify,parse_terms
from reference import solve as ref
from fixtures import box_world,build,reversal
from specialised_geometry import independent
from checks import clean,save
from master import exact_master,verify_master,milp_proposal

def clique_model(n,k,edges):
    # One decision label per unordered pair of clique positions. A box represents an edge.
    # At coordinate i or j it is a singleton vertex identifier; other coordinates span [1,n].
    # Zero widths are allowed. Add a harmless central state with all alternatives equally acceptable
    # to maintain nonempty support even when there are no edges.
    pairs=list(combinations(range(k),2));K=len(pairs)+1;W=[]
    def add(center,width,lab):
        h=[F(int(i!=lab)) if lab is not None else F(0) for i in range(K)]
        W.append(box_world(1,0,center,[[]]*k,width,[[0]]*k,h,[[]]*K))
    mid=F(n+1,2);rad=F(n-1,2);add([mid]*k,[rad]*k,0)
    for label,(i,j) in enumerate(pairs,1):
        for a,b in sorted(edges):
            for x,y in [(a,b),(b,a)]:
                c=[mid]*k;c[i]=F(x);c[j]=F(y);z=[rad]*k;z[i]=z[j]=F(0);add(c,z,label)
    return build(1,0,F(0),[1]*k,W)
def clique_test(M):
    # Efficient endpoint-grid test for nonuniform widths; independent of general basis code.
    W=M['worlds'];m=len(M['cost']);k=len(W[0]['h']);labels=[]
    for w in W:labels.append(next(i for i,h in enumerate(w['h']) if h==0))
    grids=[sorted({w['f'][j]-w['sigma'][j] for w in W}) for j in range(m)]
    for y in product(*grids):
        labs={lab for w,lab in zip(W,labels) if all(abs(a-b)<=s for a,b,s in zip(y,w['f'],w['sigma']))}
        if len(labs)==k:return y
    return None

def main(root,out):
    out.mkdir(parents=True,exist_ok=True);records=[]
    for name in ['models.json','atlas.json','edges.json']:
        for i,z in enumerate(json.loads((root/name).read_text())):
            if 'formula' not in z:continue
            M=frac_model(z['model']);Q=tuple(z.get('Q',z.get('probe')));Fml=parse_terms(z['formula']);assert verify(M,Q,Fml),(name,i)
            records.append({'file':name,'index':i,'terms':len(Fml),'verified':True})
    # Validate every slab/point of the saved 2D frontiers by the independent oracle.
    atlas_checks=0
    for z in json.loads((root/'atlas.json').read_text()):
        M=frac_model(z['model']);Q=tuple(z['probe'])
        for s in z['atlas']:
            if s['kind']=='point':x=F(s['x']);expected=(None if s['threshold'] is None else F(s['threshold']),s['closed'])
            else:
                l=F(s['left']);x=(l+F(s['right']))/2 if s['right'] is not None else l+1
                expected=(None if s['line'] is None else F(s['line'][0])*x+F(s['line'][1]),s['closed'])
            b,_=ref(M,Q,(x,F(0)),(F(0),F(1)));assert b==expected;atlas_checks+=1
    # Mutation: delete a genuinely necessary term in a compact fixture; full checker must reject.
    M=reversal();Q=(0,);G=groups(M,Q);f,_=compile_formula(G,2,1);assert f and verify(M,Q,f);assert not verify(M,Q,f[1:])
    save(out/'full_formula_verification.json',{'records':records,'atlas_slices':atlas_checks,'tampered_formula_rejected':True});print('complete formulas',len(records),'atlas slices',atlas_checks,flush=True)
    rng=random.Random(92127);rec=[]
    for i in range(24):
        n=3+i%4;k=2+i%3;edges={e for e in combinations(range(1,n+1),2) if rng.random()<.48};M=clique_model(n,k,edges);validate(M)
        actual=clique_test(M);expected=any(all(tuple(sorted(e)) in edges for e in combinations(v,2)) for v in combinations(range(1,n+1),k));assert (actual is not None)==expected
        if actual:assert all(x.denominator==1 for x in actual) and len(set(actual))==k and all(tuple(sorted(e)) in edges for e in combinations(actual,2))
        rec.append(dict(n=n,k=k,edges=sorted(edges),truth=expected,witness=actual))
    save(out/'clique.json',rec);print('clique checks',len(rec),flush=True)
    res=[];tim=[]
    for i in range(10):
        p=20+i;m=12+i;cost=[rng.randrange(1,8) for _ in range(p)];cuts=[tuple(sorted(rng.sample(range(p),rng.randrange(3,8)))) for _ in range(m)]
        a=time.perf_counter();ans,proof=exact_master(cost,cuts);b=time.perf_counter();assert verify_master(cost,cuts,ans,proof);c=time.perf_counter();milp,status=milp_proposal(cost,cuts);d=time.perf_counter();assert milp is None or milp[0]>=ans[0]
        res.append(dict(cost=cost,cuts=cuts,answer=ans,certificate=proof,milp=milp,status=status));tim.append(dict(probes=p,cuts=m,states=len(proof),exact_s=b-a,verify_s=c-b,milp_s=d-c))
    save(out/'large_master.json',res);save(out/'large_master_timing.json',tim);print('large master',len(res),'states',sum(t['states'] for t in tim),flush=True)
if __name__=='__main__':main(Path(sys.argv[1]),Path(sys.argv[2]))
