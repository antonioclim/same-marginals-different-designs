"""Run frozen structural checks. Results include full model inputs and original witnesses."""

if not __debug__:
    raise SystemExit("Exact certification requires normal Python; -O and -OO are unsupported.")

from fractions import Fraction as F
from itertools import product,combinations
from pathlib import Path
import random,json,time,sys,hashlib,platform
from poly import row
from model import groups,validate,verify_witness,cut_from_witness
from basis import compile_formula,ray,evaluate,witness,atlas2,atlas_query
from reference import solve as ref
from fixtures import random_model,reversal,sat_model,design_model,box_world,build
from master import exact_master,verify_master,milp_proposal,design
from specialised_geometry import independent,coupled,INF
from fm_oracle import coupled_reference

def clean(x):
    if isinstance(x,F):return str(x)
    if isinstance(x,dict):return {str(k):clean(v) for k,v in x.items()}
    if isinstance(x,(tuple,list)):return [clean(v) for v in x]
    if isinstance(x,float) and x==INF:return 'inf'
    return x

def save(p,x):p.write_text(json.dumps(clean(x),indent=2,allow_nan=False)+'\n')
def brute_cost(cost,cuts):
    best=None
    for bits in product((0,1),repeat=len(cost)):
        q=tuple(i for i,x in enumerate(bits) if x)
        if all(set(q)&set(c) for c in cuts):
            cand=(sum(cost[j] for j in q),q)
            if best is None or cand<best:best=cand
    return best

def run_models(out):
    rng=random.Random(52712026);records=[];times=[]
    for i in range(36):
        M=random_model(i,rng);validate(M);Q=tuple(range(len(M['cost'])));start=time.perf_counter();G=groups(M,Q);terms,stats=compile_formula(G,M['t'],len(Q));prep=time.perf_counter()-start
        rec={'model':M,'Q':Q,'stats':stats,'formula':terms,'rays':[],'points':[]}
        for j in range(2):
            base=(F(0),)*M['t'] if j==0 else tuple(F(rng.randrange(2),4) for _ in range(M['t']));direction=tuple(F(rng.randrange(1,4),2) for _ in range(M['t'])) if j else (F(1),)*M['t']
            a=ray(terms,base,direction);b,count=ref(M,Q,base,direction);assert a==b,(i,j,a,b)
            x=None;w=None
            if a[0] is not None:
                lam=a[0] if a[1] else a[0]+F(1,8);x=tuple(c+lam*d for c,d in zip(base,direction));w=witness(M,Q,x,G);assert verify_witness(M,Q,x,w)
                boundary=tuple(c+a[0]*d for c,d in zip(base,direction));assert evaluate(terms,boundary)==a[1];assert (witness(M,Q,boundary,G) is not None)==a[1]
            rec['rays'].append({'base':base,'direction':direction,'radius':a,'reference':b,'tuple_count':count,'witness_radius_vector':x,'witness':w})
        for j in range(3):
            r=tuple(F(rng.randrange(0,5),4) for _ in range(M['t']));a=evaluate(terms,r);w=witness(M,Q,r,G);b,count=ref(M,Q,r);assert a==b==(w is not None),(i,j,a,b);assert w is None or verify_witness(M,Q,r,w)
            rec['points'].append({'r':r,'fail':a,'reference':b,'tuple_count':count,'witness':w})
        records.append(rec);times.append({'i':i,'prep_s':prep,'total_s':time.perf_counter()-start});print('model',i,stats['planes'],stats['terms'],round(times[-1]['total_s'],3),flush=True)
        # incremental checkpoint outside final result until run finishes
        save(out/'model_partial.json',records);save(out/'model_times.json',times)
    save(out/'models.json',records)

def run_reversals(out):
    records=[];atlas_records=[]
    for L in [1,2,5,10,50,100]:
        d=F(1,12*L);eps=d;alpha=2*d;R=[]
        for independent_flag in [False,True]:
            M=reversal(d,eps,independent_flag);validate(M)
            for q in [(0,),(1,)]:
                G=groups(M,q);terms,stats=compile_formula(G,2,1);a=ray(terms,(F(0),F(0)),(F(1),alpha));b,count=ref(M,q,(F(0),F(0)),(F(1),alpha));assert a==b
                expected=(F(1,4),False) if q==(0,) and not independent_flag else (d/(1+alpha),True) if q==(0,) else (d+eps/2,False)
                assert a==expected,(L,q,independent_flag,a,expected)
                rw=a[0]+F(1,1000) if not a[1] else a[0];r=(rw,alpha*rw);w=witness(M,q,r,G);assert verify_witness(M,q,r,w)
                R.append(a);records.append(dict(L=L,d=d,eps=eps,alpha=alpha,product=independent_flag,probe=q,radius=a,reference=b,witness=w,witness_r=r,stats=stats))
                if L==1:
                    atlas=atlas2(terms)
                    for x in [F(0),d/4,d/2,d,F(3,2)*d,F(1),F(2)]:
                        expect=(max(eps/2,d-x),d-x>eps/2) if q==(0,) and not independent_flag else (max(F(0),d-x),True) if q==(0,) else (F(0),True) if x>d+eps/2 else (None,False)
                        a1=atlas_query(atlas,x);a2,_=ref(M,q,(x,F(0)),(F(0),F(1)));assert a1==a2==expect,(a1,a2,expect)
                    atlas_records.append(dict(model=M,product=independent_flag,probe=q,formula=terms,atlas=atlas))
        assert R[0][0]/R[1][0]==2*L
    save(out/'reversal.json',records);save(out/'atlas.json',atlas_records)
    print('reversal 24 rays and 28 slices passed',flush=True)

def run_sat(out):
    rng=random.Random(12272026);results=[]
    for i in range(32):
        n=2+i%4
        # half deliberately unsatisfiable, half satisfiable or random.
        if i%4==0:clauses=[(1,),(-1,)]
        elif i%4==1:
            assignment=[rng.choice([-1,1]) for _ in range(n)];clauses=[tuple([assignment[j]*(j+1)]+[rng.choice([-1,1])*rng.randrange(1,n+1) for _ in range(2)]) for j in range(n)]
        else:clauses=[tuple(rng.choice([-1,1])*rng.randrange(1,n+1) for _ in range(3)) for _ in range(4+i%4)]
        M=sat_model(n,clauses);Q=tuple(range(n));truth=any(all(any(bits[abs(l)-1]==(l>0) for l in C) for C in clauses) for bits in product([False,True],repeat=n));f=[w['f'] for w in M['worlds']];h=[w['h'] for w in M['worlds']];k=len(h[0]);w=specialised_check=independent(f,h,Q,[F(1,2)]*n,[F(0)]*n,F(0),[[0]*k for _ in range(k)],at_radius=F(0));assert (w is not None)==truth
        if w:
            assert all(any(w['y'][abs(l)-1]==int(l>0) for l in C) for C in clauses)
        results.append(dict(n=n,clauses=clauses,expected=truth,witness=w))
    save(out/'sat.json',results);print('SAT checks passed',flush=True)

def run_masters(out):
    rng=random.Random(6622026);res=[]
    for i in range(50):
        p=4+i%7;cost=[rng.randrange(1,6) for _ in range(p)];cuts=[tuple(j for j in range(p) if rng.random()<.32) for _ in range(i%8)]
        ans,proof=exact_master(cost,cuts);assert verify_master(cost,cuts,ans,proof);b=brute_cost(cost,cuts);assert (None if ans is None else ans[0])==(None if b is None else b[0]);milp,st=milp_proposal(cost,cuts)
        assert (milp is None or (ans is not None and milp[0]>=ans[0]))
        res.append(dict(cost=cost,cuts=cuts,answer=ans,certificate=proof,reference=b,milp=milp,status=st))
    save(out/'masters.json',res);res=[]
    for i in range(12):
        M=design_model(i,rng);r=(F(i%3,8),);a,trace=design(M,r);p=len(M['cost']);refs=[]
        for n in range(p+1):
            for Q in combinations(range(p),n):
                b,count=ref(M,Q,r);refs.append((sum(M['cost'][j] for j in Q),Q,b,count))
        optimum=min((c,q) for c,q,b,_ in refs if not b) if any(not b for _,_,b,_ in refs) else None
        assert (None if a is None else a[0])==(None if optimum is None else optimum[0])
        for rec in trace:
            if rec.get('witness') is not None:
                Q=rec['chosen'][1];assert verify_witness(M,Q,r,rec['witness']);assert cut_from_witness(M,r,rec['witness'])==rec['new_cut']
                assert all(set(q)&set(rec['new_cut']) for c,q,b,count in refs if not b)
        res.append(dict(model=M,r=r,answer=a,trace=trace,reference_optimum=optimum,all_reference=refs));print('design',i,a,'cuts',len(trace)-1,flush=True)
        save(out/'design_partial.json',res)
    save(out/'designs.json',res)

def run_edges(out):
    res=[]
    # m=0, strict boundary at 0, finite open/closed, infinite, lower-dimensional support,
    # unbounded latent support, translated orthants and mixed sign directions.
    M=build(1,1,0,[],[box_world(1,1,[],[],[],[],[0,0],[[1],[-1]])]);
    fixtures=[('no_probe_zero_open',M,(),(F(0),False))]
    M=build(1,0,0,[1],[box_world(1,0,[0],[[]],[0],[[1]],[1,0],[[],[]]),box_world(1,0,[2],[[]],[0],[[1]],[0,1],[[],[]])]);fixtures.append(('closed_collision',M,(0,),(F(1),True)))
    M=build(1,1,0,[1],[box_world(1,1,[3],[[1]],[0],[[0]],[0,0],[[1],[-1]])]);fixtures.append(('infinite_observe_difference',M,(0,),(None,False)))
    # unbounded and lower-dimensional support: u0=u1, observation fixed at -3, two rival scores ±u0.
    w=box_world(1,2,[-3],[[0,0]],[0],[[0]],[0,0],[[1,0],[-1,0]]);w['rows']=(row([0,1,-1],0),row([0,-1,1],0));M=build(1,2,0,[1],[w]);fixtures.append(('unbounded_latent_line',M,(0,),(F(0),True)))
    M=build(1,0,0,[1],[box_world(1,0,[0],[[]],[0],[[0]],[1,0],[[],[]]),box_world(1,0,[0],[[]],[0],[[0]],[0,1],[[],[]])]);fixtures.append(('identical_observation_zero_closed',M,(0,),(F(0),True)))
    for name,M,Q,expected in fixtures:
        validate(M);G=groups(M,Q);terms,stats=compile_formula(G,M['t'],len(Q));a=ray(terms,(F(0),),(F(1),));b,count=ref(M,Q,(F(0),),(F(1),));assert a==b==expected,(name,a,b,expected)
        res.append(dict(name=name,model=M,Q=Q,radius=a,formula=terms))
    # Empty origin support must be refused, even if vacuous absence of conflict.
    empty=build(1,1,0,[1],[box_world(1,1,[0],[[0]],[0],[[0]],[1,0],[[0],[0]],extra=[row([0,0],0,True)])])
    try:validate(empty)
    except ValueError:res.append({'name':'empty_support','status':'rejected'})
    else:raise AssertionError('empty support accepted')
    # tamper with witness/DP certificate, independent validation must reject.
    M=reversal();q=(0,);r=(F(1),F(1));w=witness(M,q,r);assert verify_witness(M,q,r,w);w2=dict(w,states=w['states'][:-1]);assert not verify_witness(M,q,r,w2)
    w2=dict(w,y=(F(100),));assert not verify_witness(M,q,r,w2)
    ans,proof=exact_master([2,3],[(0,1)]);bad=dict(proof);bad[(1<<1)-1]=(ans[0]+1,ans[1]);assert not verify_master([2,3],[(0,1)],ans,bad)
    res.append({'name':'tamper','rejected':3});save(out/'edges.json',res);print('edges passed',flush=True)

if __name__=='__main__':
    out=Path(sys.argv[1]);out.mkdir(parents=True,exist_ok=True)
    todo=sys.argv[2:] or ['models','reversals','sat','masters','edges']
    for t in todo:globals()['run_'+t](out)
