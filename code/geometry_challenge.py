"""Post-primary structural challenge and exploratory ablation against specialised exact methods."""

if not __debug__:
    raise SystemExit("Exact certification requires normal Python; -O and -OO are unsupported.")

from fractions import Fraction as F
from itertools import product
from pathlib import Path
import sys,time,random
from fixtures import box_world,build
from model import groups,validate
from basis import compile_formula,atlas2,atlas_query,ray,evaluate
from reference import solve as ref
from specialised_geometry import independent,coupled,INF
from checks import save

def staircase(thresholds):
    # tag probe has width zero; one group per orthant generator.
    t=len(thresholds[0]);worlds=[]
    for i,a in enumerate(thresholds):
        for k in (0,1):
            worlds.append(box_world(t,0,[F(i)]+[2*k*x for x in a],[[]]*(t+1),[0]*(t+1),[[0]*t]+[[int(j==l) for j in range(t)] for l in range(t)],[1-k,k],[[],[]]))
    return build(t,0,0,[1]*(t+1),worlds)
def main(out):
    out.mkdir(parents=True,exist_ok=True);theta=[(F(1),F(4)),(F(2),F(2)),(F(4),F(1))];M=staircase(theta);Q=tuple(range(3));validate(M);G=groups(M,Q);f,stats=compile_formula(G,2,3);atlas=atlas2(f);results=[]
    for x in [F(0),F(1,2),F(1),F(3,2),F(2),F(3),F(4),F(5)]:
        z=min((b for a,b in theta if x>=a),default=None);expected=(z,z is not None);a=atlas_query(atlas,x);b,_=ref(M,Q,(x,F(0)),(F(0),F(1)));assert a==b==expected;results.append((x,a))
    # Both sets nonconvex; exact evaluations, not a plot-only claim.
    assert evaluate(f,(F(1),F(4))) and evaluate(f,(F(4),F(1)))
    # For 3 generators midpoint of extremes is in failure; use a different exact pair.
    assert evaluate(f,(F(1),F(4))) and evaluate(f,(F(2),F(2))) and not evaluate(f,(F(3,2),F(3)))
    assert not evaluate(f,(F(0),F(6))) and not evaluate(f,(F(6),F(0))) and evaluate(f,(F(3),F(3)))
    save(out/'staircase.json',dict(model=M,Q=Q,formula=f,stats=stats,atlas=atlas,slices=results,nonconvex_failure=[(1,4),(2,2),(F(3,2),3)],nonconvex_safe=[(0,6),(6,0),(3,3)]))
    data=[];times=[]
    # Positive-radius family, duplicate/shift structure retained: no comparison selected for speed.
    for n in (4,8,12,16,24,32):
        k=4;f=[];h=[];worlds=[]
        for w in range(n):
            v=w%k;center=F(v*2)+F(w//k,1000);hs=[F(int(i!=v)) for i in range(k)];a=[F(1)];b=[[F(0)] for i in range(k)]
            # Noise-free joint measurement with expanding shared scalar error, constant scores.
            f.append([center]);h.append(hs);worlds.append(box_world(1,1,[center],[a],[0],[[0]],hs,b))
        M=build(1,1,0,[1],worlds);Q=(0,);st=time.perf_counter();G=groups(M,Q);T,stt=compile_formula(G,1,1);a=ray(T,(F(0),),(F(1),));et=time.perf_counter();x=[(w['f'][0],w['A'][0][0],w['sigma'][0],w['h'],[z[0] for z in w['B']]) for w in worlds];b=coupled(x,F(0));tt=time.perf_counter();assert a==(None if b[0]==INF else b[0],b[1]);data.append(dict(n=n,k=k,m=1,model='joint_scalar',radius=a,stats=stt));times.append(dict(n=n,m=1,ibc_s=et-st,specialised_s=tt-et))
    for n in (4,8,12,16):
        k=4;f=[];h=[];worlds=[]
        for w in range(n):
            v=w%k;center=[F(v%2)+F(w//k,1000),F(v//2)];hs=[F(int(i!=v)) for i in range(k)];f.append(center);h.append(hs);worlds.append(box_world(1,0,center,[[],[]],[0,0],[[1],[1]],hs,[[]]*k))
        M=build(1,0,0,[1,1],worlds);Q=(0,1);st=time.perf_counter();G=groups(M,Q);T,stt=compile_formula(G,1,2);a=ray(T,(F(0),),(F(1),));et=time.perf_counter();b=independent(f,h,Q,[F(0)]*2,[F(1)]*2,F(0),[[0]*k for _ in range(k)]);tt=time.perf_counter();assert a==(None if b[0]==INF else b[0],b[1]);data.append(dict(n=n,k=k,m=2,model='independent_boxes',radius=a,stats=stt));times.append(dict(n=n,m=2,ibc_s=et-st,specialised_s=tt-et))
    save(out/'specialised_comparison.json',data);save(out/'specialised_timing.json',times);print('staircase and 10 specialised comparisons passed',flush=True)
if __name__=='__main__':main(Path(sys.argv[1]))
