"""Bounded-utility separation checks. Exact rational arithmetic; separate FM reference.
Usage: python -B check_t1_plus.py /path/to/reproduction_package /path/to/new_output.json
"""

if not __debug__:
    raise SystemExit("Exact certification requires normal Python; -O and -OO are unsupported.")

from fractions import Fraction as F
from pathlib import Path
import sys,json,itertools
root=Path(sys.argv[1]).resolve(); sys.path.insert(0,str(root/'code'))
from fixtures import build,box_world
from poly import row
from model import groups,validate,verify_witness
from basis import compile_formula,ray,evaluate,witness,atlas2,atlas_query
from reference import solve as ref
from checks import clean

def make(L,product=False,cap=F(1,5),noise=True):
    d=F(1,10);eps=F(1,25);D=2 if product else 1
    extra=[row((0,0)+tuple(s*int(i==j) for j in range(D)),cap) for i in range(D) for s in (-1,1)]
    worlds=[box_world(2,D,[s,s],[[0,1],[0,0]] if product else [[1],[0]],[0,0],[[0,int(noise)],[0,0]],[F(1,2)+s,F(1,2)-s],[[1,0],[-1,0]] if product else [[1],[-1]],scale=[[L,0]]*D,extra=extra) for s in (-d,d)]
    M=build(2,D,eps,[1,1],worlds);validate(M);return M

def predicate(L,kind,x,t,cap=F(1,5),noise=True):
    # General capped model, including edge cases.  Derive from z intervals.
    d=F(1,10); e=F(1,50); m=min(L*x,cap); t=t if noise else F(0)
    if kind=='B':return m>d+e
    if kind=='productA':return m+t>=d
    return t>e and m+t>=d

def analytical(L,kind):
    return {'jointA':(F(1,5),False),'productA':(F(1,10*L+1),True),'B':(F(3,25*L),False)}[kind]

def check(L,product,p):
    M=make(L,product); Q=(p,); kind='B' if p==1 else ('productA' if product else 'jointA')
    G=groups(M,Q); T,stats=compile_formula(G,2,1); At=atlas2(T)
    base=(F(0),F(0));direction=(F(1),F(1,10)); expect=analytical(L,kind)
    R=ray(T,base,direction); Rref,n=ref(M,Q,base,direction);assert R==Rref==expect,(L,kind,R,Rref,expect)
    checks=0; wcount=0; atlaschecks=0
    points=set(itertools.product([F(0),F(1,20*L),F(1,10*L),F(3,25*L),F(1,5),F(1)],map(F,['0','1/100','1/50','21/1000','1/10','1/5'])))
    for lam in [R[0]/2,R[0],R[0]+F(1,100*L)]:points.add((lam,lam/10))
    for x,t in sorted(points):
        expected=predicate(L,kind,x,t); actual=evaluate(T,(x,t)); independent,_=ref(M,Q,(x,t));assert actual==independent==expected,(L,kind,x,t,expected,actual,independent)
        z=witness(M,Q,(x,t),G)
        assert (z is not None)==actual
        if z is not None:assert verify_witness(M,Q,(x,t),z);wcount+=1
        checks+=1
        h,c=atlas_query(At,x); assert (h is not None and (t>h or (t==h and c)))==actual;atlaschecks+=1
    # Exact vertical frontier, including slab interiors and event coordinates.
    xs=set([F(0),F(1,20*L),F(1,10*L),F(3,25*L),F(1,5),F(1)])
    for cell in At:
        if cell['kind']=='point':xs.add(cell['x'])
        else:xs.add((cell['left']+cell['right'])/2 if cell['right'] is not None else cell['left']+1)
    for x in xs:
        if kind=='B': v=(F(0),True) if L*x>F(3,25) else (None,False)
        elif kind=='productA':v=(max(F(0),F(1,10)-L*x),True)
        else:
            h=max(F(1,50),F(1,10)-L*x);v=(h,h>F(1,50))
        a=atlas_query(At,x);b,_=ref(M,Q,(x,F(0)),(F(0),F(1)));assert a==b==v,(L,kind,x,a,b,v);atlaschecks+=1
    return dict(L=L,product=product,probe=kind,radius=R,reference=Rref,tuple_count=n,points=checks,witnesses=wcount,atlas_checks=atlaschecks,stats=stats,model=M,atlas=At)

def main():
    records=[check(L,product,p) for L in [1,2,5,10,50,100,1000,1000000] for product in [False,True] for p in [0,1]]
    # Edge cases outside the strengthened theorem. B cannot fail if cap <= d+epsilon/2;
    # zero instrument noise means joint A is sufficient for all radii.
    edge=[]
    for cap,noise in [(F(3,25),True),(F(1,20),True),(F(1,5),False)]:
        for product,p in [(False,0),(False,1),(True,0),(True,1)]:
            M=make(2,product,cap,noise);Q=(p,);G=groups(M,Q);T,_=compile_formula(G,2,1);kind='B' if p else ('productA' if product else 'jointA'); a=ray(T,(F(0),F(0)),(F(1),F(1,10)));b,_=ref(M,Q,(F(0),F(0)),(F(1),F(1,10)));assert a==b
            if kind=='B' and cap<=F(3,25):assert a==(None,False)
            if kind=='jointA' and not noise:assert a==(None,False)
            for x,t in itertools.product(map(F,['0','1/40','1/20','1/10','1']),map(F,['0','1/50','1/10','1/5'])):
                c=evaluate(T,(x,t));d,_=ref(M,Q,(x,t));assert c==d==predicate(2,kind,x,t,cap,noise),(cap,noise,kind,x,t,c,d)
            edge.append(dict(cap=cap,noise=noise,product=product,probe=kind,radius=a,reference=b,points=20))
    result={'family_cases':len(records),'point_comparisons':sum(r['points'] for r in records),'witnesses':sum(r['witnesses'] for r in records),'atlas_checks':sum(r['atlas_checks'] for r in records),'edge_cases':len(edge),'edge_point_comparisons':sum(r['points'] for r in edge),'records':records,'edges':edge}
    Path(sys.argv[2]).write_text(json.dumps(clean(result),indent=2,allow_nan=False)+'\n');print({k:v for k,v in result.items() if k not in ('records','edges')})
if __name__=='__main__':main()
