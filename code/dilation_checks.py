"""Structural checks of the common dilation guarantee.
Protocol: 60 fixed-seed rational models, three equal-cost one-probe designs;
compare IBC and original tuple elimination for each joint/product radius.
This synthetic stress test is separate from the primary timing experiment.
"""

if not __debug__:
    raise SystemExit("Exact certification requires normal Python; -O and -OO are unsupported.")

from fractions import Fraction as F
from random import Random
from itertools import product
import json,sys
from pathlib import Path
from fixtures import box_world,build
from poly import row
from basis import compile_formula,ray,evaluate
from model import groups,validate
from reference import solve
from checks import clean

def make(a,kappa,eps,centres,slopes,noises,productised):
    # u is a measurement discrepancy, v a utility discrepancy.
    # Both blocks have interval marginal [-r,r]; exact product removes |u-v|<=kappa*r.
    worlds=[]
    for s in [-a,a]:
        extra=[] if productised else [row((-kappa,1,-1),0),row((-kappa,-1,1),0)]
        worlds.append(box_world(1,2,[c*s for c in centres],[[b,0] for b in slopes],[0]*3,[[n] for n in noises],[F(1,2)+s,F(1,2)-s],[[0,1],[0,-1]],scale=[[1],[1]],extra=extra))
    return build(1,2,eps,[1,1,1],worlds)

def key(z):
    return z[0],not z[1]

def main(path):
    rng=Random(513528);records=[];comparisons=0;endpoint_checks=0;finite=0;loss=0;max_ratio=F(1)
    for n in range(60):
        a=F(rng.randrange(2,7),10);eps=F(rng.randrange(1,3),10)
        kappa=F(rng.randrange(1,9),4);alpha=2/kappa
        centres=[F(rng.randrange(1,5),2),F(1),F(rng.randrange(1,5),2)]
        slopes=[F(rng.randrange(1,5),2),F(0),F(rng.randrange(1,5),2)]
        noises=[F(rng.randrange(0,5),8),F(rng.randrange(0,3),8),F(rng.randrange(0,5),8)]
        models=[make(a,kappa,eps,centres,slopes,noises,p) for p in (False,True)]
        # Exact dilation certificate: each extreme point of the product has |u-v|<=2;
        # a corner (1,-1) needs scale 2/kappa. This is the least alpha for the latent inclusion.
        assert alpha>=1 and max(abs(u-v) for u,v in product([-1,1],repeat=2))==kappa*alpha
        rr=[]
        for p in range(3):
            results=[];forms=[]
            for M in models:
                validate(M);Q=(p,);T,_=compile_formula(groups(M,Q),1,1);ans=ray(T,(F(0),),(F(1),));ref,_=solve(M,Q,(F(0),),(F(1),));assert ans==ref
                comparisons+=1;forms.append(T);results.append(ans)
            j,q=results;assert j[0] is not None and q[0] is not None and j[0]>0 and q[0]>0
            assert j[0]/alpha<=q[0]<=j[0]
            for z in {F(0),j[0],q[0],j[0]/alpha,q[0]+F(1,100),j[0]+F(1,100)}:
                J=evaluate(forms[0],(z,));P=evaluate(forms[1],(z,));expanded=evaluate(forms[0],(alpha*z,))
                assert not J or P;assert not P or expanded;endpoint_checks+=2
            rr.append(dict(probe=p,joint=j,product=q))
        i=max(range(3),key=lambda p:(key(rr[p]['joint']),-p));b=max(range(3),key=lambda p:(key(rr[p]['product']),-p));R=rr[i]['joint'][0]/rr[b]['joint'][0]
        assert 1<=R<=alpha
        finite+=1;loss+=R>1;max_ratio=max(max_ratio,R)
        records.append(dict(case=n,a=a,epsilon=eps,kappa=kappa,alpha=alpha,centres=centres,slopes=slopes,noises=noises,radii=rr,joint_choice=i,product_choice=b,ratio=R))
    out=dict(cases=60,exact_radius_comparisons=comparisons,endpoint_implication_checks=endpoint_checks,positive_finite_design_cases=finite,strict_design_losses=loss,maximum_observed_ratio=max_ratio,records=records)
    Path(path).write_text(json.dumps(clean(out),indent=2,allow_nan=False)+'\n');print({k:v for k,v in out.items() if k!='records'},flush=True)
if __name__=='__main__':main(sys.argv[1])
