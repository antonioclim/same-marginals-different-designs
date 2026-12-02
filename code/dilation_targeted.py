"""Post-protocol analytical examples for the dilation guarantee; not a timing workload."""

if not __debug__:
    raise SystemExit("Exact certification requires normal Python; -O and -OO are unsupported.")

from fractions import Fraction as F
from pathlib import Path
import sys,json
from dilation_checks import make
from model import groups,validate
from basis import compile_formula,ray
from reference import solve
from checks import clean

def main(path):
    R=[]
    for kap in map(F,['1/100','1/50','1/20','1/10','1/5','1/2','1','2']):
        a=F(1,10);eps=F(1,25);e=eps/2;alpha=2/kap;ans={}
        for prod in (False,True):
            M=make(a,kap,eps,[F(1)]*3,[F(1),F(0),F(1)],[F(0)]*3,prod);validate(M)
            for p in (0,1):
                T,_=compile_formula(groups(M,(p,)),1,1);z=ray(T,(F(0),),(F(1),));ref,_=solve(M,(p,),(F(0),),(F(1),));assert z==ref
                ans[('product' if prod else 'joint')+str(p)]=z
        assert ans['product0']==(a,True) and ans['joint1']==ans['product1']==(a+e,False)
        assert ans['joint0']==(max(a,e/kap),kap*a>e)
        ratio=max(ans['joint0'][0],ans['joint1'][0])/ans['joint1'][0];assert ratio<=alpha
        R.append(dict(kappa=kap,alpha=alpha,radii=ans,ratio=ratio))
    Path(path).write_text(json.dumps(clean({'scope':'exploratory after random test; fixed analytic family, no alteration of previous 60 cases','records':R}),indent=2)+'\n')
    print('PASS 8 targeted cases, 32 radius comparisons')
if __name__=='__main__':main(sys.argv[1])
