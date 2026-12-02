
if not __debug__:
    raise SystemExit("Exact certification requires normal Python; -O and -OO are unsupported.")

import sys,time,json,random
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(Path(sys.argv[1])/'code'))
from benchmark_core import *
def model(K):
    t=2*K;ws=[]
    for i in range(K):
        for j in (0,1):
            v=2*i+j;scale=[[int(k==v) for k in range(t)]]
            B=[[F(-1,4) if k==i else F(0)] for k in range(K)]
            extra=[row((0,)*t+(-1,),0),row((0,)*t+(1,),2)]
            ws.append(box_world(t,1,[0],[[0]],[0],[[0]*t],[F(1,2)]*K,B,scale=scale,extra=extra))
    return build(t,1,F(1,4),[1],ws)
def truth(r):return all(r[i]>1 or r[i+1]>1 for i in range(0,len(r),2))
def main(out):
    rng=Random(88213);R=[]
    for K in (2,3,4,5,6,8):
        M=model(K);validate(M);T,st=compile_formula(groups(M,(0,)),2*K,1);assert verify(M,(0,),T)
        corners=[tuple(x for b in bits for x in ((F(3,2),F(0)) if b else (F(0),F(3,2)))) for bits in product((0,1),repeat=K)]
        assert all(truth(r) and evaluate(T,r) for r in corners)
        pairs=list(combinations(range(len(corners)),2));pairs=pairs if K<=6 else rng.sample(pairs,256)
        for a,b in pairs:
            mid=tuple((u+v)/2 for u,v in zip(corners[a],corners[b]));assert not truth(mid) and not evaluate(T,mid)
        randoms=[tuple(F(rng.randrange(9),4) for _ in range(2*K)) for _ in range(100)];assert all(evaluate(T,r)==truth(r) for r in randoms)
        dct=dict(K=K,model=M,formula=T,stats=st,corner_checks=len(corners),midpoint_checks=len(pairs),random_checks=100,min_convex_pieces=2**K,IBC_bytes=bytesof(T))
        if K<=6:
            D,n=dnf(M,(0,));D2,_=dnf(M,(0,),True);assert D==D2 and len(D)==2**K;dct.update(DNF_terms=len(D),DNF_bytes=bytesof(D),enumerated=n)
        R.append(dct);print(K,'pieces',2**K,'IBC',st['terms'],'bytes',dct['IBC_bytes'],flush=True)
    dump(out,R)
if __name__=='__main__':main(Path(sys.argv[2]))
