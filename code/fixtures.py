"""Deterministic fixtures fixed for the structural verification suite."""
from fractions import Fraction as F
from random import Random
from poly import row
from itertools import product

def box_world(t,d,f,A,sigma,W,h,B,scale=None,extra=()):
    if scale is None:scale=[[int(j==i%t) for j in range(t)] for i in range(d)]
    rows=[]
    for i in range(d):
        for s in (-1,1):rows.append(row(tuple(-x for x in scale[i])+tuple(s*int(i==j) for j in range(d)),0))
    rows.extend(extra)
    return dict(rows=tuple(rows),f=tuple(map(F,f)),A=tuple(tuple(map(F,a)) for a in A),sigma=tuple(map(F,sigma)),W=tuple(tuple(map(F,a)) for a in W),h=tuple(map(F,h)),B=tuple(tuple(map(F,a)) for a in B))
def build(t,d,eps,cost,worlds):return dict(t=t,d=d,eps=F(eps),cost=cost,worlds=worlds)
def reversal(d=F(1,10),eps=F(1,10),independent=False):
    # r=(u radius, v radius), A=s+u+v (coupled); B=s.
    # Product A=s+u' +v, independent of utility u. Both have exact observation and score blocks.
    worlds=[];D=2 if independent else 1
    for s in (-d,d):
        worlds.append(box_world(2,D,[s,s],[[0,1],[0,0]] if independent else [[1],[0]],[0,0],[[0,1],[0,0]],[F(1,2)+s,F(1,2)-s],[[1,0],[-1,0]] if independent else [[1],[-1]],scale=[[1,0]]*D))
    return build(2,D,eps,[1,1],worlds)

def random_model(i,rng):
    # 3D observations exercised on bounded small cases, not crossed with maximum projection size.
    t,d,m,n,k=[(1,0,3,3,3),(2,1,2,2,2),(3,2,1,2,3),(2,2,2,2,2),(1,1,0,2,3),(2,0,1,3,3),(3,1,2,2,3),(2,1,3,1,2),(1,2,2,1,3)][i%9]
    worlds=[]
    for w in range(n):
        f=[F(rng.randrange(-2,3),2) for _ in range(m)];A=[[rng.randrange(-1,2) for _ in range(d)] for _ in range(m)];sigma=[F(rng.randrange(2),4) for _ in range(m)];W=[[F(rng.randrange(2),2) for _ in range(t)] for _ in range(m)];h=[F(rng.randrange(5),4) for _ in range(k)];B=[[rng.randrange(-1,2) for _ in range(d)] for _ in range(k)]
        extra=[]
        if d==2:
            # a genuinely coupled (non-product) halfspace, containing origin, and expanding in r.
            extra=[row(tuple(-int(j==0) for j in range(t))+(1,1),F(1,4)),row((0,)*t+(-1,1),F(1,2))]
        worlds.append(box_world(t,d,f,A,sigma,W,h,B,extra=extra))
    return build(t,d,F(rng.randrange(1,4),4),[1]*m,worlds)

def sat_model(n,clauses):
    # Special colour enforces [0,1]^n; each literal gives an equal-width unit cube.
    k=len(clauses)+1;worlds=[]
    def add(center,label):
        h=[F(int(i!=label)) for i in range(k)]
        worlds.append(box_world(1,0,center,[[] for _ in range(n)],[F(1,2)]*n,[[0]]*n,h,[[] for _ in h]))
    add([F(1,2)]*n,0)
    for i,C in enumerate(clauses,1):
        for lit in C:
            center=[F(1,2)]*n;center[abs(lit)-1]=F(3,2) if lit>0 else F(-1,2);add(center,i)
    return build(1,0,0,[1]*n,worlds)

def design_model(i,rng):
    # Coupled latent states with four catalogue probes; easy and impossible cases retained.
    d=1;t=1;p=4;worlds=[];k=2+(i%3==0)
    for w in range(2+(i%2)):
        f=[F(rng.randrange(-3,4),2) for _ in range(p)];A=[[rng.randrange(-1,2)] for _ in range(p)];h=[F(rng.randrange(5),4) for _ in range(k)];B=[[rng.randrange(-1,2)] for _ in range(k)];sigma=[F(rng.randrange(2),4) for _ in range(p)]
        worlds.append(box_world(t,d,f,A,sigma,[[0]]*p,h,B))
    return build(t,d,F(1,4),[rng.randrange(1,5) for _ in range(p)],worlds)
