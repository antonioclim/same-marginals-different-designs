"""Exact observation-space algorithms; standard library, no floating point decisions."""

if not __debug__:
    raise SystemExit("Exact certification requires normal Python; -O and -OO are unsupported.")

from fractions import Fraction as F
from itertools import product, combinations
from collections import defaultdict
INF=float('inf');NINF=-INF

def first_failure(events, test):
    """Monotone predicate, constant on each open event cell. Return infimum and membership."""
    ev=sorted({F(0)}|{x for x in events if x>=0 and x!=INF})
    def rep(i):
        a=ev[i//2]
        if i%2==0:return a
        return (a+ev[i//2+1])/2 if i//2+1<len(ev) else a+1
    lo,hi=0,2*len(ev)
    while lo<hi:
        m=(lo+hi)//2
        if test(rep(m)) is not None:hi=m
        else:lo=m+1
    if lo==2*len(ev):return INF,False,None,None,len(ev)
    r=rep(lo);witness=test(r)
    return ev[lo//2],lo%2==0,r,witness,len(ev)

def bad_threshold(h,i,eps,beta):
    ts=[]
    for j in range(len(h)):
        if i==j:continue
        gap=h[j]-h[i];s=beta[i][j]
        if s>0:ts.append((eps-gap)/s)
        elif gap>eps:ts.append(NINF)
    return min(ts,default=INF)

def independent(f,h,Q,sigma,a,eps,beta,at_radius=None):
    """Finite D3, closed axis-aligned observation boxes. Test all left-endpoint cells using bitsets."""
    n,k=len(h),len(h[0]);Q=tuple(Q)
    b=[[bad_threshold(h[w],i,eps,beta) for w in range(n)] for i in range(k)]
    events={t for row in b for t in row if t not in (INF,NINF) and t>=0}
    for p in Q:
        if a[p]:
            events.update((abs(f[w][p]-f[v][p])-2*sigma[p])/(2*a[p]) for w,v in combinations(range(n),2))
    def test(r):
        bad=[sum(1<<w for w in range(n) if r>b[i][w]) for i in range(k)]
        if not all(bad):return None
        possible=0
        for m in bad:possible|=m
        masks=[]
        for p in Q:
            width=sigma[p]+r*a[p]
            # At a common point, shift each coordinate to maximum selected left endpoint.
            # Deduplicate identical membership patterns, retaining an actual coordinate.
            starts=defaultdict(int);ends=defaultdict(int)
            for w in range(n):
                if (possible>>w)&1:
                    starts[f[w][p]-width]|=1<<w;ends[f[w][p]+width]|=1<<w
            active=0;patterns={}
            for y in sorted(starts.keys()|ends.keys()):
                active|=starts[y]
                if starts[y] and all(active&m for m in bad):patterns.setdefault(active,y)
                active&=~ends[y]
            if not patterns:return None
            masks.append(list(patterns.items()))
        for comb in product(*masks):
            active=possible
            for m,y in comb:active&=m
            if all(active&m for m in bad):
                return {'y':[y for _,y in comb], 'states':[(active&m & -(active&m)).bit_length()-1 for m in bad]}
        return None
    if at_radius is not None:return test(at_radius)
    return first_failure(events,test)

def interval(w,i,j,r,eps):
    """w=(f,a,sigma,h,b). Project u in [-r,r] with strict rival advantage to y."""
    f,a,s,h,b=w;d=b[j]-b[i];g=h[j]-h[i]-eps
    L,U=-r,r;lc=uc=True
    if not d:
        if g<=0:return None
    else:
        t=-g/d
        if d>0 and t>=L:L=t;lc=False
        elif d<0 and t<=U:U=t;uc=False
    if L>U or (L==U and not (lc and uc)):return None
    if a==0:return f-s,f+s,True,True
    if a<0:L,U,lc,uc=U,L,uc,lc
    return f+a*L-s,f+a*U+s,lc,uc

def covered(intervals,k):
    """Find point covered by every candidate label; handle open endpoints exactly."""
    events=defaultdict(lambda:[[],[],[],[]]) # closed starts, open ends, closed ends, open starts
    for i,L,U,lc,uc in intervals:
        events[L][0 if lc else 3].append(i)
        events[U][2 if uc else 1].append(i)
    counts=[0]*k;colours=0
    def update(ids,delta):
        nonlocal colours
        for i in ids:
            before=counts[i];counts[i]+=delta
            assert counts[i]>=0
            colours+=(counts[i]>0)-(before>0)
    xs=sorted(events)
    for q,x in enumerate(xs):
        cs,oe,ce,os=events[x]
        update(oe,-1);update(cs,1)
        if colours==k:return x
        update(ce,-1);update(os,1)
        if colours==k and q+1<len(xs):return (x+xs[q+1])/2
    return None

def coupled(worlds,eps):
    k=len(worlds[0][3]);events=set();lines=set()
    triples=[(w,i,j) for w in range(len(worlds)) for i in range(k) for j in range(k) if j!=i]
    for f,a,s,h,b in worlds:
        for sign in (-1,1):
            for side in (-1,1):lines.add((sign*a,f+side*s))
        for i in range(k):
            for j in range(k):
                if b[j]!=b[i]:
                    t=(eps-(h[j]-h[i]))/(b[j]-b[i]);events.add(abs(t))
                    for side in (-1,1):lines.add((F(0),f+a*t+side*s))
    for (m,c),(n,d) in combinations(sorted(lines),2):
        if m!=n:events.add((d-c)/(m-n))
    def test(r):
        spans=[]
        for w,i,j in triples:
            s=interval(worlds[w],i,j,r,eps)
            if s:spans.append((i,*s))
        y=covered(spans,k)
        if y is None:return None
        return {'y':y}
    return first_failure(events,test)
