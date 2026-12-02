"""Exact rational linear inequalities, strict FM projection and witness reconstruction.
A row is (coefficient tuple, rhs, strict). No float decisions.
"""
# The research implementation deliberately uses assertions for proof invariants.
# Reject optimisation modes before any producer or verifier can run.
if not __debug__:
    raise RuntimeError("Exact certification requires normal Python; -O and -OO are unsupported.")

from fractions import Fraction as F
from itertools import product

def dot(a,b):return sum((x*y for x,y in zip(a,b)),F(0))
def row(a,b,s=False):return tuple(map(F,a)),F(b),bool(s)
def false(n):return ((F(0),)*n,F(0),True)
def is_false(rows):return any(not any(a) and (b<0 or (b==0 and s)) for a,b,s in rows)
def holds(rows,x):return all(dot(a,x)<b if s else dot(a,x)<=b for a,b,s in rows)
def simplify(rows,n,positive=False):
    best={}
    for a,b,s in rows:
        if not any(a):
            if b<0 or (b==0 and s):return (false(n),)
            continue
        if positive:
            # Domain is nonnegative; all-nonpositive lhs is <=0.
            if all(x<=0 for x in a) and (b>0 or (b==0 and not s)):continue
            if all(x>=0 for x in a) and (b<0 or (b==0 and s)):return (false(n),)
        q=abs(next(x for x in a if x));a=tuple(x/q for x in a);b=b/q
        if a not in best or (b,not s)<(best[a][0],not best[a][1]):best[a]=b,s
    return tuple(sorted((a,b,s) for a,(b,s) in best.items()))
def eliminate(rows,j,n):
    p=[];q=[];out=[]
    for a,b,s in rows:
        c=a[j];a=a[:j]+a[j+1:]
        if c>0:p.append((a,b,s,c))
        elif c<0:q.append((a,b,s,c))
        else:out.append((a,b,s))
    for a,b,s,c in p:
        for A,B,S,C in q:
            out.append((tuple((-C)*x+c*y for x,y in zip(a,A)),(-C)*b+c*B,s or S))
    return simplify(out,n-1)
def project_last(rows,n,count):
    rows=simplify(rows,n)
    for j in range(n-1,n-count-1,-1):
        if is_false(rows):return (false(n-count),)
        rows=eliminate(rows,j,j+1)
    return rows
def fix_prefix(rows,x):
    n=len(x);return tuple((a[n:],b-dot(a[:n],x),s) for a,b,s in rows)
def sample(rows,n):
    """Construct an exact rational point or None; recursive FM back-substitution."""
    rows=simplify(rows,n)
    if is_false(rows):return None
    if n==0:return ()
    x=sample(eliminate(rows,n-1,n),n-1)
    if x is None:return None
    lo=hi=None;lc=hc=True
    for a,b,s in rows:
        c=a[-1];b=b-dot(a[:-1],x)
        if c<0:
            t=b/c
            if lo is None or t>lo:lo,lc=t,not s
            elif t==lo:lc=lc and not s
        elif c>0:
            t=b/c
            if hi is None or t<hi:hi,hc=t,not s
            elif t==hi:hc=hc and not s
        elif b<0 or (b==0 and s):raise AssertionError('projection inconsistent')
    if lo is None and hi is None:v=F(0)
    elif lo is None:v=hi-1
    elif hi is None:v=lo+1
    elif lo==hi:
        assert lc and hc;v=lo
    else:
        assert lo<hi;v=(lo+hi)/2
    z=x+(v,);assert holds(rows,z);return z

# 1D intervals on nonnegative ray: (lo, hi or None, lo_closed, hi_closed).
def interval(rows,base,direction):
    lo=F(0);hi=None;lc=hc=True
    for a,b,s in rows:
        k=dot(a,direction);v=b-dot(a,base)
        if not k:
            if v<0 or (v==0 and s):return None
        elif k>0:
            t=v/k
            if hi is None or t<hi:hi,hc=t,not s
            elif t==hi:hc=hc and not s
        else:
            t=v/k
            if t>lo:lo,lc=t,not s
            elif t==lo:lc=lc and not s
    if hi is not None and (hi<lo or (hi==lo and not(lc and hc))):return None
    return lo,hi,lc,hc if hi is not None else False

def union(spans):
    out=[]
    for x in sorted((a for a in spans if a is not None),key=lambda a:(a[0],not a[2])):
        if not out:out.append(x);continue
        l,h,c,d=out[-1];L,H,C,D=x
        if h is None:continue
        if L<h or (L==h and (d or C)):
            if H is None:out[-1]=(l,None,c,False)
            elif H>h:out[-1]=(l,H,c,D)
            elif H==h:out[-1]=(l,h,c,d or D)
        else:out.append(x)
    return out

def meet(a,b):
    l,h,c,d=a;L,H,C,D=b
    if L>l:l,c=L,C
    elif L==l:c=c and C
    if h is None or (H is not None and H<h):h,d=H,D
    elif H==h:d=d and D
    if h is not None and (l>h or (l==h and not(c and d))):return None
    return l,h,c,d if h is not None else False

def intersect(a,b):return union(meet(x,y) for x in a for y in b)
