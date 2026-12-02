"""Exact benchmark comparators and fixed case generators."""

if not __debug__:
    raise SystemExit("Exact certification requires normal Python; -O and -OO are unsupported.")

from fractions import Fraction as F
from itertools import product,combinations
from random import Random
import json,sys
from pathlib import Path
# Each executable imports the companion implementation from the package.
from fixtures import box_world,build
from poly import row,dot,project_last,simplify,is_false,interval,union,sample,fix_prefix,holds
from model import groups,raw_branch,validate,verify_witness,frac_model
from basis import compile_formula,ray,evaluate,bases,transform,simplify_union
from verify_formula import project_orig,canon,verify
from reference import solve as ref
from fm_oracle import eliminate as fm
from specialised_geometry import independent,coupled,covered,first_failure,INF

def clean(x):
    if isinstance(x,F): return str(x)
    if isinstance(x,dict): return {str(k):clean(v) for k,v in x.items()}
    if isinstance(x,(tuple,list)): return [clean(v) for v in x]
    if isinstance(x,float) and x==INF: return 'inf'
    return x

def dump(path,obj): Path(path).write_text(json.dumps(clean(obj),indent=2,allow_nan=False)+'\n')
def bytesof(x): return len(json.dumps(clean(x),separators=(',',':'),allow_nan=False).encode())
def normrad(x):return (None if x[0]==INF else x[0],x[1])

def cases():
    rng=Random(632027); out=[]
    def add(name,M,special=None):out.append(dict(name=name,M=M,Q=tuple(range(len(M['cost']))),special=special))
    def w(t,d,f,A,h,B,sigma=None,W=None,extra=(),scale=None):
        p=len(f);return box_world(t,d,f,A,[0]*p if sigma is None else sigma,[[0]*t]*p if W is None else W,h,B,scale=scale,extra=extra)
    add('zero_closed',build(2,0,0,[],[w(2,0,[],[],[1,0],[[],[]]),w(2,0,[],[],[0,1],[[],[]])]),'boxes')
    add('zero_open',build(2,1,0,[1],[w(2,1,[0],[[0]],[0,0],[[1],[-1]],scale=[[1,0]])]),'scalar2')
    add('infinite',build(2,0,F(1,4),[1],[w(2,0,[0],[[]],[1,0],[[],[]],W=[[1,1]]),w(2,0,[1],[[]],[2,1],[[],[]],W=[[1,1]])]),'boxes')
    for N,K,m in [(4,3,1),(6,3,2),(9,4,2),(12,6,2),(6,3,3)]:
        ws=[]
        W=[[F(1,2) if j==0 else F(p+1,4) for j in range(2)] for p in range(m)]
        sigma=[F(p%2,16) for p in range(m)]
        for n in range(N):
            v=n%K;f=[F((v*(p+2)+p*p)% (K+2),2)+F(rng.randrange(-2,3),32) for p in range(m)]
            h=[int(i!=v) for i in range(K)]
            ws.append(w(2,0,f,[[]]*m,h,[[]]*K,sigma,W))
        add(f'boxes_{N}_{K}_{m}',build(2,0,F(1,8),[1]*m,ws),'boxes')
    for t,name in [(1,'scalar_joint'),(2,'scalar_joint_2r')]:
        ws=[]
        for j in range(3):
            # Unequal latent sensitivities, offsets, and score slopes; not a T1+ reparametrisation.
            f=[F(j-1,2)];A=[[F(j+1,2)]];h=[F(3+((j+i*2)%4),10) for i in range(3)];B=[[F(i-1,3)] for i in range(3)]
            ws.append(w(t,1,f,A,h,B,[F(j,32)],[[0] if t==1 else [0,F(1,2)]],scale=[[1]+[0]*(t-1)]))
        add(name,build(t,1,F(1,8),[1],ws),'scalar1' if t==1 else 'scalar2')
    for m,d,n,name in [(1,2,2,'poly_coupled_1'),(2,2,2,'poly_coupled_2'),(2,2,1,'degenerate_poly'),(1,1,2,'thin_margin')]:
        ws=[]
        for j in range(n):
            f=[F(rng.randrange(-2,3),4) for _ in range(m)];A=[[F(rng.randrange(-2,3),2) for _ in range(d)] for _ in range(m)]
            h=[F(rng.randrange(2,7),8) for _ in range(3)];B=[[F(rng.randrange(-2,3),4) for _ in range(d)] for _ in range(3)]
            extra=[]
            if d==2:
                extra=[row((-1,0,1,1),F(1,8)),row((0,-1,-1,1),F(1,4))]
                if name=='degenerate_poly':extra=[row((0,0,1,1),0),row((0,0,-1,-1),0)]
            if name=='thin_margin':
                f=[F(j,10**5)];A=[[1]];h=[F(1,2)+F(i,10**6) for i in range(3)];B=[[i-1] for i in range(3)]
                extra=[row((-1,0,1),F(1,10**6),True)]
            ws.append(w(2,d,f,A,h,B,[F(1,64)]*m,[[F(1,4),F(1,4)]]*m,extra))
        add(name,build(2,d,F(1,10**6) if name=='thin_margin' else F(1,8),[1]*m,ws))
    rng=Random(736021)
    for c in out:
        t=c['M']['t'];qs=[((F(0),)*t,(F(1),)*t),((F(0),)*t,(F(0),)*t)]
        for _ in range(98):
            b=tuple(F(rng.choice([0,1,2,4,8]),8) for _ in range(t));v=tuple(F(rng.randrange(0,5),4) for _ in range(t));qs.append((b,v))
        c['queries']=qs
    return out

def load_case(c):
    c=dict(c);c['M']=frac_model(c['M']);c['Q']=tuple(c['Q']);c['queries']=[(tuple(map(F,b)),tuple(map(F,v))) for b,v in c['queries']];return c

# DNF baseline: original independent FM projector, then product of one branch per label;
# compare to a separately constructed DNF using poly.py and model.groups.
def dnf(M,Q,alternate=False):
    t,m=M['t'],len(Q);G=tuple(tuple(z for _,_,z in group) for group in groups(M,Q)) if alternate else project_orig(M,Q)
    out=set();n=0
    for tup in product(*G):
        n+=1;rr=[r for g in tup for r in g]
        if alternate:
            rr=project_last(rr,t+m,m);z=simplify(rr,t,positive=True);z=None if is_false(z) else z
        else:
            for i in range(t+m-1,t-1,-1):rr=fm(rr,i)
            z=canon(rr,t,True)
        if z is not None:out.add(z)
    return simplify_union(out),n

def dnf_query(D,b,v):
    ints=union(interval(s,b,v) for s in D)
    assert len(ints)<=1 and (not ints or ints[0][1] is None)
    return (ints[0][0],ints[0][2]) if ints else (None,False)

# Exact independent query verifier. Enumerate breakpoints of affine tests along the ray;
# test proposed boundary and adjacent open cells (monotonicity was checked at model validation).
def event_verify(T,b,v,answer,kind='ibc'):
    rows=[r for term in T for group in term for branch in group for r in branch] if kind=='ibc' else [r for branch in T for r in branch]
    def evalat(s):
        r=tuple(a+s*z for a,z in zip(b,v))
        def h(br):return all(sum(a*x for a,x in zip(A,r)) < z if strict else sum(a*x for a,x in zip(A,r))<=z for A,z,strict in br)
        if kind=='ibc':return any(all(any(h(br) for br in g) for g in term) for term in T)
        return any(h(br) for br in T)
    events={F(0)}
    for A,z,strict in rows:
        c=sum(a*x for a,x in zip(A,v));d=z-sum(a*x for a,x in zip(A,b))
        if c and d/c>=0:events.add(d/c)
    ev=sorted(events);a,closed=answer
    if a is None:return not closed and not evalat(ev[-1]+1)
    if a not in events or evalat(a)!=closed:return False
    p=ev.index(a)
    if p and evalat((a+ev[p-1])/2):return False
    if not closed:
        z=(a+ev[p+1])/2 if p+1<len(ev) else a+1
        if not evalat(z):return False
    return True

# Alternate direct oracle in the ray variable, with no parameter-space compilation.
def direct_alt(M,Q,b,v):
    t,m,d=M['t'],len(Q),M['d'];K=len(M['worlds'][0]['h']);G=[]
    for i in range(K):
        branches=set()
        for w in M['worlds']:
            for j in range(K):
                if i==j:continue
                raw=raw_branch(M,w,Q,i,j)
                rr=[((dot(a[:t],v),)+a[t:],z-dot(a[:t],b),s) for a,z,s in raw]
                z=project_last(rr,1+m+d,d)
                if not is_false(z):branches.add(z)
        G.append(tuple(branches))
    out=[]
    for tup in product(*G):
        q=project_last([r for part in tup for r in part],1+m,m)
        z=interval(q,(F(0),),(F(1),))
        if z is not None:out.append(z)
    z=union(out);assert len(z)<=1 and (not z or z[0][1] is None)
    return (z[0][0],z[0][2]) if z else (None,False)

# Specialised exact scalar sweep extended to a ray in two independent scales.
# Adapts the specialised open/closed event logic to the projected model.
def scalar2(M,Q,b,v):
    assert len(Q)==1 and M['d']==1 and M['t']==2
    p=Q[0];K=len(M['worlds'][0]['h']);lines=set();events=set();eps=M['eps']
    for w in M['worlds']:
        f,a,s,h,B=w['f'][p],w['A'][p][0],w['sigma'][p],w['h'],[z[0] for z in w['B']]
        # u in [-r1,r1], residual halfwidth sigma+W r
        z0=s+dot(w['W'][p],b);z1=dot(w['W'][p],v)
        for l in (-1,1):
            for e in (-1,1):lines.add((l*a*v[0]+e*z1,f+l*a*b[0]+e*z0))
        for i,j in product(range(K),repeat=2):
            if i==j or B[i]==B[j]:continue
            c=(eps-(h[j]-h[i]))/(B[j]-B[i])
            if v[0]:events.add((abs(c)-b[0])/v[0])
            for e in (-1,1):lines.add((e*z1,f+a*c+e*z0))
    for (a,b0),(c,d0) in combinations(sorted(lines),2):
        if a!=c:events.add((d0-b0)/(a-c))
    def test(lam):
        r=tuple(x+lam*y for x,y in zip(b,v));sp=[]
        from specialised_geometry import interval as intG
        for w in M['worlds']:
            W=(w['f'][p],w['A'][p][0],w['sigma'][p]+dot(w['W'][p],r),w['h'],[z[0] for z in w['B']])
            for i,j in product(range(K),repeat=2):
                if i==j:continue
                z=intG(W,i,j,r[0],eps)
                if z:sp.append((i,*z))
        y=covered(sp,K);return None if y is None else y
    return normrad(first_failure(events,test))

def special_prepare(M,Q,typ):
    if typ=='scalar1':
        w=[(w['f'][0],w['A'][0][0],w['sigma'][0],w['h'],[z[0] for z in w['B']]) for w in M['worlds']]
        return normrad(coupled(w,M['eps']))
    return None

def special_query(M,Q,typ,prepared,b,v):
    if typ=='boxes':
        W=M['worlds'];K=len(W[0]['h']);sigma=[s+dot(a,b) for s,a in zip(W[0]['sigma'],W[0]['W'])];a=[dot(a,v) for a in W[0]['W']]
        return normrad(independent([w['f'] for w in W],[w['h'] for w in W],Q,sigma,a,M['eps'],[[0]*K for _ in range(K)]))
    if typ=='scalar2':return scalar2(M,Q,b,v)
    r,c=prepared
    if r is None:return None,False
    if b[0]>r or (b[0]==r and c):return F(0),True
    if not v[0]:return None,False
    return (r-b[0])/v[0],c
