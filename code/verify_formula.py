"""Independent construction checker: original branches, alternate FM implementation,
Cramer's determinants, and independent rational substitution. Does not import basis/poly.
Verifies the *entire* factored Boolean formula, conditional on the basis-cover theorem.
"""
from fractions import Fraction as F
from itertools import combinations
from fm_oracle import eliminate as fm

def canon(rows,n,domain=False):
    groups={}
    for a,b,strict in rows:
        a=tuple(a)
        if a==tuple(F(0) for _ in range(n)):
            if b<0 or (b==0 and strict):return None
            continue
        if domain and max(a)<=0 and (b>0 or (b==0 and not strict)):continue
        if domain and min(a)>=0 and (b<0 or (b==0 and strict)):return None
        q=abs(next(x for x in a if x));a=tuple(x/q for x in a);b=b/q
        if a in groups:
            B,S=groups[a]
            if b>B or (b==B and (S or not strict)):continue
        groups[a]=(b,strict)
    return tuple(sorted((a,b,s) for a,(b,s) in groups.items()))
def project_orig(M,Q):
    t,d,m=M['t'],M['d'],len(Q);k=len(M['worlds'][0]['h']);G=[]
    for i in range(k):
        parts=set()
        for w in M['worlds']:
            for j in range(k):
                if j==i:continue
                rr=[(a[:t]+(F(0),)*m+a[t:],b,s) for a,b,s in w['rows']]
                for v,p in enumerate(Q):
                    e=tuple(F(z==v) for z in range(m));a=tuple(-x for x in w['W'][p]);A=w['A'][p];f=w['f'][p];sigma=w['sigma'][p]
                    rr.extend([(a+e+tuple(-x for x in A),f+sigma,False),(a+tuple(-x for x in e)+A,sigma-f,False)])
                rr.append(((F(0),)*(t+m)+tuple(w['B'][i][l]-w['B'][j][l] for l in range(d)),w['h'][j]-w['h'][i]-M['eps'],True))
                for p in reversed(range(t+m,t+m+d)):rr=fm(rr,p)
                r=canon(rr,t+m)
                if r is not None:parts.add(r)
        G.append(tuple(sorted(parts)))
    return tuple(G)
def det(A):
    n=len(A)
    if n==0:return F(1)
    if n==1:return A[0][0]
    return sum(((-1)**j*A[0][j]*det([r[:j]+r[j+1:] for r in A[1:]]) for j in range(n)),F(0))
def cramer(A,R):
    m=len(A);D=det(A)
    if D==0:return None
    if not m:return ()
    return tuple(tuple(det([a[:i]+(r[j],)+a[i+1:] for a,r in zip(A,R)])/D for j in range(len(R[0]))) for i in range(m))
def full_formula(M,Q):
    t,m=M['t'],len(Q);G=project_orig(M,Q)
    if any(not x for x in G):return ()
    p=set()
    for j in range(m):p.add((tuple(F(i==j) for i in range(m)),(F(0),)*(t+2)))
    for group in G:
        for rows in group:
            for a,b,s in rows:
                c=a[t:]
                if any(c):
                    z=next(x for x in c if x);p.add((tuple(x/z for x in c),(b/z,)+tuple(-x/z for x in a[:t])+(F(-int(s))/z,)))
    terms=set();seen=set()
    for pp in combinations(sorted(p),m):
        B=cramer([x for x,y in pp],[y for x,y in pp])
        if B is None or B in seen:continue
        seen.add(B);term=set()
        for group in G:
            branches=set()
            for rows in group:
                transformed=[]
                for a,b,s in rows:
                    coeff=list(a[:t]);rhs=b;eta=F(int(s))
                    for c,v in zip(a[t:],B):
                        rhs-=c*v[0];eta+=c*v[-1]
                        for k in range(t):coeff[k]+=c*v[k+1]
                    transformed.append((tuple(coeff),rhs,eta>0))
                br=canon(transformed,t,True)
                if br is not None:branches.add(br)
            if not branches:break
            if () not in branches:
                # Drop a conjunction only when another is a strict syntactic subset.
                brs=tuple(sorted(x for x in branches if not any(set(y)<set(x) for y in branches)))
                term.add(brs)
        else:terms.add(tuple(sorted(term)))
    return tuple(sorted(terms))
def parse_terms(data):
    def checked_row(a,b,s):
        if type(s) is not bool: raise ValueError('strict flag must be Boolean')
        return tuple(map(F,a)),F(b),s
    return tuple(tuple(tuple(tuple(checked_row(a,b,s) for a,b,s in branch) for branch in group) for group in term) for term in data)
def verify(M,Q,formula):return full_formula(M,Q)==formula
