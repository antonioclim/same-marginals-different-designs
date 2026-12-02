"""A nested rational affine/polyhedral joint discrepancy model.
world constraints: rows in (r_1,...,r_t,u_1,...,u_d), closed or strict;
F_p=f_p+A_p u; observed y_p differs by <= sigma_p+W_p r;
H_i=h_i+B_i u. Latent coupling is retained; conditional residuals are rectangular.
"""
from fractions import Fraction as F
from poly import row,dot,holds,sample,project_last,fix_prefix,is_false,simplify

def frac_model(M):
    def integer(x):
        y=F(x)
        if isinstance(x,bool) or y.denominator!=1:raise ValueError('integer required')
        return int(y)
    if any(not isinstance(s,bool) for w in M['worlds'] for _,_,s in w['rows']):raise ValueError('strict flag must be Boolean')
    return dict(t=integer(M['t']),d=integer(M['d']),eps=F(M['eps']),cost=[integer(c) for c in M['cost']],worlds=[dict(rows=tuple(row(*r) for r in w['rows']),f=tuple(map(F,w['f'])),A=tuple(tuple(map(F,a)) for a in w['A']),sigma=tuple(map(F,w['sigma'])),W=tuple(tuple(map(F,a)) for a in w['W']),h=tuple(map(F,w['h'])),B=tuple(tuple(map(F,a)) for a in w['B'])) for w in M['worlds']])
def validate(M):
    if not M['worlds']:raise ValueError('no nominal worlds')
    t,d=M['t'],M['d'];P=len(M['cost']);k=len(M['worlds'][0]['h'])
    if t<1 or d<0 or k<2 or M['eps']<0 or any(c<=0 for c in M['cost']):raise ValueError('invalid dimensions/costs/tolerance')
    witness=None
    for wi,w in enumerate(M['worlds']):
        if not(len(w['f'])==len(w['A'])==len(w['W'])==len(w['sigma'])==P and len(w['h'])==len(w['B'])==k):raise ValueError('ragged model')
        if any(len(a)!=d for a in (*w['A'],*w['B'])) or any(len(a)!=t or min(a)<0 for a in w['W']) or any(s<0 for s in w['sigma']):raise ValueError('invalid observation widths')
        if any(len(a)!=t+d or any(x>0 for x in a[:t]) for a,b,s in w['rows']):raise ValueError('nesting not established by rowwise relaxation')
        u=sample(fix_prefix(w['rows'],(F(0),)*t),d)
        if u is not None:witness=(wi,u)
    if witness is None:raise ValueError('empty support at origin; model not certified')
    return witness

def raw_branch(M,w,Q,i,j):
    t,d,m=M['t'],M['d'],len(Q);z=(F(0),)*m
    rows=[(a[:t]+z+a[t:],b,s) for a,b,s in w['rows']]
    for v,p in enumerate(Q):
        for sign in (-1,1):
            # sign*(y-f-Au) <= sigma + W r
            rows.append((tuple(-x for x in w['W'][p])+tuple(F(sign if q==v else 0) for q in range(m))+tuple(-sign*x for x in w['A'][p]),w['sigma'][p]+sign*w['f'][p],False))
    rows.append(((F(0),)*(t+m)+tuple(a-b for a,b in zip(w['B'][i],w['B'][j])),w['h'][j]-w['h'][i]-M['eps'],True))
    return tuple(rows)
def groups(M,Q):
    t,d,m=M['t'],M['d'],len(Q);k=len(M['worlds'][0]['h']);G=[]
    for i in range(k):
        out=[];seen=set()
        for wi,w in enumerate(M['worlds']):
            for j in range(k):
                if j==i:continue
                raw=raw_branch(M,w,Q,i,j);p=project_last(raw,t+m+d,d)
                if not is_false(p) and p not in seen:out.append((wi,j,p));seen.add(p)
        G.append(tuple(out))
    return tuple(G)
def verify_witness(M,Q,r,cert):
    if cert is None or len(r)!=M['t'] or any(x<0 for x in r):return False
    y=cert['y'];ws=cert['states'];k=len(M['worlds'][0]['h'])
    if len(y)!=len(Q) or len(ws)!=k:return False
    for i,(wi,j,u) in enumerate(ws):
        if not(type(wi) is int and type(j) is int and 0<=wi<len(M['worlds']) and 0<=j<k and j!=i and len(u)==M['d']):return False
        w=M['worlds'][wi]
        if not holds(w['rows'],tuple(r)+tuple(u)):return False
        if any(abs(v-w['f'][p]-dot(w['A'][p],u))>w['sigma'][p]+dot(w['W'][p],r) for v,p in zip(y,Q)):return False
        if w['h'][j]-w['h'][i]+dot(tuple(a-b for a,b in zip(w['B'][j],w['B'][i])),u)<=M['eps']:return False
    return True

def cut_from_witness(M,r,cert):
    out=[]
    for p in range(len(M['cost'])):
        lows=[];highs=[]
        for wi,j,u in cert['states']:
            w=M['worlds'][wi];center=w['f'][p]+dot(w['A'][p],u);width=w['sigma'][p]+dot(w['W'][p],r)
            lows.append(center-width);highs.append(center+width)
        if max(lows)>min(highs):out.append(p)
    return tuple(out)
