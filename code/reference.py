"""Independent original-model tuple reference: no projected geometry, no basis code.
Eliminate each latent block separately in the selected original tuple using the independent FM oracle,
then the shared observations; compare exact scalar ranges or fixed feasibility.
"""
from fractions import Fraction as F
from itertools import product
from fm_oracle import eliminate as fm
INF=float('inf')
def make_branch(M,w,Q,i,j,base,direction=None):
    # independently derive original inequalities after fixing base or substituting ray.
    d=M['d'];m=len(Q);q=int(direction is not None);rows=[]
    def add(ar,ay,au,rhs,strict=False):
        b=rhs-sum(a*x for a,x in zip(ar,base));coeff=(() if direction is None else (sum(a*x for a,x in zip(ar,direction)),))+tuple(ay)+tuple(au)
        rows.append((tuple(map(F,coeff)),F(b),strict))
    for a,b,s in w['rows']:add(a[:M['t']],(0,)*m,a[M['t']:],b,s)
    for index,p in enumerate(Q):
        ay=[0]*m;ay[index]=1
        add(tuple(-x for x in w['W'][p]),ay,tuple(-x for x in w['A'][p]),w['f'][p]+w['sigma'][p]);add(tuple(-x for x in w['W'][p]),tuple(-x for x in ay),w['A'][p],w['sigma'][p]-w['f'][p])
    add((0,)*M['t'],(0,)*m,tuple(w['B'][i][s]-w['B'][j][s] for s in range(d)),w['h'][j]-w['h'][i]-M['eps'],True)
    for pos in reversed(range(m+q,m+q+d)):rows=fm(rows,pos)
    return rows

def range1(rows):
    l=F(0);h=INF;lc=hc=True
    for (a,),b,s in rows:
        if not a:
            if b<0 or (b==0 and s):return None
        elif a<0:
            v=b/a
            if v>l:l,lc=v,not s
            elif v==l:lc=lc and not s
        else:
            v=b/a
            if v<h:h,hc=v,not s
            elif v==h:hc=hc and not s
    if l>h or (l==h and not(lc and hc)):return None
    return l,lc

def solve(M,Q,base,direction=None):
    k=len(M['worlds'][0]['h']);m=len(Q);q=int(direction is not None);gs=[]
    for i in range(k):
        parts=[]
        for w in M['worlds']:
            for j in range(k):
                if i==j:continue
                branch=make_branch(M,w,Q,i,j,base,direction)
                if any(not any(a) and (b<0 or (b==0 and s)) for a,b,s in branch):continue
                parts.append(branch)
        gs.append(parts)
    best=INF;closed=False;count=0
    for tup in product(*gs):
        count+=1;rows=[r for part in tup for r in part]
        for pos in reversed(range(q,q+m)):rows=fm(rows,pos)
        if not q:
            if all(b>0 or (b==0 and not s) for a,b,s in rows):return True,count
        else:
            z=range1(rows)
            if z:
                if z[0]<best:best,closed=z
                elif z[0]==best:closed=closed or z[1]
    if not q:return False,count
    return (None if best==INF else best,closed),count
