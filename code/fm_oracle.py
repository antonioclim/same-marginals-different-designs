"""Independent exact reference: Fourier–Motzkin elimination of strict inequalities.
Each row: (coefficients, rhs, strict); coefficients dot x <= rhs or < rhs.
"""
from fractions import Fraction as F
from itertools import product
INF=float('inf')

def eliminate(rows,j):
    p=[];n=[];z=[]
    for a,b,s in rows:
        c=a[j];a=a[:j]+a[j+1:]
        if c>0:p.append((a,b,s,c))
        elif c<0:n.append((a,b,s,c))
        else:z.append((a,b,s))
    for a,b,s,c in p:
        for d,e,t,g in n:
            z.append((tuple(x/c-y/g for x,y in zip(a,d)),b/c-e/g,s or t))
    # Normalise proportional rows to reduce duplicate constraints. Keep stricter duplicates.
    result={}
    for a,b,s in z:
        q=next((abs(x) for x in a if x),F(1));a=tuple(x/q for x in a);b=b/q
        if a not in result or (b,not s)<(result[a][0],not result[a][1]):result[a]=(b,s)
    return [(a,b,s) for a,(b,s) in result.items()]

def branch(w,i,j,eps):
    f,a,s,h,b=w;d=b[j]-b[i]
    # r,y,u
    rows=[((-1,0,1),0,False),((-1,0,-1),0,False),((0,-1,a),s-f,False),((0,1,-a),s+f,False),((0,0,-d),h[j]-h[i]-eps,True)]
    rows=[(tuple(map(F,x)),F(y),z) for x,y,z in rows]
    return eliminate(rows,2)

def scalar_range(rows):
    L=F(0);U=INF;lc=uc=True
    for (a,),b,s in rows:
        if a==0:
            if b<0 or (b==0 and s):return None
        elif a>0:
            t=b/a
            if t<U:U=t;uc=not s
            elif t==U:uc=uc and not s
        else:
            t=b/a
            if t>L:L=t;lc=not s
            elif t==L:lc=lc and not s
    if L>U or (L==U and not(lc and uc)):return None
    return L,lc

def coupled_reference(worlds,eps):
    k=len(worlds[0][3]);groups=[[branch(w,i,j,eps) for w in worlds for j in range(k) if j!=i] for i in range(k)]
    best=INF;closed=False;count=0
    for tup in product(*groups):
        count+=1
        v=scalar_range(eliminate([row for a in tup for row in a],1))
        if v:
            r,c=v
            if r<best:best=r;closed=c
            elif r==best:closed=closed or c
    return best,closed,count

def verify_y(worlds,eps,r,y):
    """Direct existential check on each colour using original constraints; not interval code."""
    k=len(worlds[0][3]);out=[]
    for i in range(k):
        found=None
        for w in worlds:
            f,a,s,h,b=w
            for j in range(k):
                if i==j:continue
                # substitute fixed r,y into original inequalities in u, shifted v=u+r>=0
                rows=[((F(1),),2*r,False),((F(-1),),F(0),False),((a,),y-f+s+a*r,False),((-a,),f+s-y-a*r,False),((b[i]-b[j],),h[j]-h[i]-eps+(b[i]-b[j])*r,True)]
                res=scalar_range(rows)
                if res is not None:found=True;break
            if found:break
        out.append(bool(found))
    return all(out)
