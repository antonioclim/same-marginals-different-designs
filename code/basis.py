"""Infinitesimal basis cover (IBC): exact projection of all-label conflict onto radii.
Uses m x m bases, no product of one world/rival per label.
"""

if not __debug__:
    raise SystemExit("Exact certification requires normal Python; -O and -OO are unsupported.")

from fractions import Fraction as F
from itertools import combinations
from poly import dot,simplify,is_false,holds,interval,intersect,union,sample,fix_prefix
from model import raw_branch,groups,verify_witness

def solve(mat,rhs):
    n=len(mat);a=[list(x)+list(y) for x,y in zip(mat,rhs)]
    for i in range(n):
        pivot=next((j for j in range(i,n) if a[j][i]),None)
        if pivot is None:return None
        a[i],a[pivot]=a[pivot],a[i];v=a[i][i];a[i]=[x/v for x in a[i]]
        for j in range(n):
            if j!=i and a[j][i]:
                v=a[j][i];a[j]=[x-v*y for x,y in zip(a[j],a[i])]
    return tuple(tuple(x[n:]) for x in a)

def planes(G,t,m):
    result=set()
    for i in range(m):result.add((tuple(F(int(j==i)) for j in range(m)),(F(0),)*(t+2)))
    for group in G:
        for _,_,rows in group:
            for a,b,s in rows:
                c=a[t:];v=next((x for x in c if x),None)
                if v is not None:result.add((tuple(x/v for x in c),tuple(x/v for x in (b,)+tuple(-x for x in a[:t])+(F(-int(s)),))))
    return sorted(result)

def bases(G,t,m):
    P=planes(G,t,m)
    for ids in combinations(range(len(P)),m):
        B=solve([P[i][0] for i in ids],[P[i][1] for i in ids])
        if B is not None:yield ids,B

def transform(rows,B,t):
    # y = B*(1,r_1,...,r_t,delta). The common delta shifts all strict inequalities.
    out=[]
    for a,b,s in rows:
        q=a[t:];u=tuple(sum((v*w[j] for v,w in zip(q,B)),F(0)) for j in range(t+2))
        out.append((tuple(x+y for x,y in zip(a[:t],u[1:-1])),b-u[0],u[-1]+int(s)>0))
    return simplify(out,t,positive=True)

def simplify_union(branches):
    if () in branches:return ((),)
    unique=sorted(set(branches),key=lambda x:(len(x),x));out=[];sets=[]
    for x in unique:
        s=set(x)
        if not any(z<=s for z in sets):out.append(x);sets.append(s)
    return tuple(sorted(out))

def compile_formula(G,t,m):
    P=planes(G,t,m);stats={'planes':len(P),'potential_bases':0,'nonsingular_bases':0,'distinct_affine_bases':0,'nonconstant_terms':0,'terms':0,'projected_rows':sum(len(z) for group in G for _,_,z in group),'projected_branches':sum(map(len,G))}
    from math import comb
    stats['potential_bases']=comb(len(P),m)
    if any(not group for group in G):return (),stats
    out=set();seen=set()
    for _,B in bases(G,t,m):
        stats['nonsingular_bases']+=1
        if B in seen:continue
        seen.add(B);stats['distinct_affine_bases']+=1
        term=[]
        for group in G:
            branches=[]
            for _,_,rows in group:
                s=transform(rows,B,t)
                if not is_false(s):branches.append(s)
            if not branches:break
            u=simplify_union(branches)
            if u!=((),):term.append(u)
        else:
            stats['nonconstant_terms']+=1
            out.add(tuple(sorted(set(term))))
    terms=tuple(sorted(out));stats['terms']=len(terms)
    return terms,stats

def evaluate(terms,r):
    if any(x<0 for x in r):raise ValueError('outside nonnegative radius domain')
    return any(all(any(holds(branch,r) for branch in group) for group in term) for term in terms)

def ray(terms,base,direction):
    if len(base)!=len(direction) or any(x<0 for x in (*base,*direction)):raise ValueError('nonnegative ray required')
    out=[]
    for term in terms:
        v=[(F(0),None,True,False)]
        for group in term:
            v=intersect(v,union(interval(b,base,direction) for b in group))
            if not v:break
        out.extend(v)
    out=union(out)
    # Validated nested models imply an upper set along this ray.
    assert len(out)<=1 and (not out or out[0][1] is None),out
    return (out[0][0],out[0][2]) if out else (None,False)

def witness(M,Q,r,G=None):
    """Returns a full rational conflict in ORIGINAL variables, or None after complete basis scan."""
    t,m,d=M['t'],len(Q),M['d'];G=groups(M,Q) if G is None else G
    if any(not group for group in G):return None
    # Evaluate basis at a fixed radius; dedup by actual affine-in-delta vector.
    seen=set()
    for _,B in bases(G,t,m):
        y0=tuple(dot(x[:-1],(F(1),)+tuple(r)) for x in B);v=tuple(x[-1] for x in B)
        if (y0,v) in seen:continue
        seen.add((y0,v));chosen=[];bounds=[]
        for group in G:
            for wi,j,rows in group:
                cur=[]
                for a,b,s in rows:
                    slack=b-dot(a[:t],r)-dot(a[t:],y0);coeff=dot(a[t:],v)+int(s)
                    if slack<0 or (slack==0 and coeff>0):break
                    if coeff>0:cur.append(slack/coeff)
                else:
                    chosen.append((wi,j));bounds.extend(cur);break
            else:break
        else:
            delta=min([F(1)]+bounds)/2;assert delta>0
            y=tuple(a+delta*b for a,b in zip(y0,v));states=[]
            for i,(wi,j) in enumerate(chosen):
                u=sample(fix_prefix(raw_branch(M,M['worlds'][wi],Q,i,j),tuple(r)+y),d)
                assert u is not None;states.append((wi,j,u))
            result={'y':y,'states':states,'delta':delta};assert verify_witness(M,Q,r,result);return result
    return None

def atlas2(terms):
    """Exact vertical lower frontier for 2D upward failure set; include point-slices separately."""
    lines={(F(0),F(0))};events={F(0)}
    for term in terms:
        for group in term:
            for branch in group:
                for (a,b),c,s in branch:
                    if b:lines.add((-a/b,c/b))
                    elif a and c/a>=0:events.add(c/a)
    lines=sorted(lines)
    for (a,b),(c,d) in combinations(lines,2):
        if a!=c and (d-b)/(a-c)>=0:events.add((d-b)/(a-c))
    events=sorted(events);result=[]
    for i,x in enumerate(events):
        L,closed=ray(terms,(x,F(0)),(F(0),F(1)));result.append({'kind':'point','x':x,'threshold':L,'closed':closed})
        right=events[i+1] if i+1<len(events) else None
        z=(x+right)/2 if right is not None else x+1
        L,closed=ray(terms,(z,F(0)),(F(0),F(1)))
        active=None
        if L is not None:
            matches=[(a,b) for a,b in lines if a*z+b==L];assert matches
            active=matches[0]
        result.append({'kind':'open_slab','left':x,'right':right,'line':active,'closed':closed})
    return result

def atlas_query(atlas,x):
    for s in atlas:
        if s['kind']=='point' and x==s['x']:return s['threshold'],s['closed']
        if s['kind']=='open_slab' and x>s['left'] and (s['right'] is None or x<s['right']):
            return (None if s['line'] is None else s['line'][0]*x+s['line'][1]),s['closed']
    raise ValueError('outside atlas')
