"""MILP-proposed weighted hitting-set master; exact DP certificates, coupled witness cuts.
For full catalogue, each cut uses the conditional per-probe intervals of fixed original latent witnesses.
"""

if not __debug__:
    raise SystemExit("Exact certification requires normal Python; -O and -OO are unsupported.")

from fractions import Fraction as F
from functools import lru_cache
from model import cut_from_witness,verify_witness,validate
from basis import witness

def exact_master(cost,cuts):
    masks=[sum(1<<j for j in c) for c in cuts]
    if any(not x for x in masks):return None,{}
    reach=[sum(1<<i for i,c in enumerate(masks) if (c>>j)&1) for j in range(len(cost))];cert={}
    @lru_cache(None)
    def go(S):
        if not S:cert[S]=(0,());return 0,()
        C=min((masks[i] for i in range(len(cuts)) if (S>>i)&1),key=lambda c:(c.bit_count(),c))
        opts=[]
        for j in range(len(cost)):
            if (C>>j)&1:
                c,q=go(S&~reach[j]);opts.append((c+cost[j],tuple(sorted((j,)+q))))
        best=min(opts);cert[S]=best;return best
    return go((1<<len(cuts))-1),cert

def verify_master(cost,cuts,ans,cert):
    if any(not c for c in cuts):return ans is None and not cert
    root=(1<<len(cuts))-1
    if root not in cert or cert[root]!=ans or cert.get(0)!=(0,()):return False
    # independent recurrence: for each state test each uncovered cut as a possible split.
    # The producer's deterministic split is not trusted: a split is admissible if all children exist
    # and their lower-bound minimum equals the claimed cost. Induction on remaining cuts validates it.
    for S,(value,q) in sorted(cert.items()):
        if S<0 or S>root or len(set(q))!=len(q) or any(j<0 or j>=len(cost) for j in q):return False
        if sum(cost[j] for j in q)!=value:return False
        active=[i for i in range(len(cuts)) if (S>>i)&1]
        if any(not set(q)&set(cuts[i]) for i in active):return False
        if not active:continue
        proven=False
        for i in active:
            vals=[]
            for j in cuts[i]:
                child=S
                for l in active:
                    if j in cuts[l]:child &= ~(1<<l)
                if child not in cert:break
                vals.append(cost[j]+cert[child][0])
            else:
                if vals and min(vals)==value:proven=True;break
        if not proven:return False
    return True

def milp_proposal(cost,cuts):
    if any(not c for c in cuts):return None,'empty_cut'
    if not cuts:return (0,()),'trivial'
    import numpy as np
    from scipy.optimize import milp,Bounds,LinearConstraint
    a=np.zeros((len(cuts),len(cost)))
    for i,c in enumerate(cuts):a[i,list(c)]=1
    r=milp(np.array(cost,dtype=float),integrality=np.ones(len(cost)),bounds=Bounds(0,1),constraints=LinearConstraint(a,1,np.inf),options={'time_limit':2.0})
    if r.x is None:return None,f'status_{r.status}'
    q=tuple(i for i,x in enumerate(r.x) if x>.5)
    if any(abs(x-int(x>.5))>1e-6 for x in r.x) or any(not set(c)&set(q) for c in cuts):return None,'invalid_proposal'
    return (sum(cost[i] for i in q),q),f'status_{r.status}'

def design(M,r):
    validate(M);cuts=[];trace=[]
    while True:
        exact,cert=exact_master(M['cost'],cuts);assert verify_master(M['cost'],cuts,exact,cert)
        milp,st=milp_proposal(M['cost'],cuts)
        # Never use an unverified objective as an optimum; MILP may break exact ties differently.
        choice=milp if milp is not None and exact is not None and milp[0]==exact[0] else exact
        rec={'cuts':list(cuts),'master_exact':exact,'master_certificate':cert,'milp':milp,'milp_status':st,'chosen':choice}
        trace.append(rec)
        if choice is None:return None,trace
        c,Q=choice;w=witness(M,Q,r)
        rec['witness']=w
        if w is None:return choice,trace
        assert verify_witness(M,Q,r,w)
        cut=cut_from_witness(M,r,w);assert not set(cut)&set(Q) and cut not in cuts
        cuts.append(cut);rec['new_cut']=cut
