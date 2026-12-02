"""Per-worker benchmark, called from a fresh fork."""

if not __debug__:
    raise SystemExit("Exact certification requires normal Python; -O and -OO are unsupported.")

import time,sys,resource,json
from pathlib import Path
from benchmark_core import *
def run(raw,method):
    C=load_case(raw);start=time.perf_counter()
    M,Q=C['M'],C['Q'];validate(M)
    def emit(**x):print(json.dumps(clean(x),allow_nan=False),flush=True)
    a=time.perf_counter();proof=None;prep=0;verify_prep=0;meta={}
    if method=='IBC':
        T,meta=compile_formula(groups(M,Q),M['t'],len(Q));prep=time.perf_counter()-a
        z=time.perf_counter();assert verify(M,Q,T);verify_prep=time.perf_counter()-z;proof=T
    elif method=='projected_DNF':
        D,n=dnf(M,Q);prep=time.perf_counter()-a;z=time.perf_counter();D2,n2=dnf(M,Q,True);assert D==D2;verify_prep=time.perf_counter()-z;meta={'tuples':n,'terms':len(D)};proof=D
    elif method=='specialised_sweep':
        cache=special_prepare(M,Q,C['special']);prep=time.perf_counter()-a;z=time.perf_counter();D,n=dnf(M,Q);D2,_=dnf(M,Q,True);assert D==D2;verify_prep=time.perf_counter()-z;proof=D;meta={'verification_tuples':n,'verification_terms':len(D)}
    elif method=='strict_FM':pass
    else:raise ValueError(method)
    size=bytesof(proof) if proof is not None else None
    emit(kind='prepare',elapsed_s=time.perf_counter()-start,prepare_s=prep,verify_prepare_s=verify_prep,representation_bytes=size,meta=meta)
    solve_s=verify_s=0;answers=[]
    for i,(b,v) in enumerate(C['queries'],1):
        z=time.perf_counter()
        if method=='IBC':ans=ray(T,b,v)
        elif method=='projected_DNF':ans=dnf_query(D,b,v)
        elif method=='specialised_sweep':ans=special_query(M,Q,C['special'],cache,b,v)
        else:ans,count=ref(M,Q,b,v)
        solve_s+=time.perf_counter()-z;z=time.perf_counter()
        if method=='IBC':assert event_verify(T,b,v,ans,'ibc'),(i,b,v,ans)
        elif method=='projected_DNF':assert event_verify(D,b,v,ans,'dnf'),(i,b,v,ans)
        elif method=='specialised_sweep':assert event_verify(D,b,v,ans,'dnf'),(i,b,v,ans)
        else:assert direct_alt(M,Q,b,v)==ans,(i,b,v,ans)
        verify_s+=time.perf_counter()-z;answers.append(ans)
        # save each verified result in stdout for censored runs; checkpoint serialisation included.
        emit(kind='query',i=i,answer=ans,elapsed_s=time.perf_counter()-start,prepare_s=prep,verify_prepare_s=verify_prep,query_s=solve_s,verify_query_s=verify_s,peak_rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,representation_bytes=size,answer_bytes=bytesof(answers))
