"""Deterministic post-run evidence audit. Timing records are not reproduced here."""

if not __debug__:
    raise SystemExit("Exact certification requires normal Python; -O and -OO are unsupported.")

import sys,hashlib,json,time,signal,collections,glob
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(Path(sys.argv[1])/'code'))
from benchmark_core import *
def records(pattern):return [json.loads(l) for f in sorted(ROOT.glob(pattern)) for l in f.read_text().splitlines() if l.strip()]
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def main(out):
    out.mkdir(parents=True,exist_ok=True);C=json.loads((ROOT/'results/cases.json').read_text());assert clean(cases())==C
    R=records('results/rays_fork/rays_*.jsonl');assert len(R)==104 and len({(z['rep'],z['case'],z['method']) for z in R})==104
    answers={};counts=collections.Counter();n=0
    for z in R:
        assert z['status'] in ('complete','timeout') and not z['stderr'],z['stderr']
        c=0
        for q in z['records']:
            if q['kind']!='query':continue
            c+=1;assert q['i']==c;key=(z['case'],c);a=(None if q['answer'][0] is None else F(q['answer'][0]),q['answer'][1]);assert answers.get(key,a)==a;answers[key]=a;n+=1
        assert (c==100)==(z['status']=='complete');counts[z['method']]+=c
    P=records('results/points/points_*.jsonl');assert len(P)==84 and len({(z['case'],z['point'],z['method']) for z in P})==84
    N=0;Y=0;U=0;A=[];p_by={};forms=out/'formulas';forms.mkdir(exist_ok=True)
    for raw in C:
        c=load_case(raw);M,Q=c['M'],c['Q'];validate(M);case=c['name'];nq=0;D=None
        # All except the most expensive 2D coupled instance had a completed DNF workload.
        if case!='poly_coupled_2':
            D,nT=dnf(M,Q);D2,_=dnf(M,Q,True);assert D==D2;dump(forms/(case+'.json'),dict(kind='DNF',formula=D,tuples=nT));
            for i,(b,v) in enumerate(c['queries'],1):
                ans=dnf_query(D,b,v);assert event_verify(D,b,v,ans,'dnf');assert answers.get((case,i),ans)==ans;assert (case,i) in answers;nq+=1
        else:
            for i,(b,v) in enumerate(c['queries'],1):
                if (case,i) in answers:assert direct_alt(M,Q,b,v)==answers[case,i];nq+=1
        for z in P:
            if z['case']!=case:continue
            r=tuple(map(F,z['r']));status=z['status'];assert status!='ERROR',z
            if status=='NO':
                W=z['witness'];W=dict(y=tuple(map(F,W['y'])),states=[(wi,j,tuple(map(F,u))) for wi,j,u in W['states']]);assert verify_witness(M,Q,r,W);N+=1
            if status=='YES':
                if D is not None:assert dnf_query(D,r,(F(0),)*M['t'])[0] is None
                else:assert ref(M,Q,r)[0] is False
                Y+=1
            if status=='UNRESOLVED':U+=1;continue
            key=case,z['point'];assert p_by.get(key,status)==status;p_by[key]=status
        A.append(dict(case=case,verified_ray_queries=nq,compiled_DNF=D is not None));print(case,nq,flush=True)
    # Scaling reference: independently use minimal span over all labels; no IBC/DNF code.
    rawS=json.loads((ROOT/'results/scaling/cases.json').read_text());C2={c['name']:load_case(c) for c in rawS};S=records('results/scaling/scale_*.jsonl');assert len(S)==30;ns=0
    for z in S:
        assert z['status'] in ('complete','timeout') and not z['stderr'];c=C2[z['case']];K=len(c['M']['worlds'][0]['h']);pts=sorted((w['f'][0],w['h'].index(0)) for w in c['M']['worlds']);span=min((pts[j][0]-pts[i][0])/2 for i in range(len(pts)) for j in range(i,len(pts)) if len({k for _,k in pts[i:j+1]})==K)
        for q in z['records']:
            if q['kind']!='query':continue
            b,v=c['queries'][q['i']-1];x=b[0]+b[1]/4;a=v[0]+v[1]/4;ans=(F(0),True) if x>=span else ((span-x)/a,True) if a else (None,False);assert list(clean(ans))==q['answer'];ns+=1
    # Verify all representation proofs, not just stored counts.
    reps=json.loads((ROOT/'results/representation_gap.json').read_text());nr=0
    from verify_formula import parse_terms
    for z in reps:
        M=frac_model(z['model']);T=parse_terms(z['formula']);assert verify(M,(0,),T);nr+=1
    # Atlas results: all completed query answers against saved reference DNF, plus poly1 partial queries.
    atlas=json.loads((ROOT/'results/atlas_challenge.json').read_text());na=0
    for z in atlas['results']:
        assert z['status'] in ('complete','timeout') and not z['error'];raw=next(c for c in C if c['name']==z['case']);M=frac_model(raw['M']);Q=tuple(raw['Q']);D,_=dnf(M,Q)
        for x,a in zip(atlas['xs'],z['answers']):assert clean(dnf_query(D,(F(x),F(0)),(F(0),F(1))))==a;na+=1
    dump(out/'audit_receipt.json',dict(primary_records=n,unique_primary_queries=len(answers),by_case=A,point_NO_verified=N,point_YES_verified=Y,point_unresolved=U,scaling_records=ns,representation_formulas=nr,atlas_answers=na,all_agree=True));print('PASS',n,len(answers),N,Y,U,ns,nr,na,flush=True)
if __name__=='__main__':main(Path(sys.argv[2]))
