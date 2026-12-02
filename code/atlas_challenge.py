
if not __debug__:
    raise SystemExit("Exact certification requires normal Python; -O and -OO are unsupported.")

import sys,time,json,signal,traceback,random,resource
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(Path(sys.argv[1])/'code'))
from benchmark_core import *
from basis import atlas2,atlas_query
class Deadline(Exception):pass
def alarm(*a):raise Deadline()
def verify_atlas(T,A):
    # reconstruct all possible vertical events from the exact formula independently
    lines={(F(0),F(0))};events={F(0)}
    for term in T:
        for g in term:
            for br in g:
                for (a,b),c,s in br:
                    if b:lines.add((-a/b,c/b))
                    elif a and c/a>=0:events.add(c/a)
    for (a,b),(c,d) in combinations(sorted(lines),2):
        if a!=c and (d-b)/(a-c)>=0:events.add((d-b)/(a-c))
    E=sorted(events);assert len(A)==2*len(E)
    checks=0
    for i,x in enumerate(E):
        p,z=A[2*i:2*i+2];right=E[i+1] if i+1<len(E) else None
        assert p['kind']=='point' and p['x']==x and z['kind']=='open_slab' and z['left']==x and z['right']==right
        assert event_verify(T,(x,F(0)),(F(0),F(1)),(p['threshold'],p['closed']));checks+=1
        xx=[(2*x+right)/3,(x+2*right)/3] if right is not None else [x+1,x+2]
        if z['line'] is not None:assert z['line'] in lines
        for y in xx:
            a=None if z['line'] is None else z['line'][0]*y+z['line'][1]
            assert event_verify(T,(y,F(0)),(F(0),F(1)),(a,z['closed']));checks+=1
    return checks

def main(out):
    spec=json.loads((ROOT/'docs/ATLAS_REUSE_PROTOCOL.json').read_text());C={c['name']:load_case(c) for c in json.loads((ROOT/'results/cases.json').read_text())};rng=Random(spec['seed']);xs=[F(0),F(1),F(1,2)]+[F(rng.randrange(200),64) for _ in range(97)];R=[]
    for name in spec['cases']:
        for mode in spec['methods']:
            c=C[name];M,Q=c['M'],c['Q'];st=time.perf_counter();status='complete';p=vc=a=va=None;n=0;ans=[];qtime=0;vtime=0;reprbytes=None;error=None;checks=0;checkpoints={}
            signal.signal(signal.SIGALRM,alarm);signal.setitimer(signal.ITIMER_REAL,3)
            try:
                validate(M);T,_=compile_formula(groups(M,Q),2,len(Q));p=time.perf_counter()-st;z=time.perf_counter();assert verify(M,Q,T);vc=time.perf_counter()-z
                if mode=='explicit_atlas':
                    z=time.perf_counter();A=atlas2(T);a=time.perf_counter()-z;z=time.perf_counter();checks=verify_atlas(T,A);va=time.perf_counter()-z;reprbytes=bytesof(A)
                else:reprbytes=bytesof(T)
                for x in xs:
                    z=time.perf_counter();r=atlas_query(A,x) if mode=='explicit_atlas' else ray(T,(x,F(0)),(F(0),F(1)));qtime+=time.perf_counter()-z;z=time.perf_counter();assert event_verify(T,(x,F(0)),(F(0),F(1)),r);vtime+=time.perf_counter()-z;ans.append(r);n+=1
                    if n in (1,10,100):checkpoints[n]=time.perf_counter()-st
            except Deadline:status='timeout'
            except BaseException:status='error';error=traceback.format_exc()
            finally:signal.setitimer(signal.ITIMER_REAL,0)
            R.append(dict(case=name,method=mode,status=status,completed=n,answers=ans,formula_build_s=p,formula_verify_s=vc,atlas_build_s=a,atlas_verify_s=va,atlas_verification_points=checks,query_s=qtime,verify_query_s=vtime,checkpoints=checkpoints,representation_bytes=reprbytes,elapsed_s=time.perf_counter()-st,error=error));print(name,mode,status,n,flush=True)
    for i in range(0,len(R),2):assert all(a==b for a,b in zip(R[i]['answers'],R[i+1]['answers']))
    dump(out,dict(xs=xs,results=R))
if __name__=='__main__':main(Path(sys.argv[2]))
