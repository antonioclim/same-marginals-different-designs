
if not __debug__:
    raise SystemExit("Exact certification requires normal Python; -O and -OO are unsupported.")

import sys,time,json,signal,resource,traceback,random,os
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(Path(sys.argv[1])/'code'))
from benchmark_core import *
from basis import planes,solve as solve_basis,compile_formula,transform
from ray_task import run as ray_run

def scale_cases():
    rng=Random(9173);out=[]
    for K in (4,6,8,10,12):
        ws=[]
        for k in range(K):
            for b in (0,1):
                f=F(k,2)+b*(K+2)+F((k*3+b)%7,31)
                extra=[row((-1,0,1,1),0),row((-1,0,-1,-1),0)]
                ws.append(box_world(2,2,[f],[[1,1]],[0],[[0,F(1,4)]],[int(i!=k) for i in range(K)],[[0,0]]*K,extra=extra))
        M=build(2,2,0,[1],ws);Q=(0,);qs=[((F(0),F(0)),(F(1),F(1))),((F(0),F(0)),(F(0),F(0)))];qs.extend((tuple(F(rng.randrange(5),4) for _ in range(2)),tuple(F(rng.randrange(5),4) for _ in range(2))) for _ in range(98))
        out.append(dict(name=f'coupled_many_labels_{K}',M=M,Q=Q,special=None,queries=qs))
    return out

# Analytic projection comparator independent of IBC / DNF: u1+u2 ranges exactly
# over [-r1,r1] since u2=0 is admissible and |u1+u2|<=r1. Utilities constant.
# Thus the entire family is equivalent to independent closed intervals with
# halfwidth r1+r2/4. This efficient comparator must not be hidden.
def sweep_run(raw):
    start=time.perf_counter();c=load_case(raw);M,Q=c['M'],c['Q'];validate(M);f=[w['f'] for w in M['worlds']];h=[w['h'] for w in M['worlds']];K=len(h[0]);anss=[];s=0;ck=0
    print(json.dumps({'kind':'prepare','elapsed_s':time.perf_counter()-start,'prepare_s':time.perf_counter()-start}),flush=True)
    for n,(b,v) in enumerate(c['queries'],1):
        z=time.perf_counter();sigma=b[0]+b[1]/4;a=v[0]+v[1]/4;ans=normrad(independent(f,h,Q,[sigma],[a],F(0),[[0]*K for _ in range(K)]));s+=time.perf_counter()-z;z=time.perf_counter()
        # Independent endpoint proof: minimum common halfwidth for interval colours
        # equals half the min span of a window containing every label.
        points=sorted((f0[0],h0.index(0)) for f0,h0 in zip(f,h));need=min((points[j][0]-points[i][0])/2 for i in range(len(points)) for j in range(i,len(points)) if len({k for _,k in points[i:j+1]})==K)
        truth=(F(0),True) if sigma>=need else ((need-sigma)/a,True) if a>0 else (None,False);assert ans==truth
        ck+=time.perf_counter()-z;anss.append(ans)
        print(json.dumps(clean(dict(kind='query',i=n,answer=ans,elapsed_s=time.perf_counter()-start,query_s=s,verify_query_s=ck,peak_rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)),allow_nan=False),flush=True)

class Deadline(Exception):pass
def alarm(*a):raise Deadline()
def run_scaling(out,lo,hi):
    C=clean(scale_cases());out.mkdir(parents=True,exist_ok=True);dump(out/'cases.json',C);jobs=[(rep,i,m) for rep in range(2) for i in range(5) for m in ['IBC','projected_DNF','scalar_projection_sweep']];random.Random(61783).shuffle(jobs)
    with (out/f'scale_{lo:03d}_{hi:03d}.jsonl').open('w') as f:
        for rep,i,m in jobs[lo:hi]:
            st=time.perf_counter();tmp=out/'_tmp.jsonl';err=out/'_tmp.err';sys.stdout.flush();sys.stderr.flush();pid=os.fork()
            if pid==0:
                with tmp.open('w') as a,err.open('w') as e:
                    sys.stdout=a;sys.stderr=e;signal.signal(signal.SIGALRM,alarm);signal.setitimer(signal.ITIMER_REAL,3.0);rc=0
                    try:sweep_run(C[i]) if m=='scalar_projection_sweep' else ray_run(C[i],m)
                    except Deadline:rc=2
                    except BaseException:traceback.print_exc();rc=1
                    finally:signal.setitimer(signal.ITIMER_REAL,0);a.flush();e.flush()
                os._exit(rc)
            _,w=os.waitpid(pid,0);rc=os.waitstatus_to_exitcode(w);R=[json.loads(l) for l in tmp.read_text().splitlines()];rec=dict(rep=rep,case=C[i]['name'],case_index=i,method=m,status={0:'complete',2:'timeout'}.get(rc,'error'),wall_s=time.perf_counter()-st,stderr=err.read_text(),records=R);tmp.unlink();err.unlink();f.write(json.dumps(rec)+'\n');f.flush();print(C[i]['name'],m,rec['status'],sum(x.get('kind')=='query' for x in R),flush=True)

def ablation_formula(G,t,m,mode):
    P=planes(G,t,m);out=[];seen=set();nb=0;vis=0;start=time.perf_counter()
    for ids,B in bases(G,t,m):
        nb+=1
        if mode!='no_basis_dedup' and B in seen:continue
        seen.add(B);vis+=1;term=[]
        for group in G:
            branches=[transform(z,B,t) for _,_,z in group];branches=[s for s in branches if not is_false(s)]
            if not branches:break
            u=simplify_union(branches) if mode!='no_subsumption' else tuple(sorted(set(branches)))
            if () not in u:term.append(u)
        else:out.append(tuple(sorted(set(term))))
    return tuple(sorted(set(out))),dict(nonsingular=nb,visited=vis,distinct_bases=len(seen),terms=len(set(out)),raw_terms=len(out),seconds=time.perf_counter()-start)

def ablations(out):
    C=[load_case(c) for c in json.loads((ROOT/'results/cases.json').read_text())];R=[]
    # First four compact cases with nontrivial measurements and at least three alternatives.
    for c in [c for c in C if len(c['Q']) and len(c['M']['worlds'][0]['h'])>=3][:4]:
        M,Q=c['M'],c['Q'];G=groups(M,Q);t,m=M['t'],len(Q);T,st=compile_formula(G,t,m);assert verify(M,Q,T)
        for mode in ('full','no_basis_dedup','no_subsumption'):
            A,stats=ablation_formula(G,t,m,mode);assert all(ray(A,b,v)==ray(T,b,v) for b,v in c['queries'][:10]);stats.update(case=c['name'],mode=mode,bytes=bytesof(A),point_checks=10);R.append(stats)
        D,n=dnf(M,Q);assert all(dnf_query(D,b,v)==ray(T,b,v) for b,v in c['queries'][:10]);R[-1]['DNF_terms']=len(D);R[-1]['DNF_tuples']=n;R[-1]['DNF_bytes']=bytesof(D)
    dump(out,R);print('ablations',len(R),flush=True)
if __name__=='__main__':
    if sys.argv[2]=='ablation':ablations(Path(sys.argv[3]))
    else:run_scaling(Path(sys.argv[3]),int(sys.argv[4]),int(sys.argv[5]))
