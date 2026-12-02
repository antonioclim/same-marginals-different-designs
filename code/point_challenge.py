"""MILP proposal plus exact original-variable verification; strict margins are not rounded away."""

if not __debug__:
    raise SystemExit("Exact certification requires normal Python; -O and -OO are unsupported.")

import sys,time,json,signal,resource,random,traceback
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(Path(sys.argv[1])/'code'))
from benchmark_core import *
import numpy as np
from scipy.optimize import milp,Bounds,LinearConstraint

def projected_fixed(M,Q,r):
    m=len(Q);d=M['d'];K=len(M['worlds'][0]['h']);G=[]
    for i in range(K):
        g={}
        for wi,w in enumerate(M['worlds']):
            for j in range(K):
                if i==j:continue
                raw=fix_prefix(raw_branch(M,w,Q,i,j),r)
                z=project_last(raw,m+d,d)
                if not is_false(z):g.setdefault(z,(wi,j,z))
        G.append(tuple(g.values()))
    return G

def make_witness(M,Q,r,tup):
    y=sample([row for _,_,z in tup for row in z],len(Q))
    if y is None:return None
    states=[]
    for i,(wi,j,z) in enumerate(tup):
        u=sample(fix_prefix(raw_branch(M,M['worlds'][wi],Q,i,j),r+y),M['d'])
        if u is None:raise AssertionError('original witness reconstruction failed')
        states.append((wi,j,u))
    W={'y':y,'states':states};assert verify_witness(M,Q,r,W);return W

def direct_point(M,Q,r,G):
    count=0
    for tup in product(*G):
        count+=1;w=make_witness(M,Q,r,tup)
        if w is not None:return w,count
    return None,count

def observation_bounds(M,Q,r):
    # For frozen fixtures, check that first 2*d rows are a symmetric bounding box.
    lows=[];highs=[];d=M['d'];t=M['t']
    for w in M['worlds']:
        u=[]
        for j in range(d):
            a,z,s=w['rows'][2*j];A,Z,S=w['rows'][2*j+1]
            assert a[t:]==tuple(F(-int(i==j)) for i in range(d)) and A[t:]==tuple(F(int(i==j)) for i in range(d)) and a[:t]==A[:t] and z==Z==0 and not s and not S
            u.append(-dot(a[:t],r))
        lo=[];hi=[]
        for p in Q:
            h=sum(abs(a)*v for a,v in zip(w['A'][p],u))+w['sigma'][p]+dot(w['W'][p],r)
            lo.append(w['f'][p]-h);hi.append(w['f'][p]+h)
        lows.append(lo);highs.append(hi)
    return tuple(min(x) for x in zip(*lows)),tuple(max(x) for x in zip(*highs))

def milp_propose(M,Q,r,G):
    if any(not g for g in G):return None,'empty_group',None
    m=len(Q);L,U=observation_bounds(M,Q,r);size=m+1+sum(map(len,G));c=np.zeros(size);c[m]=-1
    lb=np.array([*map(float,L),0]+[0]*(size-m-1));ub=np.array([*map(float,U),1]+[1]*(size-m-1));integrality=np.array([0]*(m+1)+[1]*(size-m-1));rows=[];lo=[];hi=[];idx=m+1;groups_idx=[]
    for g in G:
        choose=np.zeros(size);ids=[]
        for wi,j,rr in g:
            choose[idx]=1;ids.append(idx)
            for a,b,s in rr:
                bm=max(F(0),sum(v*(U[k] if v>=0 else L[k]) for k,v in enumerate(a))+int(s)-b)
                # a*y + delta*strict <= b + BM*(1-z)
                v=np.zeros(size);v[:m]=list(map(float,a));v[m]=int(s);v[idx]=float(bm);rows.append(v);lo.append(-np.inf);hi.append(float(b+bm))
            idx+=1
        rows.append(choose);lo.append(1);hi.append(1);groups_idx.append(ids)
    result=milp(c,integrality=integrality,bounds=Bounds(lb,ub),constraints=LinearConstraint(np.array(rows),lo,hi),options={'time_limit':0.55,'mip_rel_gap':0.0})
    st=f'status_{result.status}';delta=None
    if result.x is not None:
        delta=float(result.x[m]);tup=[]
        for g,ids in zip(G,groups_idx):
            selected=[j for j,z in enumerate(ids) if result.x[z]>.5]
            if len(selected)!=1:return None,st+'_bad_binary',delta
            tup.append(g[selected[0]])
        # Even if numerical margin is zero, reconstruct exactly; no acceptance from float.
        w=make_witness(M,Q,r,tup)
        if w is not None:return w,st,delta
    return None,st,delta

class Deadline(Exception):pass
def alarm(*a):raise Deadline()
def main(out,lo,hi):
    C=json.loads((ROOT/'results/cases.json').read_text());jobs=[]
    for i,c in enumerate(C):
        t=c['M']['t'];pts=[(F(0),)*t,(F(1,8),)*t,(F(1),)*t]
        for j,p in enumerate(pts):
            for method in ('point_DNF','MILP_verified'):jobs.append((i,j,p,method))
    random.Random(81871).shuffle(jobs)
    out.mkdir(parents=True,exist_ok=True)
    with (out/f'points_{lo:03d}_{hi:03d}.jsonl').open('w') as stream:
        for i,j,r,method in jobs[lo:hi]:
            z=time.perf_counter();status='UNRESOLVED';W=None;count=None;proposal=None;delta=None;error=None;prep=search=check=None;fallback=False
            signal.signal(signal.SIGALRM,alarm);signal.setitimer(signal.ITIMER_REAL,1.5)
            try:
                c=load_case(C[i]);M,Q=c['M'],c['Q'];validate(M);G=projected_fixed(M,Q,r);prep=time.perf_counter()-z;start=time.perf_counter()
                if method=='MILP_verified':
                    W,proposal,delta=milp_propose(M,Q,r,G)
                    if W is None:fallback=True;W,count=direct_point(M,Q,r,G)
                else:W,count=direct_point(M,Q,r,G)
                search=time.perf_counter()-start;start=time.perf_counter()
                if W is None:assert ref(M,Q,r)[0] is False;status='YES'
                else:assert verify_witness(M,Q,r,W);status='NO'
                check=time.perf_counter()-start
            except Deadline:status='UNRESOLVED'
            except BaseException:status='ERROR';error=traceback.format_exc()
            finally:signal.setitimer(signal.ITIMER_REAL,0)
            rec=dict(case=C[i]['name'],point=j,r=r,method=method,status=status,witness=W if status=='NO' else None,tuples=count,proposal=proposal,numerical_margin=delta,fallback=fallback,prep_s=prep,search_s=search,verify_s=check,wall_s=time.perf_counter()-z,peak_rss_process_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,error=error)
            stream.write(json.dumps(clean(rec),allow_nan=False)+'\n');stream.flush()
            print(C[i]['name'],j,method,status,proposal,flush=True)
if __name__=='__main__':main(Path(sys.argv[2]),int(sys.argv[3]),int(sys.argv[4]))
