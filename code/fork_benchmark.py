import sys,os,time,json,random,signal,traceback
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(Path(sys.argv[1])/'code'))
from ray_task import run
out=Path(sys.argv[2]);out.mkdir(parents=True,exist_ok=True)
cases=json.loads((ROOT/'results/cases.json').read_text());jobs=[]
for rep in range(2):
    for i,c in enumerate(cases):
        for method in ['IBC','strict_FM','projected_DNF']+(['specialised_sweep'] if c['special'] else []):jobs.append((rep,i,method))
random.Random(74321).shuffle(jobs)
lo=int(sys.argv[3]) if len(sys.argv)>3 else 0;hi=int(sys.argv[4]) if len(sys.argv)>4 else len(jobs)
class Deadline(Exception):pass
def alarm(*a):raise Deadline()
with (out/f'rays_{lo:03d}_{hi:03d}.jsonl').open('w') as f:
    for n,(rep,i,method) in enumerate(jobs[lo:hi],lo+1):
        st=time.perf_counter();tmp=out/f'_worker_{os.getpid()}.jsonl';err=out/f'_worker_{os.getpid()}.err'
        sys.stdout.flush();sys.stderr.flush();pid=os.fork()
        if pid==0:
            with tmp.open('w') as a,err.open('w') as b:
                sys.stdout=a;sys.stderr=b;signal.signal(signal.SIGALRM,alarm);signal.setitimer(signal.ITIMER_REAL,3.0)
                code=0
                try:run(cases[i],method)
                except Deadline:code=2
                except BaseException:traceback.print_exc();code=1
                finally:signal.setitimer(signal.ITIMER_REAL,0);a.flush();b.flush()
            os._exit(code)
        _,w=os.waitpid(pid,0);rc=os.waitstatus_to_exitcode(w);wall=time.perf_counter()-st
        records=[]
        for ln in tmp.read_text().splitlines():
            try:records.append(json.loads(ln))
            except json.JSONDecodeError:pass
        result=dict(rep=rep,case=cases[i]['name'],case_index=i,method=method,status={0:'complete',2:'timeout'}.get(rc,'error'),wall_s=wall,stderr=err.read_text(),records=records)
        tmp.unlink();err.unlink();f.write(json.dumps(result,allow_nan=False)+'\n');f.flush()
        print(n,len(jobs),cases[i]['name'],method,result['status'],sum(x.get('kind')=='query' for x in records),flush=True)
