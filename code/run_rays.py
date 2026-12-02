"""Run frozen sequential fresh-process benchmark. Timeout output is never a certificate."""
import sys,os,time,json,subprocess,random,platform,hashlib
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]; parent=Path(sys.argv[1]).resolve(); out=Path(sys.argv[2]);out.mkdir(parents=True,exist_ok=True)
casepath=ROOT/'results/cases.json';cases=json.loads(casepath.read_text());jobs=[]
for rep in range(2):
    for i,c in enumerate(cases):
        for method in ['IBC','strict_FM','projected_DNF']+(['specialised_sweep'] if c['special'] else []):jobs.append((rep,i,method))
random.Random(74321).shuffle(jobs)
lo=int(sys.argv[3]) if len(sys.argv)>3 else 0; hi=int(sys.argv[4]) if len(sys.argv)>4 else len(jobs); jobs=jobs[lo:hi]
env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',MKL_NUM_THREADS='1',PYTHONDONTWRITEBYTECODE='1')
# CPU pin to one allowed CPU on Linux; avoid comparing parallel workloads.
if hasattr(os,'sched_getaffinity'):os.sched_setaffinity(0,{min(os.sched_getaffinity(0))})
with (out/f'rays_{lo:03d}_{hi:03d}.jsonl').open('w') as f:
    for n,(rep,i,method) in enumerate(jobs,1):
        st=time.perf_counter();status='complete';err='';stdout=''
        try:
            r=subprocess.run([sys.executable,'-B',str(ROOT/'code/ray_worker.py'),str(parent),str(casepath),str(i),method],capture_output=True,text=True,env=env,timeout=3.0)
            stdout=r.stdout;err=r.stderr;status='complete' if r.returncode==0 else 'error'
        except subprocess.TimeoutExpired as e:
            status='timeout';stdout=(e.stdout or b'').decode() if isinstance(e.stdout,bytes) else (e.stdout or '');err=(e.stderr or b'').decode() if isinstance(e.stderr,bytes) else (e.stderr or '')
        records=[]
        for ln in stdout.splitlines():
            try:records.append(json.loads(ln))
            except json.JSONDecodeError:pass # possible partial line on kill
        result=dict(rep=rep,case=cases[i]['name'],case_index=i,method=method,status=status,wall_s=time.perf_counter()-st,stderr=err,records=records)
        f.write(json.dumps(result,allow_nan=False)+'\n');f.flush()
        print(n,len(jobs),cases[i]['name'],method,status,sum(x.get('kind')=='query' for x in records),flush=True)
print('done',len(jobs),flush=True)
