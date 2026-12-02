
if not __debug__:
    raise SystemExit("Exact certification requires normal Python; -O and -OO are unsupported.")

import sys,json,collections,statistics,csv,hashlib,platform
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
from fractions import Fraction as F
def read(p):return json.loads(Path(p).read_text())
def records(pattern):return [json.loads(l) for f in sorted(ROOT.glob(pattern)) for l in f.read_text().splitlines() if l.strip()]
def median(x):return statistics.median(x) if x else None
def main():
    R=records('results/rays_fork/rays_*.jsonl');assert len(R)==104
    Q={};A={};M=collections.Counter();by=[];methods=sorted({z['method'] for z in R})
    for z in R:
        k=(z['case'],z['rep'],z['method']);Q[k]={q['i']:q for q in z['records'] if q['kind']=='query'};M[z['method']]+=len(Q[k]);
        for i,q in Q[k].items():
            v=(z['case'],i);assert A.get(v,q['answer'])==q['answer'];A[v]=q['answer']
        for i in (1,10,100):
            q=Q[k].get(i);by.append(dict(case=z['case'],rep=z['rep'],method=z['method'],queries=i,status='complete' if q else 'UNRESOLVED',elapsed_s=q['elapsed_s'] if q else None,prepare_s=q['prepare_s'] if q else None,verify_prepare_s=q['verify_prepare_s'] if q else None,query_s=q['query_s'] if q else None,verify_query_s=q['verify_query_s'] if q else None,peak_rss_kib=q['peak_rss_kib'] if q else None,representation_bytes=q['representation_bytes'] if q else None))
    with (ROOT/'results/ray_workload_metrics.csv').open('w',newline='') as f:w=csv.DictWriter(f,fieldnames=by[0].keys());w.writeheader();w.writerows(by)
    S={'run_count':len(R),'verified_records':sum(M.values()),'unique_queries':len(A),'total_unique_queries':1400,'radius_kinds':dict(collections.Counter(('infinite' if a[0] is None else 'zero' if a[0]=='0' else 'positive')+('_closed' if a[1] else '_open') for a in A.values())), 'workloads':{},'paired':{},'method_answers':dict(M),'max_parent_wall_s':max(z['wall_s'] for z in R)}
    for m in methods:
        S['workloads'][m]={}
        for n in (1,10,100):
            z=[a for a in by if a['method']==m and a['queries']==n];c=[a for a in z if a['status']=='complete'];S['workloads'][m][n]=dict(total=len(z),complete=len(c),median_elapsed_s=median([a['elapsed_s'] for a in c]),median_rss_kib=median([a['peak_rss_kib'] for a in c]),median_representation_bytes=median([a['representation_bytes'] for a in c if a['representation_bytes'] is not None]))
    for m in ('strict_FM','projected_DNF','specialised_sweep'):
        S['paired'][m]={}
        for n in (1,10,100):
            pairs=[]
            for k,c in Q.items():
                if k[2]!='IBC' or n not in c:continue
                b=Q.get((k[0],k[1],m),{}).get(n)
                if b:pairs.append((k[0],k[1],c[n]['elapsed_s'],b['elapsed_s']))
            S['paired'][m][n]=dict(n=len(pairs),IBC_faster=sum(x[2]<x[3] for x in pairs),median_comparator_over_IBC=median([x[3]/x[2] for x in pairs]),pairs=pairs)
        switches=[]
        for k,c in Q.items():
            if k[2]!='IBC' or 100 not in c:continue
            b=Q.get((k[0],k[1],m),{})
            if 100 in b and c[1]['elapsed_s']>b[1]['elapsed_s'] and c[100]['elapsed_s']<b[100]['elapsed_s']:switches.append((k[0],k[1]))
        S['paired'][m]['switch_slow1_fast100']=switches
    P=records('results/points/points_*.jsonl');S['points']={m:dict(status=dict(collections.Counter(z['status'] for z in P if z['method']==m)),median_resolved_s=median([z['wall_s'] for z in P if z['method']==m and z['status'] in ('YES','NO')])) for m in ('point_DNF','MILP_verified')};S['points']['milp_proposal_counts']=dict(collections.Counter(z['proposal'] for z in P if z['method']=='MILP_verified'))
    sc=records('results/scaling/scale_*.jsonl');S['scaling']={}
    for m in sorted(set(z['method'] for z in sc)):
        a=[z for z in sc if z['method']==m];S['scaling'][m]=dict(runs=len(a),complete_100=sum(z['status']=='complete' for z in a),verified_queries=sum(sum(q['kind']=='query' for q in z['records']) for z in a))
    rep=read(ROOT/'results/representation_gap.json');S['representation']=[{k:v for k,v in z.items() if k not in ('model','formula','stats')} for z in rep]
    OR=[];master=[];subsets=0;raychecks=0
    spec=read(ROOT/'docs/OR_DESIGN_SPEC.json')
    for i,v in enumerate(spec['variants']):
        r=read(ROOT/f'results/or/or_{i}.json');a=r['joint'];b=r['product'];subsets+=len(a['catalogue'])+len(b['catalogue']);raychecks+=len(a['radii'])+len(b['radii']);master.extend(a['trace']+b['trace']);OR.append(dict(id=v['id'],joint_optimal=a['optimal'],product_optimal=b['optimal'],joint_best=a['best'],product_best=b['best'],true_radius_of_product_choice=r['true_radius_of_product_choice']))
    S['OR']=dict(models=OR,subsets=subsets,raychecks=raychecks,master_calls=len(master),milp_status=dict(collections.Counter(z['solver_status'] for z in master)),total_DP_and_verify_s=sum(z['dp_s']+z['verify_s'] for z in master),total_MILP_proposal_s=sum(z['milp_s'] for z in master))
    S['OR_budget_extension']=read(ROOT/'results/or_budget_extension.json');
    atlas=read(ROOT/'results/atlas_challenge.json')['results'];S['atlas']=[{k:v for k,v in z.items() if k!='answers'} for z in atlas]
    (ROOT/'results/summary.json').write_text(json.dumps(S,indent=2,allow_nan=False)+'\n');print(json.dumps({'workloads':S['workloads'],'paired':{m:{n:{k:v for k,v in x.items() if k!='pairs'} if isinstance(x,dict) else x for n,x in z.items()} for m,z in S['paired'].items()},'radius_kinds':S['radius_kinds'],'points':S['points'],'scaling':S['scaling'],'representation':S['representation'],'OR':{k:v for k,v in S['OR'].items() if k!='models'}},indent=2))
if __name__=='__main__':main()
