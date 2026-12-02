"""Derive explicit plotting tables from exact parameters and recorded benchmark summary.
No experimental rerun or random sampling. Fraction strings are exact; Fig1 display
samples are floating-point coordinates matching the original plotting procedure.
"""
from pathlib import Path
from fractions import Fraction as F
import argparse, csv, json, shutil
import numpy as np
ROOT = Path(__file__).resolve().parents[1]

def read_params(path):
    with path.open(newline='',encoding='utf-8') as f:
        return {r['parameter']:F(r['value']) for r in csv.DictReader(f)}

def write(path, fields, rows):
    with path.open('w',newline='',encoding='utf-8') as f:
        w=csv.writer(f,lineterminator='\n'); w.writerow(fields); w.writerows(rows)

def prepare(summary, params_dir, out):
    out.mkdir(parents=True,exist_ok=True)
    for name in ('Fig1_parameters.csv','Fig2_parameters.csv'):
        if (params_dir/name).resolve()!=(out/name).resolve():
            shutil.copyfile(params_dir/name,out/name)
    d=json.loads(summary.read_text(encoding='utf-8'))
    p=read_params(params_dir/'Fig1_parameters.csv'); L=p['sensitivity_L']; s=p['nominal_shift']; t=p['regret_tolerance']/2; xmax=p['x_max']; ymax=p['t_max']; slope=p['ray_t_over_x']
    # These are the boundaries proved in Theorem 1. This script uses the documented
    # displayed family; arbitrary changes require rechecking the hypotheses.
    if not (L>=1 and 0<t<s and xmax>=s/L and ymax>=s and slope>=0 and p['samples']>=2 and p['samples'].denominator==1):
        raise ValueError('Fig1 parameters outside the supported display family')
    x=np.linspace(0,float(xmax),int(p['samples']))
    joint=np.maximum(float(t),float(s)-float(L)*x); prod=np.maximum(0,float(s)-float(L)*x)
    write(out/'Fig1_curves.csv',['x','joint_floor','product_floor','common_ray_t'],zip(x,joint,prod,x*float(slope)))
    write(out/'Fig1_boundaries.csv',['panel','segment','x1','t1','x2','t2','line_style'],[
        ('joint','diagonal',0,s,(s-t)/L,t,'-'),('joint','horizontal',(s-t)/L,t,xmax,t,'--'),
        ('product','diagonal',0,s,s/L,0,'-'),('product','horizontal',s/L,0,xmax,0,'-')])
    write(out/'Fig1_points.csv',['panel','x','t','boundary_included'],[('joint',(s-t)/L,t,'false')])
    p=read_params(params_dir/'Fig2_parameters.csv'); k=p['threshold']; h=p['witness_high']; mx=p['axis_max']
    if not (0<k<h<2*k and mx>=h):raise ValueError('Fig2 parameters do not give the proved midpoint witness')
    write(out/'Fig2_regions.csv',['region','xmin','xmax','ymin','ymax'],[('failure_right',k,mx,0,mx),('failure_top',0,k,k,mx),('sufficient',0,k,0,k)])
    write(out/'Fig2_segments.csv',['segment','x1','y1','x2','y2','line_style'],[('boundary_vertical',k,0,k,k,'--'),('boundary_horizontal',0,k,k,k,'--'),('witness_segment',0,h,h,0,'-')])
    write(out/'Fig2_points.csv',['label','x','y','label_dx_pt','label_dy_pt','fails'],[('A',h,0,0,9,'true'),('B',0,h,9,0,'true'),('Midpoint',h/2,h/2,5,-15,'false')])
    methods=['IBC','projected_DNF','strict_FM','specialised_sweep']; labels=['IBC','Projected DNF','Direct strict FM','Specialised sweep']; styles=['-','--','-.',':']; marks=['o','s','^','D']
    rows=[]
    for key,label,style,marker in zip(methods,labels,styles,marks):
        for q in (1,10,100):
            v=d['workloads'][key][str(q)]; c=v['complete']; n=v['total'];
            if not (0<=c<=n and n>0):raise ValueError('invalid workload count')
            rows.append((key,label,q,c,n,str(F(c,n)),style,marker))
    write(out/'Fig3_workloads.csv',['method','label','queries','complete','total','fraction_exact','line_style','marker'],rows)
    write(out/'Fig4_representation.csv',['K','IBC_bytes','DNF_bytes','DNF_status','min_convex_pieces'],[(r['K'],r['IBC_bytes'],r.get('DNF_bytes',''),'enumerated' if 'DNF_bytes' in r else 'not_enumerated',r['min_convex_pieces']) for r in d['representation']])
    labels={'transfer':'Transfer','third_zone_competitive':'Third zone','unequal_benefit':'Unequal benefit','uniformly_acceptable':'Uniformly acceptable','bounded_shift':'Bounded shift','three_direction':'Three direction'}
    rows=[]
    for z in d['OR_budget_extension']:
        v=next(x for x in z['optima'] if x['budget']==4); j=v['joint']['radius'][0]; p=v['true_product']['radius'][0]
        if (j is None)!=(p is None): raise ValueError('mixed finite/infinite case needs an explicit new plot convention')
        rows.append((z['id'],labels[z['id']],4,j if j is not None else 'inf',p if p is not None else 'inf',v['joint']['cost'],v['true_product']['cost'],'true' if j is not None else 'false','finite pair' if j is not None else 'both radii infinite; retained but not plotted'))
    write(out/'Fig5_allocation.csv',['scenario','label','budget','joint_optimal_radius','product_optimal_evaluated_jointly_radius','joint_cost','product_cost','plotted','reason'],rows)

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__); p.add_argument('--summary',type=Path,default=ROOT/'results/summary.json');p.add_argument('--params-dir',type=Path,default=ROOT/'data');p.add_argument('--out-dir',type=Path,required=True); a=p.parse_args();prepare(a.summary,a.params_dir,a.out_dir);print('CSV derivation complete:',a.out_dir)
