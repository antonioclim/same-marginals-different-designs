"""Regenerate the five article figures from CSV tables (not from embedded plot images)."""
from pathlib import Path
from fractions import Fraction
import argparse, csv
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parents[1]
# Typography, palette and export options. Edit these for all five figures.
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'axes.labelsize':10,'axes.titlesize':10,'legend.fontsize':8,'svg.fonttype':'none','pdf.fonttype':42,'ps.fonttype':42,'axes.spines.top':False,'axes.spines.right':False,'axes.linewidth':.8,'savefig.dpi':360})
blue='#275879';orange='#ad5826';safe='#f1f3f4';fail='#c7d9e3'
def rows(d,name):
    with (d/name).open(newline='',encoding='utf-8') as f:return list(csv.DictReader(f))
def f(x):return float(Fraction(x))
def cols(r,*names):return [[f(z[n]) for z in r] for n in names]
def params(d,n):return {r['parameter']:f(r['value']) for r in rows(d,n)}

def fig1(d):
    p=params(d,'Fig1_parameters.csv'); r=rows(d,'Fig1_curves.csv'); x,joint_floor,product_floor,ray=cols(r,'x','joint_floor','product_floor','common_ray_t')
    b=rows(d,'Fig1_boundaries.csv'); pts=rows(d,'Fig1_points.csv')
    fig,ax=plt.subplots(1,2,figsize=(7.1,2.9),sharex=True,sharey=True,layout='constrained')
    for a,key,kind,base in zip(ax,['joint','product'],['Joint model','Product of block marginals'],[joint_floor,product_floor]):
        a.fill_between(x,0,base,color=safe);a.fill_between(x,base,p['t_max'],color=fail)
        for z in b:
            if z['panel']==key:a.plot([f(z['x1']),f(z['x2'])],[f(z['t1']),f(z['t2'])],z['line_style'],color=blue,lw=1.5)
        for z in pts:
            if z['panel']==key:a.plot(f(z['x']),f(z['t']),'o',mfc=blue if z['boundary_included']=='true' else 'white',mec=blue,ms=4,zorder=4)
        a.plot(x,ray,':',lw=1.5,color=orange,label='Common ray');a.set(xlim=(0,p['x_max']),ylim=(0,p['t_max']),xlabel='Latent discrepancy scale $x$',title=kind)
        # Label placement (layout, not scientific data).
        a.text(.15,.077,'Failure',ha='center',color=blue)
        if key=='joint':a.text(.145,.009,'Sufficient',ha='center',color='#333333')
        else:a.text(.014,.025,'Sufficient',ha='center',rotation=90,color='#333333')
        a.legend(loc='upper right',frameon=False)
    ax[0].set_ylabel('Measurement error bound $t$');return fig

def fig2(d):
    p=params(d,'Fig2_parameters.csv'); reg=rows(d,'Fig2_regions.csv'); seg=rows(d,'Fig2_segments.csv'); pts=rows(d,'Fig2_points.csv')
    fig,a=plt.subplots(figsize=(3.9,3.55),layout='constrained')
    for r in reg:
        x1,x2,y1,y2=[f(r[k]) for k in ('xmin','xmax','ymin','ymax')]
        if r['region']=='failure_right':a.axvspan(x1,x2,color=fail)
        else:a.fill_between([x1,x2],[y1,y1],[y2,y2],color=safe if r['region']=='sufficient' else fail)
    for r in seg:
        w=r['segment']=='witness_segment'; a.plot([f(r['x1']),f(r['x2'])],[f(r['y1']),f(r['y2'])],r['line_style'],color=orange if w else blue,lw=1.5 if w else 1.3)
    for r in pts:
        x,y=f(r['x']),f(r['y']);a.plot(x,y,'o',color=blue if r['fails']=='true' else orange,ms=5);a.annotate(r['label'],(x,y),xytext=(int(r['label_dx_pt']),int(r['label_dy_pt'])),textcoords='offset points')
    a.text(.31,.28,'Sufficient');a.text(1.35,1.35,'Failure');a.set(xlim=(0,p['axis_max']),ylim=(0,p['axis_max']),xlabel='$r_1$',ylabel='$r_2$',aspect='equal');return fig

def fig3(d):
    r=rows(d,'Fig3_workloads.csv');fig,a=plt.subplots(figsize=(6.1,3.1),layout='constrained')
    for key in dict.fromkeys(z['method'] for z in r):
        v=sorted([z for z in r if z['method']==key],key=lambda z:int(z['queries']));
        if any(not (0<=int(z['complete'])<=int(z['total']) and int(z['total'])>0 and Fraction(z['fraction_exact'])==Fraction(int(z['complete']),int(z['total']))) for z in v):raise ValueError('inconsistent workload CSV')
        a.plot([int(z['queries']) for z in v],[f(z['fraction_exact']) for z in v],v[0]['line_style'],marker=v[0]['marker'],lw=1.4,label=v[0]['label'])
    qs=sorted({int(z['queries']) for z in r});a.set(xscale='log',xticks=qs,xticklabels=list(map(str,qs)),ylim=(0,1.06),xlabel='Cumulative number of queries',ylabel='Fraction of complete runs');a.grid(axis='y',color='#d6d6d6',lw=.6);a.legend(ncols=2,loc='lower left',frameon=False);return fig

def fig4(d):
    R=rows(d,'Fig4_representation.csv');fig,a=plt.subplots(figsize=(4.8,3.1),layout='constrained');a.plot([int(z['K']) for z in R],[int(z['IBC_bytes']) for z in R],'-o',label='Factored IBC',lw=1.4);rr=[z for z in R if z['DNF_status']=='enumerated'];a.plot([int(z['K']) for z in rr],[int(z['DNF_bytes']) for z in rr],'--s',label='Projected DNF',lw=1.4);a.set(yscale='log',xlabel='Number of alternatives $K$',ylabel='Serialised representation (bytes)',xticks=[int(z['K']) for z in R]);a.grid(axis='y',color='#d6d6d6',lw=.6);a.legend(frameon=False);return fig

def fig5(d):
    R=rows(d,'Fig5_allocation.csv');r=[z for z in R if z['plotted']=='true'];fig,a=plt.subplots(figsize=(6.2,3.3),layout='constrained');x=np.arange(len(r));w=.34;a.bar(x-w/2,[f(z['joint_optimal_radius']) for z in r],w,color=blue,label='Joint-optimal');a.bar(x+w/2,[f(z['product_optimal_evaluated_jointly_radius']) for z in r],w,color='white',edgecolor=orange,hatch='///',label='Product-optimal, evaluated jointly');a.set(xticks=x,xticklabels=[z['label'] for z in r],ylabel='True critical radius',ylim=(0,3.65));a.grid(axis='y',color='#ddd',lw=.5);a.legend(frameon=False,loc='upper right');return fig

PLOTS={1:fig1,2:fig2,3:fig3,4:fig4,5:fig5}
def plot(n,d,out,tiff=False):
    out.mkdir(parents=True,exist_ok=True);fig=PLOTS[n](d)
    for ext in ['png','svg','eps','pdf']:
        fig.savefig(out/f'Fig{n}.{ext}',bbox_inches='tight',pad_inches=.05)
    plt.close(fig)
    if tiff:
        import fitz
        from PIL import Image
        with fitz.open(out/f'Fig{n}.pdf') as pdf:
            pix=pdf[0].get_pixmap(dpi=1200,alpha=False)
            Image.frombytes('RGB',(pix.width,pix.height),pix.samples).save(out/f'Fig{n}.tif',compression='tiff_lzw',dpi=(1200,1200))
    print('Generated',out/f'Fig{n}.pdf')
def main(default=None):
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--data-dir',type=Path,default=ROOT/'data');p.add_argument('--out-dir',type=Path,required=True);p.add_argument('--figure',type=int,choices=range(1,6),default=default);p.add_argument('--tiff',action='store_true',help='also render 1200 dpi TIFF (PyMuPDF and Pillow)');a=p.parse_args()
    for n in ([a.figure] if a.figure is not None else range(1,6)):plot(n,a.data_dir,a.out_dir,a.tiff)
if __name__=='__main__':main()
