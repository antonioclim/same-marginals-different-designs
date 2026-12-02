"""Regenerate CSVs and figures and optionally compare audited PDF rasters."""
from pathlib import Path
import argparse, hashlib, subprocess, sys, json
import fitz
from PIL import Image
ROOT=Path(__file__).resolve().parents[1]
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
def run():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--out-dir',type=Path,required=True)
    p.add_argument('--reference-dir',type=Path,help='audited Vector_exports directory; omit for CSV-only check plus regeneration')
    p.add_argument('--tiff',action='store_true')
    a=p.parse_args();out=a.out_dir.resolve()
    if ROOT.resolve()==out or ROOT.resolve() in out.parents:raise SystemExit('Choose an output directory outside the source tree.')
    if out.exists():raise SystemExit('Choose a new output directory.')
    out.mkdir(parents=True)
    subprocess.run([sys.executable,'-B',str(ROOT/'code/prepare_csv.py'),'--out-dir',str(out/'data')],check=True)
    names=sorted(x.name for x in (ROOT/'data').glob('*.csv'))
    if names!=sorted(x.name for x in (out/'data').glob('*.csv')):raise SystemExit('CSV inventory mismatch')
    for name in names:
        if sha(ROOT/'data'/name)!=sha(out/'data'/name):raise SystemExit('CSV mismatch: '+name)
    cmd=[sys.executable,'-B',str(ROOT/'code/build_figures.py'),'--data-dir',str(out/'data'),'--out-dir',str(out/'figures')]
    if a.tiff:cmd.append('--tiff')
    subprocess.run(cmd,check=True)
    receipt={'csv_files':len(names),'csv_byte_identical':True,'figure_checks':[]}
    for i in range(1,6):
        name=f'Fig{i}'; r={'figure':name,'reference_compared':bool(a.reference_dir)}
        path=out/'figures'/f'{name}.pdf'
        if a.reference_dir:
            with fitz.open(a.reference_dir/f'{name}.pdf') as x,fitz.open(path) as y:
                pp=x[0].get_pixmap(dpi=180);qq=y[0].get_pixmap(dpi=180)
                r['page_size_equal']=x[0].rect==y[0].rect;r['text_equal']=x[0].get_text()==y[0].get_text();r['raster_equal_at_180dpi']=(pp.width,pp.height,pp.samples)==(qq.width,qq.height,qq.samples)
            if not all(r[k] for k in ('page_size_equal','text_equal','raster_equal_at_180dpi')):raise SystemExit('Figure comparison failed: '+name)
        if a.tiff:
            with Image.open(out/'figures'/f'{name}.tif') as im:
                r['tiff_pixels']=list(im.size);r['tiff_dpi']=[float(v) for v in im.info.get('dpi',[])];r['mode']=im.mode
            if r['tiff_dpi']!=[1200.0,1200.0] or r['mode']!='RGB':raise SystemExit('TIFF format check failed: '+name)
        receipt['figure_checks'].append(r)
    (out/'receipt.json').write_text(json.dumps(receipt,indent=2)+'\n',encoding='utf-8');print('PASS: all CSVs and five regenerated figures. Reference comparison:',bool(a.reference_dir))
if __name__=='__main__':run()
