from pathlib import Path
import subprocess,sys,json,copy
from fractions import Fraction as F
from cli import load,run,verify_result
from checks import clean,save
ROOT=Path(__file__).resolve().parents[1]
def main(out):
    out.mkdir(parents=True,exist_ok=True);p=ROOT/'examples/reversal_joint.json';results=[]
    for mode in ('radius','atlas','decide','design'):
        f=out/(mode+'.json');subprocess.run([sys.executable,'-B',str(ROOT/'code/cli.py'),mode,str(p),'--output',str(f)],check=True);a=subprocess.run([sys.executable,'-B',str(ROOT/'code/cli.py'),'verify',str(p),'--certificate',str(f)],check=True,text=True,capture_output=True);results.append((mode,a.stdout.strip()))
    f=out/'unresolved.json';subprocess.run([sys.executable,'-B',str(ROOT/'code/cli.py'),'radius',str(p),'--max-bases','0','--output',str(f)],check=True);a=subprocess.run([sys.executable,'-B',str(ROOT/'code/cli.py'),'verify',str(p),'--certificate',str(f)],check=True,text=True,capture_output=True);results.append(('unresolved',a.stdout.strip()))
    doc=load(p);r=load(out/'radius.json');d=load(out/'design.json');mutations=[]
    for name,obj in [('radius_altered',dict(r,radius='1/2')),('empty_design_trace',dict(d,status='INFEASIBLE',answer=None,trace=[])),('wrong_boundary',dict(r,failure_at_boundary=not r['failure_at_boundary'])),('off_ray_witness',dict(r,witness_radius=['100','100']))]:
        try:verify_result(doc,obj)
        except (ValueError,TypeError,KeyError,IndexError,AssertionError):mutations.append(name)
        else:raise AssertionError('tampered result accepted: '+name)
    wrong=copy.deepcopy(doc);wrong['model']['cost'][0]='3/2'
    try:run(wrong,'radius',None)
    except ValueError:mutations.append('noninteger_cost')
    else:raise AssertionError('noninteger cost accepted')
    wrong=copy.deepcopy(doc);wrong['Q']=[0,0]
    try:run(wrong,'radius',None)
    except ValueError:mutations.append('duplicate_probe')
    else:raise AssertionError('duplicate probe accepted')
    save(out/'cli_receipt.json',{'runs':results,'mutations_rejected':mutations});print('CLI checks passed',len(results),len(mutations),flush=True)
if __name__=='__main__':main(Path(sys.argv[1]))
