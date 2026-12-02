"""Adversarial certificate verification. Never run with -O. Recorded evidence is read-only."""

if not __debug__:
    raise SystemExit("Exact certification requires normal Python; -O and -OO are unsupported.")

from pathlib import Path
import subprocess,sys,json,copy,os
from cli import load,run,verify_result
from checks import clean
ROOT=Path(__file__).resolve().parents[1]

def main(out):
    out.mkdir(parents=True,exist_ok=False)
    p=ROOT/'examples/reversal_joint.json'; doc=load(p);cli=ROOT/'code/cli.py'
    def invoke(args,opts=(),env=None):
        return subprocess.run([sys.executable,*opts,'-B',str(cli),*map(str,args)],capture_output=True,text=True,env=env)
    verified=[];cases={}
    for mode in ('radius','atlas','decide','design'):
        f=out/(mode+'.json');a=invoke([mode,p,'--output',f]);assert a.returncode==0,a.stderr
        a=invoke(['verify',p,'--certificate',f]);assert a.returncode==0 and a.stdout.startswith('PASS:'),a.stderr
        cases[mode]=load(f);verified.append(mode)
    r=cases['radius'];d=cases['design'];a=cases['atlas'];dec=cases['decide']
    tests=[]
    def change(base,name,fn):
        z=copy.deepcopy(base);fn(z);tests.append((name,z))
    change(r,'wrong_radius',lambda x:x.update(radius='999'))
    change(r,'wrong_boundary',lambda x:x.update(failure_at_boundary=not x['failure_at_boundary']))
    change(r,'integer_boundary',lambda x:x.update(failure_at_boundary=int(x['failure_at_boundary'])))
    change(r,'invalid_origin_index',lambda x:x.update(origin_witness=[999,[]]))
    change(r,'invalid_origin_latent',lambda x:x.update(origin_witness=[0,['1']]))
    change(r,'off_ray_witness',lambda x:x.update(witness_radius=['100','100']))
    change(r,'negative_delta',lambda x:x['conflict'].update(delta='-1'))
    change(r,'negative_world_index',lambda x:x['conflict']['states'][0].__setitem__(0,-1))
    change(r,'boolean_world_index',lambda x:x['conflict']['states'][0].__setitem__(0,False))
    change(r,'wrong_input_hash',lambda x:x.update(input_sha256='0'*64))
    change(r,'wrong_probe',lambda x:x.update(Q=[999]))
    change(r,'empty_formula',lambda x:x.update(formula=[]))
    def integer_strict(x):
        x['formula'][0][0][0][0][2]=int(x['formula'][0][0][0][0][2])
    change(r,'integer_strict_flag',integer_strict)
    change(d,'empty_design_trace',lambda x:x.update(trace=[],status='INFEASIBLE',answer=None))
    change(d,'invalid_master_cost',lambda x:x['trace'][0].update(master_exact=[999,[]]))
    change(a,'empty_atlas',lambda x:x.update(atlas=[]))
    change(dec,'flipped_decision',lambda x:x.update(status='NO' if x['status']=='YES' else 'YES'))
    results=[]
    for name,obj in tests:
        f=out/(name+'.json');f.write_text(json.dumps(obj));z=invoke(['verify',p,'--certificate',f]);assert z.returncode!=0 and not z.stdout.startswith('PASS:'),(name,z.stdout,z.stderr);results.append(name)
    f=out/'duplicate.json';f.write_text('{"model":{},"model":{}}');z=invoke(['radius',f]);assert z.returncode!=0;results.append('duplicate_json_key')
    f=out/'nan.json';f.write_text('{"model":NaN}');z=invoke(['radius',f]);assert z.returncode!=0;results.append('nonfinite_json')
    for flags in (['-O'],['-OO']):
        for cert in (out/'radius.json',out/'wrong_radius.json'):
            z=invoke(['verify',p,'--certificate',cert],flags);assert z.returncode!=0 and 'requires normal Python' in z.stderr
            results.append(flags[0]+' '+cert.name)
    z=invoke(['verify',p,'--certificate',out/'wrong_radius.json'],env=dict(os.environ,PYTHONOPTIMIZE='1'));assert z.returncode!=0 and 'requires normal Python' in z.stderr;results.append('PYTHONOPTIMIZE=1')
    f=out/'unresolved.json';z=invoke(['radius',p,'--max-bases','0','--output',f]);assert z.returncode==0;z=invoke(['verify',p,'--certificate',f]);assert z.stdout.strip()=='UNRESOLVED: not a certificate';verified.append('unresolved_not_certificate')
    receipt=dict(genuine=verified,rejected=results,scope='CLI proof fields, malformed JSON, optimisation-mode guard; not a security guarantee for arbitrary code execution or denial-of-service')
    (out/'receipt.json').write_text(json.dumps(receipt,indent=2)+'\n');print('PASS',len(verified),len(results),flush=True)
if __name__=='__main__':main(Path(sys.argv[1]))
