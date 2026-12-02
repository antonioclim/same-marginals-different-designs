"""Exact geometry CLI; exact rational certificates, optional basis preflight, no network.
JSON has model plus Q, base, direction and/or r. Fractions may be strings or decimal literals.
"""

if not __debug__:
    raise SystemExit("Exact certification requires normal Python; -O and -OO are unsupported.")

from fractions import Fraction as F
from pathlib import Path
import argparse,json,hashlib,math
from model import frac_model,validate,groups,verify_witness,cut_from_witness
from basis import planes,compile_formula,ray,evaluate,witness,atlas2
from verify_formula import verify,parse_terms
from reference import solve as ref
from master import design,verify_master
from checks import clean

def unique_object(pairs):
    out={}
    for key,value in pairs:
        if key in out: raise ValueError(f'duplicate JSON key: {key}')
        out[key]=value
    return out

def reject_constant(value):
    raise ValueError(f'nonfinite JSON constant: {value}')

def load(p):
    return json.loads(Path(p).read_text(encoding='utf-8'),parse_float=str,
                      parse_constant=reject_constant,object_pairs_hook=unique_object)

def exact_index(x):
    return type(x) is int

def verify_origin(M, proof):
    from poly import holds
    if not isinstance(proof,(list,tuple)) or len(proof)!=2: return False
    wi,u=proof
    if not exact_index(wi) or not 0<=wi<len(M['worlds']) or len(u)!=M['d']: return False
    return holds(M['worlds'][wi]['rows'],(F(0),)*M['t']+tuple(map(F,u)))
def vec(x,n):
    z=tuple(map(F,x))
    if len(z)!=n or any(v<0 for v in z):raise ValueError('invalid radius vector')
    return z

def setup(doc):
    M=frac_model(doc['model']);origin=validate(M);Q=tuple(doc.get('Q',range(len(M['cost']))))
    if any(not isinstance(q,int) or isinstance(q,bool) or q<0 or q>=len(M['cost']) for q in Q) or len(set(Q))!=len(Q):raise ValueError('invalid probe index')
    return M,Q,origin

def parse_w(w):
    if w is None:return None
    if any(not exact_index(i) or not exact_index(j) for i,j,_ in w['states']):
        raise ValueError('invalid witness index')
    delta=F(w['delta'])
    if delta<=0: raise ValueError('nonpositive witness delta')
    return {'y':tuple(map(F,w['y'])),'states':tuple((i,j,tuple(map(F,u))) for i,j,u in w['states']),'delta':delta}

def run(doc,mode,max_bases):
    M,Q,origin=setup(doc);t=M['t'];G=groups(M,Q);base=vec(doc.get('base',[0]*t),t);direction=vec(doc.get('direction',[1]*t),t)
    if mode=='design':
        r=vec(doc['r'],t)
        # Full-design upper bound on this preflight would not safely bound projections for subsets.
        # The exact catalogue loop has no wall-time guarantee. Deliberately limit CLI catalogue size.
        if len(M['cost'])>12:return {'status':'UNRESOLVED','reason':'CLI design catalogue cap 12; use research API for larger catalogues'}
        ans,trace=design(M,r)
        return {'status':'OPTIMAL' if ans is not None else 'INFEASIBLE','answer':ans,'trace':trace,'r':r,'origin_witness':origin}
    count=math.comb(len(planes(G,t,len(Q))),len(Q))
    if max_bases is not None and count>max_bases:return {'status':'UNRESOLVED','reason':'basis preflight cap','potential_bases':count,'origin_witness':origin}
    T,stats=compile_formula(G,t,len(Q));result={'status':'EXACT','mode':mode,'Q':Q,'origin_witness':origin,'formula':T,'stats':stats}
    if mode=='atlas':
        if t!=2:raise ValueError('explicit vertical atlas requires two radii')
        result['atlas']=atlas2(T)
    elif mode=='decide':
        r=vec(doc['r'],t);w=witness(M,Q,r,G);assert evaluate(T,r)==(w is not None)
        result.update(r=r,status='NO' if w is not None else 'YES',conflict=w)
    elif mode=='radius':
        a,b=ray(T,base,direction);rr=None;w=None
        if a is not None:
            lam=a if b else a+F(1);rr=tuple(c+lam*d for c,d in zip(base,direction));w=witness(M,Q,rr,G);assert verify_witness(M,Q,rr,w)
        result.update(base=base,direction=direction,radius=a,failure_at_boundary=b if a is not None else None,witness_radius=rr,conflict=w)
    else:raise ValueError('unsupported mode')
    return result

def verify_result(doc,res):
    M,Q,origin=setup(doc);t=M['t'];st=res['status']
    if st=='UNRESOLVED':return 'UNRESOLVED: not a certificate'
    if not verify_origin(M,res['origin_witness']):raise ValueError('invalid origin witness')
    if st in ['OPTIMAL','INFEASIBLE']:
        r=vec(doc['r'],t);cuts=[];trace=res['trace'];last=None
        assert trace, 'empty design certificate'
        if vec(res['r'],t)!=r:raise ValueError('radius differs')
        for k,z in enumerate(trace):
            cc=[tuple(c) for c in z['cuts']];assert cc==cuts
            ex=z['master_exact'];ex=None if ex is None else (ex[0],tuple(ex[1]));cert={int(S):(v,tuple(q)) for S,(v,q) in z['master_certificate'].items()};assert verify_master(M['cost'],cuts,ex,cert)
            chosen=z['chosen'];last=None if chosen is None else (chosen[0],tuple(chosen[1]))
            if last is None:assert ex is None and k==len(trace)-1
            else:
                c,q=last;assert len(set(q))==len(q) and all(exact_index(j) and 0<=j<len(M['cost']) for j in q);assert c==ex[0] and c==sum(M['cost'][j] for j in q) and all(set(q)&set(x) for x in cuts)
                w=parse_w(z.get('witness'))
                if w is None:assert k==len(trace)-1 and not ref(M,q,r)[0]
                else:
                    assert verify_witness(M,q,r,w);cut=cut_from_witness(M,r,w);assert list(cut)==z['new_cut'] and not set(cut)&set(q) and k<len(trace)-1;cuts.append(cut)
        ans=res['answer'];ans=None if ans is None else (ans[0],tuple(ans[1]));assert last==ans and (ans is None)==(st=='INFEASIBLE')
        return 'PASS: original-model cuts and exact master optimality; final design by tuple oracle'
    assert tuple(res['Q'])==Q;T=parse_terms(res['formula']);assert verify(M,Q,T)
    mode=res['mode']
    if mode=='atlas':assert st=='EXACT' and clean(atlas2(T))==res['atlas']
    elif mode=='decide':
        r=vec(doc['r'],t);assert st in ['YES','NO'] and vec(res['r'],t)==r;w=parse_w(res['conflict']);assert evaluate(T,r)==(st=='NO') and (w is not None)==(st=='NO');assert w is None or verify_witness(M,Q,r,w);assert ref(M,Q,r)[0]==(st=='NO')
    elif mode=='radius':
        assert st=='EXACT'
        b=vec(doc.get('base',[0]*t),t);d=vec(doc.get('direction',[1]*t),t);assert vec(res['base'],t)==b and vec(res['direction'],t)==d
        if res['radius'] is not None and type(res['failure_at_boundary']) is not bool:raise ValueError('finite radius requires Boolean endpoint flag')
        a,c=ray(T,b,d);assert a==(None if res['radius'] is None else F(res['radius'])) and (c if a is not None else None)==res['failure_at_boundary'];assert ref(M,Q,b,d)[0]==(a,c)
        w=parse_w(res['conflict']);assert (a is None)==(w is None)
        if w is not None:
            r=vec(res['witness_radius'],t);lam=a if c else a+F(1);assert r==tuple(x+lam*y for x,y in zip(b,d));assert verify_witness(M,Q,r,w)
        else:assert res['witness_radius'] is None
    else:raise ValueError('unsupported verification mode')
    return 'PASS: independent full-formula reconstruction and original-model reference where applicable'

def main():
    ap=argparse.ArgumentParser();ap.add_argument('mode',choices=['radius','atlas','decide','design','verify']);ap.add_argument('input');ap.add_argument('--output');ap.add_argument('--certificate');ap.add_argument('--max-bases',type=int,default=200000);a=ap.parse_args()
    try:
        doc=load(a.input);digest=hashlib.sha256(Path(a.input).read_bytes()).hexdigest()
        if a.mode=='verify':
            if a.certificate is None:raise ValueError('--certificate required')
            cert=load(a.certificate);assert cert['input_sha256']==digest,'input hash mismatch';print(verify_result(doc,cert));return
        result=clean(run(doc,a.mode,a.max_bases));result['input_sha256']=digest;txt=json.dumps(result,indent=2,allow_nan=False)+'\n'
        if a.output:Path(a.output).write_text(txt)
        else:print(txt)
    except (ValueError,TypeError,KeyError,IndexError,AssertionError) as exc:raise SystemExit(f'ERROR: {type(exc).__name__}: {exc}')
if __name__=='__main__':main()
