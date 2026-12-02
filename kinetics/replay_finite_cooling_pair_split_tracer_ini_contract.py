"""Synthetic prepare-only differential; no native CLASS or physics validation."""
import hashlib, json, os, sys, tempfile
from pathlib import Path
import numpy as np

ROOT=Path(__file__).parent
PREFIX='finite_cooling_pairmix_tracer_ratio5_s14'
ONE=PREFIX+'_sync'; TWO=PREFIX+'_split_sync'; PROMPT='finite_cooling_tracer_ratio5_s14_sync'
RAW='finite_pair_only_ratio5_s14.dat'; MAPPED='finite_pair_only_ratio5_s14_remapped.dat'; INI=TWO+'.ini'
MATCH={'output':'mPk,dTk','P_k_max_h/Mpc':'10','z_pk':'0,5,20','h':'0.6736','T_cmb':'2.72548','omega_b':'0.02237','A_s':'2.1e-9','n_s':'0.965','tau_reio':'0.054','N_ur':'3.044','gauge':'synchronous','omega_cdm':'0.12','l_max_ncdm':'14','ncdm_fluid_trigger_tau_over_tau_k':'20'}
EXTRA={'N_ncdm':'1','m_ncdm':'86','T_ncdm':'1','deg_ncdm':'1','use_ncdm_psd_files':'1','ncdm_psd_filenames':'old.dat','omega_ncdm':'2.2e-9','ncdm_quadrature_strategy':'2','ncdm_maximum_q':'20','ncdm_N_momentum_bins':'224','root':'old_'}
BAD={
'N_ncdm':['2','0','1,1','1.0','1_0','\uff11',''],
'm_ncdm':['87','85','86,86','8_6','NaN',''],
'deg_ncdm':['2','0','1,1','NaN',''],
'use_ncdm_psd_files':['0','1,1','yes',''],
'ncdm_psd_filenames':['','a.dat,b.dat','a.dat,'],
'T_ncdm':['0','-1','NaN','inf','1,1','1e999',''],
'omega_ncdm':['0','-1','NaN','inf','2.2e-9,2.2e-9',''],
'ncdm_quadrature_strategy':['0','1','2,2',''],
'ncdm_maximum_q':['10','0','20,20','NaN',''],
'ncdm_N_momentum_bins':['0','-1','2.5','224,224','2_24',''],
}
class Background:
    def __init__(self,eos): self.T0=.001; self.gs0=1.
    def scale(self,a): return 1.
def conversion(eos): return {'Omega_h2_per_GeV_times_yield':1.}
def support(n,p2,target): return np.array([1.,2.,3.]),np.array([.2,.3,.5])*target
def smooth(q,w,sigma,nodes): return q.copy(),np.array([.4,.3,.1])
def digest(x): return hashlib.sha256(x).hexdigest()
def snapshot(dest): return {p.name:digest(p.read_bytes()) for p in sorted(dest.iterdir())} if dest.exists() else None
def check(cond,msg):
    if not cond: raise RuntimeError(msg)
def load_source(path):
    source=path.read_text(); start=source.index('def sha(')
    end=source.index('\ndef indices(',start) if '\ndef indices(' in source else len(source)
    return source[start:end]
def run(source,base,existing,side=None,key=None,value=None,nodes=160,comma_dest=False,alternative=False):
    eos=base/'EOS.dat'; eos.write_bytes(b'synthetic EOS'); pair=base/'pair.json'; joined=base/'joined'; prompt=base/'prompt'; dest=base/('dest,comma' if comma_dest else 'dest')
    for p in (joined,prompt): p.mkdir(exist_ok=True)
    if dest.exists():
        for p in dest.iterdir(): p.unlink()
        dest.rmdir()
    if existing:
        dest.mkdir()
        for name in (RAW,MAPPED,INI,'unrelated.txt'): (dest/name).write_bytes(('sentinel:'+name).encode())
    raw={'eos_sha256':digest(eos.read_bytes()),'episodes':[{'modes':[{'new_scalar_omega':[[2e-10,0],[3e-10,0]],'new_scalar_recoil_shape':{'count_fraction_by_epoch':[[.2,.1],[.3,.4]],'q2_weighted_count_fraction_by_epoch':[[.2,.1],[.3,.4]]}}]}]}
    pair.write_text(json.dumps(raw)); p=dict(MATCH,**EXTRA); j=dict(p); j['omega_ncdm']=str(float(p['omega_ncdm'])+5e-10)
    if alternative:
        for settings in (p,j): settings.update(m_ncdm='8.6e1',deg_ncdm='1.0',ncdm_maximum_q='20.0',T_ncdm='.75')
    if side is not None:
        setting=p if side=='prompt' else j
        if value is None: setting.pop(key)
        else: setting[key]=value
    for path,settings in ((prompt/(PROMPT+'.ini'),p),(joined/(ONE+'.ini'),j)):
        path.write_text(''.join(f'{k} = {v}\n' for k,v in settings.items()))
    before=snapshot(dest); calls=[]
    def scan(path,n):
        calls.append((n,digest(path.read_bytes())))
        check(np.loadtxt(path).shape==(3,2),'scanner input malformed')
        val=5e-8 if n==nodes else 2e-7
        return {'best':{'scale':.75,'maximum_residual':val,'energy_pressure_residual':[abs(val),abs(val)],'dilation_residual':[abs(val),abs(val)]}}
    ns=dict(hashlib=hashlib,json=json,np=np,Path=Path,Background=Background,conversion=conversion,mp=1.,support=support,smooth=smooth,scan=scan,ONE=ONE,TWO=TWO,PROMPT=PROMPT)
    exec(compile(source,'split_tracer_prepare_excerpt','exec'),ns)
    try:
        receipt=ns['prepare'](eos,pair,joined,prompt,dest); outcome='returned'; error=None
    except Exception as e:
        outcome='refused'; receipt=None; error=type(e).__name__+': '+str(e)
    after=snapshot(dest)
    output=ns['fields'](dest/INI) if outcome=='returned' else None
    if output is not None: output={k:v for k,v in output.items() if k!='root' and k!='ncdm_psd_filenames'}
    return dict(outcome=outcome,error=error,receipt=receipt,before=before,after=after,changed=after!=before,scan_calls=calls,output=output)

def main():
    old=load_source(Path(sys.argv[1])); new=load_source(Path(sys.argv[2])); records=[]
    with tempfile.TemporaryDirectory() as d:
        base=Path(d)
        for existing in (False,True):
            for side in ('prompt','joined'):
                for key,values in BAD.items():
                    for value in [None,*values]:
                        kw=dict(side=side,key=key,value=value)
                        a=run(old,base,existing,**kw); b=run(new,base,existing,**kw)
                        check(b['outcome']=='refused' and not b['changed'] and not b['scan_calls'],str((kw,b)))
                        records.append(dict(kind='adverse',existing=existing,config=kw,old=a,new=b))
            a=run(old,base,existing,comma_dest=True); b=run(new,base,existing,comma_dest=True)
            check(b['outcome']=='refused' and not b['changed'] and not b['scan_calls'],str(b))
            records.append(dict(kind='adverse',existing=existing,config={'comma_dest':True},old=a,new=b))
            for nodes in (160,224,320):
                for alternative in (False,True):
                    kw=dict(nodes=nodes,alternative=alternative)
                    a=run(old,base,existing,**kw); b=run(new,base,existing,**kw)
                    check(a==b and b['outcome']=='returned' and b['receipt']['hot_momentum_nodes']==nodes,str((kw,a,b)))
                    check(b['output']['N_ncdm']=='2' and len(b['output']['m_ncdm'].split(','))==2,str(b))
                    records.append(dict(kind='valid',existing=existing,config=kw,old=a,new=b))
    adverse=[r for r in records if r['kind']=='adverse']; valid=[r for r in records if r['kind']=='valid']
    summary=dict(optimized=not __debug__,python=sys.version.split()[0],numpy=np.__version__,old_excerpt_sha256=digest(old.encode()),new_excerpt_sha256=digest(new.encode()),adverse=len(adverse),old_adverse_returned=sum(r['old']['outcome']=='returned' for r in adverse),old_adverse_changed=sum(r['old']['changed'] for r in adverse),new_adverse_returned=0,new_adverse_changed=0,new_adverse_scanned=0,valid_exact=len(valid),total=len(records))
    print(json.dumps(dict(summary=summary,records=records),allow_nan=False))
if __name__=='__main__': main()
