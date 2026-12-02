"""Synthetic split-tracer INI differential, not native solver validation."""
import hashlib, json, sys, tempfile
from pathlib import Path
import numpy as np

ONE='finite_cooling_pairmix_tracer_ratio5_s14_sync'
TWO='finite_cooling_pairmix_tracer_ratio5_s14_split_sync'
PROMPT='finite_cooling_tracer_ratio5_s14_sync'
HOT=5.094399153774671e-10
P_DENS=2.2325586277116858e-9
J_DENS=2.7419985430891527e-9
BASE={
    'output':'mPk,dTk','P_k_max_h/Mpc':'10','z_pk':'0,5,20','h':'0.6736',
    'T_cmb':'2.72548','omega_b':'0.02237','A_s':'2.1e-9','n_s':'0.965',
    'tau_reio':'0.054','N_ur':'3.044','gauge':'synchronous','background_verbose':'2',
    'thermodynamics_verbose':'0','perturbations_verbose':'3','write background':'yes',
    'headers':'yes','k_per_decade_for_pk':'14','tol_perturbations_integration':'1e-07',
    'root':'old_','omega_cdm':'0.12','N_ncdm':'1','m_ncdm':'86','T_ncdm':'1',
    'deg_ncdm':'1','use_ncdm_psd_files':'1','ncdm_psd_filenames':'old.dat',
    'tol_ncdm':'1e-05','tol_ncdm_bg':'1e-07','omega_ncdm':'1e-9',
    'ncdm_quadrature_strategy':'2','ncdm_maximum_q':'20','ncdm_N_momentum_bins':'224',
    'ncdm_fluid_trigger_tau_over_tau_k':'20','l_max_ncdm':'14','k_min_tau0':'100',
}

def digest(data): return hashlib.sha256(data).hexdigest()
def check(ok,msg):
    if not ok: raise RuntimeError(msg)
def excerpt(path):
    s=path.read_text(); start=s.index('def sha(')
    end=s.index('\ndef indices(',start) if '\ndef indices(' in s else len(s)
    return s[start:end]
class Background:
    def __init__(self,eos): self.T0=.001; self.gs0=1.
    def scale(self,a): return 1.
def conversion(eos): return {'Omega_h2_per_GeV_times_yield':1.}
def support(n,p2,target): return np.array([1.,2.,3.]),np.array([.2,.3,.5])*target
def smooth(q,w,sigma,nodes): return q.copy(),np.array([.4,.3,.1])
def snapshot(dest):
    return {p.name:digest(p.read_bytes()) for p in sorted(dest.iterdir())} if dest.exists() else None

def run(src,base,existing,side=None,key=None,kind='valid',nodes=160):
    eos=base/'EOS.dat'; eos.write_bytes(b'synthetic EOS'); pair=base/'pair.json'
    joined=base/'joined'; prompt=base/'prompt'; dest=base/'dest'
    for p in (joined,prompt): p.mkdir(exist_ok=True)
    if dest.exists():
        for p in dest.iterdir(): p.unlink()
        dest.rmdir()
    if existing:
        dest.mkdir()
        for name in ('finite_pair_only_ratio5_s14.dat','finite_pair_only_ratio5_s14_remapped.dat',TWO+'.ini','unrelated.txt'):
            (dest/name).write_bytes(('sentinel:'+name).encode())
    pair.write_text(json.dumps({'eos_sha256':digest(eos.read_bytes()),'episodes':[{'modes':[{'new_scalar_omega':[[HOT,0]],'new_scalar_recoil_shape':{'count_fraction_by_epoch':[[.2,.1],[.3,.4]],'q2_weighted_count_fraction_by_epoch':[[.2,.1],[.3,.4]]}}]}]}))
    pp=prompt/(PROMPT+'.dat'); jp=joined/(ONE+'.dat')
    pp.write_bytes(b'1 1\n2 0.5\n3 0.1\n'); jp.write_bytes(b'1 2\n2 1\n3 0.2\n')
    for label,d,name,path,abundance,scale in (('prompt',prompt,PROMPT,pp,P_DENS,.3389284838056316),('joined',joined,ONE,jp,J_DENS,.5919307113219938)):
        settings=dict(BASE,root=str(d/(name+'_')),ncdm_psd_filenames=str(path),omega_ncdm=str(abundance),T_ncdm=str(scale))
        if side==label:
            if kind=='missing_psd': settings['ncdm_psd_filenames']=str(base/'absent.dat')
            if kind=='swapped_psd': settings['ncdm_psd_filenames']=str(jp if label=='prompt' else pp)
        text=''.join(f'{k} = {v}\n' for k,v in settings.items())
        if side==label:
            if kind=='duplicate_same': text+=f'  {key}\t= {settings[key]}\n'
            elif kind=='duplicate_conflict': text=f'\t{key} = invalid first assignment\n'+text
            elif kind=='empty_key': text+='   = orphan\n'
            elif kind=='no_separator': text+='not an assignment\n'
        if kind=='comments': text='  # omega_ncdm = invalid\n\n'+text+'\t# omega_ncdm = invalid\n'
        (d/(name+'.ini')).write_text(text)
    before=snapshot(dest); calls=[]
    def scan(path,n):
        calls.append([n,digest(path.read_bytes())])
        check(np.loadtxt(path).shape==(3,2),'bad synthetic table')
        return {'best':{'scale':.75,'maximum_residual':5e-8 if n==nodes else 2e-7}}
    ns=dict(hashlib=hashlib,json=json,np=np,Path=Path,Background=Background,conversion=conversion,mp=1.,support=support,smooth=smooth,scan=scan,ONE=ONE,TWO=TWO,PROMPT=PROMPT)
    exec(compile(src,'split_tracer_prepare_excerpt','exec'),ns)
    try:
        receipt=ns['prepare'](eos,pair,joined,prompt,dest); outcome='returned'; error=None
    except Exception as exc:
        receipt=None; outcome='refused'; error=type(exc).__name__+': '+str(exc)
    after=snapshot(dest)
    return dict(outcome=outcome,error=error,receipt=receipt,before=before,after=after,changed=after!=before,calls=calls)

def main():
    old,new=[excerpt(Path(p)) for p in sys.argv[1:3]]; rows=[]
    with tempfile.TemporaryDirectory() as tmp:
        base=Path(tmp)
        def pair(**kw):
            a=run(old,base,**kw); b=run(new,base,**kw)
            rows.append(dict(config=kw,old=a,new=b)); return a,b
        for existing in (False,True):
            for side in ('prompt','joined'):
                for key in BASE:
                    for kind in ('duplicate_same','duplicate_conflict'):
                        a,b=pair(existing=existing,side=side,key=key,kind=kind)
                        check(a['outcome']=='returned' and a['changed'] and a['calls'],str(rows[-1]))
                        check(b['outcome']=='refused' and 'duplicate INI key' in b['error'] and not b['changed'] and not b['calls'],str(rows[-1]))
                for kind in ('empty_key','no_separator'):
                    a,b=pair(existing=existing,side=side,kind=kind)
                    check(b['outcome']=='refused' and not b['changed'] and not b['calls'],str(rows[-1]))
                    check(a['outcome']==('returned' if kind=='empty_key' else 'refused'),str(rows[-1]))
                for kind in ('missing_psd','swapped_psd'):
                    a,b=pair(existing=existing,side=side,kind=kind)
                    check(a==b and b['outcome']=='returned',str(rows[-1]))
            for kind in ('valid','comments'):
                for nodes in (160,224,320):
                    a,b=pair(existing=existing,kind=kind,nodes=nodes)
                    check(a==b and b['outcome']=='returned' and b['receipt']['hot_momentum_nodes']==nodes,str(rows[-1]))
    summary={'python':sys.version.split()[0],'numpy':np.__version__,'optimized':not __debug__,
             'old_sha256':digest(old.encode()),'new_sha256':digest(new.encode()),'total':len(rows),'groups':{}}
    for kind in sorted({r['config']['kind'] for r in rows}):
        q=[r for r in rows if r['config']['kind']==kind]
        summary['groups'][kind]={'total':len(q),'old_returned':sum(r['old']['outcome']=='returned' for r in q),
            'new_returned':sum(r['new']['outcome']=='returned' for r in q),'old_changed':sum(r['old']['changed'] for r in q),
            'new_changed':sum(r['new']['changed'] for r in q),'old_scanned':sum(bool(r['old']['calls']) for r in q),
            'new_scanned':sum(bool(r['new']['calls']) for r in q),'exact':sum(r['old']==r['new'] for r in q)}
    print(json.dumps({'summary':summary,'rows':rows},allow_nan=False,separators=(',',':')))
if __name__=='__main__': main()
