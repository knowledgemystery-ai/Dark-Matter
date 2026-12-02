"""Prepare-only admission regression with injected numerical dependencies."""
import hashlib,json,math,tempfile,unittest
from pathlib import Path
import numpy as np
ROOT=Path(__file__).parent
PREFIX='finite_cooling_pairmix_tracer_ratio5_s14'
ONE=PREFIX+'_sync'; TWO=PREFIX+'_split_sync'; PROMPT='finite_cooling_tracer_ratio5_s14_sync'
RAW='finite_pair_only_ratio5_s14.dat'; MAPPED='finite_pair_only_ratio5_s14_remapped.dat'; INI=TWO+'.ini'
MATCH={'output':'mPk,dTk','P_k_max_h/Mpc':'10','z_pk':'0,5,20','h':'0.6736','T_cmb':'2.72548','omega_b':'0.02237','A_s':'2.1e-9','n_s':'0.965','tau_reio':'0.054','N_ur':'3.044','gauge':'synchronous','omega_cdm':'0.12','l_max_ncdm':'14','ncdm_fluid_trigger_tau_over_tau_k':'20'}
EXTRA={'N_ncdm':'1','m_ncdm':'86','T_ncdm':'1','deg_ncdm':'1','use_ncdm_psd_files':'1','ncdm_psd_filenames':'old.dat','omega_ncdm':'2.2e-9','ncdm_quadrature_strategy':'2','ncdm_maximum_q':'20','ncdm_N_momentum_bins':'224','root':'old_'}
CASES={'valid_160':{},'valid_224':{'residuals':[2e-7,5e-8]},'valid_320':{'residuals':[2e-7,1e-7,5e-8]},'wrong_eos':{'eos':False},'ini_mismatch':{'ini':'h'},'density_mismatch':{'density':3.2e-9},'residual_fail':{'residuals':[2e-7,2e-7,2e-7]},'residual_equal':{'residuals':[1e-7]*3},'negative_residual':{'residuals':[-1e-8]*3},'negative_scale':{'scale':-1},'missing_match':{'missing':'h'},'missing_extra':{'missing':'m_ncdm'}}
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
def run(case,config,base,existing):
    eos=base/'EOS.dat'; eos.write_bytes(b'synthetic EOS'); pair=base/'pair.json'; joined=base/'joined'; prompt=base/'prompt'; dest=base/'dest'
    for p in (joined,prompt): p.mkdir(exist_ok=True)
    if dest.exists():
        for p in dest.iterdir(): p.unlink()
        dest.rmdir()
    if existing:
        dest.mkdir()
        for name in (RAW,MAPPED,INI,'unrelated.txt'): (dest/name).write_bytes(('sentinel:'+name).encode())
    fine=dict(steps=64,incoming_momentum_bins=56,epoch_order=['pre','post'],new_scalar_omega=[[2e-10,0],[3e-10,0]],new_scalar_recoil_shape={'count_fraction_by_epoch':[[.2,.1],[.3,.4]],'q2_weighted_count_fraction_by_epoch':[[.2,.1],[.3,.4]]})
    coarse=dict(fine,steps=32,incoming_momentum_bins=42,new_scalar_recoil_shape={'count_fraction_by_epoch':[[.2,.1],[.3,.4]],'q2_weighted_count_fraction_by_epoch':[[.4,.2],[.6,.8]]})
    ratio=dict(T_R_GeV=.006,Tmax_GeV=5*.006,modes=[coarse,fine])
    instant=dict(T_R_GeV=.009,Tmax_GeV=.009,modes=[coarse,dict(fine,new_scalar_recoil_shape=coarse['new_scalar_recoil_shape'])])
    histories=[instant,ratio]
    variant=config.get('identity')
    if variant=='instant_only': histories=[instant]
    elif variant=='duplicate_ratio5': histories=[ratio,ratio]
    elif variant=='reversed_histories': histories=[ratio,instant]
    elif variant=='swapped_modes': ratio['modes']=[fine,coarse]
    elif variant=='single_mode': ratio['modes']=[fine]
    elif variant=='wrong_epoch': ratio['modes']=[coarse,dict(fine,epoch_order=['post','pre'])]
    raw={'eos_sha256':digest(eos.read_bytes()) if config.get('eos',True) else '0'*64,'episodes':histories}
    pair.write_text(json.dumps(raw)); p=dict(MATCH,**EXTRA); j=dict(p); j['omega_ncdm']=str(config.get('density',float(p['omega_ncdm'])+5e-10))
    if 'ini' in config: j[config['ini']]='different'
    if 'missing' in config: p.pop(config['missing'])
    for path,fields in ((prompt/(PROMPT+'.ini'),p),(joined/(ONE+'.ini'),j)):
        psd=path.with_suffix('.dat')
        psd.write_bytes(b'1 1\n2 0.5\n3 0.1\n')
        fields['ncdm_psd_filenames']=str(psd)
        if config.get('psd_side')==path.parent.name:
            if config['psd_kind']=='missing': psd.unlink()
            elif config['psd_kind']=='swapped':
                other=joined/(ONE+'.dat') if path.parent==prompt else prompt/(PROMPT+'.dat')
                fields['ncdm_psd_filenames']=str(other)
            elif config['psd_kind']=='wrong_name':
                wrong=psd.with_name('renamed.dat'); wrong.write_bytes(psd.read_bytes())
                fields['ncdm_psd_filenames']=str(wrong)
        path.write_text(''.join(f'{k} = {v}\n' for k,v in fields.items()))
    before=snapshot(dest); calls=[]
    def scan(path,n):
        calls.append((n,digest(path.read_bytes())))
        check(np.loadtxt(path).shape==(3,2),'scanner input malformed')
        r=config.get('residuals',[5e-8]); val=r[min(len(calls)-1,len(r)-1)]
        return {'best':{'scale':config.get('scale',.75),'maximum_residual':val,'energy_pressure_residual':[abs(val),abs(val)],'dilation_residual':[abs(val),abs(val)]}}
    supports=[]
    def record_support(n,p2,target):
        supports.append((n.tolist(),p2.tolist(),target))
        return support(n,p2,target)
    ns=dict(hashlib=hashlib,json=json,math=math,np=np,Path=Path,Background=Background,conversion=conversion,mp=1.,support=record_support,smooth=smooth,scan=scan,ONE=ONE,TWO=TWO,PROMPT=PROMPT)
    source=(ROOT/'finite_cooling_pair_split_tracer_reference.py').read_text()
    start=source.index('def sha('); end=source.index('\ndef indices(',start)
    labels=(ROOT/'export_finite_cooling_class_psd_reference.py').read_text()
    a=labels.index('def labeled_cases('); b=labels.index('\ndef epoch_totals(',a)
    exec(compile(labels[a:b],'labeled_cases_excerpt','exec'),ns)
    exec(compile(source[start:end],'split_tracer_prepare_excerpt','exec'),ns)
    try:
        receipt=ns['prepare'](eos,pair,joined,prompt,dest); outcome='returned'; error=None
    except Exception as e:
        outcome='refused'; receipt=None; error=type(e).__name__+': '+str(e)
    return dict(outcome=outcome,error=error,receipt=receipt,before=before,after=snapshot(dest),changed=snapshot(dest)!=before,scan_calls=calls,support_calls=supports)
class SplitTracerPrepare(unittest.TestCase):
    def test_failed_admission_preserves_destination(self):
        with tempfile.TemporaryDirectory() as d:
            for case,config in CASES.items():
                if case.startswith('valid'): continue
                for existing in (False,True):
                    with self.subTest(case=case,existing=existing):
                        result=run(case,config,Path(d),existing)
                        self.assertEqual(result['outcome'],'refused')
                        self.assertFalse(result['changed'])
    def test_native_psd_paths_refused_before_scan_or_write(self):
        for side in ('prompt','joined'):
            for kind in ('missing','swapped','wrong_name'):
                for existing in (False,True):
                    with self.subTest(side=side,kind=kind,existing=existing), tempfile.TemporaryDirectory() as d:
                        result=run('psd',dict(psd_side=side,psd_kind=kind),Path(d),existing)
                        self.assertEqual(result['outcome'],'refused')
                        self.assertFalse(result['changed'])
                        self.assertFalse(result['scan_calls'])
    def test_pair_identity_refused_before_support_scan_or_write(self):
        for identity in ('instant_only','duplicate_ratio5','swapped_modes','single_mode','wrong_epoch'):
            for existing in (False,True):
                with self.subTest(identity=identity,existing=existing), tempfile.TemporaryDirectory() as d:
                    result=run('identity',dict(identity=identity),Path(d),existing)
                    self.assertEqual(result['outcome'],'refused')
                    self.assertTrue(result['error'].startswith('ValueError:'))
                    self.assertFalse(result['changed'])
                    self.assertFalse(result['scan_calls'])
                    self.assertFalse(result['support_calls'])
    def test_ratio5_selected_independently_of_history_order(self):
        with tempfile.TemporaryDirectory() as d:
            ordered=run('ordered',{},Path(d),False)
            reversed_=run('reversed',dict(identity='reversed_histories'),Path(d),False)
            self.assertEqual(ordered['outcome'],'returned')
            self.assertEqual(reversed_['outcome'],'returned')
            self.assertEqual(ordered['support_calls'],reversed_['support_calls'])
            self.assertEqual(ordered['after'],reversed_['after'])

    def test_valid_fallback_and_serialization(self):
        with tempfile.TemporaryDirectory() as d:
            for case,nodes in (('valid_160',160),('valid_224',224),('valid_320',320)):
                for existing in (False,True):
                    with self.subTest(case=case,existing=existing):
                        result=run(case,CASES[case],Path(d),existing)
                        self.assertEqual(result['outcome'],'returned')
                        receipt=result['receipt']
                        self.assertEqual(receipt['hot_momentum_nodes'],nodes)
                        self.assertEqual(result['after'][RAW],receipt['raw_hot_psd_sha256'])
                        self.assertEqual(result['after'][MAPPED],receipt['mapped_hot_psd_sha256'])
                        self.assertEqual(result['scan_calls'][-1],(nodes,receipt['raw_hot_psd_sha256']))
                        self.assertIn(INI,result['after'])
                        if existing:
                            self.assertEqual(result['before']['unrelated.txt'],result['after']['unrelated.txt'])

if __name__=='__main__': unittest.main()
