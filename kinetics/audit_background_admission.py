"""Targeted class-only replay; no imported native archive dependencies or historical inputs."""
import hashlib, json, os, pathlib, platform, sys, tempfile, warnings
import numpy as np
import scipy
from scipy import constants
from scipy.interpolate import PchipInterpolator
from scipy.special import roots_legendre

def load(path, optimize=-1):
    raw=pathlib.Path(path).read_bytes()
    source=raw.decode()
    ns=dict(np=np,constants=constants,PchipInterpolator=PchipInterpolator,roots_legendre=roots_legendre)
    exec(compile(source[source.index('class Background:'):source.index('\n\ndef summarize')],path,'exec',optimize=optimize),ns)
    return ns,hashlib.sha1(f'blob {len(raw)}\0'.encode()+raw).hexdigest()

def capture(fn):
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter('always')
        try:
            x=np.asarray(fn()); return dict(kind='returned',shape=x.shape,values=[float(v) if np.isfinite(v) else str(v) for v in x.ravel()],finite=bool(np.isfinite(x).all()),warnings=[str(v.message) for v in w])
        except Exception as e: return dict(kind=type(e).__name__,message=str(e),warnings=[str(v.message) for v in w])

with tempfile.TemporaryDirectory() as d:
    table=np.array([[0,3.91,3.36],[1e-6,3.91,3.36],[.001,10.75,10.75],[1,100,100]])
    p=pathlib.Path(d)/'eos.txt'; np.savetxt(p,table)
    cases={}
    for label,path in [('before','original.py'),('after','candidate.py')]:
        ns,blob=load(path); Bg=ns['Background']; bg=Bg(p)
        q=np.array([1e-16,1e-14,1e-12]); mass=86e-9; ai=bg.scale(.001); af=bg.aeq
        def inflated():
            def altered(n):
                x,w=roots_legendre(n); return x,w*100
            ns['roots_legendre']=altered
            try:return bg.streams(q,mass,ai,af,7)
            finally:ns['roots_legendre']=roots_legendre
        def bad_table(mod):
            t=table.copy(); mod(t); temp=pathlib.Path(d)/'bad.txt'; np.savetxt(temp,t)
            return Bg(temp).streams(q,mass,ai,af,7)
        def set_at(t,i,j,v):t[i,j]=v
        valid={
          'default':lambda:bg.streams(q,mass,ai,af,7),
          'order4':lambda:bg.streams(q,mass,ai,af,4),
          'late':lambda:bg.streams(q,mass,af,1.,7),
          'different_mass':lambda:bg.streams(q,5.7e-6,ai,af,7),
          'different_background':lambda:Bg(p,H0=70.,omega_m=.3).streams(q,mass,ai,af,7),
          'empty_batch':lambda:bg.streams(np.array([]),mass,ai,af,7),
          'float32_q':lambda:bg.streams(q.astype(np.float32),mass,ai,af,7),
          'longdouble_q':lambda:bg.streams(q.astype(np.longdouble),mass,ai,af,7),
          'EOS_knot_scale':lambda:bg.scale(.001),
          'EOS_late_radiation':lambda:bg.weighted_radiation(np.array([af,1.])),
        }
        adverse={
          'negative_momentum':lambda:bg.streams(-q,mass,ai,af,7),
          'negative_mass':lambda:bg.streams(q,-mass,ai,af,7),
          'zero_mass':lambda:bg.streams(q,0.,ai,af,7),
          'reverse_scales':lambda:bg.streams(q,mass,af,ai,7),
          'equal_scales':lambda:bg.streams(q,mass,ai,ai,7),
          'NaN_momentum':lambda:bg.streams(np.array([np.nan]),mass,ai,af,7),
          'infinite_momentum':lambda:bg.streams(np.array([np.inf]),mass,ai,af,7),
          'negative_H0':lambda:Bg(p,H0=-67.36).streams(q,mass,ai,af,7),
          'negative_matter':lambda:Bg(p,omega_m=-.1).streams(q,mass,ai,af,7),
          'negative_lambda':lambda:Bg(p,omega_m=1.).streams(q,mass,ai,af,7),
          'negative_temperature':lambda:bg.scale(-1.),
          'negative_radiation_scale':lambda:bg.weighted_radiation(-1.),
          'zero_radiation_scale':lambda:bg.weighted_radiation(0.),
          'negative_initial_scale':lambda:bg.streams(q,mass,-ai,af,7),
          'zero_order':lambda:bg.streams(q,mass,ai,af,0),
          'bool_order':lambda:bg.streams(q,mass,ai,af,True),
          'float_order':lambda:bg.streams(q,mass,ai,af,7.),
          'bool_momentum':lambda:bg.streams(np.array([True]),mass,ai,af,7),
          'two_dim_momentum':lambda:bg.streams(q[:,None],mass,ai,af,7),
          'negative_EOS_degree':lambda:bad_table(lambda t:set_at(t,2,1,-10.75)),
          'duplicate_EOS_temperature':lambda:bad_table(lambda t:set_at(t,2,0,1e-6)),
          'nonfinite_EOS_degree':lambda:bad_table(lambda t:set_at(t,2,2,np.nan)),
          'inflated_quadrature_weights':inflated,
        }
        boundary={'mixed_zero_momentum':lambda:bg.streams(np.r_[0.,q],mass,ai,af,7), 'only_zero_momentum':lambda:bg.streams(np.zeros(3),mass,ai,af,7)}
        residual={'high_temperature_scale':lambda:bg.scale(2.), 'pretable_radiation':lambda:bg.weighted_radiation(np.exp(bg.v[-1])*np.array([.01,.5,1.])),'pretable_stream':lambda:bg.streams(q,mass,bg.scale(2.),af,7)}
        cases[label]={'source_blob':blob, 'valid':{k:capture(f) for k,f in valid.items()}, 'adverse':{k:capture(f) for k,f in adverse.items()}, 'boundary':{k:capture(f) for k,f in boundary.items()},'residual':{k:capture(f) for k,f in residual.items()}}
    old,new=cases['before'],cases['after']
    exact=[k for k,v in old['valid'].items() if v==new['valid'][k] and v['kind']=='returned' and v['finite']]
    bad_rejected=[k for k,v in new['adverse'].items() if v['kind']=='ValueError']
    old_finite=[k for k,v in old['adverse'].items() if v['kind']=='returned' and v['finite']]
    mixed=new['boundary']['mixed_zero_momentum']; zero=new['boundary']['only_zero_momentum']
    # Compare equal-shape batches: BLAS can round differently when adding a row.
    old_ns,_=load('original.py',optimize=1); old_bg=old_ns['Background'](p)
    old_mixed=capture(lambda:old_bg.streams(np.r_[0.,q],mass,ai,af,7))
    boundary_ok=(mixed['kind']=='returned' and mixed['values']==old_mixed['values'] and mixed['values'][0]==0. and not mixed['warnings'] and zero['kind']=='returned' and zero['values']==[0.,0.,0.] and not zero['warnings'])
    report={'environment':{'python':platform.python_version(),'numpy':np.__version__,'scipy':scipy.__version__,'optimized':not __debug__,'OPENBLAS_NUM_THREADS':os.environ.get('OPENBLAS_NUM_THREADS')},'synthetic_eos':table.tolist(),'cases':cases,'same_shape_old_optimized_mixed':old_mixed,'summary':{'valid_total':len(old['valid']),'valid_exact':exact,'adverse_total':len(old['adverse']),'new_ValueError':bad_rejected,'old_finite_adverse':old_finite,'zero_boundary_pass':boundary_ok,'residual_exact':old['residual']==new['residual']}}
    print(json.dumps(report,indent=2,allow_nan=False))
    if len(exact)!=len(old['valid']) or len(bad_rejected)!=len(old['adverse']) or not boundary_ok or old['residual']!=new['residual']:sys.exit(1)
