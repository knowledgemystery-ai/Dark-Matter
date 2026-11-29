"""Audit archived CLASS arrays and finite-volume spectra; no solver rerun.
Pass the directory holding the five named Actions ZIPs as argument.
"""
import sys, json, hashlib, zipfile
from pathlib import Path
import numpy as np

ROOT = Path(sys.argv[1] if len(sys.argv)>1 else '.')
ARCHIVES = {
 'fixed-bath-45625224041.zip': (15028418154,139243501076,'success'),
 'energy-closed-45625224293.zip': (15027668407,139243502298,'success'),
 'early-onset-failed-45625464842.zip': (15028558602,139244348892,'failure'),
 'early-onset-class-45625981547.zip': (15027508607,139246162400,'success'),
 'hierarchy-45625885016.zip': (15027749526,139245823893,'success'),
}
def sha(x): return hashlib.sha256(x).hexdigest()
def m(x): return float(np.max(np.abs(x)))
def moments(s,sp='phi',theta=1.):
 e=np.array(s['edges'])/theta; f=np.array(s['f_'+sp]); g=s['g_'+sp]
 return np.array([g*np.dot(f,np.diff(e**(j+3)))/(2*np.pi**2*(j+3)) for j in range(3)])
def cross(k,r):
 ii=np.flatnonzero((r[:-1]>=.5)&(r[1:]<.5))
 if len(ii)==0: return None
 i=ii[0]; return float(np.exp(np.log(k[i]) + (.5-r[i])/(r[i+1]-r[i])*np.log(k[i+1]/k[i])))
def reldrift(a,b,mask): return m(a[mask]/b[mask]-1)
def rate(k,rec):
 r=np.array(rec['power_ratio']); assert len(k)==len(r) and np.all(np.isfinite(r)) and np.all(r>0)
 h=cross(k,r); h0=rec['half_power_k_per_Mpc']; assert (h is None)==(h0 is None)
 err=0 if h is None else abs(h/h0-1)
 large=k<=.03; assert np.any(large)
 out=dict(n=len(k),min=float(r.min()),min_k=float(k[np.argmin(r)]),half=h,longwave_max=m(r[large]-1),half_rel_error=err)
 for x in (1,10):
  if k[0]<=x<=k[-1] and f'P_ratio_k{x}' in rec:
   value=float(np.interp(np.log(x),np.log(k),r)); out[f'P{x}']=value; out[f'P{x}_abs_error']=abs(value-rec[f'P_ratio_k{x}'])
 assert err<1e-12 and out['longwave_max']<.05
 assert all(v<1e-12 for key,v in out.items() if key.endswith('_abs_error'))
 if h is None: assert out['min']>.5
 return out

a={}; alltrans={}; allspec={}; manifest={}; spectral_checks={}; runs={}; diagnostics={}
for file,(artifact,job,status) in ARCHIVES.items():
 raw=(ROOT/file).read_bytes(); run=file.rsplit('-',1)[1][:-4]
 with zipfile.ZipFile(ROOT/file) as z:
  assert z.testzip() is None
  a[run]={name:json.loads(z.read(name)) for name in z.namelist()}
  manifest[run]=dict(artifact_id=artifact,job_id=job,status=status,archive=file,bytes=len(raw),sha256=sha(raw),members={name:sha(z.read(name)) for name in z.namelist()})
 for name,obj in sorted(a[run].items(), key=lambda item: not isinstance(item[1],list)):
  if isinstance(obj,list):
   assert len(obj)==1
   row=obj[0]; s=row['frozen_cell_spectrum']; n,E,Q=moments(s); n2,_,_=moments(s,'chi2'); f=row['final']
   er=m(np.array([n/f['number'],E/n/f['mean_q'],np.sqrt(Q/n)/f['rms_q'],n2/n])-1)
   assert er<1e-12 and min(s['f_phi'])>=0 and min(s['f_chi2'])>=0 and max(s['f_chi2'])<=1
   spectral_checks[run+'/'+name]=dict(n=int(row['n']),number=n,mean=E/n,rms=np.sqrt(Q/n),phi_chi_number_rel=n2/n-1,max_final_moment_rel_error=er,max_phi=max(s['f_phi']),max_chi2=max(s['f_chi2']),omega=f.get('omega_phi_h2_m86',f.get('omega_phi_h2_m86_g106p75')),theta=s.get('theta_freezeout',1.),hot_fraction=f['hot_fraction_q_gt_0p1'])
   allspec[run+'/'+name]=s
  if isinstance(obj,dict) and 'k_per_Mpc' in obj:
   k=np.array(obj['k_per_Mpc']); assert np.all(np.diff(k)>0) and np.all(k>0)
   if 'runs' in obj:
    rrs={tag:{z:rate(k,r) for z,r in rr['ratios'].items()} for tag,rr in obj['runs'].items()}
    compare={}
    for z in ('0.0','5.0'):
     lo,hi=(obj['runs'][tag]['ratios'][z] for tag in ('full_l30','full_l45')); v,w=(np.array(t['power_ratio']) for t in (lo,hi)); mask=k<=min(lo['half_power_k_per_Mpc'],hi['half_power_k_per_Mpc']); q=dict(half_shift=abs(lo['half_power_k_per_Mpc']/hi['half_power_k_per_Mpc']-1),max_pre_half_drift=reldrift(v,w,mask),max_all_drift=reldrift(v,w,k>0)); assert m(np.array([q[key]-obj['checks'][z][key] for key in q]))<1e-12
     compare[z]=q
    runs[run+'/'+name]=dict(grid=[float(k[0]),float(k[-1]),len(k)],curves=rrs,hierarchy_checks=compare)
    alltrans[run+'/'+name]=obj
   elif obj.get('results') and 'CLASS' in obj['results'][0]:
    rrs={}; compare={}; export_error=0.
    for row in obj['results']:
     n=row['n']; tag=str(n); rr=row['CLASS']['ratios']; alt=row['alternate_CLASS']['ratios']; rrs[tag]={}
     match=[v for key,v in allspec.items() if key.startswith(run+'/') and key.endswith(str(n)+'.json')]; assert len(match)==1
     s=match[0]; mom=moments(s,theta=s.get('theta_freezeout',1.))
     for typ in ('export','alternate_export'):
      ex=row[typ]; e=m(np.array([ex['raw_number'],ex['raw_energy'],ex['raw_q2']])/mom-1); export_error=max(export_error,e); assert e<1e-12
      sums=np.array([sum(c[key] for c in ex['components']) for key in ('number','energy','q2')]); assert m(sums/mom-1-np.array(ex['moment_relative_errors']))<1e-12
     for z,rec in rr.items():
      h=rec['half_power_k_per_Mpc']; v,w=(np.array(t['power_ratio']) for t in (rec,alt[z])); mask=k<=min(10,h or 10); q=reldrift(w,v,mask); prev=row.get('comparisons',row.get('partition_and_sampling_comparison'))[z]; p=prev.get('partition_drift_before_half',prev.get('max_relative_difference_before_half')); assert abs(q-p)<1e-12
      rrs[tag][z]=dict(primary=rate(k,rec),alternate=rate(k,alt[z]),partition_prehalf=q)
     if row.get('fluid_diagnostic'):
      diag=row['fluid_diagnostic']; d=np.array(diag['ratios']['default']); no=np.array(diag['ratios']['no_fluid']); diagnostics[run+'/'+name]=dict(k=diag['k_per_Mpc'],default=d.tolist(),no_fluid=no.tolist(),no_fluid_over_default_minus_one=(no/d-1).tolist())
    if len(obj['results'])==2:
     for z in obj['results'][0]['CLASS']['ratios']:
      lo,hi=(row['CLASS']['ratios'][z] for row in obj['results']); v,w=(np.array(t['power_ratio']) for t in (lo,hi)); hs=[lo['half_power_k_per_Mpc'],hi['half_power_k_per_Mpc']]; mask=k<=min(hs) if hs[0] is not None and hs[1] is not None else k>0
      compare[z]=dict(mesh_prehalf=reldrift(v,w,mask),mesh_all=reldrift(v,w,k>0),half_shift=abs(hs[0]/hs[1]-1) if hs[0] is not None and hs[1] is not None else None)
    runs[run+'/'+name]=dict(grid=[float(k[0]),float(k[-1]),len(k)],curves=rrs,mesh_checks=compare,raw_export_moment_rel_error=export_error)
    alltrans[run+'/'+name]=obj
# Same grids and physical count weights, failed vs successful history.
restart={}
for n in (320,480):
 name=f'early{n}.json'; old=allspec['45625464842/'+name]; new=allspec['45625981547/'+name]; e=np.array(old['edges']); en=np.array(new['edges']); edrift=m(e/en-1); assert edrift<1e-14 and e[0]==en[0] and e[-1]==en[-1]; w=np.diff(e**3)/3
 restart[str(n)]={sp:float(np.dot(w,np.abs(np.array(old['f_'+sp])-np.array(new['f_'+sp])))/np.dot(w,new['f_'+sp])) for sp in ('phi','chi2')}
 restart[str(n)]['relative_edge_drift']=edrift
receipt=dict(scope='Independent audit of archived arrays only; not a new CLASS run, physical production validation or observational likelihood.',manifest=manifest,spectral_checks=spectral_checks,transfer_checks=runs,fluid_diagnostic=diagnostics,failed_to_successful_weighted_L1=restart)
(ROOT/'round007-class-archive-audit.json').write_text(json.dumps(receipt,indent=2,allow_nan=False)+'\n')
print(json.dumps(dict(spectra=len(spectral_checks),max_spectrum_error=max(x['max_final_moment_rel_error'] for x in spectral_checks.values()),max_export_error=max(x.get('raw_export_moment_rel_error',0) for x in runs.values()),n_curves=sum((len(r['curves'])*2 if 'hierarchy_checks' in r else len(r['curves'])*4) for r in runs.values()),restart=restart,results={key:dict(grid=r['grid'],mesh=r.get('mesh_checks',r.get('hierarchy_checks')),z5={n:(v['5.0'].get('primary',v['5.0'])) for n,v in r['curves'].items()}) for key,r in runs.items()},fluid_diagnostic=diagnostics),indent=2))
