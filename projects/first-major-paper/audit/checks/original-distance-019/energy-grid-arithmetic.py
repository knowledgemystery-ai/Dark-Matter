import numpy as np, scipy
from scipy.special import expit,logit
import json
cases=[('fully_collapsed',[0.,1e-9,2e-9],1.),('partly_collapsed',[0.,1e-9,.1],1.),('overflow',[0.,1e308,1.5e308],1.5e308),('near_rest_resolved',[0.,2e-8,4e-8],1.),('finite_grid_overflow_query',[0.,1e307,3e307],1.5e308)]
out={'numpy':np.__version__,'scipy':scipy.__version__,'cases':[]}
for name,q,m in cases:
 with np.errstate(over='ignore'):
  e=np.hypot(q,m)
 valid=bool(np.all(np.isfinite(e)) and np.all(np.diff(e)>0))
 out['cases'].append({'name':name,'grid':[float(x) if np.isfinite(x) else 'inf' for x in e],'valid':valid})
with np.errstate(over='ignore'):
 out['query_overflow']=bool(not np.isfinite(np.hypot(1.5e308,1.5e308)))
# Direct independent barycentric arithmetic, not importing PR31.
q=np.array([0.,.3,.7,1.4,2.2,4.,7.,11.]);m=.1;e=np.hypot(q,m);f=expit(.2-e);p=np.array([0.,.004,.25,.9,1.5,4.,8.,15.,19.,25.,33.]);ep=np.hypot(p,m)
y=np.interp(ep,e,logit(f));sel=ep>e[-1];y[sel]=logit(f[-1])+(ep[sel]-e[-1])*(logit(f[-1])-logit(f[-2]))/(e[-1]-e[-2]);out['FD_max_relative']=float(np.max(abs(expit(y)/expit(.2-ep)-1)))
Ei=np.array([.2,.8,1.5,3.2,4.8]);Ef=np.array([.9,2.2,.4,6.5,3.0]);W=np.array([-.03,.11,.2,-.08,.15]);dn=np.zeros_like(e)
for initial,final,rate in zip(Ei,Ef,W):
 for energy,sign in [(initial,-1),(final,1)]:
  j=np.searchsorted(e,energy)-1;j=max(0,min(j,len(e)-2));alpha=(energy-e[j])/(e[j+1]-e[j]);dn[j]+=sign*rate*(1-alpha);dn[j+1]+=sign*rate*alpha
out['projection']={'number_residual':float(sum(dn)),'grid_energy':float(e@dn),'event_energy':float(W@(Ef-Ei)),'defect':float(e@dn-W@(Ef-Ei))}
print(json.dumps(out,indent=2));assert [x['valid'] for x in out['cases']]==[False,False,False,True,True];assert out['query_overflow'];assert out['FD_max_relative']<1e-13;assert abs(out['projection']['defect'])<1e-13
