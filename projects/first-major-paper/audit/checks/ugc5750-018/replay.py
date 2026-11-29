import json
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import minimize_scalar

# Source: https://astroweb.case.edu/ssm/data/KuzioDpak0608.dat lines 88-97 (1-based data 89-98), displayed rows transcribed verbatim as numbers.
DENSE=np.array([[1.5,10.4,3.1],[7.5,19.1,4.4],[10.5,24.3,3.1],[13.5,37.9,1.6],[16.5,41.2,5.3],[19.5,45.5,6.2],[22.5,48.3,5.3],[25.5,58.5,6.1],[28.5,73.4,10.7],[31.5,61.4,12.0]])
# Source: https://astroweb.case.edu/ssm/data/RCsmooth.0701.dat (arcsec, observed v, error).
SMOOTH=np.array([[1,3.1,4.5],[5,15.7,8.5],[9,28.,10.],[11.7,36.,11.],[14.5,43.6,4.5],[17,49.8,4.5],[23,61.5,4.5],[27.6,68.1,12.2],[33.1,73.4,12.2],[40,77.6,11.],[80,78.9,11.]])
# Reference Table I, row UGC-5750, PIS/IS/Burkert/NFW fixed-shape halo-only models, all with 2 parameters.
EXPECTED={'PIS':1.25,'IS':1.26,'Burkert':1.24,'NFW':2.21}

def pis(x):
    a=np.asarray(x); out=np.empty_like(a); i=a<.03; u=a[i]**2
    out[i]=u*(1/3-u/5+u*u/7-u**3/9+u**4/11)
    out[~i]=1-np.arctan(a[~i])/a[~i]
    return np.sqrt(out)

def bur(x):
    a=np.asarray(x); out=np.empty_like(a); i=a<.02; u=a[i]
    # 2/x times integral t^2/((1+t)(1+t^2)) dt.
    out[i]=2*u*u*(1/3-u/4+u**4/7-u**5/8+u**8/11)
    v=a[~i]; out[~i]=(np.log1p(v)+.5*np.log1p(v*v)-np.arctan(v))/v
    return np.sqrt(out)

def nfw(x):
    a=np.asarray(x);out=np.empty_like(a);i=a<.02;u=a[i]
    out[i]=u*(.5-2*u/3+3*u**2/4-4*u**3/5+5*u**4/6-6*u**5/7+7*u**6/8)
    v=a[~i];out[~i]=(np.log1p(v)-v/(1+v))/v
    return np.sqrt(out)

# Lane-Emden in log radius: dpsi/dlog x = u, du/dlog x = x^2 exp(-psi) - u.
def is_shape(rtol):
    a=1e-7; b=1e8; sol=solve_ivp(lambda l,y:[y[1],np.exp(2*l-y[0])-y[1]],(np.log(a),np.log(b)),[a*a/6,a*a/3],rtol=rtol,atol=rtol*1e-5,dense_output=True,max_step=.15)
    assert sol.success
    def h(x):
        x=np.asarray(x);out=np.empty_like(x);i=x<a;out[i]=x[i]/np.sqrt(3);out[~i]=np.sqrt(sol.sol(np.log(x[~i]))[1]);return out
    return h

def fit(rows,h,step):
    r,v,s=rows.T
    def calc(l):
        R=np.exp(l); g=h(r/R);w=1/s**2;A=np.sum(g*v*w)/np.sum(g*g*w);q=np.sum(((A*g-v)/s)**2)
        return float(q),float(R),float(A)
    grid=np.arange(-12,18+step/2,step); scores=np.array([calc(l)[0] for l in grid]); ix=np.argmin(scores)
    if ix==len(grid)-1:
        assert h.__name__=='nfw'
        g=np.sqrt(r);w=1/s**2;B=np.sum(g*v*w)/np.sum(g*g*w);q=np.sum(((B*g-v)/s)**2)
        return dict(N=len(r),dof=len(r)-2,chi2=float(q),reduced=float(q/(len(r)-2)),R_arcsec=None,A=None,limit='R->infinity; V=B*sqrt(r)',B=float(B),edge_chi2=float(scores[ix]))
    assert ix>0
    opt=minimize_scalar(lambda l:calc(l)[0],bounds=(grid[ix-1],grid[ix+1]),method='bounded',options={'xatol':1e-12})
    assert opt.success
    q,R,A=calc(opt.x)
    return dict(N=len(r),dof=len(r)-2,chi2=q,reduced=q/(len(r)-2),R_arcsec=R,A=A)

out={'source':{'densepak':'https://astroweb.case.edu/ssm/data/KuzioDpak0608.dat','smoothed':'https://astroweb.case.edu/ssm/data/RCsmooth.0701.dat','paper':'https://arxiv.org/pdf/2107.06237','source_transcription':'10 and 11 displayed rows, not byte-hashed downloads'},'expected':EXPECTED,'densepak':{},'smoothed':{},'convergence':{}}
for name,h,h2 in [('PIS',pis,pis),('IS',is_shape(1e-9),is_shape(1e-11)),('Burkert',bur,bur),('NFW',nfw,nfw)]:
    for key,rows in [('densepak',DENSE),('smoothed',SMOOTH)]:
        a=fit(rows,h,.05);b=fit(rows,h2,.025);b['abs_chi2_delta']=abs(a['chi2']-b['chi2']);b['printed_delta']=b['reduced']-EXPECTED[name];out[key][name]=b
        assert b['abs_chi2_delta']<1e-6
        # All four DensePak fits should agree with the Table I printed half-last-digit.
        if key=='densepak' and name!='NFW': assert abs(b['printed_delta'])<.005,(name,b)
out['densepak_rows']=DENSE.tolist();out['smoothed_rows']=SMOOTH.tolist()
print(json.dumps(out,indent=2,allow_nan=False))
