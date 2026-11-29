import argparse,gzip,json
from pathlib import Path
from hashlib import sha256
from scipy.special import expit
import numpy as np
from numpy.polynomial.legendre import leggauss


def run(path,reference_expansion=None):
    blob=path.read_bytes()
    raw=gzip.decompress(blob) if path.suffix=='.gz' else blob
    a=json.loads(raw)
    e=a['endpoint_profile']
    q=np.array(e['comoving_pivots'])
    m=e['fermion_mass']
    D=e['dark_chart_D0']
    terminal=e['terminal_expansion']
    scale=terminal if reference_expansion is None else reference_expansion
    if not np.isfinite(scale) or scale<terminal:
        raise ValueError("Reference expansion must be the same or later than the recorded state")
    ds=D*np.exp(-scale)
    norm=2*D**3/(np.pi*np.pi)
    def weights(q):
        p=ds*q
        E=np.hypot(m,p)
        v2=(p/E)**2
        return np.stack((np.ones_like(q),E,p*p/(3*E),v2,v2*v2),axis=-1)
    def free(n,limit):
        x,w=leggauss(n)
        x=(x+1)*limit/2.
        xw=(norm*limit/2)*w*x*x*expit(e['initial_eta']-np.hypot(m,D*x)/D)
        return xw@weights(x)
    B=free(256,96.)
    B1=free(320,112.)
    np.testing.assert_allclose(B,B1,rtol=2e-13,atol=0)
    pmap=weights(q)
    edge=np.r_[0.,(q[:-1]+q[1:])/2,q[-1]]
    z,w=leggauss(8)
    nodes=(edge[:-1,None]+edge[1:,None])/2+(edge[1:,None]-edge[:-1,None])/2*z
    v=norm*(edge[1:,None]-edge[:-1,None])*w/2*nodes*nodes
    basis=np.einsum('ij,ijk->ik',v,weights(nodes))/np.array(e['control_volume'])[:,None]
    # F(q) <= exp(eta - q) and E(q) <= m + d_phys*q.
    qmax=q[-1]
    q2tail=np.exp(e['initial_eta']-qmax)*(qmax*qmax+2*qmax+2)
    q3tail=np.exp(e['initial_eta']-qmax)*(qmax**3+3*qmax**2+6*qmax+6)
    free_tail_bound=norm*np.array([q2tail,m*q2tail+ds*q3tail,ds*q3tail/3,q2tail,q2tail])

    cell_n=np.asarray(e['trajectories'][0]['cell_number_increment'])
    finite=cell_n@pmap
    frozen=np.asarray(e['frozen_trajectory']['cell_number_increment'])@pmap
    assert np.all(np.isfinite(finite)) and np.min(B+finite)>0
    def ratios(B): return [float(np.sqrt(B[3]/B[0])),float(B[4]/B[0]),float(B[2]/B[1])]
    return dict(raw_sha256=sha256(raw).hexdigest(),radial=a['radial'],terminal_expansion=terminal,reference_expansion=scale,
        ratio_names=['rms_v','mean_v4','P_over_rho'],names=['comoving number','comoving energy','comoving pressure','number weighted v2','number weighted v4'],
        free=B.tolist(),frozen_increment=frozen.tolist(),finite_increment=finite.tolist(),
        increment_over_free=(finite/B).tolist(),
        piecewise_constant_minus_pivot_over_retained=((cell_n@basis-finite)/finite).tolist(),
        free_tail_bound_relative_to_free=(free_tail_bound/B).tolist(),finite_feedback_over_total=((finite-frozen)/(B+finite)).tolist(),
        actual_speed_and_pressure=ratios(B+finite),free_speed_and_pressure=ratios(B))


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('path',type=Path)
    print(json.dumps(run(p.parse_args().path),indent=2,allow_nan=False))
