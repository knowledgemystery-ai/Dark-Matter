"""Independent continuous azimuth: quadratic numerator and two squared factors."""
import numpy as np

from finite_mass_qed_native_transfer_azimuth_bound import RBAR
from finite_mass_qed_transverse_factorized_spinor_reference import denominator
from finite_mass_qed_transverse_real_pauli_reference import transverse_real_pauli


def moments(r,s):
    r,s=np.broadcast_arrays(r,s)
    if not np.isfinite([r,s]).all() or np.any(np.maximum(abs(r),abs(s))>=1):
        raise ValueError('Both azimuth slope magnitudes must be strictly below one')
    u,v=np.sqrt((1-r)*(1+r)),np.sqrt((1-s)*(1+s))
    du,dv=-r/u,-s/v
    A=1+u*v+r*s
    H=u+v
    G=A/(u*v*H)
    Ar=du*v+s
    As=u*dv+r
    Gr=Ar/A-du/u-du/H
    Gs=As/A-dv/v-dv/H
    Crs=(du*dv+1)/A-Ar*As/(A*A)+du*dv/(H*H)
    M2=G*(Gr*Gs+Crs)
    M1=-G*(Gr+Gs)/2-(r+s)*M2/2
    M0=G-(r+s)*M1-r*s*M2
    if np.any(M0<=0) or np.any(M2<=0) or np.any(M0*M2<M1*M1):
        raise ArithmeticError('Positive moments and the Cauchy bound are required')
    return M0,M1,M2


def integrated_average(a,b,d,r,s):
    m0,m1,m2=moments(r,s)
    scale=abs(a*m0)+abs(b*m1)+abs(d*m2)
    mean=a*m0+b*m1+d*m2
    if not np.isfinite(mean).all() or np.any(mean < -2e-12*scale):
        raise ArithmeticError('Required nonnegative reconstructed spin average')
    return np.maximum(mean,0.)


def three_continuous(P,B,K,M,m):
    if P.shape!=B.shape or P.shape[-2:]!=(3,4):
        raise ArithmeticError('Require the same three reflected heavy geometries')
    w,k=K[0],K[3]
    mu2=(w-k)*(w+k)
    if not 0<mu2<4*m*m:
        raise ArithmeticError('Require the same nonsingular timelike transverse branch')
    c=np.sqrt(3.)/2.
    L=mu2+2*denominator(P,M,w,k)
    R=mu2-2*denominator(B,m,w,k)
    if np.any(L<=0) or np.any(R>=0):
        raise ArithmeticError('Wrong real-axis propagator signs')
    def fit(U):
        z=U[:,1]
        s=(U[:,0]-U[:,2])/(2*c*z)
        if np.max(abs((U[:,0]+U[:,2])/(2*z)-1.))>3e-13 or np.any(abs(s)>float(RBAR)+1e-13):
            raise ArithmeticError('Affine azimuth denominator did not close within the active envelope')
        return s,U/z[:,None]
    r,l=fit(L);s,g=fit(R)
    Y=transverse_real_pauli(P,B,K,M,m)*(l*g)**2
    a=Y[:,1]
    b=(Y[:,0]-Y[:,2])/(2*c)
    d=((Y[:,0]+Y[:,2])/2-a)/(c*c)
    avg=integrated_average(a,b,d,r,s)
    return np.repeat(avg[:,None],3,axis=1)
