"""Finite late bath and momentum feedback with an exactly redshifting scalar spectator."""
import argparse
from functools import lru_cache, partial
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.optimize import brentq
from scipy.special import expit, logit

from fd_portal_collisionless_hubble_weight import free_background
from fd_portal_combined_entropy_split_expansion import CombinedExpansion
from fd_portal_lepton_nullcline_cross import PositivePortal
from fd_portal_pair_elastic_mixed_tangent import elastic_rows,leptons,mchi,redistrib
from fd_portal_pair_projection_core import project
from fd_portal_qcd_window_switch_off import EOS
from fd_portal_redshifted_shape_vs_fd import PIN
from fd_portal_pair_projection_probe import event_arrays
from fd_portal_tabulated_entropy_split_expansion import hubble
from sm_dark_entropy_exchange_reference import StandardModel
from fd_portal_nonthermal_extended_eos import ExtendedEOS,recover_with_safe_bracket
from fd_portal_elastic_reciprocal_box import load_witness,elastic_factors
from fd_portal_contact_reference import (ContactPortal,elastic_rows_contact,LinearTransferPortal,
    elastic_rows_linear_transfer,ContactMatchedMassPortal,elastic_rows_mass_scaled,mediator,
    QuadraticTransferPortal,elastic_rows_quadratic_transfer)


def recover_visible_temperature(sm,T,entropy_shift_density):
    target=sm.state(T)[2]+entropy_shift_density
    return brentq(lambda x:sm.state(x)[2]-target,T*.95,T*1.05,xtol=2e-15)


def occupation_at_events(q,baseline,pivots,profile,shape,interpolation="occupation"):
    """Check rather than clip the actual dark Fermi factors on retained events."""
    q=np.asarray(q)
    f=baseline.copy()
    if profile is not None:
        delta=np.interp(q.ravel(),pivots,profile).reshape(shape)
        if interpolation=="logit":
            if not np.isfinite(profile).all():
                raise ArithmeticError("Non-finite logit profile")
            f=expit(logit(f)+delta)
        elif interpolation=="occupation":
            f+=delta
        else:
            raise ValueError("Unknown interpolation")
    if np.any((q<=pivots[-1])&((f<0.)|(f>1.)|(~np.isfinite(f)))):
        raise ArithmeticError('Actual Pauli factor outside [0,1]')
    return f


def q_grid(n,limit):
    """Change the edge at fixed asinh(q/3) spacing below the common edge."""
    if not np.isfinite(limit) or not 32<=limit<=112:
        raise ValueError("Support sweep is allowed only on 32 <= q_max <= 112")
    a=np.arcsinh(64/3)
    q=3*np.sinh(np.linspace(0,a,n+1))
    if limit==64:
        return q
    if limit<64:
        return np.r_[q[q<limit],limit]
    h=a/n
    amax=np.arcsinh(limit/3)
    extra=a+h*np.arange(1,int(np.floor((amax-a)/h))+1)
    new=3*np.sinh(extra[extra<amax-1e-13])
    return np.r_[q,new,limit]


def resolve_rates(rate_one,rates):
    if rates is None:
        return (1,) if rate_one else (1,2,4)
    if rate_one or not rates or not all(np.isfinite(x) and 0<x<=4 for x in rates):
        raise ValueError("Choose either --rate-one or a finite rate ladder with 0 < rates <= 4")
    if sorted(set(rates))!=list(rates):
        raise ValueError("Rate multipliers must be distinct and strictly increasing")
    return tuple(rates)


def run(eos,restart,n=128,segments=8,fine=False,rate_one=False,interpolation="occupation",q_max=64.,pair_refine=False,elastic_refine=False,flavor_audit=False,channels="both",rates=None,warm_thresholds=None,warm_width=.18,stop_temperature=.0107,extra_panels=12,observe_at_stop=False,extend_eos=False,export_profile=False,elastic_witness=None,witness_strength=0.,contact_mode="none",linear_transfer_mode="none",mediator_scale=1.,quadratic_transfer_mode="none",pair_no_spin_l2=False,pair_visible_classical=False,elastic_visible_classical=False,pair_exact_support_angle=False,elastic_exact_support_angle=False):
    if contact_mode not in ("none","pair","elastic","both"):
        raise ValueError("Unknown contact control")
    if linear_transfer_mode not in ("none","pair","elastic","both"):
        raise ValueError("Unknown linear transfer control")
    if quadratic_transfer_mode not in ("none","pair","elastic","both"):
        raise ValueError("Unknown quadratic transfer control")
    selected=sum(x!="none" for x in (contact_mode,linear_transfer_mode,quadratic_transfer_mode))
    if selected>1:
        raise ValueError("Choose a single alternative propagator approximation")
    if not .95<=mediator_scale<=1.05:
        raise ValueError("Declared comparison is confined to a ±5% mass interval")
    if mediator_scale!=1. and selected:
        raise ValueError("Vary the exact mass or change the propagator approximation, not both")
    if elastic_visible_classical and (selected or mediator_scale!=1. or channels=="pair" or elastic_witness is not None):
        raise ValueError("Classical elastic control requires unmodified elastic propagator and retained elastic events")
    box=None
    if elastic_witness is not None:
        if q_max!=64. or channels=="pair":
            raise ValueError("Box witness is for the retained elastic q<=64 calculation only")
        box=load_witness(elastic_witness,witness_strength,include_basis=True)
    elif witness_strength!=0.:
        raise ValueError("Witness strength requires a witness file")
    floor=.0085 if extend_eos else .0098
    if not floor<=stop_temperature<=.0107 or extra_panels<2:
        raise ValueError("Stop within the valid EOS interval and supply at least two appended panels")
    if elastic_exact_support_angle and (channels=="pair" or selected or mediator_scale!=1. or elastic_witness is not None):
        raise ValueError("Exact elastic angular cutoff requires original elastic propagator and elastic events")
    if pair_exact_support_angle and channels=="elastic":
        raise ValueError("Exact pair angular cutoff requires pair events")
    if pair_visible_classical and (pair_no_spin_l2 or channels=="elastic"):
        raise ValueError("The pair classical control removes spin L2 intrinsically and requires pair events")
    thresholds=(32.,) if warm_thresholds is None else tuple(warm_thresholds)
    if not thresholds or any(not 0<t<=q_max for t in thresholds):
        raise ValueError("Require warm thresholds inside or at the edge of the retained support")
    if list(thresholds)!=sorted(set(thresholds)) or not 0<warm_width<=1:
        raise ValueError("Require unique increasing thresholds and 0 < warm width <= 1")
    if channels not in ("both","pair","elastic"):
        raise ValueError("Unrecognized channel selection")
    if interpolation not in ("occupation","logit"):
        raise ValueError("Unknown interpolation")
    if min(n,segments)<2:
        raise ValueError('Require at least two radial and time intervals')
    for p,h in ((eos,EOS),(restart,PIN)):
        if sha256(p.read_bytes()).hexdigest()!=h:
            raise ValueError('Require exact held-state inputs')
    _,T0,e0,l0,*_=json.loads(restart.read_bytes())['live'][-1]
    sm=ExtendedEOS(eos) if extend_eos else StandardModel(eos)
    recover=recover_with_safe_bracket if extend_eos else recover_visible_temperature
    orders,pc,nodes,eo,ec=((21,52,40),75.,192,28,42.) if fine else ((17,44,32),70.,168,22,35.)
    if pair_refine or elastic_refine:
        if not fine:
            raise ValueError("Refinement contrasts require fixed fine caps and background")
        if pair_refine:
            orders=(25,60,48)
        if elastic_refine:
            eo=36
    kernel=ContactPortal if contact_mode in ("pair","both") else PositivePortal
    eps_elastic=elastic_rows_contact if contact_mode in ("elastic","both") else elastic_rows
    if linear_transfer_mode in ("pair","both"):
        kernel=LinearTransferPortal
    if linear_transfer_mode in ("elastic","both"):
        eps_elastic=elastic_rows_linear_transfer
    if quadratic_transfer_mode in ("pair","both"):
        kernel=QuadraticTransferPortal
    if quadratic_transfer_mode in ("elastic","both"):
        eps_elastic=elastic_rows_quadratic_transfer
    if elastic_visible_classical:
        eps_elastic=partial(elastic_rows,visible_classical=True)
    if mediator_scale!=1.:
        portal=ContactMatchedMassPortal(orders,tail=pc,mass_scale=mediator_scale)
        def eps_elastic(T,D,m,eo,ec):
            return elastic_rows_mass_scaled(T,D,m,eo,ec,mediator_scale)
    else:
        portal=kernel(orders,tail=pc)
    bg=CombinedExpansion(sm,portal,nodes)
    upper_bg=CombinedExpansion(sm.original,portal,nodes) if extend_eos else bg
    D0=np.exp(l0)
    if mediator_scale!=1. and 2*np.hypot(mchi,D0*q_max)>=mediator*min(1.,mediator_scale):
        raise ValueError("Retained pair support must stay below both finite masses")
    s0=sm.state(T0)[2]
    old_bracket_end=np.log(s0/sm.state(.0098)[2])/3
    original_end=np.log(s0/sm.state(.0107)[2])/3
    end=np.log(s0/sm.state(stop_temperature)[2])/3
    observable_end=end if observe_at_stop else original_end
    extension=(stop_temperature<.0107)
    checkpoint={}
    terminal_profiles={}
    time_grid=np.linspace(0,original_end,segments+1)
    if extension:
        time_grid=np.r_[time_grid,np.linspace(original_end,end,extra_panels+1)[1:]]
    original_n=n
    q=q_grid(n,q_max)
    n=len(q)-1
    nobs=2+len(thresholds)
    end_obs=n+2+nobs
    budget_size=6*nobs if flavor_audit else 0
    columns=["number","endpoint kinetic",*[f"smooth q>{t:g} endpoint kinetic" for t in thresholds]]
    edge=np.r_[0.,(q[:-1]+q[1:])/2,q_max]
    volume=2*D0**3/(3*np.pi**2)*np.diff(edge**3)
    base_occ=expit(e0-np.hypot(mchi,D0*q)/D0)

    base_logits=logit(base_occ) if interpolation=="logit" else None

    def mapq(E,x):
        return np.sqrt(np.maximum((E-mchi)*(E+mchi),0.))*np.exp(x)/D0

    def dark(E,x):
        return expit(e0-np.hypot(mchi,D0*mapq(E,x))/D0)

    def observ(E,x):
        qq=mapq(E,x)
        p=D0*qq*np.exp(-observable_end)
        K=p*p/(np.hypot(mchi,p)+mchi)
        return np.stack((np.ones_like(E),K,*(K*expit(np.log(np.maximum(qq,1e-200)/t)/warm_width)
            for t in thresholds)),axis=-1)

    @lru_cache(maxsize=256)
    def bgat(x):
        clock=upper_bg if x<=old_bracket_end else bg
        T,_,l=clock.drift_chart([T0,e0,l0],x)
        return T,np.exp(l),free_background(x,D0,e0,168,96.)[1],sm.state(T)

    def local(x,T,D,H,profile=None):
        piv=np.hypot(mchi,D0*q*np.exp(-x))
        def depo(E,w):
            ok,ks,us=project(E,piv)
            ans=np.zeros_like(q)
            for k,u in zip(ks,us,strict=True):
                ans+=np.bincount(k.ravel(),weights=(w*u*ok).ravel(),minlength=len(q))
            return ans
        def actual(E):
            return occupation_at_events(mapq(E,x),dark(E,x),q,profile,E.shape,interpolation)
        groups=np.zeros((6,nobs)) if flavor_audit else None
        if channels!="elastic":
            events=event_arrays(portal,T,D,by_flavor=flavor_audit,spin_l2=not (pair_no_spin_l2 or pair_visible_classical),
                                visible_classical=pair_visible_classical,
                                energy_ceiling=piv[-1] if pair_exact_support_angle else None)
            ea,eb,U,R=events[:4]
            f,g=actual(ea),actual(eb)
            keep=(ea<=piv[-1])&(eb<=piv[-1])
            w=(U*(1-f)*(1-g)-R*f*g)*keep
            jout=depo(ea,w)+depo(eb,w)
            measure=observ(ea,x)+observ(eb,x)
            obs=w@measure
            if flavor_audit:
                for flavor,(UF,RF) in enumerate(events[4]):
                    contribution=(UF*(1-f)*(1-g)-RF*f*g)*keep
                    groups[flavor]=contribution@measure
            source=abs(w@(ea+eb))
            direct=w@(ea+eb)
        else:
            jout=np.zeros_like(q)
            obs=np.zeros(nobs)
            source=direct=0.
        elastic_cap=dict(energy_ceiling=piv[-1]) if elastic_exact_support_angle else {}
        for flavor,m in enumerate(leptons if channels!="pair" else ()):
            for E,W in eps_elastic(T,D,m,eo,ec,**elastic_cap):
                h=actual(E)
                keep=E<=piv[-1]
                if box is not None:
                    W=W*elastic_factors(mapq(E,x),box[0],box[1][flavor],box[3])
                z=redistrib(W*h[:,:,None]*(1-h[:,None,:])*(keep[:,:,None]&keep[:,None,:]))
                jout+=depo(E,z)
                d_obs=np.einsum('ij,ijk->k',z,observ(E,x))
                obs+=d_obs
                if flavor_audit:
                    if abs(d_obs[0])>5e-14*max(abs(z).sum(),1e-290):
                        raise ArithmeticError("Elastic flavor changed dark number")
                    groups[3+flavor]+=d_obs
                v=np.sum(z*E)
                direct+=v
                source+=abs(v)
        if abs(jout@piv-direct)>8e-13*max(source,1e-290):
            raise ArithmeticError('Direct collision heat does not match projected energy')
        scale=np.exp(3*x)/H
        if flavor_audit:
            scale_check=np.maximum(abs(groups).sum(axis=0),1e-290)
            if np.max(abs(groups.sum(axis=0)-obs)/scale_check)>2e-11:
                raise ArithmeticError("Direct independent total does not reclose flavor budget")
        return jout*scale,obs*scale,(jout@piv)*scale,scale*groups.ravel() if flavor_audit else []

    @lru_cache(maxsize=256)
    def frozen(x):
        T,D,r,b=bgat(x)
        return local(x,T,D,hubble(b[0],r))

    def rhs(x,y,lam,feedback):
        T0,D,r,vis=bgat(x)
        if feedback:
            ent=y[n+1]
            T=recover(sm,T0,ent*np.exp(-3*x))
            e=np.hypot(mchi,D0*q*np.exp(-x))
            vh=sm.state(T)
            H=hubble(vh[0],r+np.exp(-3*x)*(y[:n+1]@e))
            profile=y[:n+1]/volume
            f=base_occ+profile
            if np.any((f<0.)|(f>1.)):
                raise ArithmeticError('Grid occupation outside [0,1]')
            if interpolation=="logit":
                if np.any((f<=0.)|(f>=1.)):
                    raise ArithmeticError("Logit interpolation needs strictly interior knot occupations")
                profile=logit(f)-base_logits
            j,o,Q,audit=local(x,T,D,H,profile)
            Ws=3*np.exp(3*x)*(vh[1]-vis[1])
            Wd=y[:n+1]@((D0*q*np.exp(-x))**2/e)
        else:
            T=T0; j,o,Q,audit=frozen(x)
            Ws=Wd=0.
        return np.r_[lam*j,-lam*Q/T,lam*o,lam*np.asarray(audit),Ws,Wd,lam*Q]

    def trajectory(lam,feedback):
        y=np.zeros(end_obs+budget_size+3)
        history=[]
        minimum=1.; maximum=0.; ndef=0.
        x=time_grid
        for step,(a,b) in enumerate(zip(x[:-1],x[1:],strict=True),start=1):
            h=b-a
            y1=y+h*rhs(a,y,lam,feedback)
            y2=.75*y+.25*(y1+h*rhs(b,y1,lam,feedback))
            y=y/3+2*(y2+h*rhs((a+b)/2,y2,lam,feedback))/3
            if extension and step==segments:
                checkpoint[lam,feedback]=dict(x=float(b),original_observables=y[n+2:end_obs].tolist(),
                    visible_entropy_shift=float(y[n+1]),transferred_heat=float(y[-1]))
            if flavor_audit and step in (segments//2,segments,len(x)-1):
                history.append(dict(x=b,total=y[n+2:end_obs].tolist(),
                       groups=y[end_obs:-3].reshape(6,nobs).tolist()))
            if feedback:
                f=base_occ+y[:n+1]/volume
                if np.any((f<0.)|(f>1.)):
                    raise ArithmeticError('Accepted grid occupation outside [0,1]')
                minimum=min(minimum,float(f.min()))
                maximum=max(maximum,float(f.max()))
                if channels=="elastic":
                    ndef=max(ndef,float(max(abs(y[:n+1].sum()),abs(y[n+2]))))
                else:
                    ndef=max(ndef,float(abs(y[:n+1].sum()/y[n+2]-1.)))
        T,D,r,vis=bgat(end)
        if feedback:
            S=y[n+1]
            T1=recover(sm,T,S*np.exp(-3*end))
            U_s=np.exp(3*end)*(sm.state(T1)[0]-vis[0])
            U_d=y[:n+1]@np.hypot(mchi,D0*q*np.exp(-end))
            error=np.array([(U_s+y[-3]+y[-1])/y[-1],(U_d+y[-2]-y[-1])/y[-1]])
        else:
            error=np.zeros(2)
            T1=T
        if export_profile:
            terminal_profiles[lam,feedback]=dict(cell_number_increment=y[:n+1].tolist(),
                reference_observables=y[n+2:end_obs].tolist(),
                visible_entropy_shift=float(y[n+1]),transferred_heat=float(y[-1]),
                dark_pressure_work=float(y[-2]),visible_pressure_work=float(y[-3]))
        return y[n+2:end_obs],error.tolist(),T1/T-1,dict(
            min_grid_occupation=minimum,max_grid_occupation=maximum,**({"elastic_number_absolute":ndef} if channels=="elastic" else {"number_ledger_relative":ndef})),history
    base,_,_,_,base_history=trajectory(1.,False)
    multipliers=resolve_rates(rate_one,rates)
    all_=[trajectory(x,True) for x in multipliers]
    den=base.copy()
    if channels=="elastic":
        den[0]=1.
    diff=np.stack([(z-x*base)/(x*x*den) for x,(z,_,__,___,____) in zip(multipliers,all_,strict=True)]).tolist()
    if channels=="elastic":
        for row in diff:
            row[0]=None
    result=dict(scope='Finite visible entropy, Friedmann rate and Pauli evolution over retained shells with a free scalar spectator.',
                eos_sha256=EOS,restart_sha256=PIN,segments=segments,radial=n,original_radial=original_n,q_max=q_max,pair_orders=list(orders),elastic_order=eo,
                interpolation=interpolation,multipliers=list(multipliers),columns=columns,
                frozen_increment=base.tolist(),finite_increment=[z.tolist() for z,_,__,___,____ in all_],
                relative_response_over_rate_squared=diff,channels=channels,
                endpoint_visible_relative_temperature_change=[t for _,__,t,___,____ in all_],
                energy_closure_relative_to_transferred_heat=[e for _,e,__,___,____ in all_],
                final_and_accepted_state_checks=[v for _,__,___,v,____ in all_] )
    if contact_mode!="none":
        result.update(contact_mode=contact_mode)
    if linear_transfer_mode!="none":
        result.update(linear_transfer_mode=linear_transfer_mode)
    if quadratic_transfer_mode!="none":
        result.update(quadratic_transfer_mode=quadratic_transfer_mode)
    if mediator_scale!=1.:
        result.update(mediator_scale=mediator_scale,mediator_normalization="fixed zero transfer and width/mass")
    if elastic_exact_support_angle:
        result.update(elastic_support_angle="both dark polar cosines rescaled to exact chart cutoff")
    if pair_exact_support_angle:
        result.update(pair_support_angle="Gauss rule rescaled to exact dark angular cutoff")
    if pair_no_spin_l2 or pair_visible_classical:
        result.update(pair_spin_l2_enabled=False)
    if pair_visible_classical:
        result.update(pair_visible_statistics="classical only in pair visible leg; inverse product 1")
    if elastic_visible_classical:
        result.update(elastic_visible_statistics="classical in elastic visible leg; retain Boltzmann incoming weight")
    if box is not None:
        result.update(elastic_witness_sha256=box[2],witness_strength=witness_strength)
        if box[3]!="bins":
            result.update(elastic_witness_basis=box[3])
    if export_profile:
        result.update(endpoint_profile=dict(comoving_pivots=q.tolist(),control_volume=volume.tolist(),
            reference_grid_occupation=base_occ.tolist(),dark_chart_D0=D0,fermion_mass=mchi,initial_eta=e0,
            terminal_expansion=end,observable_expansion=observable_end,
            frozen_trajectory=terminal_profiles[1.,False],
            trajectories=[terminal_profiles[x,True] for x in multipliers]))
    if extend_eos:
        result.update(lower_eos_join_temperature=sm.join,lowest_eos_temperature=float(np.exp(sm.lo)))
    if extension:
        result.update(stop_visible_chart_temperature=stop_temperature,appended_time_panels=extra_panels,
            observable_terminal_redshift=observable_end, original_end_redshift=original_end,
            frozen_at_original_checkpoint=checkpoint[1.,False],
            finite_at_original_checkpoint=[checkpoint[x,True] for x in multipliers])
    if warm_thresholds is not None or warm_width!=.18:
        result.update(warm_thresholds=list(thresholds),warm_width=warm_width)
    if flavor_audit:
        result.update(flavor_labels=['pair_e','pair_mu','pair_tau','elastic_e','elastic_mu','elastic_tau'],
                      frozen_flavor_history=base_history,
                      finite_flavor_history=[h for _,__,___,____,h in all_])
    return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('eos',type=Path)
    p.add_argument('restart',type=Path)
    p.add_argument('--n',type=int,default=256)
    p.add_argument('--segments',type=int,default=16)
    p.add_argument('--fine',action='store_true')
    p.add_argument('--rate-one',action='store_true')
    p.add_argument('--rates',type=float,nargs='+')
    p.add_argument('--warm-thresholds',type=float,nargs='+')
    p.add_argument('--warm-width',type=float,default=.18)
    p.add_argument('--stop-temperature',type=float,default=.0107)
    p.add_argument('--extra-panels',type=int,default=12)
    p.add_argument('--observe-at-stop',action='store_true')
    p.add_argument('--extend-eos',action='store_true')
    p.add_argument('--export-profile',action='store_true')
    p.add_argument('--elastic-witness',type=Path)
    p.add_argument('--witness-strength',type=float,default=0.)
    p.add_argument('--contact-mode',choices=('none','pair','elastic','both'),default='none')
    p.add_argument('--linear-transfer-mode',choices=('none','pair','elastic','both'),default='none')
    p.add_argument('--mediator-scale',type=float,default=1.)
    p.add_argument('--pair-no-spin-l2',action='store_true')
    p.add_argument('--pair-visible-classical',action='store_true')
    p.add_argument('--pair-exact-support-angle',action='store_true')
    p.add_argument('--elastic-exact-support-angle',action='store_true')
    p.add_argument('--elastic-visible-classical',action='store_true')
    p.add_argument('--quadratic-transfer-mode',choices=('none','pair','elastic','both'),default='none')
    p.add_argument('--q-max',type=float,default=64.)
    p.add_argument('--pair-refine',action='store_true')
    p.add_argument('--elastic-refine',action='store_true')
    p.add_argument('--flavor-audit',action='store_true')
    p.add_argument('--channels',choices=('both','pair','elastic'),default='both')
    p.add_argument('--interpolation',choices=('occupation','logit'),default='occupation')
    print(json.dumps(run(**vars(p.parse_args())),indent=2,allow_nan=False))
