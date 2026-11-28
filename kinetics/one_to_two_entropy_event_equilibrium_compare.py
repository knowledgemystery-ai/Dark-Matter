"""Check deposited moments and true thermal cancellation of two finite operator formulations."""
import json
import numpy as np
from scipy.special import expit
from one_to_two_energy_remap_feasibility import channels, reproject
from one_to_two_entropy_event_trial import model
from one_to_two_partial_burst_control import GRIDS, kernel


def test_case(g):
    a=kernel(g)
    b=model(g)
    y=np.r_[1/np.expm1(a.avg_q),expit(-a.avg_q)]
    e,F,R=channels(a,y,True)
    u,v=a.parentE,e
    net=np.sum(F-R,axis=0)
    gross=np.sum(F+R,axis=0)
    old_ratio=float(np.max(abs(net)/np.maximum(gross,1e-100)))
    af,ix=reproject(v,F,u)
    ar,jx=reproject(v,R,u)
    if np.any(ix|jx) or np.max(abs(np.sum(af-ar,axis=0)-net)/np.maximum(gross,1e-100))>2e-14:
        raise ArithmeticError('Conservative redistribution does not change old total event reaction')
    ne,ge,blocked=b.event(y)
    newratio=float(np.max(abs(ne)/np.maximum(ge,1e-100)))
    if not (old_ratio>1e-6 and newratio<2e-12 and not np.any(blocked)):
        raise ArithmeticError('Require a resolved original thermal defect and a cancelled separate trial')
    return dict(grid_index=g,original_grid=list(GRIDS[g]),
                original_event_count_relative_gross_residual=old_ratio,
                redistributed_original_event_count_relative_gross_residual=float(np.max(abs(np.sum(af-ar,axis=0))/np.maximum(gross,1e-100))),
                entropy_event_count_relative_gross_residual=newratio,
                original_thermal_total_positive_net_per_T3=float(np.sum(np.maximum(net,0))),
                original_thermal_total_negative_net_per_T3=float(np.sum(np.minimum(net,0))),
                entropy_thermal_total_signed_net_per_T3=float(np.sum(ne)),
                original_absolute_relative_energy_defect=float(abs(np.sum((v-u)*(F-R)))/np.sum(u*abs(F-R))),
                entropy_full_gate=b.gate())


if __name__=='__main__':
    print(json.dumps([test_case(g) for g in range(3)],indent=2,allow_nan=False))
