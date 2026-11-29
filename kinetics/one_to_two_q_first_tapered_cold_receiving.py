"""Control sharp receiving transitions and short-resolved warm donor momenta."""
import argparse
import json

from one_to_two_q_first_cold_refinement import adapt, remap, static
from one_to_two_q_first_cold_transition_audit import hat_volumes
from one_to_two_q_first_frozen_seed import peak, spontaneous


def run():
    a=peak(.99);t=a['rate_per_rest_decay'];s=spontaneous(.99,.001)
    anchor=adapt(8,True,84)
    rows=[]
    for f,warm in ((4,0),(8,0),(4,42),(4,84),(8,42),(8,84)):
        k=adapt(f,True,warm);ret=static(k,s,t)
        ratio=hat_volumes(k)/k.phi_volume
        ip=int((k.avg_q==ret['peak_q']).argmax())
        ret.update(cold_strength=f,extra_warm_shells=warm,projection_volume_factor=float(ratio[ip]))
        ret['on_common_anchor']=static(remap(k,anchor),s,t)
        rows.append(ret)
    return dict(scope='Smooth log-spacing receiver, mapped static uniform ray. No change to conserved stencil rule and no time evolution.',
                parent_nominal=180,cold_taper_band=[.00022,.004],warm_taper_band=[1.8,12.],
                continuous_reference_peak=a,comparison=rows)


if __name__=='__main__':
    argparse.ArgumentParser(description=__doc__).parse_args()
    print(json.dumps(run(),indent=2,allow_nan=False))
