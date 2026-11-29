"""Rigid retained-support bound for a width change at fixed contact factor."""
import argparse,gzip,json
from hashlib import sha256
from pathlib import Path
import numpy as np
from timelike_portal_onsager_coverage_reference import V,width,mchi


def run(profile,cap):
    raw=profile.read_bytes()
    if profile.suffix==".gz": raw=gzip.decompress(raw)
    p=json.loads(raw)
    r=p['endpoint_profile']
    if p['q_max']!=64.:
        raise ValueError("Use the q<=64 held profile")
    energy0=np.hypot(mchi,64.*r['dark_chart_D0'])
    tau=(2*energy0/V)**2
    if not 0<tau<1:
        raise ValueError("No sub-pole bound from this retained support")
    lo=(1-tau)**2
    z=(width/V)**2
    a=json.loads(cap.read_bytes())['cases']['pair']['cases']['32']
    full=np.asarray(a['original'])
    gross=full[1::2]
    signed=full[::2]
    rows=[]
    for c in (.5,2.):
        upper=abs(c*c-1)*z*(1-lo)/((lo+c*c*z)*(1+z))
        rows.append(dict(width_scale=c,pointwise_rate_ratio_error_bound=float(upper),
            discrete_frozen_signal_relative_error_bound=(upper*gross/abs(signed)).tolist()))
    return dict(scope='Sub-pole pair rate width sensitivity at fixed zero-transfer normalization and frozen reference only.',
        q_max=64.,max_pair_center_of_mass_energy_GeV=float(2*energy0),max_s_over_mass_squared=float(tau),
        mediator_mass_GeV=V,reference_width_GeV=width,retained_signed_labels=['pair net','warm net','heat net'],
        frozen_gross_over_abs_signed=(gross/abs(signed)).tolist(),
        provenance_sha256={'profile':sha256(raw).hexdigest(),'pair_cap_tape':sha256(cap.read_bytes()).hexdigest()},
        results=rows)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('profile',type=Path)
    p.add_argument('cap',type=Path)
    print(json.dumps(run(**vars(p.parse_args())),indent=2,allow_nan=False))
