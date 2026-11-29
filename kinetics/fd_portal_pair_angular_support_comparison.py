"""Compare exact retained angular integration against discrete-node masking."""
import argparse
import gzip
from hashlib import sha256
import json
from pathlib import Path

import numpy as np


def compare(path, alternative, radial):
    blob=[p.read_bytes() for p in (path,alternative)]
    a,b=[json.loads(gzip.decompress(u)) for u in blob]
    keys=("eos_sha256","restart_sha256","radial","segments","original_radial","q_max","pair_orders",
          "elastic_order","columns","interpolation","multipliers","channels",
          "stop_visible_chart_temperature","appended_time_panels","observable_terminal_redshift")
    if any(a[k]!=b[k] for k in keys) or (a["radial"],a["channels"],a["q_max"])!=(radial,"both",64.):
        raise ValueError("Use matched canonical cases at native support")
    if "pair_support_angle" in a or b["pair_support_angle"]!="Gauss rule rescaled to exact dark angular cutoff":
        raise ValueError("Require original and rescaled angular rule in that order")
    if any(k in d for d in (a,b) for k in ("pair_visible_statistics","elastic_visible_statistics",
            "pair_spin_l2_enabled","linear_transfer_mode","quadratic_transfer_mode","contact_mode",
            "mediator_scale","elastic_witness_sha256")):
        raise ValueError("Other event changes are not permitted")

    def at(d, original):
        if original:
            live=d["finite_at_original_checkpoint"][0]["original_observables"]
            frozen=d["frozen_at_original_checkpoint"]["original_observables"]
        else:
            live=d["finite_increment"][0]
            frozen=d["frozen_increment"]
        return np.vstack((live,frozen,np.subtract(live,frozen)))

    attempts={}
    for key, orig in (("original",True),("continued",False)):
        base=at(a,orig)
        delta=at(b,orig)-base
        if np.any(base==0.):
            raise ValueError("Zero comparison denominator")
        attempts[key]=dict(baseline=base.tolist(),absolute_shift=delta.tolist(),
                           ratio_to_baseline=(delta/base).tolist())
    energy=max(np.abs(d["energy_closure_relative_to_transferred_heat"]).max() for d in (a,b))
    number=max(d["final_and_accepted_state_checks"][0]["number_ledger_relative"] for d in (a,b))
    if not energy<2.3e-5 or not number<1e-10:
        raise ArithmeticError("Retained energy or number ledger failed")
    return dict(radial=radial,columns=a["columns"],rows=["live","frozen","live-minus-frozen"],
                file_sha256=[sha256(x).hexdigest() for x in blob],maximum_relative_heat_residual=energy,
                maximum_number_residual=number,**attempts)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("files",nargs=4,type=Path)
    a=p.parse_args()
    print(json.dumps(dict(scope=__doc__,rows=[compare(*a.files[i:i+2],n)
                    for i,n in ((0,512),(2,1024))]),indent=2,allow_nan=False))
