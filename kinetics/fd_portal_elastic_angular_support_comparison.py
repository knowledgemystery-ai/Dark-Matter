"""Verify the separate and crossed retained angular masks on the same physical chart."""
import argparse
import gzip
from hashlib import sha256
import json
from pathlib import Path

import numpy as np


def run(paths, radial):
    raw=[p.read_bytes() for p in paths]
    cases=[json.loads(gzip.decompress(u)) for u in raw]
    base=cases[0]
    keys=("eos_sha256","restart_sha256","radial","segments","original_radial","q_max","pair_orders",
          "elastic_order","columns","interpolation","multipliers","channels","stop_visible_chart_temperature",
          "appended_time_panels","observable_terminal_redshift")
    if (base["radial"],base["channels"],base["q_max"],base["multipliers"]) != (radial,"both",64.,[1.]):
        raise ValueError("Require canonical retained chart")
    for i,d in enumerate(cases):
        if any(d[k]!=base[k] for k in keys):
            raise ValueError("Cases are not matched")
        if ("pair_support_angle" in d,"elastic_support_angle" in d)!=(bool(i&1),bool(i&2)):
            raise ValueError("Expected exact, pair-capped, elastic-capped, both-capped in order")
        if any(k in d for k in ("pair_visible_statistics","elastic_visible_statistics","pair_spin_l2_enabled",
                                "elastic_witness_sha256","mediator_scale","contact_mode",
                                "quadratic_transfer_mode","linear_transfer_mode")):
            raise ValueError("Confounding physics change")
    def at(d, original):
        if original:
            l=d["finite_at_original_checkpoint"][0]["original_observables"]
            f=d["frozen_at_original_checkpoint"]["original_observables"]
        else:
            l=d["finite_increment"][0]
            f=d["frozen_increment"]
        return np.vstack((l,f,np.subtract(l,f)))

    stats={}
    for label,orig in (("original",True),("continued",False)):
        z=np.array([at(d,orig) for d in cases])
        baseline=z[0]
        delta=z[1:]-baseline
        if np.any(baseline==0.):
            raise ValueError("Undefined relative shifts")
        stats[label]=dict(reference=baseline.tolist(),delta=delta.tolist(),relative=(delta/baseline).tolist(),
                          mixed=((delta[2]-delta[1]-delta[0])/baseline).tolist())
    energy=max(np.abs(d["energy_closure_relative_to_transferred_heat"]).max() for d in cases)
    number=max(d["final_and_accepted_state_checks"][0]["number_ledger_relative"] for d in cases)
    if not energy<2.3e-5 or not number<1e-10:
        raise ArithmeticError("Retained energy or number ledger failed")
    return dict(radial=radial,columns=base["columns"],rows=["live","frozen","live-minus-frozen"],
                cases=["pair","elastic","both"],hashes=[sha256(x).hexdigest() for x in raw],
                maximum_relative_heat_residual=energy,maximum_number_residual=number,**stats)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("files",nargs=8,type=Path)
    a=p.parse_args()
    print(json.dumps(dict(scope=__doc__,rows=[run(a.files[i:i+4],n)
                     for i,n in ((0,512),(4,1024))]),indent=2,allow_nan=False))
