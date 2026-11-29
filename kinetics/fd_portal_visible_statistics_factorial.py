"""Pair and elastic visible-statistics factorial on the retained FD chart."""
import argparse
import gzip
from hashlib import sha256
import json
from pathlib import Path

import numpy as np


LABELS = ("exact_FD","classical_pair","classical_elastic","classical_both")
PAIR = "classical only in pair visible leg; inverse product 1"
ELASTIC = "classical in elastic visible leg; retain Boltzmann incoming weight"


def read(path):
    raw=path.read_bytes()
    return json.loads(gzip.decompress(raw)),sha256(raw).hexdigest()


def compare(paths, radial):
    cases, hashes=zip(*(read(p) for p in paths),strict=True)
    base=cases[0]
    keys=("eos_sha256","restart_sha256","segments","radial","original_radial","q_max",
          "pair_orders","elastic_order","interpolation","multipliers","columns",
          "channels","stop_visible_chart_temperature","appended_time_panels",
          "observable_terminal_redshift","original_end_redshift")
    for i,d in enumerate(cases):
        if any(d[k]!=base[k] for k in keys):
            raise ValueError("Cases are not matched")
        have=(d.get("pair_visible_statistics"),d.get("elastic_visible_statistics"))
        want=(PAIR if i&1 else None,ELASTIC if i&2 else None)
        if have!=want or d.get("pair_spin_l2_enabled",True)!= (not bool(i&1)):
            raise ValueError("Require cases in order: exact, pair-only, elastic-only, both")
        if any(k in d for k in ("mediator_scale","contact_mode","linear_transfer_mode",
                                "quadratic_transfer_mode","elastic_witness_sha256")):
            raise ValueError("Confounding kernel or propagator change")
    if (base["radial"],base["channels"],base["multipliers"]) != (radial,"both",[1.]):
        raise ValueError("Require both channels at native strength on the expected mesh")

    def original(d):
        return (d["finite_at_original_checkpoint"][0]["original_observables"],
                d["frozen_at_original_checkpoint"]["original_observables"])

    def continued(d):
        return d["finite_increment"][0],d["frozen_increment"]

    def summary(fn):
        a=np.array([fn(d) for d in cases])
        v=np.concatenate((a,(a[:,0]-a[:,1])[:,None]),axis=1)
        ref=v[0]
        if np.any(ref==0.):
            raise ValueError("An increment or feedback denominator is zero")
        pair=v[1]-ref
        elastic=v[2]-ref
        both=v[3]-ref
        interaction=both-pair-elastic
        frozen_scale=np.max(np.abs(a[:,1]),axis=0)
        error=float(np.max(np.abs(interaction[1])/frozen_scale))
        if not error<5e-12:
            raise ArithmeticError("At fixed state the independent channel substitutions must add")
        return dict(exact=ref.tolist(), pair_absolute=pair.tolist(), elastic_absolute=elastic.tolist(),
                    both_absolute=both.tolist(), nonadditive_absolute=interaction.tolist(),
                    pair_delta_over_exact=(pair/ref).tolist(),elastic_delta_over_exact=(elastic/ref).tolist(),
                    both_delta_over_exact=(both/ref).tolist(),nonadditive_over_exact=(interaction/ref).tolist(),
                    frozen_additivity_maximum_scaled_residual=error)

    ledger=float(np.max(np.abs([d["energy_closure_relative_to_transferred_heat"] for d in cases])))
    number=max(d["final_and_accepted_state_checks"][0]["number_ledger_relative"] for d in cases)
    if not ledger<2.5e-5 or not number<1e-10:
        raise ArithmeticError("Energy or number ledger failed")
    return dict(radial=radial,observables=base["columns"],kinds=["live","frozen","feedback"],
                gzip_sha256=dict(zip(LABELS,hashes,strict=True)),at_original=summary(original),
                at_continued_endpoint=summary(continued),energy_ledger_max_abs=ledger,
                number_ledger_max_abs=number)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("files",nargs=8,type=Path)
    a=p.parse_args()
    rows=[compare(a.files[i:i+4],n) for i,n in ((0,512),(4,1024))]
    print(json.dumps(dict(scope=__doc__,rows=rows),indent=2,allow_nan=False))
