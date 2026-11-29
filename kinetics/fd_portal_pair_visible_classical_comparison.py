"""Decompose an exact-to-classical visible pair-leg comparison in two matched steps."""
import argparse
import gzip
from hashlib import sha256
import json
from pathlib import Path

import numpy as np


def record(file):
    z = file.read_bytes()
    return json.loads(gzip.decompress(z)), sha256(z).hexdigest()


def compare(files, radial):
    (exact, A), (flat, B), (classical, C) = map(record, files)
    family = (exact, flat, classical)
    keys = ("eos_sha256", "restart_sha256", "segments", "radial", "original_radial", "q_max",
            "pair_orders", "elastic_order", "interpolation", "multipliers", "columns", "channels",
            "stop_visible_chart_temperature", "appended_time_panels", "observable_terminal_redshift",
            "original_end_redshift")
    if any(t[k] != exact[k] for t in family[1:] for k in keys):
        raise ValueError("Unmatched configurations")
    if (exact["radial"], exact["channels"], exact["multipliers"]) != (radial, "both", [1.]):
        raise ValueError("Require both channels at native strength on the announced mesh")
    if [t.get("pair_spin_l2_enabled", True) for t in family] != [True, False, False]:
        raise ValueError("Require exact, flat FD, and flat classical results in order")
    if ("pair_visible_statistics" in exact or "pair_visible_statistics" in flat
            or classical["pair_visible_statistics"] != "classical only in pair visible leg; inverse product 1"):
        raise ValueError("Require classical visible statistics in third leg only")
    if any(k in t for k in ("mediator_scale", "contact_mode", "elastic_witness_sha256",
                             "linear_transfer_mode", "quadratic_transfer_mode") for t in family):
        raise ValueError("Confounding changes")

    def original(x):
        return (x["finite_at_original_checkpoint"][0]["original_observables"],
                x["frozen_at_original_checkpoint"]["original_observables"])

    def terminal(x):
        return x["finite_increment"][0], x["frozen_increment"]

    def steps(snap):
        e, f, c = np.array([snap(t) for t in family])
        ref = np.array([e[0],e[1],e[0]-e[1]])
        if np.any(ref == 0):
            raise ValueError("Zero reference makes ratios undefined")

        def join(val):
            return np.array([val[0],val[1],val[0]-val[1]])

        def step(shift):
            delta=join(shift)
            return dict(absolute=delta.tolist(), relative_to_exact= (delta/ref).tolist(),
                        over_magnitude_of_exact_feedback=(delta/abs(ref[2])).tolist())

        return dict(reference=ref.tolist(), remove_spin=step(f-e),
                    remove_visible_blocking_at_fixed_flat_kernel=step(c-f),
                    combined_classical_minus_exact=step(c-e))

    energy = float(np.max(np.abs([t["energy_closure_relative_to_transferred_heat"] for t in family])))
    number = max(t["final_and_accepted_state_checks"][0]["number_ledger_relative"] for t in family)
    if not energy < 2.4e-5 or not number < 1e-10:
        raise ArithmeticError("Energy or number ledger failed")
    return dict(radial=radial, columns=exact["columns"], kinds=["live","frozen","live_minus_frozen"],
                gzip_sha256=dict(exact=A,flat_fd=B,flat_classical=C), original=steps(original),
                continued=steps(terminal), maximum_absolute_energy_ledger=energy,
                maximum_absolute_number_ledger=number)


if __name__ == "__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("files",nargs=6,type=Path)
    a=p.parse_args()
    print(json.dumps(dict(scope=__doc__,rows=[compare(a.files[i:i+3],n)
                     for i,n in ((0,512),(3,1024))]),indent=2,allow_nan=False))
