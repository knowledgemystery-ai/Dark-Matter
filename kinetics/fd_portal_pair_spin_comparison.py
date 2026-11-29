"""Compare matched live/frozen runs with and without pair spin L2."""
import argparse
import gzip
from hashlib import sha256
import json
from pathlib import Path
import numpy as np


def read(path):
    raw = path.read_bytes()
    return json.loads(gzip.decompress(raw)), sha256(raw).hexdigest()


def compare(base_path, control_path):
    base, bsha = read(base_path)
    control, csha = read(control_path)
    keys = ("eos_sha256", "restart_sha256", "segments", "radial", "original_radial", "q_max",
            "pair_orders", "elastic_order", "interpolation", "multipliers", "columns",
            "channels", "stop_visible_chart_temperature", "appended_time_panels",
            "observable_terminal_redshift", "original_end_redshift")
    if any(base[k] != control[k] for k in keys):
        raise ValueError("Inputs are not matched physics and quadrature controls")
    if base.get("pair_spin_l2_enabled", True) is not True or control.get("pair_spin_l2_enabled") is not False:
        raise ValueError("Require reference and removed spin L2")
    if any(k in d for d in (base, control) for k in
           ("mediator_scale", "contact_mode", "linear_transfer_mode", "quadratic_transfer_mode",
            "elastic_witness_sha256")):
        raise ValueError("Confounding kernel changes")
    if base["channels"] != "both" or base["multipliers"] != [1.]:
        raise ValueError("Require both collision channels at the native scale")

    def original(x):
        return (x["finite_at_original_checkpoint"][0]["original_observables"],
                x["frozen_at_original_checkpoint"]["original_observables"])

    def terminal(x):
        return x["finite_increment"][0], x["frozen_increment"]

    def difference(snapshot):
        live, frozen = np.asarray(snapshot(base), dtype=float)
        clive, cfrozen = np.asarray(snapshot(control), dtype=float)
        dl, df = clive - live, cfrozen - frozen
        feedback = live - frozen
        if np.any(feedback == 0.) or np.any(live == 0.) or np.any(frozen == 0.):
            raise ArithmeticError("Undefined comparison")
        return dict(reference_live=live.tolist(), reference_frozen=frozen.tolist(),
                    reference_signed_feedback=feedback.tolist(),
                    live_change=dl.tolist(), frozen_change=df.tolist(),
                    live_relative=(dl/live).tolist(), frozen_relative=(df/frozen).tolist(),
                    live_over_abs_reference_feedback=(dl/abs(feedback)).tolist(),
                    frozen_over_abs_reference_feedback=(df/abs(feedback)).tolist(),
                    signed_feedback_fractional_change=((dl-df)/feedback).tolist())

    energy = float(np.max(np.abs([d["energy_closure_relative_to_transferred_heat"]
                                  for d in (base, control)])))
    number = max(d["final_and_accepted_state_checks"][0]["number_ledger_relative"]
                 for d in (base, control))
    if not energy < 2.2e-5 or not number < 1e-10:
        raise ArithmeticError("Energy or number ledger failed")
    return dict(radial=base["radial"], columns=base["columns"],
                reference_gzip_sha256=bsha, control_gzip_sha256=csha,
                at_original=difference(original), at_continued_endpoint=difference(terminal),
                maximum_absolute_energy_ledger_relative_to_heat=energy,
                maximum_absolute_number_ledger_relative=number)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("files", type=Path, nargs=4)
    args = p.parse_args()
    rows = [compare(*args.files[i:i+2]) for i in (0, 2)]
    if [r["radial"] for r in rows] != [512, 1024]:
        raise ValueError("Require matched 512 and 1024 meshes in order")
    print(json.dumps(dict(scope=__doc__, rows=rows), indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
