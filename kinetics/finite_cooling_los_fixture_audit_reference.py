"""Compare portable metric integration to the archived raw-metric results."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np


# This is the fixed 2026-11-26 archive, not a general LOS convergence test.
MODES = ((2.6944, 4), (6.736, 10))
REFINEMENTS = ((720, 9000), (1300, 19000))
DENSITY = "los_over_cdm_joined_prompt_recoil_losIBP_direct_monopoleIC"
PRESSURE = "independent_deltaP_over_deltaRho_joined_prompt_recoil"


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def require(ok, message):
    if not ok:
        raise ValueError(message)


def array(case, key, shape):
    a = np.asarray(case[key], dtype=float)
    require(a.shape == shape and np.all(np.isfinite(a)), f"invalid {key} shape or values")
    return a


def compare(r, t):
    rho = float(np.max(abs(array(r, DENSITY, (3, 3)) - array(t, DENSITY, (3, 3)))))
    p, q = [array(c, PRESSURE, (3,)) for c in (r, t)]
    require(np.all(q != 0), "undefined relative pressure comparison")
    with np.errstate(over="ignore", invalid="ignore", divide="ignore"):
        pres = float(np.max(abs(p / q - 1)))
    require(np.isfinite(rho) and np.isfinite(pres) and rho < 3e-8 and pres < 2e-6,
            "portable/raw compaction tolerance exceeded")
    return rho, pres


def run(root):
    keep = []
    common = None
    for s in ("off", "on"):
        paths = [root / f"finite-cooling-los-{s}-{i}-2026-11-26.json" for i in ("raw-reference", "portable", "fixture")]
        raw, port, manifest = [json.loads(p.read_text()) for p in paths]
        for receipt in (raw, port):
            hashes = (receipt["eos_sha256"], receipt["spectrum_sha256"])
            if common is None:
                common = hashes
            require(hashes == common and receipt["z"] == 20, "different EOS, spectra or redshift")
        sequences = (raw["results"], port["results"], manifest["files"])
        for seq in sequences:
            require([v["k_Mpc_minus1"] for v in seq] == [k for k, _ in MODES],
                    "missing, duplicate, unexpected or reordered archive modes")
        for (k, kh), (a, b, c) in zip(MODES, zip(*sequences, strict=True), strict=True):
            require(a["k_h_per_Mpc"] == b["k_h_per_Mpc"] == kh, "inconsistent mode label")
            name = f"finite-cooling-native-metric-k{k:g}.npz"
            require(c["file"] == name, "unexpected metric fixture filename")
            metric = root / f"los-metric-{s}" / name
            require(a["metric_sha256"] == b["original_native_metric_sha256"] == c["raw_metric_sha256"],
                    "raw metric provenance mismatch")
            require(b["metric_sha256"] == c["fixture_sha256"] == sha(metric), "fixture hash mismatch")
            require(c["bytes"] == metric.stat().st_size, "fixture byte count mismatch")
            for v in (a, b):
                require([(r["q_nodes"], r["tau_nodes"]) for r in v["cases"]] == list(REFINEMENTS),
                        "missing or mismatched LOS refinement cases")
            comparisons = [compare(r, t) for r, t in zip(a["cases"], b["cases"], strict=True)]
            rho, pres = comparisons[-1]
            keep.append(dict(metric_driver=s, k_h_per_Mpc=kh, fixture_bytes=metric.stat().st_size,
                             max_abs_density_compaction_change=rho, max_relative_pressure_compaction_change=pres,
                             refinement_checks=[dict(q_nodes=nq, tau_nodes=nt,
                                 max_abs_density_compaction_change=dr, max_relative_pressure_compaction_change=dp)
                                 for (nq, nt), (dr, dp) in zip(REFINEMENTS, comparisons, strict=True)]))
    return dict(rows=keep, scope="Comparison of archived raw-driver results and compressed-driver outputs at both declared refinements; legacy row maxima refer to the finer case. The source metric is prescribed, not reconstructed or evolved.")


if __name__ == "__main__":
    p=argparse.ArgumentParser()
    p.add_argument("results",type=Path)
    a=p.parse_args()
    print(json.dumps(run(a.results),indent=2,allow_nan=False))
