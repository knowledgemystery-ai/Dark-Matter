"""Fixed-archive receipt admission tests; no native LOS calculation."""
import copy
import hashlib
import json
import os
from importlib import import_module

import numpy as np
import pytest

module = import_module(os.environ.get("LOS_AUDIT_MODULE", "finite_cooling_los_fixture_audit_reference"))
D = "los_over_cdm_joined_prompt_recoil_losIBP_direct_monopoleIC"
P = "independent_deltaP_over_deltaRho_joined_prompt_recoil"


def write(root, data):
    for s, receipts in data.items():
        for i, r in zip(("raw-reference", "portable", "fixture"), receipts, strict=True):
            (root / f"finite-cooling-los-{s}-{i}-2026-11-26.json").write_text(json.dumps(r))


def fixture(root):
    data = {}
    for s in ("off", "on"):
        folder = root / f"los-metric-{s}"
        folder.mkdir()
        raw = dict(eos_sha256="e"*64, spectrum_sha256=["a"*64, "b"*64, "c"*64], z=20, results=[])
        port = copy.deepcopy(raw)
        manifest = dict(files=[])
        for k, kh in ((2.6944, 4), (6.736, 10)):
            name = f"finite-cooling-native-metric-k{k:g}.npz"
            file = folder / name
            np.savez(file, k=k, fake=np.arange(3))
            h = hashlib.sha256(file.read_bytes()).hexdigest()
            raw_h = hashlib.sha256(f"{s}-{k}".encode()).hexdigest()
            a = dict(k_Mpc_minus1=k, k_h_per_Mpc=kh, metric_sha256=raw_h, cases=[])
            for nq, nt in ((720, 9000), (1300, 19000)):
                a["cases"].append(dict(q_nodes=nq, tau_nodes=nt, **{D: [[0.8, 0.7, 0.6], [0.5, 0.4, 0.3], [0.2, 0.1, 0.9]], P: [1e-9, -2e-9, 3e-9]}))
            b = copy.deepcopy(a)
            b.update(metric_sha256=h, original_native_metric_sha256=raw_h)
            b["cases"][0][D][0][0] += 1e-8
            b["cases"][1][D][0][0] += 2e-8
            b["cases"][1][P][1] *= 1 + 1e-6
            raw["results"].append(a)
            port["results"].append(b)
            manifest["files"].append(dict(k_Mpc_minus1=k, file=name, bytes=file.stat().st_size, raw_metric_sha256=raw_h, fixture_sha256=h))
        data[s] = [raw, port, manifest]
    write(root, data)
    return data


def test_complete_control(tmp_path):
    fixture(tmp_path)
    out = module.run(tmp_path)
    assert [(r["metric_driver"], r["k_h_per_Mpc"]) for r in out["rows"]] == [("off", 4), ("off", 10), ("on", 4), ("on", 10)]
    for r in out["rows"]:
        assert r["max_abs_density_compaction_change"] == pytest.approx(2e-8, abs=1e-15)
        assert r["max_relative_pressure_compaction_change"] == pytest.approx(abs(1/(1+1e-6)-1), abs=1e-15)


def test_refinement_coverage(tmp_path):
    fixture(tmp_path)
    for r in module.run(tmp_path)["rows"]:
        assert [(x["q_nodes"], x["tau_nodes"]) for x in r["refinement_checks"]] == [(720, 9000), (1300, 19000)]
        assert r["refinement_checks"][0]["max_abs_density_compaction_change"] == pytest.approx(1e-8, abs=1e-15)
        assert r["refinement_checks"][1]["max_abs_density_compaction_change"] == r["max_abs_density_compaction_change"]


def mutate(data, name):
    raw, port, manifest = data["off"]
    a, b, c = raw["results"][0], port["results"][0], manifest["files"][0]
    if name == "empty":
        raw["results"].clear(); port["results"].clear(); manifest["files"].clear()
    elif name == "raw_prefix": raw["results"].pop()
    elif name == "portable_prefix": port["results"].pop()
    elif name == "manifest_prefix": manifest["files"].pop()
    elif name == "duplicate_mode":
        raw["results"][1] = copy.deepcopy(a); port["results"][1] = copy.deepcopy(b); manifest["files"][1] = copy.deepcopy(c)
    elif name == "all_reordered":
        raw["results"].reverse(); port["results"].reverse(); manifest["files"].reverse()
    elif name == "extra_raw": raw["results"].append(copy.deepcopy(a))
    elif name == "wrong_redshift": port["z"] = 10
    elif name == "wrong_label": b["k_h_per_Mpc"] = 400
    elif name == "cross_driver_eos":
        for r in data["on"][:2]: r["eos_sha256"] = "f"*64
    elif name == "cross_driver_spectrum":
        for r in data["on"][:2]: r["spectrum_sha256"][0] = "f"*64
    elif name == "bytes": c["bytes"] += 1
    elif name == "filename": c["file"] = "../los-metric-off/" + c["file"]
    elif name == "raw_missing_coarse": a["cases"].pop(0)
    elif name == "port_missing_coarse": b["cases"].pop(0)
    elif name == "duplicate_fine": b["cases"][0] = copy.deepcopy(b["cases"][1])
    elif name == "wrong_nodes": b["cases"][1]["q_nodes"] = 1
    elif name == "coarse_density": b["cases"][0][D][0][0] += 1e-3
    elif name == "coarse_pressure": b["cases"][0][P][0] *= 2
    elif name == "coarse_nan": b["cases"][0][D][0][0] = float("nan")
    elif name == "density_broadcast":
        a["cases"][1][D] = [[0.5]*3]*3; b["cases"][1][D] = [0.5]*3
    elif name == "pressure_broadcast":
        a["cases"][1][P] = [1e-9]*3; b["cases"][1][P] = 1e-9
    elif name == "zero_pressure": b["cases"][1][P][0] = 0
    elif name == "fine_nan": b["cases"][1][D][0][0] = float("nan")
    elif name == "fine_density": b["cases"][1][D][0][0] += 1e-3
    elif name == "fine_pressure": b["cases"][1][P][0] *= 2
    elif name == "hash": b["metric_sha256"] = "f"*64
    elif name == "raw_hash": b["original_native_metric_sha256"] = "f"*64
    elif name == "same_driver_eos": port["eos_sha256"] = "f"*64
    else: raise RuntimeError(name)


MUTATIONS = ("empty", "raw_prefix", "portable_prefix", "manifest_prefix", "duplicate_mode", "all_reordered", "extra_raw", "wrong_redshift", "wrong_label", "cross_driver_eos", "cross_driver_spectrum", "bytes", "filename", "raw_missing_coarse", "port_missing_coarse", "duplicate_fine", "wrong_nodes", "coarse_density", "coarse_pressure", "coarse_nan", "density_broadcast", "pressure_broadcast", "zero_pressure", "fine_nan", "fine_density", "fine_pressure", "hash", "raw_hash", "same_driver_eos")


@pytest.mark.parametrize("name", MUTATIONS)
def test_reject(tmp_path, name):
    data = fixture(tmp_path)
    mutate(data, name)
    write(tmp_path, data)
    with pytest.raises((ValueError, AssertionError)):
        module.run(tmp_path)
