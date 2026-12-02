"""Existing finite-cooling comparison gates must survive optimized Python.

The extracted diagnostics are injected at the wrapper boundary; INI parsing,
PCHIP comparisons and strict JSON serialization are real. No native solver,
background integration, log coverage or new numerical threshold is certified.
"""
import copy
import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import numpy as np
import prepare_finite_cooling_scalar_tracer_reference as target

FAULTS=("density_mismatch", "horizon_limit", "horizon_above", "range_low_equal",
        "range_high_equal", "range_high_short", "spread_above", "spread_equal")

class StubBackground:
    def __init__(self, eos):
        self.eos=eos
    def scale(self, temp):
        if temp!=.001:
            raise ValueError("unexpected archive temperature")
        return 1e-8


def exercise(module, root, pairmix, fault, position):
    prefix="finite_cooling_pairmix_tracer" if pairmix else "finite_cooling_tracer"
    cases=[f"{prefix}_{tag}_s{sigma}_sync" for tag in ("instant","ratio5") for sigma in (10,14)]
    if fault=="single_control":
        cases=cases[::2]
    anchors=[]
    for name in cases:
        (root/(name+".ini")).write_text("omega_ncdm = 1e-10\n")
        anchors.append(dict(case=name, present_NATIVE_energy_density_omega_h2=1e-10,
              largest_mode_k_times_tau_at_archive=.0005, tau_at_archive_Mpc=1e-5,
              largest_k_times_tau_at_native_perturbation_start=.01))
    rows=[]
    for z in (0,5,20):
        rows.append(dict(z=z,probe_max_variant_spread=.01,cases=[dict(case=name,
            native_k_h_per_Mpc=[.01,.015,.1,1.,10.,12.],
            native_delta_scalar_over_delta_cdm=[.3+(.005 if "s14" in name else 0.)]*6)
            for name in cases]))
    if fault=="density_mismatch":
        anchors[0 if position==0 else -1]["present_NATIVE_energy_density_omega_h2"]*=1.01
    if fault.startswith("horizon_"):
        anchors[0 if position==0 else -1]["largest_mode_k_times_tau_at_archive"]=.001 if fault=="horizon_limit" else .002
    if fault.startswith("range_"):
        ks=rows[position]["cases"][0 if position==0 else -1]["native_k_h_per_Mpc"]
        if fault=="range_low_equal": ks.pop(0); rows[position]["cases"][0 if position==0 else -1]["native_delta_scalar_over_delta_cdm"].pop(0)
        elif fault=="range_high_equal": ks.pop(); rows[position]["cases"][0 if position==0 else -1]["native_delta_scalar_over_delta_cdm"].pop()
        else: ks[-2:]=[4.,8.]
    if fault in ("spread_equal","spread_above"):
        # Exactly representable threshold computed from 0 and .016, no subtraction cancellation.
        index=0 if position==0 else 2
        rows[position]["cases"][index]["native_delta_scalar_over_delta_cdm"]=[0.]*6
        rows[position]["cases"][index+1]["native_delta_scalar_over_delta_cdm"]=[.016 if fault=="spread_equal" else .02]*6
    if fault=="spread_below":
        rows[position]["cases"][0]["native_delta_scalar_over_delta_cdm"]=[0.]*6
        rows[position]["cases"][1]["native_delta_scalar_over_delta_cdm"]=[np.nextafter(.016,0.)]*6
    source=dict(rows=rows,anchor_diagnostics=anchors,scope="fixture")
    calls=[]
    def extract(out,names,anchor):
        calls.append((str(out),list(names),anchor))
        return copy.deepcopy(source)
    before={p.name:p.read_bytes() for p in root.iterdir()}
    result=None
    error=None
    with patch.object(module,"Background",StubBackground),patch.object(module,"extract",side_effect=extract):
        try:
            v=module.compare(root,root/"eos.dat",cases)
            result=json.dumps(v,sort_keys=True,allow_nan=False)
        except Exception as exc:
            error=type(exc).__name__
    return dict(error=error,result=result,unchanged=before=={p.name:p.read_bytes() for p in root.iterdir()},calls=len(calls))


def exercise_case_list(module,root,cases):
    values=[dict(case=name,native_k_h_per_Mpc=[.01,20.],
                 native_delta_scalar_over_delta_cdm=[.1+.001*i,.1+.001*i])
            for i,name in enumerate(cases)]
    source=dict(rows=[dict(z=0,cases=values,probe_max_variant_spread=0.)],
                anchor_diagnostics=[],scope="fixture")
    calls=[]
    def extract(out,names,anchor):
        calls.append(list(names))
        return copy.deepcopy(source)
    before={p.name:p.read_bytes() for p in root.iterdir()}
    result=None
    error=None
    with patch.object(module,"Background",StubBackground),patch.object(module,"extract",side_effect=extract):
        try:
            result=json.dumps(module.compare(root,root/"eos.dat",cases),sort_keys=True,allow_nan=False)
        except Exception as exc:
            error=type(exc).__name__
    return dict(error=error,result=result,calls=len(calls),
                unchanged=before=={p.name:p.read_bytes() for p in root.iterdir()})


class CompareGuardTests(unittest.TestCase):
    def test_reject_existing_comparison_gates(self):
        for pairmix in (False,True):
            for fault in FAULTS:
                for position in (0,2):
                    with self.subTest(pairmix=pairmix,fault=fault,position=position):
                        with tempfile.TemporaryDirectory() as d:
                            v=exercise(target,Path(d),pairmix,fault,position)
                        self.assertEqual(v["error"],"ValueError")
                        self.assertIsNone(v["result"])
                        self.assertTrue(v["unchanged"])
                        self.assertEqual(v["calls"],1)

    def test_valid_receipts(self):
        for pairmix in (False,True):
            for fault in ("valid","single_control","spread_below"):
                for position in (0,2):
                    with self.subTest(pairmix=pairmix,fault=fault,position=position):
                        with tempfile.TemporaryDirectory() as d:
                            v=exercise(target,Path(d),pairmix,fault,position)
                        self.assertIsNone(v["error"])
                        self.assertTrue(v["unchanged"])
                        self.assertEqual(v["calls"],1)
                        result=json.loads(v["result"])
                        for row in result["rows"]:
                            self.assertEqual(len(row["per_history_control_comparison"]),2)
                            for c in row["per_history_control_comparison"]:
                                self.assertEqual(c["smoothing_control_count"],1 if fault=="single_control" else 2)
                                self.assertLess(c["max_spread_between_shape_and_momentum_grid_controls"],.016)
                        self.assertEqual("first-order prompt plus pre-anchor spontaneous pair count" in result["scope"],pairmix)


    def test_invalid_case_contract_is_rejected_before_extract(self):
        prompt="finite_cooling_tracer"
        pairmix="finite_cooling_pairmix_tracer"
        invalid=(
            ("duplicate", [f"{prompt}_instant_s10_sync",f"{prompt}_instant_s10_sync"]),
            ("more_than_two", [f"{prompt}_instant_s10_sync",f"{prompt}_instant_s14_sync",f"{prompt}_instant_s18_sync"]),
            ("mixed_modes", [f"{prompt}_instant_s10_sync",f"{pairmix}_instant_s14_sync"]),
            ("unknown_history", [f"{prompt}_unlisted_s10_sync"]),
        )
        for name,cases in invalid:
            with self.subTest(name=name),tempfile.TemporaryDirectory() as d:
                v=exercise_case_list(target,Path(d),cases)
            self.assertEqual(v["error"],"ValueError")
            self.assertIsNone(v["result"])
            self.assertEqual(v["calls"],0)
            self.assertTrue(v["unchanged"])

    def test_single_history_single_control_remains_valid(self):
        cases=["finite_cooling_pairmix_tracer_ratio5_s14_sync"]
        with tempfile.TemporaryDirectory() as d:
            v=exercise_case_list(target,Path(d),cases)
        self.assertIsNone(v["error"])
        self.assertEqual(v["calls"],1)
        self.assertTrue(v["unchanged"])
        result=json.loads(v["result"])
        self.assertEqual(len(result["rows"][0]["per_history_control_comparison"]),1)
        control=result["rows"][0]["per_history_control_comparison"][0]
        self.assertEqual(control["history"],"ratio5")
        self.assertEqual(control["smoothing_control_count"],1)
        self.assertIn("first-order prompt plus pre-anchor spontaneous pair count",result["scope"])


if __name__=="__main__":
    unittest.main()
