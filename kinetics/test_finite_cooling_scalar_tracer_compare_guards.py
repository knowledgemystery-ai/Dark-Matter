"""Regression of compare() scientific gates in normal and optimized Python."""
import ast
import copy
from pathlib import Path
import re
import tempfile
import unittest

import numpy as np

SOURCE = Path(__file__).with_name("prepare_finite_cooling_scalar_tracer_reference.py")


def load_compare(payload):
    tree = ast.parse(SOURCE.read_text())
    compare_node = next(
        node for node in tree.body
        if isinstance(node, ast.FunctionDef) and node.name == "compare"
    )

    class Background:
        def __init__(self, eos):
            self.eos = eos

        def scale(self, z):
            return 1.0

    def extract(out, cases, anchor):
        return copy.deepcopy(payload)

    namespace = dict(np=np, re=re, Background=Background, extract=extract)
    module = ast.Module(body=[compare_node], type_ignores=[])
    exec(compile(ast.fix_missing_locations(module), str(SOURCE), "exec"), namespace)
    return namespace["compare"]


def fixture(kind="valid"):
    anchor = dict(
        case="anchor",
        present_NATIVE_energy_density_omega_h2=1.0,
        largest_mode_k_times_tau_at_archive=0.0005,
    )
    k = [0.01, 20.0]
    amplitudes = ([0.100, 0.100], [0.101, 0.101])
    if kind == "native_density":
        anchor["present_NATIVE_energy_density_omega_h2"] = 1.01
    elif kind == "start_clock":
        anchor["largest_mode_k_times_tau_at_archive"] = 0.0011
    elif kind == "common_range_low":
        k = [0.02, 20.0]
    elif kind == "common_range_high":
        k = [0.01, 9.0]
    elif kind == "two_control_spread":
        amplitudes = ([0.0, 0.0], [0.1, 0.1])
    elif kind != "valid":
        raise ValueError(kind)

    controls = [
        dict(case="shape_instant_a", native_k_h_per_Mpc=k,
             native_delta_scalar_over_delta_cdm=amplitudes[0]),
        dict(case="shape_instant_b", native_k_h_per_Mpc=k,
             native_delta_scalar_over_delta_cdm=amplitudes[1]),
    ]
    return dict(
        anchor_diagnostics=[anchor],
        rows=[dict(z=0, cases=controls, probe_max_variant_spread=0.0)],
    )


class CompareGuardTests(unittest.TestCase):
    def run_compare(self, kind="valid"):
        with tempfile.TemporaryDirectory() as directory:
            out = Path(directory)
            (out / "anchor.ini").write_text("omega_ncdm = 1.0\n")
            compare = load_compare(fixture(kind))
            return compare(out, "synthetic-eos", ["case-a", "case-b"])

    def test_native_density_mismatch_is_rejected(self):
        with self.assertRaisesRegex(ValueError, "native density consistency gate"):
            self.run_compare("native_density")

    def test_archive_start_clock_failure_is_rejected(self):
        with self.assertRaisesRegex(ValueError, "archive start-clock gate"):
            self.run_compare("start_clock")

    def test_common_native_k_range_low_edge_is_rejected(self):
        with self.assertRaisesRegex(ValueError, "common native k-range gate"):
            self.run_compare("common_range_low")

    def test_common_native_k_range_high_edge_is_rejected(self):
        with self.assertRaisesRegex(ValueError, "common native k-range gate"):
            self.run_compare("common_range_high")

    def test_two_control_spread_is_rejected(self):
        with self.assertRaisesRegex(ValueError, "two-control spread gate"):
            self.run_compare("two_control_spread")

    def test_valid_controls_are_preserved(self):
        result = self.run_compare("valid")
        self.assertEqual(result["anchor_diagnostics"][0]["relative_native_density_defect"], 0.0)
        control = result["rows"][0]["per_history_control_comparison"][0]
        self.assertEqual(control["smoothing_control_count"], 2)
        self.assertLess(control["max_spread_between_shape_and_momentum_grid_controls"], 0.016)


if __name__ == "__main__":
    unittest.main()
