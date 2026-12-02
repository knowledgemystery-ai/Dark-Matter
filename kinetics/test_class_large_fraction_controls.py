"""Synthetic CLASS-format tests; no CLASS solver or physical claim."""
import json
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import numpy as np
import class_archived_scalar_fraction_counterfactual_reference as target


def write_fixture(out, kind):
    k = np.unique(np.r_[np.geomspace(.04, .85, 150), [.08, .10, .15, .2, .3, .5]])
    smooth = 1/(1+(k/.20)**3)
    raw = 1/(1+(k/.21)**3)
    cold = np.ones_like(k)
    if kind == "two_downcrossings":
        raw = np.interp(k, [.04,.10,.20,.35,.55,.85], [1.,.3,.8,.8,.3,.1])
    elif kind == "left_censored":
        raw = np.interp(k, [.04,.10,.20,.35,.55,.85], [.3,.8,.9,.8,.3,.1])
    elif kind == "no_crossing":
        raw = np.full_like(k, .8)
    elif kind == "underflow_raw_tail":
        cold[:] = 1e100
    elif kind == "overflow_raw_tail":
        cold[:] = 1e-100
    smooth *= cold
    raw *= cold
    if kind == "underflow_raw_tail":
        raw[k > .65] = 1e-300
    if kind == "overflow_raw_tail":
        raw[k > .65] = 1e300
    for i, z in enumerate((0, 5, 20), 1):
        for name, power in [("scalar_fraction_000_smooth", cold),
                            ("scalar_fraction_050_smooth", smooth),
                            ("scalar_fraction_050_raw_short", raw)]:
            np.savetxt(out/f"{name}_00_z{i}_pk.dat", np.column_stack((k, power)),
                       header=f"Matter power spectrum P(k) at redshift z={z}",
                       comments="# ", fmt="%.17g")


class LargeFractionAdmission(unittest.TestCase):
    def test_adverse_file_controls(self):
        for kind in ("two_downcrossings", "left_censored", "no_crossing",
                     "underflow_raw_tail", "overflow_raw_tail"):
            with self.subTest(kind=kind), tempfile.TemporaryDirectory() as d:
                out = Path(d)
                write_fixture(out, kind)
                with self.assertRaises(ValueError):
                    target.check_large_fraction(out, ["050"])

    def test_valid_file_control(self):
        with tempfile.TemporaryDirectory() as d:
            out = Path(d)
            write_fixture(out, "valid")
            result = target.check_large_fraction(out, ["050"])
            json.dumps(result, allow_nan=False)
            self.assertEqual([r["z"] for r in result["rows"]], [0, 5, 20])
            for row in result["rows"]:
                c, = row["controls"]
                a, b = c["first_matter_power_half_smooth_then_raw_h_per_Mpc"]
                self.assertAlmostEqual(a, .20, places=6)
                self.assertAlmostEqual(b, .21, places=6)
                self.assertEqual(len(c["native_ratio_smooth_then_raw"]), 2)
                self.assertTrue(all(len(v) == 6 for v in c["native_ratio_smooth_then_raw"]))

    def test_unrepresented_root_and_probe_ratios(self):
        # Defense in depth: isolate ratio admission at single-root and probe queries.
        original_at = target.at
        for size in (1, 6):
            def injected(table, k):
                if np.size(k) == size:
                    return np.full(np.shape(k), 1e100 if table[0, 1] == 1. else 1e-300)
                return original_at(table, k)
            with self.subTest(query_size=size), tempfile.TemporaryDirectory() as d:
                out = Path(d)
                write_fixture(out, "valid")
                with patch.object(target, "at", side_effect=injected):
                    with self.assertRaisesRegex(ValueError, "power ratio"):
                        target.check_large_fraction(out, ["050"])


if __name__ == "__main__":
    unittest.main()
