"""Finite-cooling export admission; run with python and python -O."""
import copy
import hashlib
import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import export_finite_cooling_class_psd_reference as export


def make_case(tmax, tr):
    # Synthetic two-epoch, two-species, two-bin control, not a production history.
    return dict(Tmax_GeV=tmax, T_R_GeV=tr,
                species=[dict(Omega_h2=1e-9), dict(Omega_h2=.12)],
                count_fraction_per_epoch_species_bin=[[[.2,.3],[.1,.4]],
                                                      [[.2,.3],[.2,.3]]],
                p_over_T_squared_fractional_number_moment_per_epoch_species_bin=[
                    [[.2,.3*1.2**2],[.1*1.1**2,.4*1.3**2]],
                    [[.2,.3*1.2**2],[.2*1.1**2,.3*1.3**2]]])


class FiniteCoolingClassPsdExportAdmission(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.eos = self.root / "synthetic-late-eos.dat"
        self.eos.write_text("0 3.93 3.38\n1e-5 3.93 3.38\n1e-4 4.8 4.3\n1e-3 10.5 10.5\n")
        self.valid = dict(eos_sha256=hashlib.sha256(self.eos.read_bytes()).hexdigest(),
                          anchor_temperature_GeV=export.TF,
                          species_order=["86 eV scalar","stable fermion"],
                          cases=[make_case(.01,.01), make_case(.05,.01)])

    def run_export(self, raw, nodes=5200):
        source = self.root / "distribution.json"
        source.write_text(json.dumps(raw))
        return export.write(self.eos, source, self.root / "out", nodes)

    def test_eos_hash(self):
        raw = copy.deepcopy(self.valid)
        raw["eos_sha256"] = "0" * 64
        with self.assertRaisesRegex(ValueError, "EOS SHA-256 mismatch"):
            self.run_export(raw)
        self.assertEqual(list((self.root / "out").glob("*.dat")), [])

    def test_clipped_number(self):
        raw = copy.deepcopy(self.valid)
        p2 = raw["cases"][0]["p_over_T_squared_fractional_number_moment_per_epoch_species_bin"]
        p2[0][0][0] = p2[1][0][0] = 0.
        with self.assertRaisesRegex(ValueError, "clipped number or squared momentum"):
            self.run_export(raw)
        self.assertEqual(list((self.root / "out").glob("*.dat")), [])

    def test_coarse_grid(self):
        with self.assertRaisesRegex(ValueError, "sampled spline positivity or decreasing tail"):
            self.run_export(self.valid, nodes=5)
        self.assertEqual(list((self.root / "out").glob("*.dat")), [])

    def test_moment_drift(self):
        # Fault injection: a smooth positive PSD with a wrong momentum scale.
        original = export.smooth
        def shifted(*args):
            q, f = original(*args)
            return 1.01*q, f
        with patch.object(export, "smooth", shifted):
            with self.assertRaisesRegex(ValueError, "number or squared momentum drift"):
                self.run_export(self.valid)
        self.assertEqual(list((self.root / "out").glob("*.dat")), [])

    def test_valid_export(self):
        result = self.run_export(self.valid)
        self.assertEqual(len(result["components"]), 8)
        self.assertEqual(len(list((self.root / "out").glob("*.dat"))), 8)
        for component in result["components"]:
            path = self.root / "out" / component["file"]
            self.assertEqual(hashlib.sha256(path.read_bytes()).hexdigest(), component["sha256"])
            self.assertLess(max(map(abs, component["relative_table_trapezoid_defects"])), 1e-7)


if __name__ == "__main__":
    unittest.main()
