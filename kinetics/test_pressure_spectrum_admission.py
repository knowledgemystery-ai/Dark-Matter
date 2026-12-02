"""Synthetic matched-grid and positive-ratio regression (no native CLASS run)."""
import json
import tempfile
import unittest
from pathlib import Path

import numpy as np

from archived_class_pressure_balanced_reference import spectrum


NAMES = ["cdm_balanced_grid_sync", "cdm_true_sync", "psd_balanced_sync", "control"]
ADVERSE = ["few", "shape", "shift", "self", "under_balanced", "under_alternative",
           "under_control", "over_balanced", "over_alternative", "over_control"]
VALID = ["valid", "valid_21", "valid_shift", "valid_other_grid", "valid_wide_dynamic"]


def make(out, kind, epoch):
    for i, z in enumerate([0, 5], 1):
        k = np.geomspace(.01, 3, 48)
        if kind == "valid_21":
            k = np.r_[.01, np.geomspace(.012, 2.9, 21), 3.]
        if kind == "few" and i == epoch:
            k = np.geomspace(.01, 3, 18)
        grids = [k.copy() for _ in NAMES]
        powers = [(1+.1*j)*k**(-.9)*(1+i) for j in range(4)]
        if kind == "valid_shift":
            grids[2][15] *= 1+1e-8
            powers[2] = 1.2*grids[2]**(-.9)*(1+i)
        if kind == "valid_other_grid":
            grids[1] = np.geomspace(.009, 3.1, 57)
            powers[1] = 1.1*grids[1]**(-.9)*(1+i)
        if kind == "valid_wide_dynamic":
            powers = [np.full(len(k), v) for v in (1e100, 1e-100, 2e-100, 1e200)]
        if i == epoch:
            if kind == "shape":
                grids[2] = np.r_[k, 3.1]
                powers[2] = 1.2*grids[2]**(-.9)*(1+i)
            if kind == "shift":
                grids[2][15] *= 1+2e-6
                powers[2] = 1.2*grids[2]**(-.9)*(1+i)
            if kind == "self":
                grids[2][15] *= 1+5e-7
                powers[2] = grids[2]**50
            if kind.startswith(("under_", "over_")):
                idx = {"balanced": 2, "alternative": 1, "control": 3}[kind.split("_")[1]]
                base, other = (1e250, 1e-250) if kind.startswith("under") else (1e-250, 1e250)
                powers = [np.full(len(k), base) for _ in NAMES]
                powers[idx] = np.full(len(k), other)
        for name, q, p in zip(NAMES, grids, powers):
            if not (np.all(np.isfinite(p)) and np.all(p>0) and np.all(np.diff(q)>0)):
                raise RuntimeError("invalid synthetic fixture")
            np.savetxt(out/f"{name}_00_z{i}_pk.dat", np.c_[q,p], fmt="%.17e",
                       header=f"Matter power spectrum P(k) at redshift z={z}")


class SpectrumAdmission(unittest.TestCase):
    def test_adverse_both_epochs(self):
        for kind in ADVERSE:
            for epoch in (1,2):
                with self.subTest(kind=kind, epoch=epoch), tempfile.TemporaryDirectory() as d:
                    out = Path(d)
                    make(out, kind, epoch)
                    with self.assertRaises(ValueError):
                        spectrum(out, ["control"])

    def test_valid(self):
        for kind in VALID:
            with self.subTest(kind=kind), tempfile.TemporaryDirectory() as d:
                out = Path(d)
                make(out, kind, 0)
                rows = spectrum(out, ["control"])
                self.assertEqual([row["z"] for row in rows], [0,5])
                json.dumps(rows, allow_nan=False)
                for row in rows:
                    curve = row["archived_ratio_curve_on_reference_nodes"]
                    self.assertGreater(row["mode_count"], 20)
                    if kind == "valid_21":
                        self.assertEqual(row["mode_count"], 21)
                    for arr in (curve["balanced_over_CDM"], curve["alternative_CDM_over_CDM"],
                                curve["other_cases_over_CDM"]["control"]):
                        self.assertEqual(len(arr), row["mode_count"])
                        self.assertTrue(np.all(np.isfinite(arr)))
                        self.assertTrue(np.all(np.asarray(arr)>0))


if __name__ == "__main__":
    unittest.main()
