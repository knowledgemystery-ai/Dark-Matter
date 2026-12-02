"""Regression: scientific preflight must not touch destination artifacts on failure."""
import hashlib
import json
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import numpy as np
import archived_class_scalar_tracer_reference as tracer


def snapshot(directory):
    return {p.name: p.read_bytes() for p in directory.iterdir() if p.is_file()}


def write_input(fine, scale):
    q = np.geomspace(1e-5 * scale, 100 * scale, 10001)
    f = np.exp(-q / scale)
    np.savetxt(fine / "scalar.dat", np.c_[q, f], fmt="%.16e")
    scalar_count = float(4*np.pi*np.trapezoid(q*q*f, q))
    (fine / "manifest.json").write_text(json.dumps({"components": [
        {"file": "stable.dat", "mass_eV": 20e6,
         "rest_number_per_today_Tgamma_cube": scalar_count*(.118/3e-10)*(86./20e6),
         "omega_h2_from_retained_rest_count": .118},
        {"file": "scalar.dat", "mass_eV": 86.,
         "rest_number_per_today_Tgamma_cube": scalar_count,
         "omega_h2_from_retained_rest_count": 3e-10}]}))


class PreflightTest(unittest.TestCase):
    def test_preflight(self):
        with tempfile.TemporaryDirectory() as directory:
            fine = Path(directory) / "fine"
            out = Path(directory) / "out"
            fine.mkdir()
            out.mkdir()
            write_input(fine, 1)
            inputs = snapshot(fine)
            result = tracer.generate(fine, out)
            outputs = snapshot(out)
            self.assertEqual(len(outputs), 8)
            self.assertEqual(result["psd_sha256"][1], hashlib.sha256(
                outputs["scalar-balanced.dat"]).hexdigest())
            self.assertEqual(snapshot(fine), inputs)
            json.dumps(result, allow_nan=False)
            for name, data in outputs.items():
                if name.endswith(".ini"):
                    self.assertIn(str(out), data.decode())

            def prepare(existing):
                for p in out.iterdir():
                    p.unlink()
                if existing:
                    for name in outputs:
                        (out / name).write_bytes(("prior:" + name).encode())
                (out / "unrelated.txt").write_bytes(b"unchanged")
                return snapshot(out)

            for scale in (3, 5, 10):
                write_input(fine, scale)
                inputs = snapshot(fine)
                for existing in (False, True):
                    with self.subTest(scale=scale, existing=existing):
                        before = prepare(existing)
                        with self.assertRaisesRegex(ValueError, "reference dilation gate"):
                            tracer.generate(fine, out)
                        self.assertEqual(snapshot(out), before)
                        self.assertEqual(snapshot(fine), inputs)

            write_input(fine, 1)
            inputs = snapshot(fine)
            actual = tracer.audit
            for stage in (1, 2, 3):
                for existing in (False, True):
                    with self.subTest(stage=stage, existing=existing):
                        before = prepare(existing)
                        calls = []

                        def injected(path, ns, qmax):
                            calls.append(Path(path).name)
                            if len(calls) == stage:
                                raise ValueError("injected audit failure")
                            return actual(path, ns, qmax)

                        with patch.object(tracer, "audit", side_effect=injected):
                            with self.assertRaisesRegex(ValueError, "injected audit failure"):
                                tracer.generate(fine, out)
                        self.assertEqual(len(calls), stage)
                        self.assertEqual(snapshot(out), before)
                        self.assertEqual(snapshot(fine), inputs)

            before = prepare(True)
            with patch.object(tracer, "audit", return_value={"results": [float("nan")]}):
                with self.assertRaises(ValueError):
                    tracer.generate(fine, out)
            self.assertEqual(snapshot(out), before)
            self.assertEqual(snapshot(fine), inputs)


if __name__ == "__main__":
    unittest.main()
