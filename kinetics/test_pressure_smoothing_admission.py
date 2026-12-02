"""Scoped admission and pre-publication regression for pressure smoothing."""
import hashlib
import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import numpy as np

import archived_class_pressure_balanced_reference as module


class PressureSmoothingAdmission(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.root = Path(self.tmp.name)
        self.raw = self.root / "raw.dat"
        self.out = self.root / "balanced.dat"
        self.q = np.geomspace(1e-5, 20., 2000)
        self.f = np.exp(-2*self.q)

    def write(self, q=None, f=None):
        np.savetxt(self.raw, np.c_[self.q if q is None else q,
                                   self.f if f is None else f])

    def check_refusal(self, sigma=.055):
        initial = self.raw.read_bytes()
        for existing in (False, True):
            with self.subTest(existing=existing):
                self.out.unlink(missing_ok=True)
                if existing:
                    self.out.write_bytes(b"previous result\n")
                with self.assertRaises(ValueError):
                    module.smoothing(self.raw, self.out, sigma)
                if existing:
                    self.assertEqual(self.out.read_bytes(), b"previous result\n")
                else:
                    self.assertFalse(self.out.exists())
                self.assertEqual(self.raw.read_bytes(), initial)
                self.assertFalse(list(self.root.glob(".pressure-smoothing-*")))

    def test_grid_psd_and_sigma_guards(self):
        for index, value in ((800, self.q[800]*1.0001), (800, self.q[799]), (0, 0.), (0, -1.)):
            q = self.q.copy(); q[index] = value
            with self.subTest(q_index=index, q_value=value):
                self.write(q=q); self.check_refusal()
        for value in (0., -1., np.nan, np.inf):
            f = self.f.copy(); f[800] = value
            with self.subTest(f_value=value):
                self.write(f=f); self.check_refusal()
        self.write()
        for sigma in (0., -.01, np.nan, np.inf):
            with self.subTest(sigma=sigma):
                self.check_refusal(sigma)

    def test_existing_pressure_gate_and_real_late_quadrature(self):
        self.write(f=np.exp(-self.q)); self.check_refusal()
        self.write(f=np.exp(-1.25*self.q)); self.check_refusal()
        self.write(); self.check_refusal(.2)

    def test_second_audit_and_strict_json_preflight(self):
        self.write()
        real = module.audit
        for fault in ('raise', 'nan'):
            for existing in (False, True):
                with self.subTest(fault=fault, existing=existing):
                    self.out.unlink(missing_ok=True)
                    if existing:
                        self.out.write_bytes(b"previous result\n")
                    initial = self.raw.read_bytes()
                    def second(*args):
                        if Path(args[0]) == self.raw:
                            return real(*args)
                        if fault == 'raise':
                            raise ValueError('injected second audit refusal')
                        return {'results': [{'fault': float('nan')}]}
                    with patch.object(module, 'audit', side_effect=second) as calls:
                        with self.assertRaises(ValueError):
                            module.smoothing(self.raw, self.out)
                    self.assertEqual(calls.call_count, 2)
                    if existing:
                        self.assertEqual(self.out.read_bytes(), b"previous result\n")
                    else:
                        self.assertFalse(self.out.exists())
                    self.assertEqual(self.raw.read_bytes(), initial)
                    self.assertFalse(list(self.root.glob(".pressure-smoothing-*")))

    def test_input_output_alias_and_valid_receipt(self):
        self.write()
        initial = self.raw.read_bytes()
        with self.assertRaises(ValueError):
            module.smoothing(self.raw, self.raw)
        self.assertEqual(self.raw.read_bytes(), initial)
        self.out.hardlink_to(self.raw)
        with self.assertRaises(ValueError):
            module.smoothing(self.raw, self.out)
        self.assertEqual(self.raw.read_bytes(), initial)
        self.out.unlink()
        self.out.write_bytes(b"previous result\n")
        result = module.smoothing(self.raw, self.out)
        json.dumps(result, allow_nan=False)
        self.assertEqual(result['input_and_output_sha256'], [
            hashlib.sha256(self.raw.read_bytes()).hexdigest(),
            hashlib.sha256(self.out.read_bytes()).hexdigest()])
        self.assertLess(abs(result['q_moments_after_over_before'][1]-1.), 6e-6)
        self.assertEqual(self.raw.read_bytes(), initial)
        self.assertFalse(list(self.root.glob(".pressure-smoothing-*")))


if __name__ == '__main__':
    unittest.main()
