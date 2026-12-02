"""Regression of the archived finite-shell PSD export admission in Python and -O."""
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest


HERE = Path(__file__).resolve().parent
EXPORT = HERE / "export_archived_class_psd_reference.py"
SNAPSHOT = HERE / "results" / "low-reheat-quantum-bridge-wide-shape-2026-11-26.json"


class ArchivedClassPsdExportAdmission(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.root = Path(self.tmp.name)
        self.eos = self.root / "synthetic-late-eos.dat"
        # Deliberately synthetic: isolate smoothing checks, no external EOS needed.
        self.eos.write_text("0 3.93 3.38\n1e-5 3.93 3.38\n1e-4 4.8 4.3\n1e-3 10.5 10.5\n")

    def run_export(self, mode, label, sigma, nodes=3200):
        dest = self.root / label
        args = [sys.executable] + (["-O"] if mode else [])
        args += ["-W", "error", str(EXPORT), str(self.eos), str(SNAPSHOT), str(dest),
                 "--sigma", str(sigma), "--nodes", str(nodes)]
        env = dict(os.environ, OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1")
        return subprocess.run(args, env=env, capture_output=True, text=True, timeout=45), dest

    def test_bad_smoothing_refused_without_publication_in_both_modes(self):
        for mode in (False, True):
            for sigma, error in ((.04, "moment drift"), (.08, "moment drift"),
                                 (.0001, "sampled spline positivity")):
                with self.subTest(optimized=mode, sigma=sigma):
                    result, dest = self.run_export(mode, f"bad-{mode}-{sigma}", sigma)
                    self.assertNotEqual(result.returncode, 0)
                    self.assertIn("ValueError", result.stderr)
                    self.assertIn(error, result.stderr)
                    self.assertFalse((dest / "manifest.json").exists())
                    self.assertEqual(list(dest.glob("*.dat")), [])

    def test_valid_standard_and_fine_modes_identical(self):
        for sigma, nodes in ((.010, 3200), (.006, 6200)):
            with self.subTest(sigma=sigma):
                baseline, left = self.run_export(False, f"good-normal-{nodes}", sigma, nodes)
                optimized, right = self.run_export(True, f"good-opt-{nodes}", sigma, nodes)
                self.assertEqual(baseline.returncode, 0, baseline.stderr)
                self.assertEqual(optimized.returncode, 0, optimized.stderr)
                for file in ("manifest.json", "stable.dat", "scalar.dat"):
                    self.assertEqual((left / file).read_bytes(), (right / file).read_bytes())
                manifest = json.loads((left / "manifest.json").read_text())
                self.assertEqual(manifest["grid_nodes"], nodes)
                for component in manifest["components"]:
                    self.assertLess(max(abs(x - 1.) for x in component["table_q_moments_1_2_3_over_shell"]), .0012)


if __name__ == "__main__":
    unittest.main()
