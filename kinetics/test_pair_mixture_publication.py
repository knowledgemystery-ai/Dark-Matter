"""Numerical rejection must not publish or overwrite any pair-mixture table."""
import hashlib
import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import export_finite_cooling_pair_mixture_reference as export
from test_finite_cooling_pair_mixture_history_pairing import history


class Publication(unittest.TestCase):
    def run_case(self, failure, existing):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            eos, a, b, out = [root / name for name in ("eos.dat", "a.json", "b.json", "out")]
            eos.write_text("0 3.93 3.38\n1e-5 3.93 3.38\n1e-4 4.8 4.3\n1e-3 10.5 10.5\n")
            p, q = history(.01, .01)
            r, s = history(.05, .01, 2e-9)
            if failure == "late_rms":
                s["modes"][-1]["first_order_mixture_scalar_rms_p_over_TF"] *= 1.1
            if failure == "late_support":
                s["modes"][-1]["new_scalar_recoil_shape"]["count_fraction_by_epoch"][0][0] = -1.
            a.write_text(json.dumps(dict(eos_sha256=export.sha(eos), reference_sha256="a" * 64, cases=[p, r],
                                         anchor_temperature_GeV=export.TF, species_order=["86 eV scalar","stable fermion"])))
            b.write_text(json.dumps(dict(eos_sha256=export.sha(eos), reference_sha256="a" * 64, episodes=[q, s])))
            if existing:
                out.mkdir()
                (out / "instant-scalar-pair-mix-sigma0.10.dat").write_bytes(b"existing output must not change\n")
                (out / "unrelated.txt").write_bytes(b"unrelated sentinel\n")

            def snapshot():
                return {p.name: p.read_bytes() for p in out.iterdir()} if out.exists() else None

            before = snapshot()
            smooth = export.smooth
            calls = 0

            def inject(q, n, sigma, nodes):
                nonlocal calls
                calls += 1
                # Inject a coarse quadrature only after earlier widths pass.
                return smooth(q, n, sigma, 20 if calls == {"late_sigma": 2, "last_sigma": 4}.get(failure) else nodes)

            with patch.object(export, "smooth", side_effect=inject):
                if failure:
                    pattern = {"late_rms": "source RMS drift", "late_support": "finite and nonnegative",
                               "late_sigma": "squared momentum drift", "last_sigma": "squared momentum drift"}[failure]
                    with self.assertRaisesRegex(ValueError, pattern):
                        export.run(eos, a, b, out, 5200)
                    self.assertEqual(snapshot(), before)
                else:
                    receipt = export.run(eos, a, b, out, 5200)
                    rows = receipt["components"]
                    self.assertEqual(len(rows), 4)
                    self.assertEqual(len({row["file"] for row in rows}), 4)
                    for row in rows:
                        self.assertEqual(hashlib.sha256((out / row["file"]).read_bytes()).hexdigest(), row["sha256"])
                    if existing:
                        self.assertEqual((out / "unrelated.txt").read_bytes(), before["unrelated.txt"])

    def test_late_rms(self):
        for existing in (False, True):
            with self.subTest(existing=existing):
                self.run_case("late_rms", existing)

    def test_late_support(self):
        for existing in (False, True):
            with self.subTest(existing=existing):
                self.run_case("late_support", existing)

    def test_second_width(self):
        for existing in (False, True):
            with self.subTest(existing=existing):
                self.run_case("late_sigma", existing)

    def test_last_width(self):
        for existing in (False, True):
            with self.subTest(existing=existing):
                self.run_case("last_sigma", existing)

    def test_valid(self):
        for existing in (False, True):
            with self.subTest(existing=existing):
                self.run_case(None, existing)


if __name__ == "__main__":
    unittest.main()
