"""Case identity and grouping for the finite-cooling CLASS tracer wrapper.

Synthetic CLASS-format transfer/background/log files, not solver output.
Only the EOS scale is injected; no payload provenance is certified.
"""
import itertools
import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import numpy as np
import prepare_finite_cooling_scalar_tracer_reference as target


class StubBackground:
    def __init__(self, eos):
        self.eos = eos

    def scale(self, temp):
        if temp != .001:
            raise ValueError("unexpected archive temperature")
        return 1e-8


def names(mode):
    prefix = "finite_cooling" + mode + "_tracer"
    return [f"{prefix}_{tag}_s{s}_sync"
            for tag in ("instant", "ratio5") for s in (10, 14)]


def fixture(root, cases, values):
    for name in set(cases):
        (root / (name + ".ini")).write_text("omega_ncdm = 1e-10\n")
        rho = 1e-10 / .6736**2
        (root / (name + "_00_background.dat")).write_text(
            "# 1:z 2:proper time [Mpc] 3:conf. time [Mpc] 4:H [1/Mpc] 5:(.)rho_ncdm[0]\n"
            f"99999999 0 1e-5 1 1\n0 1 1 1 {rho:.17g}\n")
        (root / (name + ".log")).write_text("".join(
            f"Mode k={k:.17g}: initializing vector at tau=0.02\n"
            for k in np.linspace(50./21, 50., 21)))
        for j, z in enumerate((0, 5, 20), 1):
            val = values.get(name, .305 if "s14" in name else .3)
            header = f"# transfer at redshift z={z}\n# 1:k (h/Mpc) 2:d_cdm 3:d_ncdm[0]\n"
            (root / f"{name}_00_z{j}_tk.dat").write_text(header + "".join(
                f"{k:.17g} -1 {-val:.17g}\n" for k in (.01, .015, .1, 1., 10., 12.)))


def malformed(mode):
    a, b, c, d = names(mode)
    other = names("_pairmix" if mode == "" else "")
    extra = a.replace("_s10_", "_s18_")
    return [
        ([a, a], {}),
        ([a, a, b], {a: .3, b: .34}),
        ([a, b, extra], {a: .3, b: .34, extra: .31}),
        ([a.replace("_instant_", "_other_")], {}),
        ([a, a.replace("_instant_", "_other_")], {}),
        ([a.replace("_instant_", "_instant_ratio5_")], {}),
        ([a.replace("finite_cooling", "unrelated_pairmix")], {}),
        ([a.replace("_sync", "_hierarchy_sync")], {}),
        ([extra], {}),
        ([a, other[1]], {}),
        ([a, other[2]], {}),
        ([a, other[0]], {}),
        ([a, b, c, d, other[0]], {}),
    ]


def snapshot(root):
    return {p.name: p.read_bytes() for p in root.iterdir()}


class GroupingTests(unittest.TestCase):
    def test_reject_ambiguous_case_sets_before_extraction(self):
        for mode in ("", "_pairmix"):
            for cases, values in malformed(mode):
                with self.subTest(mode=mode, cases=cases), tempfile.TemporaryDirectory() as d:
                    root = Path(d)
                    fixture(root, cases, values)
                    before = snapshot(root)
                    # The generic extractor accepts these synthetic files.
                    json.dumps(target.extract(root, cases, 1e-8), allow_nan=False)
                    with patch.object(target, "Background", StubBackground), \
                         patch.object(target, "extract", wraps=target.extract) as extraction:
                        with self.assertRaises(ValueError):
                            target.compare(root, root / "eos.dat", cases)
                        extraction.assert_not_called()
                    self.assertEqual(before, snapshot(root))
        with tempfile.TemporaryDirectory() as d, patch.object(target, "extract") as extraction:
            with self.assertRaises(ValueError):
                target.compare(Path(d), Path(d) / "eos.dat", [])
            extraction.assert_not_called()

    def test_all_nonempty_subsets_and_full_permutations(self):
        for mode in ("", "_pairmix"):
            full = names(mode)
            orders = [x for n in range(1, 4) for x in itertools.combinations(full, n)]
            orders += list(itertools.permutations(full))
            for order in orders:
                cases = list(order)
                with self.subTest(mode=mode, cases=cases), tempfile.TemporaryDirectory() as d:
                    root = Path(d)
                    fixture(root, cases, {})
                    before = snapshot(root)
                    with patch.object(target, "Background", StubBackground):
                        v = target.compare(root, root / "eos.dat", cases)
                    json.dumps(v, allow_nan=False)
                    self.assertEqual(before, snapshot(root))
                    self.assertEqual("first-order prompt plus pre-anchor spontaneous pair count" in v["scope"], bool(mode))
                    for row in v["rows"]:
                        self.assertEqual([c["case"] for c in row["cases"]], cases)
                        expected = {tag: sum(f"_{tag}_" in c for c in cases)
                                    for tag in ("instant", "ratio5")}
                        expected = {tag: n for tag, n in expected.items() if n}
                        actual = {c["history"]: c["smoothing_control_count"]
                                  for c in row["per_history_control_comparison"]}
                        self.assertEqual(actual, expected)

    def test_existing_spread_gate(self):
        for mode in ("", "_pairmix"):
            a, b = names(mode)[:2]
            with self.subTest(mode=mode), tempfile.TemporaryDirectory() as d:
                root = Path(d)
                fixture(root, [a, b], {a: .3, b: .34})
                with patch.object(target, "Background", StubBackground):
                    with self.assertRaisesRegex(ValueError, "two-control spread gate"):
                        target.compare(root, root / "eos.dat", [a, b])


if __name__ == "__main__":
    unittest.main()
