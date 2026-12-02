"""Synthetic producer/reader manifest provenance regression; no CLASS solver."""
import copy
import json
import tempfile
import unittest
from pathlib import Path

import numpy as np
import archived_class_scalar_tracer_reference as tracer


def fixture(fine, scale=1.):
    q = np.geomspace(1e-5, 100., 10001)
    f = np.exp(-q)
    count = 2.172523795019247e-11 * scale
    f *= count / (4. * np.pi * np.trapezoid(q*q*f, q))
    np.savetxt(fine / "scalar.dat", np.c_[q, f], fmt="%.16e")
    return {"components": [
        {"file": "stable.dat", "mass_eV": 20e6,
         "rest_number_per_today_Tgamma_cube": 3.692248452227043e-8 * scale,
         "omega_h2_from_retained_rest_count": .11816900374571636 * scale},
        {"file": "scalar.dat", "mass_eV": 86.,
         "rest_number_per_today_Tgamma_cube": count,
         "omega_h2_from_retained_rest_count": 2.9898242112084535e-10 * scale}]}


def mutations(base):
    for label, i, key, value in (
        ("wrong_scalar_filename", 1, "file", "stable.dat"),
        ("wrong_stable_filename", 0, "file", "scalar.dat"),
        ("wrong_scalar_mass", 1, "mass_eV", 87.),
        ("wrong_stable_mass", 0, "mass_eV", 19e6),
        ("negative_count", 1, "rest_number_per_today_Tgamma_cube", -1.),
        ("scalar_count_double", 1, "rest_number_per_today_Tgamma_cube", 2*base["components"][1]["rest_number_per_today_Tgamma_cube"]),
        ("stable_count_double", 0, "rest_number_per_today_Tgamma_cube", 2*base["components"][0]["rest_number_per_today_Tgamma_cube"]),
        ("scalar_density_half", 1, "omega_h2_from_retained_rest_count", .5*base["components"][1]["omega_h2_from_retained_rest_count"]),
        ("stable_density_double", 0, "omega_h2_from_retained_rest_count", 2*base["components"][0]["omega_h2_from_retained_rest_count"]),
        ("boolean_mass", 1, "mass_eV", True),
        ("string_density", 1, "omega_h2_from_retained_rest_count", str(base["components"][1]["omega_h2_from_retained_rest_count"]))):
        doc = copy.deepcopy(base)
        doc["components"][i][key] = value
        yield label, json.dumps(doc), 1.
    doc = copy.deepcopy(base)
    doc["components"][0]["file"], doc["components"][1]["file"] = "scalar.dat", "stable.dat"
    yield "swapped_labels_only", json.dumps(doc), 1.
    doc = copy.deepcopy(base)
    doc["components"].append(copy.deepcopy(doc["components"][1]))
    yield "third_component", json.dumps(doc), 1.
    doc = copy.deepcopy(base)
    del doc["components"][1]["rest_number_per_today_Tgamma_cube"]
    yield "missing_count", json.dumps(doc), 1.
    yield "wrong_PSD_count", json.dumps(base), 1.01
    yield "duplicate_key", json.dumps(base).replace('"file": "stable.dat"', '"file": "wrong.dat", "file": "stable.dat"'), 1.


def outputs(out):
    return {p.name: p.read_bytes() for p in out.iterdir() if p.is_file()}


class ManifestTest(unittest.TestCase):
    def test_invalid_before_publication(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            fine, out = root / "fine", root / "out"
            fine.mkdir(); out.mkdir()
            base = fixture(fine)
            (out / "scalar-balanced.dat").write_bytes(b"prior output")
            (out / "unrelated.txt").write_bytes(b"untouched")
            before = outputs(out)
            for name, data, scale in mutations(base):
                with self.subTest(name=name):
                    fixture(fine, scale)
                    (fine / "manifest.json").write_text(data)
                    with self.assertRaises(ValueError):
                        tracer.generate(fine, out)
                    self.assertEqual(outputs(out), before)

    def test_valid_producer_shape(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            fine, out = root / "fine", root / "out"
            fine.mkdir(); out.mkdir()
            for scale in (.5, 1., 2.):
                with self.subTest(scale=scale):
                    doc = fixture(fine, scale)
                    (fine / "manifest.json").write_text(json.dumps(doc))
                    result = tracer.generate(fine, out)
                    self.assertEqual(len(outputs(out)), 8)
                    self.assertEqual(result["scalar_density_omega_h2"], doc["components"][1]["omega_h2_from_retained_rest_count"])
                    json.dumps(result, allow_nan=False)


if __name__ == "__main__":
    unittest.main()
