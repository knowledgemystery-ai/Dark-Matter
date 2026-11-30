"""Exact accumulator/return-expression regressions, without EOS/portal imports.

These tests isolate represented histogram accounting, not continuum tail physics.
"""
import ast
import math
import os
from pathlib import Path

import numpy as np
import pytest

SOURCE = Path(os.environ.get("DM_INJECTION_SOURCE", Path(__file__).with_name("empty_lepton_pair_spectrum_reference.py")))


def replay(batches, tf=1.):
    tree = ast.parse(SOURCE.read_text())
    spectrum = next(n for n in tree.body if isinstance(n, ast.FunctionDef) and n.name == "spectrum")
    accum = next(n for n in spectrum.body if isinstance(n, ast.FunctionDef) and n.name == "accum")
    init_names = {"dn", "rho", "pp", "edges", "hist", "inscale", "exterior_n", "exterior_rho"}
    init = [n for n in spectrum.body if isinstance(n, ast.Assign) and any(isinstance(t, ast.Name) and t.id in init_names for t in n.targets)]
    env = {"np": np, "TF": tf, "nhist": 97}
    exec(compile(ast.Module(body=init+[accum], type_ignores=[]), str(SOURCE), "exec"), env)
    for k, mi, ei, g, red in batches:
        env["accum"](k, mi, np.asarray(ei, dtype=float), np.asarray(g, dtype=float), red)
    ret = next(n for n in spectrum.body if isinstance(n, ast.Return))
    fields = {kw.arg: kw.value for kw in ret.value.keywords}
    with np.errstate(invalid="ignore", divide="ignore"):
        result = {k: eval(compile(ast.Expression(v), str(SOURCE), "eval"), env) for k,v in fields.items() if k in {"boltzmann_tail_fraction", "histogram_exterior_energy_fraction"}}
    return env, result


def reference(batches, tf):
    weights, energies, out_n, out_e = [], [], [], []
    for k, mi, ei, g, red in batches:
        if k != 0:
            continue
        for e, w in zip(np.asarray(ei).flat, np.asarray(g).flat, strict=True):
            p = math.sqrt(max(0., (float(e)-mi)*(float(e)+mi)))*red
            energy = math.hypot(p, mi)
            weights.append(float(w))
            energies.append(float(w)*energy)
            if p/tf > 90.:
                out_n.append(float(w))
                out_e.append(float(w)*energy)
    return math.fsum(out_n)/math.fsum(weights), math.fsum(out_e)/math.fsum(energies)


CASES = [
    ([(0, 0., [1.,91.], [1.,1e-18], 1.)], 1.),
    ([(0, 0., [1.,91.], [1.,1e-30], 1.)], 1.),
    ([(0, 0., [1.,91.], [1.,1e-8], 1.)], 1.),
    ([(0, 0., np.r_[1.,np.full(10000,2.)], np.r_[1.,np.full(10000,1e-16)], 1.)], 1.),
    ([(0, 0., np.r_[1.,np.full(10000,2.)], np.r_[1.,np.full(10000,2e-16)], 1.)], 1.),
    ([(0, 0., [1.,90.], [1.,.25], 1.)], 1.),
    ([(0, 0., [1.,np.nextafter(90.,np.inf)], [1.,1e-16], 1.)], 1.),
    ([(0, 0., [0.,10.,90.,91.], [1.,2.,3.,4.], 1.)], 1.),
    ([(0, .02, [[.03, .5],[2.,3.]], [[2.,1.],[.1,.01]], .5)], .01),
    ([(0, 0., [1.,91.], [1.,1e-30], 1.), (0,0.,[2.,92.],[.5,2e-30],1.)], 1.),
]


@pytest.mark.parametrize("batches,tf", CASES)
def test_direct_number_fraction(batches, tf):
    env, result = replay(batches, tf)
    expected, _ = reference(batches, tf)
    assert result["boltzmann_tail_fraction"][0] == pytest.approx(expected, rel=2e-14, abs=0.)
    assert env["dn"][0] > 0.


@pytest.mark.parametrize("batches,tf", CASES)
def test_direct_energy_fraction(batches, tf):
    _, result = replay(batches, tf)
    _, expected = reference(batches, tf)
    assert result["histogram_exterior_energy_fraction"][0] == pytest.approx(expected, rel=2e-14, abs=0.)


def test_all_species_and_nonhistogram_parent():
    batches = [(k, 0., [1.,91.], [1.,float(k+1)*1e-22], 1.) for k in range(4)]
    env, result = replay(batches)
    assert len(result["boltzmann_tail_fraction"]) == 3
    assert result["boltzmann_tail_fraction"] == pytest.approx([1e-22,2e-22,3e-22], rel=2e-14, abs=0.)
    assert result["histogram_exterior_energy_fraction"] == pytest.approx([91e-22,182e-22,273e-22], rel=2e-14, abs=0.)
    assert env["dn"][3] == 1.
    assert env["rho"][3] == 1.
