"""Isolated actual Screened.collision method, controlled single-packet geometry."""
import ast
from decimal import Decimal, localcontext
import os
from pathlib import Path
from types import SimpleNamespace
import numpy as np
import pytest
from scipy.special import expit


def method():
    path = Path(os.environ.get('SCREENED_SOURCE', Path(__file__).with_name(
        'early_pole_archived_cold_screened_elastic_reference.py')))
    tree = ast.parse(path.read_text())
    cls = next(n for n in tree.body if isinstance(n, ast.ClassDef) and n.name == 'Screened')
    node = next(n for n in cls.body if isinstance(n, ast.FunctionDef) and n.name == 'collision')
    scope = {'np': np, 'expit': expit}
    exec(compile(ast.Module(body=[node], type_ignores=[]), str(path), 'exec'), scope)
    return scope['collision']


def reference(logits):
    with localcontext() as ctx:
        ctx.prec = 100
        a, b, c, d = map(Decimal.from_float, map(float, logits))
        # Independent directed odds, stable even when binary64 occupations round to 1.
        f = [1 / (1 + (-x).exp()) for x in (a, b, c, d)]
        v = [1 / (1 + x.exp()) for x in (a, b, c, d)]
        plus = f[0]*f[1]*v[2]*v[3]
        minus = f[2]*f[3]*v[0]*v[1]
        aff = a+b-c-d
        rate = plus-minus if aff else Decimal(0)
        mobility = rate/aff if aff else (plus*minus).sqrt()
        return float(rate), float(mobility), float(aff)


def packet(logits, split):
    e = np.array([[2., .25], [1., .25], [2., .25], [3., .25]])
    f = np.zeros_like(e)
    a, b, c, d = logits
    f[:, 0] = (a, c, b, d)
    M = SimpleNamespace(r=[slice(0, 0), slice(0, 2), slice(2, 4)], shape=e,
        cells=[SimpleNamespace(pfrombare=lambda x: x) for _ in range(4)])
    m = SimpleNamespace(M=M, graph=(np.array([[0],[2],[1]]), np.zeros((3,1)),
        np.array([2.]), np.array([1.5]), np.array([1.])), reject_E=0.,
        factor=1., strength=1., cut=.08)
    result = method()(m, e, f, e, split_affinity=split)
    assert m.reject_E == 0.
    return result


CASES = [(0, 0, 0, 0), (2, -1, 1, 0), (2, -1, 1, .125),
         (40,40,39,40), (39,40,40,40), (40,40,40,40),
         (45,-45,45,-45), (45,-45,44.5,-45), (45,-45,45,-44.5),
         (40,-20,40,0), (40,0,40,-20),
         (45,45,35,45), (35,45,45,45),
         (40,40,40,40-2**-40), (36,36,35,36),
         (-40,-40,-39,-40), (-45,45,-44.5,45),
         (8,4,1,1), (8,4,1,1+2**-20), (8,4,1,1-2**-20)]


@pytest.mark.parametrize('logits', CASES)
def test_rate_and_split(logits):
    rate, mobility, aff = reference(logits)
    out, ent, work, heat = packet(logits, False)
    assert -out[0,0] == pytest.approx(rate, rel=4e-13, abs=0.)
    assert ent == pytest.approx(rate*aff, rel=4e-13, abs=0.)
    assert heat == pytest.approx(rate, rel=4e-13, abs=0.)
    split = packet(logits, True)
    assert split['conductance'] == pytest.approx(mobility, rel=4e-13, abs=0.)
    assert split['entropy'] == pytest.approx(rate*aff, rel=4e-13, abs=0.)
    assert work == pytest.approx(0., abs=1e-14)


@pytest.mark.parametrize('logits', [(200,200,199,200),(-200,-200,-199,-200),
                                    (300,300,299,300),(300,300,300,299)])
def test_sqrt_product_not_prematurely_underflowed(logits):
    rate, _, aff = reference(logits)
    out, ent, _, _ = packet(logits, False)
    assert rate != 0.
    assert -out[0,0] == pytest.approx(rate, rel=4e-13, abs=0.)
    assert ent == pytest.approx(rate*aff, rel=4e-13, abs=0.)
