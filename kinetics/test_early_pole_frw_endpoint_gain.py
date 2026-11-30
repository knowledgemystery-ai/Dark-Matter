"""Isolated diagnostic tests; not a test of physical evolution."""
import ast
import math
from pathlib import Path
from fractions import Fraction
import numpy as np
import pytest

SOURCE = Path(__file__).with_name('early_pole_live_scalar_exterior_frw_reference.py')


def _load_gain():
    tree = ast.parse(SOURCE.read_text())
    nodes = [n for n in tree.body if isinstance(n, ast.FunctionDef) and n.name == '_endpoint_gain']
    if not nodes:
        # Reproduce the original per-bin subtraction and reduction.
        return lambda a, b: float((b-a).sum())
    env = {'math': math}
    exec(compile(ast.Module(body=nodes, type_ignores=[]), str(SOURCE), 'exec'), env)
    return env['_endpoint_gain']


def _exact(a, b):
    return float(sum((Fraction.from_float(float(y))-Fraction.from_float(float(x))
                      for x, y in zip(a, b, strict=True)), Fraction(0)))


@pytest.mark.parametrize('exponent', [-20, -40, -70])
@pytest.mark.parametrize('n', [3, 11, 32])
@pytest.mark.parametrize('sign', [-1, 1])
@pytest.mark.parametrize('kind', ['reduction', 'subtraction'])
def test_signed_residual(exponent, n, sign, kind):
    big = 2.**exponent
    tiny = 2.**(exponent-54)
    if kind == 'reduction':
        a = np.array([big, tiny, 2*big]+[tiny]*(n-3))
        b = np.array([2*big, 2*tiny, big]+[tiny]*(n-3))
    else:
        a = np.array([tiny, big]+[tiny]*(n-2))
        b = np.array([big, 0.]+[tiny]*(n-2))
    if sign < 0:
        a, b = b, a
    expected = _exact(a, b)
    assert expected != 0.
    assert _load_gain()(a, b) == expected


def test_ordinary_dyadic_and_empty():
    gain = _load_gain()
    rng = np.random.default_rng(231)
    for n in (1, 11, 32, 128):
        for _ in range(100):
            a = np.ldexp(rng.integers(0, 1000, size=n).astype(float), -70)
            b = np.ldexp(rng.integers(0, 1000, size=n).astype(float), -70)
            assert gain(a, b) == _exact(a, b)
    assert gain(np.array([]), np.array([])) == 0.
