"""Targeted CLASS v3.3.4 present-row admission; synthetic files, not a native run."""
import ast
import json
import math
from pathlib import Path
import re
import tempfile
import unittest

import numpy as np

SOURCE = Path(__file__).with_name('archived_class_scalar_tracer_reference.py')


def load(path):
    tree = ast.parse(path.read_text())
    extract = next(n for n in tree.body if isinstance(n, ast.FunctionDef) and n.name == 'extract')
    branch = next(n for n in extract.body if isinstance(n, ast.If) and ast.unparse(n.test) == 'anchor is not None')
    wrapper = ast.parse('def diagnostic(out,cases,anchor):\n    details=[]\n    return details\n')
    wrapper.body[0].body.insert(1, branch)
    ns = dict(np=np, re=re)
    exec(compile(ast.fix_missing_locations(wrapper), str(path), 'exec'), ns)
    return ns['diagnostic']


def native_end(loga_ini, count):
    # Same arithmetic order as background.c v3.3.4 lines 1940-1942, 2720, 2508.
    n = count - 1
    end = loga_ini + n * (0. - loga_ini) / n
    return 1. / math.exp(loga_ini) - 1., 1. / math.exp(end) - 1.


VALID = ('zero', 'negative_zero', 'roundoff_positive', 'roundoff_negative',
         'native_default', 'native_positive', 'native_negative', 'no_anchor')
ADVERSE = ('truncated_one', 'truncated_two', 'early_1e-3', 'early_1e-6', 'early_1e-8',
           'future_1e-8', 'outside_positive', 'outside_negative', 'future_half')


def fixture(out, name):
    labels = ['z', 'proper time [Gyr]', 'conf. time [Mpc]', 'H [1/Mpc]',
              'comov. dist.', 'ang.diam.dist.', 'lum. dist.', 'comov.snd.hrz.',
              '(.)rho_g', '(.)rho_b', '(.)rho_cdm', '(.)rho_ncdm[0]', '(.)p_ncdm[0]']
    table = np.ones((4, len(labels)))
    table[:, 0] = [9., 3., 1., 0.]
    table[:, 2] = [1., 2., 4., 10.]
    table[:, 3] = [4., 3., 2., .001]
    table[:, 11] = [1e-3, 1e-5, 1e-7, 1e-15]
    bound = 8. * np.finfo(float).eps * np.log1p(table[0, 0])
    anchor = .25
    if name == 'negative_zero': table[-1, 0] = -0.
    elif name == 'roundoff_positive': table[-1, 0] = bound / 2.
    elif name == 'roundoff_negative': table[-1, 0] = -bound / 2.
    elif name == 'native_default': table[[0, -1], 0] = native_end(math.log(1e-14), 40000)
    elif name == 'native_positive': table[[0, -1], 0] = native_end(-208.44408950441573, 24535)
    elif name == 'native_negative': table[[0, -1], 0] = native_end(-428.43257793760864, 91015)
    elif name == 'no_anchor': return None
    elif name == 'truncated_one': table = table[:-1]
    elif name == 'truncated_two': table = table[:-2]
    elif name == 'early_1e-3': table[-1, 0] = 1e-3
    elif name == 'early_1e-6': table[-1, 0] = 1e-6
    elif name == 'early_1e-8': table[-1, 0] = 1e-8
    elif name == 'future_1e-8': table[-1, 0] = -1e-8
    elif name == 'outside_positive': table[-1, 0] = 2. * bound
    elif name == 'outside_negative': table[-1, 0] = -2. * bound
    elif name == 'future_half': table[-1, 0] = -.5
    elif name != 'zero': raise ValueError(name)
    with (out / 'fixture_00_background.dat').open('w') as f:
        f.write('# ' + ' '.join(f'{i}:{label}' for i, label in enumerate(labels, 1)) + '\n')
        np.savetxt(f, table, fmt='%24.12e')
    (out / 'fixture.log').write_text('\n'.join(f'Mode k={a:e}: initializing vector at tau={b:e}'
        for a, b in zip(.001 * np.arange(1, 22), 20. + np.arange(21))) + '\n')
    return anchor


class TracerPresentRowAdmission(unittest.TestCase):
    def test_adverse(self):
        diagnostic = load(SOURCE)
        for name in ADVERSE:
            with self.subTest(name=name), tempfile.TemporaryDirectory() as t:
                out = Path(t)
                with self.assertRaisesRegex(ValueError, 'not at the present epoch'):
                    diagnostic(out, ['fixture'], fixture(out, name))

    def test_valid(self):
        diagnostic = load(SOURCE)
        for name in VALID:
            with self.subTest(name=name), tempfile.TemporaryDirectory() as t:
                out = Path(t)
                result = diagnostic(out, ['fixture'], fixture(out, name))
                if name == 'no_anchor':
                    self.assertEqual(result, [])
                else:
                    self.assertEqual(result[0]['present_NATIVE_energy_density_omega_h2'],
                        float(.6736**2 * np.float64(1e-15) / np.float64(.001)**2))
                    self.assertEqual(result[0]['tau_at_archive_Mpc'], 2.)
                json.dumps(result, allow_nan=False)


if __name__ == '__main__':
    unittest.main()
