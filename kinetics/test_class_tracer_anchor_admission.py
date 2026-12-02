"""Bounded CLASS anchor diagnostics regression; synthetic files, no CLASS run."""
import ast
import json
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


def fixture(out, name):
    anchor = .25
    labels = ['z', 'proper time [Gyr]', 'conf. time [Mpc]', 'H [1/Mpc]',
              'comov. dist.', 'ang.diam.dist.', 'lum. dist.', 'comov.snd.hrz.',
              '(.)rho_g', '(.)rho_b', '(.)rho_cdm', '(.)rho_ncdm[0]', '(.)p_ncdm[0]']
    table = np.ones((4, len(labels)))
    table[:, 0] = [9., 3., 1., 0.]
    table[:, 2] = [1., 2., 4., 10.]
    table[:, 3] = [4., 3., 2., .001]
    table[:, 11] = [1e-3, 1e-5, 1e-7, 1e-15]
    indices = list(range(1, len(labels) + 1))
    count = 21
    k = .001 * np.arange(1, count + 1)
    tau = 20. + np.arange(count)
    lines = None
    duplicate = False
    if name == 'valid_lower': anchor = .1
    elif name == 'valid_today': anchor = 1.
    elif name == 'valid_rounded_lower':
        table[0, 0] = 6.
        anchor = 1./7.
    elif name == 'valid_none': anchor = None
    elif name == 'before_domain': anchor = .01
    elif name == 'just_before_domain': anchor = np.nextafter(.1, 0.)
    elif name == 'after_domain': anchor = 1.1
    elif name == 'zero_anchor': anchor = 0.
    elif name == 'negative_anchor': anchor = -.1
    elif name == 'nan_anchor': anchor = float('nan')
    elif name == 'infinite_anchor': anchor = float('inf')
    elif name == 'bool_anchor': anchor = True
    elif name == 'text_anchor': anchor = '.25'
    elif name == 'duplicate_header': duplicate = True
    elif name == 'wrong_z_label': labels[0] = 'scale factor'
    elif name == 'wrong_H_label': labels[3] = 'H [km/s/Mpc]'
    elif name == 'wrong_tau_units': labels[2] = 'conf. time [Gyr]'
    elif name == 'duplicate_label': labels[12] = labels[11]
    elif name == 'duplicate_index': indices[12] = indices[11]
    elif name == 'extra_column': table = np.column_stack((table, np.ones(4)))
    elif name == 'reversed_rows': table = table[::-1]
    elif name == 'duplicate_z': table[1, 0] = table[0, 0]
    elif name == 'invalid_redshift': table[0, 0] = -1.
    elif name == 'decreasing_tau': table[2, 2] = .5
    elif name == 'negative_tau': table[0, 2] = -1.
    elif name == 'negative_H': table[-1, 3] = -.001
    elif name == 'zero_H': table[-1, 3] = 0.
    elif name == 'negative_rho': table[-1, 11] = -1e-15
    elif name == 'nan_H': table[0, 3] = float('nan')
    elif name == 'single_row': table = table[-1:]
    elif name == 'short_log': k, tau = k[:-1], tau[:-1]
    elif name == 'early_start': tau[0] = 1.5
    elif name == 'zero_k': k[0] = 0.
    elif name == 'negative_k': k[0] = -.001
    elif name == 'overflow_k': k[-1] = float('inf')
    elif name == 'overflow_product': k[-1], tau[-1] = 1e308, 1e308
    elif name == 'overflow_density': table[-1, 3] = 1e-200
    elif name == 'suffix_log': lines = [f'Mode k={a:e}: initializing vector at tau={b:e}junk' for a,b in zip(k,tau)]
    elif name == 'extra_malformed_log': lines = [f'Mode k={a:e}: initializing vector at tau={b:e}' for a,b in zip(k,tau)] + ['Mode k=oops: initializing vector at tau=3e1']
    elif name != 'valid': raise ValueError(name)
    header = '# ' + ' '.join(f'{i}:{label}' for i,label in zip(indices,labels)) + '\n'
    with (out / 'fixture_00_background.dat').open('w') as f:
        f.write(header * (2 if duplicate else 1))
        np.savetxt(f, table, fmt='%.17g')
    if lines is None:
        lines = [f'Mode k={a:e}: initializing vector at tau={b:e}' for a,b in zip(k,tau)]
    (out / 'fixture.log').write_text('\n'.join(lines) + '\n')
    return anchor


VALID = ('valid', 'valid_lower', 'valid_today', 'valid_rounded_lower', 'valid_none')
ADVERSE = ('before_domain', 'just_before_domain', 'after_domain', 'zero_anchor', 'negative_anchor',
           'nan_anchor', 'infinite_anchor', 'bool_anchor', 'text_anchor',
           'duplicate_header', 'wrong_z_label', 'wrong_H_label', 'wrong_tau_units',
           'duplicate_label', 'duplicate_index', 'extra_column', 'reversed_rows',
           'duplicate_z', 'invalid_redshift', 'decreasing_tau', 'negative_tau',
           'negative_H', 'zero_H', 'negative_rho', 'nan_H', 'single_row',
           'short_log', 'early_start', 'zero_k', 'negative_k', 'overflow_k',
           'overflow_product', 'overflow_density', 'suffix_log', 'extra_malformed_log')


class TracerAnchorAdmission(unittest.TestCase):
    def test_adverse(self):
        diagnostic = load(SOURCE)
        with tempfile.TemporaryDirectory() as t:
            out = Path(t)
            for name in ADVERSE:
                with self.subTest(name=name), self.assertRaises(ValueError):
                    diagnostic(out, ['fixture'], fixture(out, name))

    def test_valid(self):
        diagnostic = load(SOURCE)
        with tempfile.TemporaryDirectory() as t:
            out = Path(t)
            for name in VALID:
                with self.subTest(name=name):
                    anchor = fixture(out, name)
                    result = diagnostic(out, ['fixture'], anchor)
                    if anchor is None:
                        self.assertEqual(result, [])
                    else:
                        z = [6., 3., 1., 0.] if name == 'valid_rounded_lower' else [9., 3., 1., 0.]
                        expected_tau = float(np.interp(np.log(anchor), -np.log1p(z), [1., 2., 4., 10.]))
                        self.assertEqual(result, [dict(case='fixture', tau_at_archive_Mpc=expected_tau,
                            largest_mode_k_times_tau_at_archive=float(np.float64(.021)*expected_tau),
                            largest_k_times_tau_at_native_perturbation_start=float(np.float64(.021)*40.),
                            present_NATIVE_energy_density_omega_h2=float(.6736**2*np.float64(1e-15)/np.float64(.001)**2))])
                    json.dumps(result, allow_nan=False)


if __name__ == '__main__':
    unittest.main()
