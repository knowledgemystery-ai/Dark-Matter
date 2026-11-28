import unittest

from early_pole_native_full_cold_support import join, GATE, LOW_Q, UP_Q, PANELS


def fixture():
    counts = (1, 3, 3)
    levels = (2, 4, 8)
    n = 2.5e-9
    def make_row(level, field, ne, pair):
        return dict(level=level, moment_count=ne, **{field: [
            dict(exact_accumulated_inputs=list(pair)) for _ in range(ne)
        ]})
    d8 = dict(q=LOW_Q[:], held_n=n, strict_gate=GATE, exact_ids=PANELS[:],
              weighted_and_raw_max_drift=[1e-6, 2e-6],
              node_hashes=[{f'upper-{j:03d}-{i:02d}.json': 'a'*64 for j in PANELS
                            for i in range(2**(k+1))} for k in (1, 2)],
              net_weighted=[dict(exact=['-3', '-2']) for _ in range(3)])
    a = dict(q=LOW_Q[:], held_n=n, charts=[make_row(k, 'observed', w, ('-3', '-2'))
                                         for k, w in zip(levels[:2], counts[:2], strict=True)])
    b = dict(exact_joined_q=UP_Q[:], common_held_n=n, by_level=[
        make_row(k, 'joined', w, ('4', '5')) for k, w in zip(levels, counts, strict=True)])
    return a, d8, b


class FullColdSupport(unittest.TestCase):
    def test_exact_addition_and_cancellation(self):
        a, d8, b = fixture()
        out = join(a, d8, b)
        self.assertEqual([x['moment_count'] for x in out['by_level']], [1, 3, 3])
        self.assertEqual(out['by_level'][2]['observed'][0]['exact_accumulated_inputs'], ['1', '3'])
        self.assertEqual(out['by_level'][2]['observed'][0]['strict_sign'], 1)
        d8['net_weighted'][0]['exact'] = ['-6', '-4']
        self.assertEqual(join(a, d8, b)['by_level'][2]['observed'][0]['strict_sign'], 0)

    def test_no_gap_or_incomplete_mesh_or_inferred_d2_energy(self):
        a, d8, b = fixture()
        b['exact_joined_q'][0] = 3.01e-6
        with self.assertRaises(ArithmeticError):
            join(a, d8, b)
        a, d8, b = fixture()
        del d8['node_hashes'][0]['upper-035-03.json']
        with self.assertRaises(ArithmeticError):
            join(a, d8, b)
        a, d8, b = fixture()
        b['by_level'][0]['joined'] *= 3
        with self.assertRaises(ArithmeticError):
            join(a, d8, b)
