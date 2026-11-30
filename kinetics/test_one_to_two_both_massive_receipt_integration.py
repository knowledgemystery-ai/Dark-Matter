"""Exercise both receipt entry points with small manufactured chart substitutes."""
from copy import deepcopy
from hashlib import sha256
import json
import math
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

import numpy as np

import one_to_two_both_massive_grid_cross_receipt as grid
import one_to_two_both_massive_fixed_event_receipt as fixed


class Chart:
    def __init__(self, u, n=240):
        self.nq = n
        self.edges = np.geomspace(1e-5, 32., n+1)
        self.phi_volume = np.diff(self.edges**3)/(6*math.pi**2)
        self.chi_volume = 4*self.phi_volume
        self.qphi = np.array([.001, .004])
        for key in ('phi_energy', 'chi_energy', 'parentE', 'rateprefactor', 'ip', 'ic', 'wp', 'wc'):
            setattr(self, key, np.array([1., 2.]))

    def seed(self):
        return np.zeros(2*self.nq)

    def moments(self, y):
        n = self.nq
        return np.dot(y[:n], self.phi_volume), np.dot(y[n:], self.chi_volume), 0.

    def event(self, y):
        return np.array([-.1, .5]), np.array([.1, .5]), np.array([False, False])


def fixture(u, n, steps):
    k = Chart(u, n)
    y = np.where(k.edges[:-1] < .01, .2, 0.)
    state = np.r_[y, y/4]
    N = float(k.moments(state)[0])
    cold = float(np.dot(y, np.maximum(np.minimum(.003, k.edges[1:])**3-k.edges[:-1]**3, 0.)/(6*math.pi**2)))
    clocks = [dict(tGamma=t, N=N, cold_N_q003=cold, total_N_rate=.4,
                   direct_cold_rate_q003=-.1, ledger_relative_over_gross=1e-9,
                   limiter_fraction=.25) for t in (.01, .02)]
    return dict(terminal_state=state.tolist(), clocks=clocks, admission={'events': 2},
                scalar_over_M=u, steps=steps, identity=dict(receivers=n, scalar=u,
                source_receivers=240, source_event_sha256='event-tag'))


class ReceiptEntryPoints(unittest.TestCase):
    def setUp(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.reference = self.root/'base.json'
        self.regenerated = self.root/'regen.json'
        base = {'cases': []}
        regen = {'dual_mass_cases': []}
        for u in (.001, .05):
            rows = []
            g360 = []
            for nt in (8000, 16000):
                rows.append({'clocks': fixture(u, 240, nt)['clocks']})
                g360.append({'clocks': fixture(u, 360, nt)['clocks']})
                for n in (180, 360):
                    self.write(f'u{u}-g{n}-n{nt}.json', fixture(u, n, nt))
                self.write(f'u{u}-f360-n{nt}.json', fixture(u, 360, nt))
            base['cases'].append({'rows': rows})
            regen['dual_mass_cases'].append({'receivers': [{'receivers': 360, 'cases': g360}]})
        self.write('base.json', base)
        self.write('regen.json', regen)
        pin = sha256(self.reference.read_bytes()).hexdigest()
        rpin = sha256(self.regenerated.read_bytes()).hexdigest()
        for mod, values in ((grid, {'BothMassive': Chart, 'BothMassiveGrid': Chart, 'PIN': pin}),
                            (fixed, {'BothMassive': Chart, 'FrozenG360': lambda u: Chart(u, 360),
                                     'signature': lambda k: 'event-tag', 'PIN': pin,
                                     'REGENERATED_PIN': rpin})):
            values['admit'] = lambda k: {'events': 2}
            for key, value in values.items():
                p = patch.object(mod, key, value, create=True)
                p.start()
                self.addCleanup(p.stop)

    def write(self, name, value):
        (self.root/name).write_text(json.dumps(value))

    def run_grid(self):
        return grid.run(self.root, self.reference)

    def run_fixed(self):
        return fixed.run(self.root, self.reference, self.regenerated)

    def modify_raw(self, suffix, mutate):
        for nt in (8000, 16000):
            name = f'u0.001-{suffix}-n{nt}.json'
            obj = json.loads((self.root/name).read_text())
            mutate(obj)
            self.write(name, obj)

    def test_valid_both_entry_points(self):
        self.run_grid()
        self.run_fixed()

    def test_consistently_wrong_cold_count_grid(self):
        self.modify_raw('g180', lambda o: o['clocks'][-1].__setitem__('cold_N_q003', 1.05*o['clocks'][-1]['cold_N_q003']))
        with self.assertRaisesRegex(ArithmeticError, 'cold count'):
            self.run_grid()

    def test_consistently_wrong_cold_count_fixed(self):
        self.modify_raw('f360', lambda o: o['clocks'][-1].__setitem__('cold_N_q003', 1.05*o['clocks'][-1]['cold_N_q003']))
        with self.assertRaisesRegex(ArithmeticError, 'cold count'):
            self.run_fixed()

    def test_negative_ledger_grid(self):
        self.modify_raw('g180', lambda o: o['clocks'][0].__setitem__('ledger_relative_over_gross', -1.))
        with self.assertRaisesRegex(ArithmeticError, 'clock domain'):
            self.run_grid()

    def test_negative_ledger_fixed(self):
        self.modify_raw('f360', lambda o: o['clocks'][0].__setitem__('ledger_relative_over_gross', -1.))
        with self.assertRaises(ArithmeticError):
            self.run_fixed()

    def test_mutated_regenerated_summary(self):
        o = json.loads(self.regenerated.read_text())
        c = o['dual_mass_cases'][0]['receivers'][0]['cases'][0]['clocks'][-1]
        c['cold_N_q003'] *= 1.05
        self.write('regen.json', o)
        with self.assertRaisesRegex(ArithmeticError, 'regenerated G360 receipt'):
            self.run_fixed()


if __name__ == '__main__':
    unittest.main()
