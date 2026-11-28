from fractions import Fraction as F
import gzip
import json
from pathlib import Path
import unittest

import numpy as np

from early_pole_native_d8_panel_sign_ledger import show
from early_pole_native_d8_upper_signed_nodes import transition


class PanelSigns(unittest.TestCase):
    def test_exact_hidden_local_loss_and_cumulative_reversal(self):
        W=np.ones([3,3,3])*7.
        W[:,:,1]=3.
        W[:,:,2]=np.array([1,4,5])[:,None]
        q=[(1,2),(2,3),(3,4)]
        r=show(q,W,W,F(1))[0]
        self.assertEqual(r['counts'],[1,0,2])
        self.assertEqual(r['summed_exact_rational_bounds'],['1','1'])
        self.assertEqual(r['cumulative_sign_by_q_edge'],[-1,-1,1])
        self.assertEqual(r['first_persistent_prefix_end_q'],4)
        a,b=r['gross_absolute_panel_net_over_total_cancellation_enclosure']
        self.assertLess(a,5)
        self.assertGreater(b,5)

    def test_archived_sign_ranges(self):
        p=Path(__file__).parent/'results'/'early-pole-native-d8-panel-sign-ledger-2026-11-28.json.gz'
        x=json.loads(gzip.decompress(p.read_bytes()))
        self.assertEqual(len(x['paths']),9)
        for r in x['paths']:
            e=r['panel_edges']
            spans=list(zip(e[:-1],e[1:],strict=True))
            want=1 if r['level']!=2 and r['q'][0]<1e-5 else -1
            for t in r['observed_moments']:
                self.assertEqual(t['sign'],want)
                self.assertEqual(sum(t['counts']),len(spans))
                s=[]
                for z in t['ordered_strict_panel_sign_blocks']:
                    self.assertIn(z['q'][0],e)
                    self.assertIn(z['q'][1],e)
                    self.assertEqual(e.index(z['q'][1])-e.index(z['q'][0]),z['count'])
                    s.extend([z['sign']]*z['count'])
                self.assertEqual(len(s),len(spans))
                self.assertEqual([s.count(j) for j in (-1,0,1)],t['counts'])
                self.assertIn(t['first_persistent_prefix_end_q'],e)
                pref=t['cumulative_sign_by_q_edge']
                i=e.index(t['first_persistent_prefix_end_q'])-1
                self.assertTrue(all(v==want for v in pref[i:]))
                if i:
                    self.assertNotEqual(pref[i-1],want)

    def test_different_node_signs_inside_integrated_positive_panel(self):
        base=Path(__file__).parent/'results'
        panel=json.loads(gzip.decompress((base/'early-pole-native-d8-panel-sign-ledger-2026-11-28.json.gz').read_bytes()))
        nodes=json.loads((base/'early-pole-native-d8-upper-signed-nodes-2026-11-28.json').read_bytes())
        self.assertEqual(panel['held_n'],nodes['held_n'])
        p=panel['paths'][-1]
        self.assertEqual(p['level'],8)
        flip,=p['adjacent_shared_strict_flips']
        self.assertEqual(flip['finite_scalar_bins'],[26,26])
        self.assertTrue(F(flip['exact_occupation_interval'][0])<F(panel['held_n'])<F(flip['exact_occupation_interval'][1]))
        self.assertEqual(flip['moment_signs_in_left_right'],[1,-1])
        for m,(n0,n1) in zip(nodes['meshes'],[(74,78),(148,156)],strict=True):
            f,=m['adjacent_sample_sign_changes']
            self.assertEqual(m['counts'],[n0,0,n1])
            self.assertEqual(f['signs'],[1,-1])
            self.assertEqual(f['panels'],[176,176])
            self.assertEqual(f['finite_scalar_bins'],[26,26])
            self.assertTrue(flip['q_edges'][0]<f['left']<f['right']<flip['q_edges'][1])
        self.assertEqual(sum(t['count'] for t in p['observed_moments'][0]['ordered_strict_panel_sign_blocks']),38)

    def test_sample_sign_changes_not_assumed_monotone(self):
        t=transition([(1,1,4,6),(2,-1,4,6),(3,1,4,6)])
        self.assertEqual(t['counts'],[1,0,2])
        self.assertEqual([z['signs'] for z in t['adjacent_sample_sign_changes']],[[1,-1],[-1,1]])


if __name__=='__main__':
    unittest.main()
