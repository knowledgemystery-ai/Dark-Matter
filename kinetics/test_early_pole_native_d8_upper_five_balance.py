from fractions import Fraction as F
import gzip
import json
import os
from pathlib import Path
import unittest

from early_pole_native_d8_upper_balanced_smooth_switch import moment,shape
from early_pole_native_d8_upper_five_balance import exact_solve,ledger
from early_pole_native_d8_upper_switch_profile import KNOTS,TUBE,profile


class FiveExactBalances(unittest.TestCase):
    def test_rational_correction_elimination(self):
        A=[[F(3),F(2)],[F(2),F(3)]]
        self.assertEqual(exact_solve(A,[F(1),F(0)]),[F(3,5),F(-2,5)])
        with self.assertRaisesRegex(ArithmeticError,'Singular'):
            exact_solve([[F(1),F(1)]]*2,[F(1),F(0)])

    def test_exact_geometric_and_both_numerical_meshes(self):
        p=Path(__file__).parent/'results'
        q=p/'early-pole-native-d8-upper-five-balance-2026-11-28.json.gz'
        z=json.loads(gzip.decompress(q.read_bytes()))
        root=Path(os.environ.get('D8_VERIFIED_ORIGINAL_RESULTS',p))
        basis=[]
        for a in z['exact_corrections']:
            n,d=(int(v,0) for v in a['coefficient_rational_hex'])
            coeff=F(n,d)
            k=[tuple(map(F,t)) for t in a['knots']]
            self.assertLess(abs(coeff),TUBE)
            self.assertTrue(k[-1][0]<KNOTS[0][0] or KNOTS[-1][0]<k[0][0])
            basis.append((k,coeff))
        basis.sort()
        self.assertTrue(all(a[0][-1][0]<b[0][0][0] for a,b in zip(basis[:-1],basis[1:],strict=True)))
        self.assertEqual(TUBE*moment(KNOTS)+sum(c*moment(k) for k,c in basis),0)
        rows,_,_=ledger(root)
        for M,ref in zip(rows,z['corrected_meshes'],strict=True):
            t=[profile(q)+sum(c*shape(q,k) for k,c in basis) for q,*_ in M]
            self.assertLessEqual(max(map(abs,t)),TUBE)
            for col in (1,2):
                self.assertEqual(sum(v*row[col] for v,row in zip(t,M,strict=True)),0)
            self.assertEqual(len(ref['sampled_switch_indices']),3)
            self.assertLess(ref['witness_net'],0)
            self.assertLess(abs(ref['witness_net']/ref['unperturbed_net']-1),2e-6)


if __name__=='__main__':
    unittest.main()
