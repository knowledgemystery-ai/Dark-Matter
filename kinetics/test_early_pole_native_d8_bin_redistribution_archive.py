"""Check archived exact balanced-box primal, dual and strict sign witnesses."""
from fractions import Fraction as F
import gzip
import json
from pathlib import Path
import unittest


class Archive(unittest.TestCase):
    def test_relaxed_and_balanced_robustness(self):
        p=Path(__file__).parent/'results'/'early-pole-native-d8-bin-redistribution-2026-11-28.json.gz'
        x=json.loads(gzip.decompress(p.read_bytes()))
        qs=[[F(t) for t in row['q']] for row in x['exact_scalar_bins']]
        volume=[(b**3-a**3)/3 for a,b in qs]
        w=[v/sum(volume) for v in volume]
        self.assertEqual(len(w),6)
        self.assertEqual(len(set(q['index'] for q in x['exact_scalar_bins'])),6)
        for k in x['sign_robustness']:
            self.assertEqual(len(k['constraints']),9*len(k['moment_indices']))
            self.assertEqual([F(a) for a in k['exact_normalized_mass_weights']],w)
            balanced=F(k['balanced_open_radius_exact'])
            free=F(k['independent_open_radius_exact'])
            self.assertTrue(0<free<=balanced<=1)
            self.assertEqual(min([F(1)]+[F(d['balanced_exact_face_radius']) for d in k['constraints']
                                        if d['balanced_exact_face_radius'] is not None]),balanced)
            self.assertEqual(min([F(1)]+[F(d['independent_exact_face_radius']) for d in k['constraints']
                                        if d['independent_exact_face_radius'] is not None]),free)
            for d in k['constraints']:
                a=list(map(F,d['signed_gradients']))
                self.assertTrue(all(d['label']['required_sign']*t>=0 for t in a))
                e=list(map(F,d['balanced_unit_box_worst_direction']))
                tau=F(d['weighted_dual_slope'])
                m=F(d['nominal_worst_signed_margin'])
                loss=-sum(a[j]*e[j] for j in range(len(a)))
                self.assertEqual(len(a),len(w))
                self.assertTrue(all(-1<=z<=1 for z in e))
                self.assertEqual(sum(w[j]*e[j] for j in range(len(w))),0)
                self.assertEqual(loss,sum(abs(a[j]-tau*w[j]) for j in range(len(w))))
                self.assertEqual(loss,F(d['balanced_unit_box_loss']))
                self.assertEqual(sum(map(abs,a)),F(d['independently_shifted_unit_box_loss']))
                self.assertGreater(m-balanced*loss/2,0)
                if loss and m/loss==balanced:
                    self.assertEqual(m-balanced*loss,0)
                    if balanced<1:
                        slightly_above=(balanced+min(F(1),balanced+F(1,100)))/2
                        self.assertLess(m-slightly_above*loss,0)


if __name__=='__main__':
    unittest.main()
