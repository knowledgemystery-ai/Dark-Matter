"""Producer metadata and epoch-axis admission; no geodesic solver replay."""
import copy
import unittest
from unittest.mock import patch

import finite_cooling_pair_mixture_audit_reference as audit
import test_finite_cooling_pair_mixture_audit_lineage as fixtures


def mutations():
    def modes(b,i=0): return b['episodes'][i]['modes']
    yield 'swapped',lambda b:modes(b).reverse()
    yield 'duplicate coarse',lambda b:modes(b).__setitem__(1,copy.deepcopy(modes(b)[0]))
    yield 'duplicate fine',lambda b:modes(b).__setitem__(0,copy.deepcopy(modes(b)[1]))
    for i,k,v in ((1,'steps',63),(0,'incoming_momentum_bins',43),(0,'steps',32.),
                  (1,'incoming_momentum_bins','56'),(0,'steps',True),
                  (1,'epoch_order',['post','pre']),(0,'epoch_order',['pre','pre']),
                  (1,'epoch_order',['pre','post','other']),(1,'epoch_order',None)):
        yield (i,k,v),lambda b,i=i,k=k,v=v:modes(b)[i].update({k:v})
    for i,k in ((0,'steps'),(1,'incoming_momentum_bins'),(0,'epoch_order')):
        yield ('missing',i,k),lambda b,i=i,k=k:modes(b)[i].pop(k)
    yield 'modes missing',lambda b:b['episodes'][0].pop('modes')
    yield 'modes null',lambda b:b['episodes'][0].update(modes=None)
    yield 'one mode',lambda b:modes(b).pop()
    yield 'three modes',lambda b:modes(b).append(copy.deepcopy(modes(b)[1]))
    yield 'not object',lambda b:modes(b).__setitem__(0,[])
    yield 'late wrong bins',lambda b:modes(b,1)[1].update(incoming_momentum_bins=42)


class ModeMetadataTests(unittest.TestCase):
    setUp=fixtures.LineageTests.setUp
    run_case=fixtures.LineageTests.run_case

    def test_mode_metadata_preflight(self):
        for label,mutate in mutations():
            b=copy.deepcopy(self.b); mutate(b)
            with self.subTest(label=label),patch.object(audit,'Background') as bg,patch.object(audit,'stream_bounds',return_value=fixtures.STREAM) as stream:
                with self.assertRaises(ValueError): self.run_case(self.a,b)
                bg.assert_not_called(); stream.assert_not_called()

    def test_epoch_axis_length(self):
        for extra in (False,True):
            b=copy.deepcopy(self.b); mode=b['episodes'][0]['modes'][1]; shape=mode['new_scalar_recoil_shape']
            for k in ('count_fraction_by_epoch','q2_weighted_count_fraction_by_epoch'):
                if extra: shape[k].append([0.,0.,0.])
                else: shape[k].pop()
            if extra: mode['new_scalar_omega'].append([0.,0.])
            else: mode['new_scalar_omega'].pop()
            with self.subTest(extra=extra),patch.object(audit,'Background'),patch.object(audit,'stream_bounds',return_value=fixtures.STREAM) as stream:
                with self.assertRaises(ValueError): self.run_case(self.a,b)
                stream.assert_not_called()

    def test_valid_distinct_modes(self):
        b=copy.deepcopy(self.b)
        for row in b['episodes']:
            coarse=row['modes'][0]
            coarse['new_scalar_recoil_shape']['fraction_below_thresholds'][0]=.011
            coarse['new_scalar_omega'][0][0]=.0301
        with patch.object(audit,'Background'),patch.object(audit,'stream_bounds',return_value=fixtures.STREAM) as stream:
            result=self.run_case(self.a,b)
            self.assertEqual(stream.call_count,2)
            for row in result['cases']:
                self.assertEqual(row['pair_fraction_of_two_component_count'],.2)
                self.assertAlmostEqual(row['pair_shape_absolute_max_CDF_probe_difference'],.001)


if __name__=='__main__': unittest.main()
