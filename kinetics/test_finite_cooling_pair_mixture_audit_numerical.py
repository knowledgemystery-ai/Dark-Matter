"""Admission-only numerical contract tests; streaming is deliberately mocked."""
import copy
import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import finite_cooling_pair_mixture_audit_reference as audit
from test_finite_cooling_pair_mixture_audit_lineage import inputs,STREAM


class NumericalAdmissionTests(unittest.TestCase):
    def setUp(self):
        tmp=tempfile.TemporaryDirectory(); self.addCleanup(tmp.cleanup)
        root=Path(tmp.name); self.eos=root/'eos'; self.eos.write_text('synthetic EOS placeholder\n')
        self.prompt=root/'p'; self.pair=root/'q'; self.a,self.b=inputs(self.eos)

    def run_case(self,a,b):
        self.prompt.write_text(json.dumps(a)); self.pair.write_text(json.dumps(b))
        return audit.run(self.eos,self.prompt,self.pair)

    def test_adverse_admission(self):
        def mode(y,i=1): return y['episodes'][0]['modes'][i]
        def shape(y,i=1): return mode(y,i)['new_scalar_recoil_shape']
        def source(x): return x['cases'][0]['species'][0]
        cases=[
            ('wrong prompt cut',lambda x,y:x.update(cdf_thresholds_p_over_T=[.051]+x['cdf_thresholds_p_over_T'][1:])),
            ('wrong pair cut',lambda x,y:y.update(recoil_shape_probe_thresholds=[.051]+y['recoil_shape_probe_thresholds'][1:])),
            ('missing cut',lambda x,y:x['cdf_thresholds_p_over_T'].pop()),
            ('reversed grid',lambda x,y:x['cdf_thresholds_p_over_T'].reverse()),
            ('duplicate grid',lambda x,y:x['cdf_thresholds_p_over_T'].insert(0,.05)),
            ('count total',lambda x,y:shape(y).update(count_fraction_by_epoch=[[.4,.45,.05],[0.,0.,0.]])),
            ('probe disagreement',lambda x,y:shape(y,0)['fraction_below_thresholds'].__setitem__(4,.45)),
            ('descending mix',lambda x,y:(source(x)['CDF_at_probes'].__setitem__(4,.9),shape(y,0)['fraction_below_thresholds'].__setitem__(4,.9),shape(y)['fraction_below_thresholds'].__setitem__(4,.9))),
            ('mix above one',lambda x,y:(source(x)['CDF_at_probes'].__setitem__(-1,1.2),shape(y,0)['fraction_below_thresholds'].__setitem__(-1,1.2),shape(y)['fraction_below_thresholds'].__setitem__(-1,1.2))),
            ('negative pair abundance',lambda x,y:mode(y).update(new_scalar_omega=[[-.03,.02],[0.,0.]])),
            ('negative prompt abundance',lambda x,y:source(x).update(Omega_h2=-.01)),
            ('zero total',lambda x,y:mode(y).update(new_scalar_omega=[[-.12,.02],[0.,0.]])),
            ('negative count',lambda x,y:shape(y).update(count_fraction_by_epoch=[[-.2,1.15,.05],[0.,0.,0.]])),
            ('negative q2',lambda x,y:shape(y).update(q2_weighted_count_fraction_by_epoch=[[-.125,.9,.25],[0.,0.,0.]])),
        ]
        for label,mutate in cases:
            x,y=copy.deepcopy(self.a),copy.deepcopy(self.b); mutate(x,y)
            with self.subTest(label=label),patch.object(audit,'Background'),patch.object(audit,'stream_bounds',return_value=STREAM) as stream:
                with self.assertRaises(ValueError): self.run_case(x,y)
                stream.assert_not_called()

    def test_valid_endpoints(self):
        for prompt,pair,w in ((.12,.03,.2),(.12,0.,0.),(0.,.03,1.)):
            x,y=copy.deepcopy(self.a),copy.deepcopy(self.b)
            x['cases'][0]['species'][0]['Omega_h2']=prompt
            for mode in y['episodes'][0]['modes']: mode['new_scalar_omega']=[[pair,.02],[0.,0.]]
            with self.subTest(weight=w),patch.object(audit,'Background'),patch.object(audit,'stream_bounds',return_value=STREAM) as stream:
                r=self.run_case(x,y)
                self.assertEqual(r['cases'][0]['pair_fraction_of_two_component_count'],w)
                self.assertEqual(stream.call_count,2)


if __name__=='__main__': unittest.main()
