"""Producer abundance matrix admission; synthetic, not a solver replay."""
import copy
import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import finite_cooling_pair_mixture_audit_reference as audit
from test_pair_prompt_species import inputs, STREAM


class PairAbundanceMatrixTests(unittest.TestCase):
    def setUp(self):
        tmp=tempfile.TemporaryDirectory(); self.addCleanup(tmp.cleanup)
        root=Path(tmp.name); self.eos=root/'eos'; self.eos.write_text('synthetic EOS\n')
        self.prompt=root/'prompt.json'; self.pair=root/'pair.json'; self.a,self.b=inputs(self.eos)

    def run_case(self,b):
        self.prompt.write_text(json.dumps(self.a,allow_nan=False))
        self.pair.write_text(json.dumps(b,allow_nan=False))
        result=audit.run(self.eos,self.prompt,self.pair)
        json.dumps(result,allow_nan=False)
        return result

    def test_all_producer_matrices_preflight(self):
        mutations=[[[.03],[0.]],[[.03,.02,.04],[0.,0.,0.]],[[],[]],[[.03,.02]],
                   [[.03,.02],[0.,0.],[0.,0.]],[[.03,-.02],[0.,0.]],[[.03,.02],[-.01,0.]],
                   [[.03,True],[0.,0.]],[[.03,'0.02'],[0.,0.]],[[.03,.02],[0.]],None,
                   {'pre':[.03,.02],'post':[0.,0.]},'MISSING']
        for i in range(2):
            for j in range(2):
                for value in mutations:
                    b=copy.deepcopy(self.b); mode=b['episodes'][i]['modes'][j]
                    if value=='MISSING': mode.pop('new_scalar_omega')
                    else: mode['new_scalar_omega']=value
                    with self.subTest(history=i,mode=j,value=value),patch.object(audit,'Background') as bg,patch.object(audit,'stream_bounds',return_value=STREAM) as stream:
                        with self.assertRaises(ValueError): self.run_case(b)
                        bg.assert_not_called(); stream.assert_not_called()

    def test_valid_full_kernel_is_first_column(self):
        matrices=[([[.03,.02],[0.,0.]],.03),([[.015,.02],[.015,.01]],.03),
                  ([[0.,0.],[0.,0.]],0.),([[.03,0.],[0.,0.]],.03),([[.03,.8],[0.,.1]],.03)]
        for matrix,pair in matrices:
            b=copy.deepcopy(self.b);
            for mode in b['episodes'][0]['modes']: mode['new_scalar_omega']=copy.deepcopy(matrix)
            with self.subTest(matrix=matrix),patch.object(audit,'Background'),patch.object(audit,'stream_bounds',return_value=STREAM) as stream:
                row=self.run_case(b)['cases'][0]
                self.assertEqual(row['conditional_mixture_scalar_Omega_h2'],.12+pair)
                self.assertEqual(row['pair_fraction_of_two_component_count'],pair/(.12+pair))
                self.assertEqual(stream.call_count,2)

    def test_same_shape_payload_not_authenticated(self):
        b=copy.deepcopy(self.b);
        for mode in b['episodes'][0]['modes']: mode['new_scalar_omega']=[[.02,.03],[0.,0.]]
        with patch.object(audit,'Background'),patch.object(audit,'stream_bounds',return_value=STREAM):
            row=self.run_case(b)['cases'][0]
        self.assertEqual(row['conditional_mixture_scalar_Omega_h2'],.12+.02)
        self.assertEqual(row['pair_fraction_of_two_component_count'],.02/(.12+.02))


if __name__=='__main__': unittest.main()
