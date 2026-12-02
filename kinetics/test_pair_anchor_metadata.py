"""Prompt anchor metadata admission; synthetic, not a native geodesic replay."""
import copy
import json
import math
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import finite_cooling_pair_mixture_audit_reference as audit
from test_pair_prompt_species import inputs, STREAM


class PairAnchorMetadataTests(unittest.TestCase):
    def setUp(self):
        tmp=tempfile.TemporaryDirectory(); self.addCleanup(tmp.cleanup)
        root=Path(tmp.name); self.eos=root/'eos'; self.eos.write_text('synthetic EOS\n')
        self.prompt=root/'prompt.json'; self.pair=root/'pair.json'; self.a,self.b=inputs(self.eos)

    def run_case(self,a):
        self.prompt.write_text(json.dumps(a)); self.pair.write_text(json.dumps(self.b))
        result=audit.run(self.eos,self.prompt,self.pair)
        json.dumps(result,allow_nan=False)
        return result

    def test_anchor_preflight(self):
        values=[None,'0.001',True,0,-.001,.0005,.002,1.,math.nextafter(.001,1.),
                [.001],{'value':.001},float('nan'),float('inf')]
        for label, value in [('missing',None)]+[(str(v),v) for v in values]:
            a=copy.deepcopy(self.a)
            if label=='missing': a.pop('anchor_temperature_GeV')
            else: a['anchor_temperature_GeV']=value
            with self.subTest(anchor=label),patch.object(audit,'Background') as bg,patch.object(audit,'stream_bounds',return_value=STREAM) as stream:
                with self.assertRaises(ValueError): self.run_case(a)
                bg.assert_not_called(); stream.assert_not_called()

    def test_valid_pinned_anchor(self):
        with patch.object(audit,'Background'),patch.object(audit,'stream_bounds',return_value=STREAM) as stream:
            result=self.run_case(self.a)
        self.assertEqual(stream.call_count,2)
        self.assertEqual(len(result['cases']),2)
        for row in result['cases']:
            self.assertEqual(row['conditional_mixture_scalar_Omega_h2'],.15)
            self.assertEqual(row['pair_fraction_of_two_component_count'],.2)


if __name__=='__main__': unittest.main()
