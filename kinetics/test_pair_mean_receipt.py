"""Check pair mean receipt admission before conversion, not the geodesic solver."""
import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import numpy as np
import finite_cooling_pair_mixture_audit_reference as audit
from test_pair_quantile_brackets import STREAM, inputs


def invalid_streams():
    yield 'not object', None
    for field in ('mean_Mpc','global_Jensen_upper_Mpc'):
        missing=dict(STREAM); missing.pop(field)
        yield 'missing '+field, missing
    for label,raw in [
        ('bool lower',[False,.3]),('bool upper',[.2,True]),
        ('both bool',[False,False]),('numeric string',['0.2',.3]),
        ('tuple',(.2,.3)),('array',np.array([.2,.3])),
        ('scalar',.2),('short',[.2]),('long',[.1,.2,.3]),
        ('negative',[-.1,.3]),('reversed',[.3,.2]),('above Jensen',[.2,.5]),
        ('NaN',[.2,float('nan')]),('infinity',[.2,float('inf')]),
        ('huge int',[.2,10**400]),('null',None),
    ]:
        s=dict(STREAM,mean_Mpc=raw)
        if label=='bool upper': s['global_Jensen_upper_Mpc']=2.
        yield 'mean '+label,s
    for label,whole in [
        ('bool',True),('bool zero',False),('numeric string','0.4'),
        ('0d array',np.array(.4)),('numpy scalar',np.float32(.4)),
        ('list',[.4]),('negative',-.4),('too small',.1),
        ('NaN',float('nan')),('infinity',float('inf')),
        ('huge int',10**400),('null',None),
    ]:
        s=dict(STREAM,global_Jensen_upper_Mpc=whole)
        if label=='bool zero': s['mean_Mpc']=[0.,0.]
        yield 'Jensen '+label,s


def valid_streams():
    for mean,whole in [([.2,.3],.4),([0.,0.],0.),([0,1],1),
                       ([.2,.3],.3),([.2,.3*(1+5e-13)],.3)]:
        yield dict(STREAM,mean_Mpc=mean,global_Jensen_upper_Mpc=whole)


class PairMeanReceiptTests(unittest.TestCase):
    def setUp(self):
        tmp=tempfile.TemporaryDirectory(); self.addCleanup(tmp.cleanup)
        root=Path(tmp.name); self.eos=root/'eos'; self.eos.write_text('synthetic EOS\n')
        self.prompt=root/'p'; self.pair=root/'q'; a,b=inputs(self.eos)
        self.prompt.write_text(json.dumps(a)); self.pair.write_text(json.dumps(b))

    def run_case(self,stream):
        with patch.object(audit,'Background'),patch.object(audit,'stream_bounds',return_value=stream) as producer:
            try: return audit.run(self.eos,self.prompt,self.pair)
            finally: producer.assert_called_once()

    def test_invalid_receipts(self):
        for label,stream in invalid_streams():
            with self.subTest(label=label):
                with self.assertRaisesRegex(ValueError,'recoil (mean streaming bounds|streaming receipt)'):
                    self.run_case(stream)

    def test_valid_receipts_unchanged(self):
        for stream in valid_streams():
            with self.subTest(stream=stream):
                r=self.run_case(stream)['cases'][0]
                self.assertEqual(r['standalone_pair_recoil_streaming'],stream)
                w=.03/(.12+.03)
                self.assertEqual(r['mixture_mean_streaming_Mpc'],[a*(1-w)+b*w for a,b in zip([.1,.2],stream['mean_Mpc'])])


if __name__=='__main__': unittest.main()
