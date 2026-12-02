"""Check pair streaming output admission, not the geodesic solver."""
import copy
import hashlib
import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import finite_cooling_pair_mixture_audit_reference as audit

CUT=[.05,.1,.2,.5,1.,2.,4.,8.,16.]
CDF=[.01,.03,.08,.2,.4,.6,.8,.9,.99]
STREAM=dict(mean_Mpc=[.2,.3],global_Jensen_upper_Mpc=.4,
            quantile_brackets_Mpc=[[.1,.2],[.1,.2],[.2,.3]])


def inputs(eos):
    ref=dict(eos_sha256=hashlib.sha256(eos.read_bytes()).hexdigest(),reference_sha256='a'*64)
    old=dict(Omega_h2=.12,CDF_at_probes=CDF,streaming=dict(mean_Mpc=[.1,.2],global_Jensen_upper_Mpc=.3))
    shape=dict(count_fraction_by_epoch=[[.5,.45,.05],[0.,0.,0.]],
               q2_weighted_count_fraction_by_epoch=[[.125,.9,.25],[0.,0.,0.]],fraction_below_thresholds=CDF)
    mode=dict(new_scalar_recoil_shape=shape,new_scalar_omega=[[.03,.02],[0.,0.]])
    return (dict(**ref,anchor_temperature_GeV=.001,species_order=["86 eV scalar","stable fermion"],cdf_thresholds_p_over_T=CUT,cases=[dict(T_R_GeV=.01,Tmax_GeV=.01,species=[old,dict(Omega_h2=.57,CDF_at_probes=[0.]*len(CUT),streaming=dict(mean_Mpc=[.01,.02],global_Jensen_upper_Mpc=.03))])]),
            dict(**ref,recoil_shape_probe_thresholds=CUT,recoil_p_over_TF_lower_edges=[0.,1.,2.],
                 episodes=[dict(T_R_GeV=.01,Tmax_GeV=.01,modes=[dict(copy.deepcopy(mode),steps=32,incoming_momentum_bins=42,epoch_order=["pre","post"]),dict(copy.deepcopy(mode),steps=64,incoming_momentum_bins=56,epoch_order=["pre","post"])])]))


def bad_streams():
    missing=dict(STREAM); missing.pop('quantile_brackets_Mpc')
    yield 'missing',missing
    for label,raw in [
        ('null',None),('scalar',.1),('flat',[.1,.2,.3]),
        ('short',[[.1,.2],[.2,.3]]),('long',[[.1,.2]]*4),
        ('ragged',[[.1,.2],[.2],[.2,.3]]),('extra endpoint',[[.1,.2,.3],[.2,.3],[.3,.4]]),
        ('bool',[[False,.2],[.1,.2],[.2,.3]]),('string',[['0.1',.2],[.1,.2],[.2,.3]]),
        ('huge int',[[.1,.2],[.1,.2],[.2,10**400]]),
        ('negative',[[-.1,.2],[.1,.2],[.2,.3]]),
        ('NaN',[[.1,.2],[.1,.2],[.2,float('nan')]]),
        ('infinity',[[.1,.2],[.1,.2],[.2,float('inf')]]),
        ('reversed within row',[[.2,.1],[.2,.3],[.3,.4]]),
        ('decreasing lower',[[.2,.3],[.1,.3],[.3,.4]]),
        ('decreasing upper',[[.1,.3],[.2,.25],[.3,.4]]),
    ]:
        yield label,dict(STREAM,quantile_brackets_Mpc=raw)


class PairQuantileTests(unittest.TestCase):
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
        for label,stream in bad_streams():
            with self.subTest(label=label):
                with self.assertRaisesRegex(ValueError,'quantile brackets'):
                    self.run_case(stream)

    def test_valid_receipts_unchanged(self):
        for bounds in (STREAM['quantile_brackets_Mpc'],[[0.,.2]]*3,
                       [[0.,0.],[0.,0.],[0.,0.]],[[0.,.1],[.1,.2],[.2,.3]]):
            with self.subTest(bounds=bounds):
                stream=dict(STREAM,quantile_brackets_Mpc=bounds)
                r=self.run_case(stream)['cases'][0]
                self.assertEqual(r['standalone_pair_recoil_streaming'],stream)
                w=.03/(.12+.03)
                self.assertEqual(r['mixture_mean_streaming_Mpc'],[a*(1-w)+b*w for a,b in zip([.1,.2],STREAM['mean_Mpc'])])


if __name__=='__main__': unittest.main()
