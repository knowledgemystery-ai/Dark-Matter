"""Per-source admission regression; synthetic receipts, mocked geodesic solver."""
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
STREAM={"mean_Mpc":[.2,.3],"global_Jensen_upper_Mpc":.4,"quantile_brackets_Mpc":[[.1,.2],[.2,.3],[.3,.4]]}


def inputs(eos):
    ref=dict(eos_sha256=hashlib.sha256(eos.read_bytes()).hexdigest(),reference_sha256='a'*64)
    old=dict(Omega_h2=.12,CDF_at_probes=CDF.copy(),streaming={'mean_Mpc':[.1,.2],'global_Jensen_upper_Mpc':.3})
    shape=dict(count_fraction_by_epoch=[[.25,.2,.025],[.25,.25,.025]],
               q2_weighted_count_fraction_by_epoch=[[.0625,.45,.125],[.0625,.45,.125]],
               fraction_below_thresholds=CDF.copy())
    mode=dict(new_scalar_recoil_shape=shape,new_scalar_omega=[[.015,.01],[.015,.01]])
    p=dict(T_R_GeV=.01,Tmax_GeV=.01,species=[old,dict(Omega_h2=.57,CDF_at_probes=[0.]*len(CUT),streaming=dict(mean_Mpc=[.01,.02],global_Jensen_upper_Mpc=.03))])
    q=dict(T_R_GeV=.01,Tmax_GeV=.01,modes=[dict(copy.deepcopy(mode),steps=32,incoming_momentum_bins=42,epoch_order=["pre","post"]),dict(copy.deepcopy(mode),steps=64,incoming_momentum_bins=56,epoch_order=["pre","post"])])
    return (dict(**ref,anchor_temperature_GeV=.001,species_order=["86 eV scalar","stable fermion"],cdf_thresholds_p_over_T=CUT.copy(),cases=[p]),
            dict(**ref,recoil_shape_probe_thresholds=CUT.copy(),recoil_p_over_TF_lower_edges=[0.,1.,2.],episodes=[q]))


def adverse(a,b):
    def old(x): return x['cases'][0]['species'][0]
    def mode(y,i=1): return y['episodes'][0]['modes'][i]
    def shape(y,i=1): return mode(y,i)['new_scalar_recoil_shape']
    cases=[
        ('prompt below zero hidden by pair',lambda x,y:old(x)['CDF_at_probes'].__setitem__(0,-.001)),
        ('prompt above one hidden by pair',lambda x,y:old(x)['CDF_at_probes'].__setitem__(-1,1.001)),
        ('prompt descending hidden by pair',lambda x,y:old(x)['CDF_at_probes'].__setitem__(1,.009)),
        ('pair below zero hidden by prompt',lambda x,y:[shape(y,i)['fraction_below_thresholds'].__setitem__(0,-.001) for i in (0,1)]),
        ('pair above one hidden by prompt',lambda x,y:[shape(y,i)['fraction_below_thresholds'].__setitem__(-1,1.001) for i in (0,1)]),
        ('pair descending hidden by prompt',lambda x,y:[shape(y,i)['fraction_below_thresholds'].__setitem__(1,.009) for i in (0,1)]),
        ('pair excessive near-unity upper error',lambda x,y:[shape(y,i)['fraction_below_thresholds'].__setitem__(-1,1.+4e-12) for i in (0,1)]),
        ('coarse only negative within tolerance',lambda x,y:shape(y,0)['fraction_below_thresholds'].__setitem__(0,-.001)),
        ('extra prompt CDF sample',lambda x,y:old(x)['CDF_at_probes'].append(1.)),
        ('extra pair CDF samples',lambda x,y:[shape(y,i)['fraction_below_thresholds'].append(1.) for i in (0,1)]),
        ('negative count cancels',lambda x,y:shape(y).update(count_fraction_by_epoch=[[-.25,.2,.025],[.75,.25,.025]])),
        ('negative squared moment cancels',lambda x,y:shape(y).update(q2_weighted_count_fraction_by_epoch=[[-.0625,.45,.125],[.1875,.45,.125]])),
        ('negative abundance cancels',lambda x,y:mode(y).update(new_scalar_omega=[[-.015,.01],[.045,.01]])),
        ('epoch count mismatch',lambda x,y:shape(y).update(q2_weighted_count_fraction_by_epoch=[[.125,.9,.25]])),
        ('omega epoch count mismatch',lambda x,y:mode(y).update(new_scalar_omega=[[.03,.02]])),
        ('negative lower edge',lambda x,y:y.update(recoil_p_over_TF_lower_edges=[-1.,1.,2.])),
        ('nonzero first lower edge',lambda x,y:y.update(recoil_p_over_TF_lower_edges=[.1,1.,2.])),
        ('duplicate lower edge',lambda x,y:y.update(recoil_p_over_TF_lower_edges=[0.,1.,1.])),
        ('descending lower edge',lambda x,y:y.update(recoil_p_over_TF_lower_edges=[0.,2.,1.])),
        ('infinite lower edge',lambda x,y:y.update(recoil_p_over_TF_lower_edges=[0.,1.,float('inf')])),
        ('open-bin quantile',lambda x,y:shape(y).update(count_fraction_by_epoch=[[.2,.1,.2],[.2,.1,.2]])),
    ]
    for label,mutate in cases:
        x,y=copy.deepcopy(a),copy.deepcopy(b);mutate(x,y)
        yield label,x,y


class SourceAdmissionTests(unittest.TestCase):
    def setUp(self):
        tmp=tempfile.TemporaryDirectory();self.addCleanup(tmp.cleanup)
        root=Path(tmp.name);self.eos=root/'eos';self.eos.write_text('synthetic EOS\n')
        self.prompt=root/'p';self.pair=root/'q';self.a,self.b=inputs(self.eos)

    def run_case(self,a,b):
        self.prompt.write_text(json.dumps(a));self.pair.write_text(json.dumps(b))
        return audit.run(self.eos,self.prompt,self.pair)

    def test_source_admission(self):
        for label,x,y in adverse(self.a,self.b):
            with self.subTest(label=label),patch.object(audit,'Background'),patch.object(audit,'stream_bounds',return_value=STREAM) as stream:
                with self.assertRaises(ValueError): self.run_case(x,y)
                stream.assert_not_called()

    def test_archived_roundoff_tail(self):
        x,y=copy.deepcopy(self.a),copy.deepcopy(self.b)
        y['recoil_shape_probe_thresholds'].append(110.)
        for m,v in zip(y['episodes'][0]['modes'],(.9999999999999997,1.0000000000000004)):
            m['new_scalar_recoil_shape']['fraction_below_thresholds'].append(v)
        with patch.object(audit,'Background'),patch.object(audit,'stream_bounds',return_value=STREAM):
            r=self.run_case(x,y)['cases'][0]
        self.assertEqual(r['pair_CDF'],CDF)
        self.assertEqual(r['pair_shape_absolute_max_CDF_probe_difference'],abs(.9999999999999997-1.0000000000000004))

    def test_valid_endpoints_and_weighted_mix(self):
        for prompt,pair in ((.12,.03),(.12,0.),(0.,.03)):
            x,y=copy.deepcopy(self.a),copy.deepcopy(self.b)
            x['cases'][0]['species'][0]['Omega_h2']=prompt
            for mode in y['episodes'][0]['modes']: mode['new_scalar_omega']=[[pair/2,.01],[pair/2,.01]]
            with self.subTest(prompt=prompt,pair=pair),patch.object(audit,'Background'),patch.object(audit,'stream_bounds',return_value=STREAM) as stream:
                r=self.run_case(x,y)['cases'][0]
                self.assertEqual(r['pair_fraction_of_two_component_count'],pair/(prompt+pair))
                self.assertEqual(r['prompt_CDF'],CDF)
                self.assertEqual(r['pair_CDF'],CDF)
                stream.assert_called_once()


if __name__=='__main__': unittest.main()
