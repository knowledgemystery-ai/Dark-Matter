"""Validate the existing prompt streaming receipt contract, not the geodesic solver."""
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
PROMPT={"mean_Mpc":[.1,.2],"global_Jensen_upper_Mpc":.3}


def inputs(eos):
    ref=dict(eos_sha256=hashlib.sha256(eos.read_bytes()).hexdigest(),reference_sha256='a'*64)
    old=dict(Omega_h2=.12,CDF_at_probes=CDF.copy(),streaming=copy.deepcopy(PROMPT))
    shape=dict(count_fraction_by_epoch=[[.25,.2,.025],[.25,.25,.025]],
               q2_weighted_count_fraction_by_epoch=[[.0625,.45,.125],[.0625,.45,.125]],
               fraction_below_thresholds=CDF.copy())
    mode=dict(new_scalar_recoil_shape=shape,new_scalar_omega=[[.015,.01],[.015,.01]])
    p=dict(T_R_GeV=.01,Tmax_GeV=.01,species=[old,dict(Omega_h2=.57,CDF_at_probes=[0.]*len(CUT),streaming=dict(mean_Mpc=[.01,.02],global_Jensen_upper_Mpc=.03))])
    q=dict(T_R_GeV=.01,Tmax_GeV=.01,modes=[dict(copy.deepcopy(mode),steps=32,incoming_momentum_bins=42,epoch_order=["pre","post"]),dict(copy.deepcopy(mode),steps=64,incoming_momentum_bins=56,epoch_order=["pre","post"])])
    return (dict(**ref,anchor_temperature_GeV=.001,species_order=["86 eV scalar","stable fermion"],cdf_thresholds_p_over_T=CUT.copy(),cases=[p]),
            dict(**ref,recoil_shape_probe_thresholds=CUT.copy(),recoil_p_over_TF_lower_edges=[0.,1.,2.],episodes=[q]))


def mutations():
    return [
        ('negative hidden by convex mix',dict(PROMPT,mean_Mpc=[-.01,.2])),
        ('reversed hidden by convex mix',dict(PROMPT,mean_Mpc=[.21,.2])),
        ('scalar broadcast',dict(PROMPT,mean_Mpc=.1)),
        ('singleton broadcast',dict(PROMPT,mean_Mpc=[.1])),
        ('column broadcast',dict(PROMPT,mean_Mpc=[[.1],[.2]])),
        ('boolean pair',dict(PROMPT,mean_Mpc=[False,True])),
        ('nonfinite mean NaN',dict(PROMPT,mean_Mpc=[.1,float('nan')])),
        ('nonfinite mean infinity',dict(PROMPT,mean_Mpc=[.1,float('inf')])),
        ('missing Jensen',{'mean_Mpc':[.1,.2]}),
        ('Jensen too low',dict(PROMPT,global_Jensen_upper_Mpc=.19)),
        ('negative Jensen',dict(PROMPT,global_Jensen_upper_Mpc=-1.)),
        ('nonfinite Jensen NaN',dict(PROMPT,global_Jensen_upper_Mpc=float('nan'))),
        ('nonfinite Jensen infinity',dict(PROMPT,global_Jensen_upper_Mpc=float('inf'))),
        ('vector Jensen',dict(PROMPT,global_Jensen_upper_Mpc=[.3])),
        ('boolean Jensen',dict(PROMPT,global_Jensen_upper_Mpc=True)),
        ('string Jensen',dict(PROMPT,global_Jensen_upper_Mpc='0.3')),
    ]


class PromptStreamingTests(unittest.TestCase):
    def setUp(self):
        tmp=tempfile.TemporaryDirectory(); self.addCleanup(tmp.cleanup)
        root=Path(tmp.name); self.eos=root/'eos'; self.eos.write_text('synthetic EOS\n')
        self.prompt=root/'p'; self.pair=root/'q'; self.a,self.b=inputs(self.eos)

    def run_case(self,a,b):
        self.prompt.write_text(json.dumps(a)); self.pair.write_text(json.dumps(b))
        return audit.run(self.eos,self.prompt,self.pair)

    def test_invalid_prompt_brackets(self):
        for label,s in mutations():
            x=copy.deepcopy(self.a); x['cases'][0]['species'][0]['streaming']=s
            with self.subTest(label=label),patch.object(audit,'Background'),patch.object(audit,'stream_bounds',return_value=STREAM) as stream:
                with self.assertRaises(ValueError): self.run_case(x,self.b)
                stream.assert_not_called()

    def test_valid_endpoints_and_producer_slack(self):
        for prompt,pair,bracket in ((.12,.03,PROMPT),(.12,0.,PROMPT),(0.,.03,PROMPT),
                (.12,.03,dict(PROMPT,mean_Mpc=[.1,.3*(1+1e-12)]))):
            x,y=copy.deepcopy(self.a),copy.deepcopy(self.b)
            x['cases'][0]['species'][0].update(Omega_h2=prompt,streaming=bracket)
            for mode in y['episodes'][0]['modes']: mode['new_scalar_omega']=[[pair/2,.01],[pair/2,.01]]
            with self.subTest(prompt=prompt,pair=pair,bracket=bracket),patch.object(audit,'Background'),patch.object(audit,'stream_bounds',return_value=STREAM) as stream:
                r=self.run_case(x,y)['cases'][0]
                w=pair/(prompt+pair)
                self.assertEqual(r['mixture_mean_streaming_Mpc'],[a*(1-w)+b*w for a,b in zip(bracket['mean_Mpc'],STREAM['mean_Mpc'])])
                stream.assert_called_once()


if __name__=='__main__': unittest.main()
