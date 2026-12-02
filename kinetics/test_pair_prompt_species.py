"""Prompt producer species metadata admission; synthetic, no solver replay."""
import copy
import hashlib
import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import finite_cooling_pair_mixture_audit_reference as audit

ORDER=['86 eV scalar','stable fermion']
CUT=[.05,.1,.2,.5,1.,2.,4.,8.,16.]
CDF=[.01,.03,.08,.2,.4,.6,.8,.9,.99]
FERMION_CDF=[.1,.2,.3,.4,.5,.6,.7,.8,.9]
STREAM=dict(mean_Mpc=[.2,.3],global_Jensen_upper_Mpc=.4,
            quantile_brackets_Mpc=[[.1,.2],[.2,.3],[.3,.4]])


def inputs(eos):
    ref=dict(eos_sha256=hashlib.sha256(eos.read_bytes()).hexdigest(),reference_sha256='a'*64)
    a=dict(**ref,anchor_temperature_GeV=.001,species_order=ORDER.copy(),cdf_thresholds_p_over_T=CUT.copy(),cases=[])
    b=dict(**ref,recoil_shape_probe_thresholds=CUT.copy(),recoil_p_over_TF_lower_edges=[0.,1.,2.],episodes=[])
    for tr,tm in ((.01,.01),(.006,.03)):
        scalar=dict(Omega_h2=.12,CDF_at_probes=CDF.copy(),streaming=dict(mean_Mpc=[.1,.2],global_Jensen_upper_Mpc=.3))
        fermion=dict(Omega_h2=.57,CDF_at_probes=FERMION_CDF.copy(),streaming=dict(mean_Mpc=[.01,.02],global_Jensen_upper_Mpc=.03))
        a['cases'].append(dict(T_R_GeV=tr,Tmax_GeV=tm,species=[scalar,fermion]))
        modes=[]
        for steps,bins in ((32,42),(64,56)):
            shape=dict(count_fraction_by_epoch=[[.5,.45,.05],[0.,0.,0.]],
                       q2_weighted_count_fraction_by_epoch=[[.125,.9,.25],[0.,0.,0.]],
                       fraction_below_thresholds=CDF.copy())
            modes.append(dict(steps=steps,incoming_momentum_bins=bins,epoch_order=['pre','post'],
                              new_scalar_recoil_shape=shape,new_scalar_omega=[[.03,.02],[0.,0.]]))
        b['episodes'].append(dict(T_R_GeV=tr,Tmax_GeV=tm,modes=modes))
    return a,b


def mutations():
    def species(a,i=0): return a['cases'][i]['species']
    def swap(a):
        a['species_order'].reverse()
        for row in a['cases']: row['species'].reverse()
    yield 'order and payload reversed',swap
    for label,order in [('order reversed',ORDER[::-1]),('duplicate scalar',[ORDER[0]]*2),
                        ('duplicate fermion',[ORDER[1]]*2),('unknown scalar',['scalar',ORDER[1]]),
                        ('one label',ORDER[:1]),('extra label',ORDER+['other']),
                        ('null order',None),('string order',','.join(ORDER)),('object order',{'0':ORDER[0],'1':ORDER[1]}),
                        ('nonstring label',[True,ORDER[1]])]:
        yield label,lambda a,order=order:a.update(species_order=order)
    yield 'missing order',lambda a:a.pop('species_order')
    yield 'missing rows',lambda a:a['cases'][0].pop('species')
    yield 'null rows',lambda a:a['cases'][0].update(species=None)
    yield 'object rows',lambda a:a['cases'][0].update(species={'0':species(a)[0],'1':species(a)[1]})
    yield 'empty rows',lambda a:species(a).clear()
    yield 'scalar only',lambda a:species(a).pop()
    yield 'fermion only',lambda a:species(a).pop(0)
    yield 'extra row',lambda a:species(a).append(copy.deepcopy(species(a)[0]))
    yield 'scalar not object',lambda a:species(a).__setitem__(0,[])
    yield 'fermion not object',lambda a:species(a).__setitem__(1,None)
    yield 'late missing fermion',lambda a:species(a,1).pop()
    yield 'late malformed fermion',lambda a:species(a,1).__setitem__(1,True)


class PromptSpeciesTests(unittest.TestCase):
    def setUp(self):
        tmp=tempfile.TemporaryDirectory(); self.addCleanup(tmp.cleanup)
        root=Path(tmp.name); self.eos=root/'eos'; self.eos.write_text('synthetic EOS\n')
        self.prompt=root/'prompt.json'; self.pair=root/'pair.json'; self.a,self.b=inputs(self.eos)

    def run_case(self,a,b):
        self.prompt.write_text(json.dumps(a)); self.pair.write_text(json.dumps(b))
        return audit.run(self.eos,self.prompt,self.pair)

    def test_species_preflight(self):
        for label,mutate in mutations():
            a=copy.deepcopy(self.a); mutate(a)
            with self.subTest(label=label),patch.object(audit,'Background') as bg,patch.object(audit,'stream_bounds',return_value=STREAM) as stream:
                with self.assertRaises(ValueError): self.run_case(a,self.b)
                bg.assert_not_called(); stream.assert_not_called()

    def test_valid_distinct_species(self):
        with patch.object(audit,'Background'),patch.object(audit,'stream_bounds',return_value=STREAM) as stream:
            result=self.run_case(self.a,self.b)
        self.assertEqual(stream.call_count,2)
        for row in result['cases']:
            self.assertEqual(row['conditional_mixture_scalar_Omega_h2'],.15)
            self.assertEqual(row['pair_fraction_of_two_component_count'],.2)
            self.assertEqual(row['prompt_CDF'],CDF)

    def test_valid_one_history(self):
        self.a['cases'].pop(); self.b['episodes'].pop()
        with patch.object(audit,'Background'),patch.object(audit,'stream_bounds',return_value=STREAM) as stream:
            result=self.run_case(self.a,self.b)
        self.assertEqual(stream.call_count,1)
        self.assertEqual(len(result['cases']),1)


if __name__=='__main__': unittest.main()
