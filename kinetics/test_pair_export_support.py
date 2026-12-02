"""Pair support finite-reduction and representability regressions."""
import json
import math
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import numpy as np
import export_finite_cooling_pair_mixture_reference as export


def fixture(eos,pa,pb,overflow=False,abundance=None):
    a=dict(eos_sha256=export.sha(eos),reference_sha256='a'*64,
           anchor_temperature_GeV=export.TF,species_order=['86 eV scalar','stable fermion'],cases=[])
    b=dict(eos_sha256=export.sha(eos),reference_sha256='a'*64,episodes=[])
    n=[.25,.25,5e-17] if overflow else [.25,.25]
    moment=[4.4e307,4.4e307,5e306] if overflow else [.25,.5625]
    pair_moment=moment[:2]
    rms=math.sqrt(1.76e308) if overflow else math.sqrt(1.625)
    for tmax,tr in ((.01,.01),(.05,.01)):
        p=dict(Tmax_GeV=tmax,T_R_GeV=tr,species=[dict(Omega_h2=2.**-30 if abundance is None else abundance),dict(Omega_h2=.12)],
               count_fraction_per_epoch_species_bin=[[n,[.25]*len(n)],[n,[.25]*len(n)]],
               p_over_T_squared_fractional_number_moment_per_epoch_species_bin=[[moment,[.25]*len(n)],[moment,[.25]*len(n)]])
        modes=[]
        for steps,bins in ((32,42),(64,56)):
            modes.append(dict(steps=steps,incoming_momentum_bins=bins,epoch_order=['pre','post'],
                new_scalar_omega=[[2.**-32,0.],[2.**-32,0.]],first_order_mixture_scalar_rms_p_over_TF=rms,
                new_scalar_recoil_shape=dict(count_fraction_by_epoch=[[.25,.25],[.25,.25]],
                    q2_weighted_count_fraction_by_epoch=[pair_moment,pair_moment])))
        a['cases'].append(p); b['episodes'].append(dict(Tmax_GeV=tmax,T_R_GeV=tr,modes=modes))
    pa.write_text(json.dumps(a,allow_nan=False)); pb.write_text(json.dumps(b,allow_nan=False))


def snapshot(out):
    return out.exists(),{p.name:p.read_bytes() for p in out.iterdir()} if out.exists() else {}


def direct_bad():
    return {
        'moment_total_overflow':([.5,.5,1e-16],[8.8e307,8.8e307,1e307],1.),
        'number_total_overflow':([1e308,1e308],[1.,1.],1.),
        'negative_target':([.5,.5],[.5,.5],-1.),
        'infinite_target':([.5,.5],[.5,.5],float('inf')),
        'nan_target':([.5,.5],[.5,.5],float('nan')),
        'weight_product_overflow':([2.,1.],[2.,1.],1e308),
        'weight_product_underflow':([1.1e-15,1.],[1.1e-15,1.],1e-310),
        'all_weight_products_underflow':([2e-15,2e-15],[2e-15,2e-15],1e-310),
        'moment_ratio_overflow':([.25,.5],[1e308,.5],1.),
        'moment_ratio_underflow':([1e100,1.],[5e-324,1.],1.),
    }


class PairSupport(unittest.TestCase):
    def test_invalid_support(self):
        for name,args in direct_bad().items():
            with self.subTest(name=name), self.assertRaises(ValueError):
                export.support(*args)

    def test_legacy_valid_support(self):
        for n,p2,target in (([.5,.5],[.5,1.125],1.),([.25,.75,1e-16],[.25,.75,1e-15],.5),
                            ([1.,2.],[1.,8.],0.),([1.,2.],[1.,8.],1e-200)):
            with self.subTest(target=target):
                n,p2=np.asarray(n),np.asarray(p2)
                k=(n>1e-15)&(p2>0.)
                q,g=export.support(n,p2,target)
                np.testing.assert_array_equal(q,np.sqrt(p2[k]/n[k]))
                np.testing.assert_array_equal(g,target*n[k]/n[k].sum())

    def test_bad_full_run_no_publication(self):
        for label,overflow,abundance,norm in (
            ('clip_overflow',True,None,(1e-154,1e8)),
            ('target_underflow',False,5e-324,(1.,.25)),
            ('target_overflow',False,1e308,(1.,2.)),
        ):
            for existing in (False,True):
                with self.subTest(label=label,existing=existing),tempfile.TemporaryDirectory() as tmp:
                    p=Path(tmp); eos,pa,pb,out=[p/k for k in ('eos','prompt','pairs','out')]
                    eos.write_text('synthetic EOS\n'); fixture(eos,pa,pb,overflow,abundance)
                    if existing:
                        out.mkdir(); (out/'instant-scalar-pair-mix-sigma0.10.dat').write_bytes(b'previous')
                    before=snapshot(out)
                    with patch.object(export,'normalization',return_value=norm),patch.object(export,'smooth') as smooth:
                        with self.assertRaises(ValueError):
                            export.run(eos,pa,pb,out,5200)
                        smooth.assert_not_called()
                    self.assertEqual(snapshot(out),before)


if __name__=='__main__':
    unittest.main()
