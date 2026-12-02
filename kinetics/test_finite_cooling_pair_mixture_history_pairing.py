"""Pair-mixture history identity, completeness and preflight regression."""
import copy
import json
import math
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import numpy as np

import export_finite_cooling_pair_mixture_reference as export


def history(tmax,tr,omega=1e-9):
    # Synthetic two-epoch distributions; not a coupled production history.
    p=dict(Tmax_GeV=tmax,T_R_GeV=tr,
           species=[dict(Omega_h2=omega),dict(Omega_h2=.12)],
           count_fraction_per_epoch_species_bin=[[[.2,.3],[.1,.4]],[[.2,.3],[.2,.3]]],
           p_over_T_squared_fractional_number_moment_per_epoch_species_bin=[
               [[.2,.3*1.2**2],[.1*1.1**2,.4*1.3**2]],
               [[.2,.3*1.2**2],[.2*1.1**2,.3*1.3**2]]])
    n1=.5e-9
    rms=math.sqrt((omega*(.4+.6*1.2**2)+n1*(.4+.6*1.2**2))/(omega+n1))
    mode=dict(new_scalar_recoil_shape=dict(count_fraction_by_epoch=[[.2,.3],[.2,.3]],
                  q2_weighted_count_fraction_by_epoch=[[.2,.3*1.2**2],[.2,.3*1.2**2]]),
              new_scalar_omega=[[n1/2,0],[n1/2,0]],first_order_mixture_scalar_rms_p_over_TF=rms)
    coarse=copy.deepcopy(mode)
    coarse.update(steps=32,incoming_momentum_bins=42,epoch_order=["pre","post"])
    mode.update(steps=64,incoming_momentum_bins=56,epoch_order=["pre","post"])
    s=dict(Tmax_GeV=tmax,T_R_GeV=tr,modes=[coarse,mode])
    return p,s


class Pairing(unittest.TestCase):
    def setUp(self):
        tmp=tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root=Path(tmp.name)
        self.eos=self.root/"eos.dat"
        self.eos.write_text("0 3.93 3.38\n1e-5 3.93 3.38\n1e-4 4.8 4.3\n1e-3 10.5 10.5\n")
        self.out=self.root/"out"
        self.a,self.b=history(.01,.01)
        self.c,self.d=history(.05,.01)

    def run_export(self,cases,episodes,*,pair_eos=None,prompt_reference="a"*64,pair_reference="a"*64,nodes=5200):
        a,b=self.root/"a.json",self.root/"b.json"
        esh=export.sha(self.eos)
        prompt=dict(eos_sha256=esh,reference_sha256=prompt_reference,cases=cases,
                    anchor_temperature_GeV=export.TF,species_order=["86 eV scalar","stable fermion"])
        pairs=dict(eos_sha256=esh if pair_eos is None else pair_eos,episodes=episodes)
        if pair_reference is not None:
            pairs["reference_sha256"]=pair_reference
        a.write_text(json.dumps(prompt))
        b.write_text(json.dumps(pairs))
        return export.run(self.eos,a,b,self.out,nodes)

    def check_valid(self,cases,episodes,labels):
        result=self.run_export(cases,episodes)
        rows=result["components"]
        self.assertEqual([r["case"] for r in rows],[v for v in labels for _ in range(2)])
        self.assertEqual(len({r["file"] for r in rows}),2*len(labels))
        for r in rows:
            self.assertEqual(export.sha(self.out/r["file"]),r["sha256"])

    def check_rejected(self,cases,episodes,pattern,**kwargs):
        self.out.mkdir(exist_ok=True)
        sentinel=self.out/"instant-scalar-pair-mix-sigma0.10.dat"
        sentinel.write_bytes(b"existing output must not change\n")
        before={p.name:p.read_bytes() for p in self.out.iterdir()}
        with self.assertRaisesRegex(ValueError,pattern):
            self.run_export(cases,episodes,**kwargs)
        self.assertEqual({p.name:p.read_bytes() for p in self.out.iterdir()},before)

    def test_archived_temperatures(self):
        a,b=history(.009019069895524137,.009019069895524137)
        c,d=history(.031180912013837606,.006236182402767521)
        self.check_valid([a,c],[b,d],["instant","ratio5"])

    def test_single_history(self):
        self.check_valid([self.c],[self.d],["ratio5"])

    def test_both_reversed(self):
        self.check_valid([self.c,self.a],[self.d,self.b],["ratio5","instant"])

    def test_missing_pair(self):
        self.check_rejected([self.a,self.c],[self.b],"history counts differ")

    def test_extra_pair(self):
        self.check_rejected([self.a],[self.b,self.d],"history counts differ")

    def test_same_tr_wrong_tmax(self):
        self.check_rejected([self.a],[self.d],"history temperatures differ")

    def test_only_episodes_reversed(self):
        self.check_rejected([self.a,self.c],[self.d,self.b],"history temperatures differ")

    def test_near_but_not_identical_tr(self):
        tr=math.nextafter(.01,math.inf)
        _,b=history(tr,tr)
        self.check_rejected([self.a],[b],"history temperatures differ")

    def test_duplicate_labels(self):
        a,b=history(.02,.02,omega=2e-9)
        self.check_rejected([self.a,a],[self.b,b],"duplicate finite-cooling history label")

    def test_unsupported_history(self):
        a,b=history(.03,.01)
        self.check_rejected([a],[b],"unsupported finite-cooling history")

    def test_empty_histories(self):
        self.check_rejected([],[],"nonempty list")


    def test_eos_mismatch(self):
        self.check_rejected([self.a],[self.b],"EOS SHA-256 mismatch",pair_eos="b"*64)

    def test_reference_mismatch(self):
        self.check_rejected([self.a],[self.b],"reference SHA-256",pair_reference="b"*64)

    def test_reference_missing(self):
        self.check_rejected([self.a],[self.b],"reference SHA-256",pair_reference=None)

    def test_reference_malformed(self):
        self.check_rejected([self.a],[self.b],"reference SHA-256",prompt_reference="invalid",pair_reference="invalid")

    def test_later_missing_recoil(self):
        self.d["modes"][-1]["new_scalar_recoil_shape"]=None
        self.check_rejected([self.a,self.c],[self.b,self.d],"last mode lacks a scalar recoil shape")

    def test_negative_support(self):
        for key in ("count_fraction_per_epoch_species_bin","p_over_T_squared_fractional_number_moment_per_epoch_species_bin"):
            for ep in self.a[key]:
                ep[0].append(-.1)
                ep[1].append(0.)
        self.check_rejected([self.a],[self.b],"finite and nonnegative")

    def test_clipped_support(self):
        for ep in self.a["count_fraction_per_epoch_species_bin"]:
            ep[0].append(.01)
            ep[1].append(0.)
        for ep in self.a["p_over_T_squared_fractional_number_moment_per_epoch_species_bin"]:
            ep[0].append(0.)
            ep[1].append(0.)
        self.check_rejected([self.a],[self.b],"clipped number or squared momentum")

    def test_rms_mismatch(self):
        self.b["modes"][-1]["first_order_mixture_scalar_rms_p_over_TF"]*=1.1
        self.check_rejected([self.a],[self.b],"source RMS drift")

    def test_coarse_second_moment(self):
        self.check_rejected([self.a],[self.b],"squared momentum drift",nodes=20)

    def test_sampled_spline_rejected(self):
        # Inject a failing sampled spline diagnostic; this is not a native spline counterexample.
        with patch.object(export,"CubicSpline",return_value=lambda x: -np.ones_like(x)):
            self.check_rejected([self.a],[self.b],"sampled spline positivity")


if __name__=="__main__":
    unittest.main()
