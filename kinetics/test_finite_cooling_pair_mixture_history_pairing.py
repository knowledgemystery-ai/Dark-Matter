"""Pair-mixture history identity, completeness and preflight regression."""
import json
import math
from pathlib import Path
import tempfile
import unittest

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
    s=dict(Tmax_GeV=tmax,T_R_GeV=tr,modes=[mode])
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

    def run_export(self,cases,episodes):
        a,b=self.root/"a.json",self.root/"b.json"
        esh=export.sha(self.eos)
        a.write_text(json.dumps(dict(eos_sha256=esh,cases=cases)))
        b.write_text(json.dumps(dict(eos_sha256=esh,episodes=episodes)))
        return export.run(self.eos,a,b,self.out,5200)

    def check_valid(self,cases,episodes,labels):
        result=self.run_export(cases,episodes)
        rows=result["components"]
        self.assertEqual([r["case"] for r in rows],[v for v in labels for _ in range(2)])
        self.assertEqual(len({r["file"] for r in rows}),2*len(labels))
        for r in rows:
            self.assertEqual(export.sha(self.out/r["file"]),r["sha256"])

    def check_rejected(self,cases,episodes,pattern):
        self.out.mkdir(exist_ok=True)
        sentinel=self.out/"instant-scalar-pair-mix-sigma0.10.dat"
        sentinel.write_bytes(b"existing output must not change\n")
        before={p.name:p.read_bytes() for p in self.out.iterdir()}
        with self.assertRaisesRegex(ValueError,pattern):
            self.run_export(cases,episodes)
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


if __name__=="__main__":
    unittest.main()
