"""Raw epoch cells and abundance channels must be admitted before reduction."""
import json
import math
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import export_finite_cooling_pair_mixture_reference as export
from test_finite_cooling_pair_mixture_history_pairing import history

P="count_fraction_per_epoch_species_bin"
P2="p_over_T_squared_fractional_number_moment_per_epoch_species_bin"
S="count_fraction_by_epoch"
S2="q2_weighted_count_fraction_by_epoch"
W="new_scalar_omega"
R="first_order_mixture_scalar_rms_p_over_TF"
N0=2.**-30
N1=2.**-31


def fixture(esh):
    a=dict(eos_sha256=esh,reference_sha256="a"*64,anchor_temperature_GeV=export.TF,
           species_order=["86 eV scalar","stable fermion"],cases=[])
    b=dict(eos_sha256=esh,reference_sha256="a"*64,episodes=[])
    for tmax,tr in ((.01,.01),(.05,.01)):
        p,s=history(tmax,tr,N0)
        p[P]=[[[.25,.25],[.25,.25]],[[.25,.25],[.25,.25]]]
        p[P2]=[[[.25,.5625],[.25,.5625]],[[.25,.5625],[.25,.5625]]]
        for mode in s["modes"]:
            mode[W]=[[N1/2,0.],[N1/2,0.]]
            mode[R]=math.sqrt(1.625)
            mode["new_scalar_recoil_shape"]={S:[[.25,.25],[.25,.25]],S2:[[.25,.5625],[.25,.5625]]}
        a["cases"].append(p)
        b["episodes"].append(s)
    return a,b


def p(a): return a["cases"][-1]
def modes(b): return b["episodes"][-1]["modes"]
def fine(b): return modes(b)[-1]
def coarse(b): return modes(b)[0]
def sm(b): return fine(b)["new_scalar_recoil_shape"]


def cancel_prompt(a,b,key):
    x=p(a)[key];x[0][0][0]=-.125;x[1][0][0]=.625


def cancel_pair(a,b,key):
    x=sm(b)[key];x[0][0]=-.125;x[1][0]=.625


def cancel_abundance(a,b):
    for mode in modes(b):
        mode[W][0][0]=-N1/2;mode[W][1][0]=3*N1/2


def tenfold(a,b):
    for row in fine(b)[W]:row[0]*=10.


def masked_zero_epoch(a,b):
    for mode in modes(b):mode[W]=[[0.,0.],[N1,0.]]
    coarse(b)[W][0][0]=N1/20
    sm(b)[S]=[[0.,0.],[.5,.5]]
    sm(b)[S2]=[[0.,0.],[.5,1.125]]


MUTATIONS={
    "prompt_count_cancellation":lambda a,b:cancel_prompt(a,b,P),
    "prompt_moment_cancellation":lambda a,b:cancel_prompt(a,b,P2),
    "pair_count_cancellation":lambda a,b:cancel_pair(a,b,S),
    "pair_moment_cancellation":lambda a,b:cancel_pair(a,b,S2),
    "abundance_cancellation":cancel_abundance,
    "prompt_one_epoch":lambda a,b:p(a)[P].pop(),
    "pair_one_epoch":lambda a,b:sm(b)[S].pop(),
    "abundance_one_epoch":lambda a,b:fine(b)[W].pop(),
    "abundance_one_column":lambda a,b:fine(b).update({W:[[N1/2],[N1/2]]}),
    "abundance_three_columns":lambda a,b:fine(b).update({W:[[N1/2,0.,0.],[N1/2,0.,0.]]}),
    "fine_negative_approximation":lambda a,b:fine(b)[W][0].__setitem__(1,-1.),
    "coarse_negative_approximation":lambda a,b:coarse(b)[W][0].__setitem__(1,-1.),
    "fine_bool_approximation":lambda a,b:fine(b)[W][0].__setitem__(1,False),
    "coarse_string_approximation":lambda a,b:coarse(b)[W][0].__setitem__(1,"0"),
    "stable_bool_count":lambda a,b:p(a)[P][0][1].__setitem__(0,False),
    "forward_tenfold":tenfold,
    "coarse_nonconvergence":lambda a,b:coarse(b)[W][0].__setitem__(0,2*N1),
    "prompt_missing_count":lambda a,b:p(a).pop(P),
    "ragged_count":lambda a,b:p(a)[P][0][0].pop(),
    "pair_missing_abundance":lambda a,b:fine(b).pop(W),
    "prompt_string_abundance":lambda a,b:p(a)["species"][0].update(Omega_h2="1e-9"),
    "pair_rms_string":lambda a,b:fine(b).update({R:"1.2747548783981961"}),
    "negative_scalar_abundance":lambda a,b:p(a)["species"][0].update(Omega_h2=-N0),
    "negative_stable_bin":lambda a,b:p(a)[P][0][1].__setitem__(0,-.25),
}


class ExportNumericAdmission(unittest.TestCase):
    def test_preflight(self):
        for name,mutate in MUTATIONS.items():
            with self.subTest(name=name), tempfile.TemporaryDirectory() as tmp:
                root=Path(tmp)
                eos,pa,pb,out=[root/name for name in ("eos","prompt","pairs","out")]
                eos.write_text("0 3.93 3.38\n1e-5 3.93 3.38\n1e-4 4.8 4.3\n1e-3 10.5 10.5\n")
                a,b=fixture(export.sha(eos));mutate(a,b)
                pa.write_text(json.dumps(a,allow_nan=False));pb.write_text(json.dumps(b,allow_nan=False))
                out.mkdir();sentinel=out/"instant-scalar-pair-mix-sigma0.10.dat"
                sentinel.write_bytes(b"unchanged")
                with patch.object(export,"Background") as background:
                    with self.assertRaises(ValueError):export.run(eos,pa,pb,out,5200)
                    background.assert_not_called()
                self.assertEqual({p.name:p.read_bytes() for p in out.iterdir()},{sentinel.name:b"unchanged"})

    def test_masked_zero_epoch(self):
        a,b=fixture("a"*64)
        masked_zero_epoch(a,b)
        *_,n0,n1,rms=export.validated_inputs(p(a),b["episodes"][-1])
        self.assertEqual((n0,n1,rms),(N0,N1,math.sqrt(1.625)))


if __name__=="__main__":
    unittest.main()
