"""Source identity regression; numerical dependencies mocked, not a physics test."""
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
REF="02d3220b70065ec64ff3d7239bbe208b9e95984ecdcb976c86713b1a54f9ceae"
STREAM={"mean_Mpc":[.2,.3],"global_Jensen_upper_Mpc":.4,"quantile_brackets_Mpc":[[.1,.2],[.2,.3],[.3,.4]]}


def inputs(eos):
    digest=hashlib.sha256(eos.read_bytes()).hexdigest()
    a=dict(eos_sha256=digest,reference_sha256=REF,anchor_temperature_GeV=.001,species_order=["86 eV scalar","stable fermion"],cdf_thresholds_p_over_T=CUT,cases=[])
    b=dict(eos_sha256=digest,reference_sha256=REF,recoil_p_over_TF_lower_edges=[0.,1.,2.],recoil_shape_probe_thresholds=CUT,episodes=[])
    for tr,tm in [(0.009019069895524137,0.009019069895524137),(0.006236182402767521,0.031180912013837606)]:
        a["cases"].append(dict(T_R_GeV=tr,Tmax_GeV=tm,species=[dict(Omega_h2=.12,CDF_at_probes=CDF,streaming={"mean_Mpc":[.1,.2],"global_Jensen_upper_Mpc":.3}),dict(Omega_h2=.57,CDF_at_probes=[0.]*len(CUT),streaming={"mean_Mpc":[.01,.02],"global_Jensen_upper_Mpc":.03})]))
        shape=dict(count_fraction_by_epoch=[[.5,.45,.05],[0.,0.,0.]],q2_weighted_count_fraction_by_epoch=[[.125,.9,.25],[0.,0.,0.]],fraction_below_thresholds=CDF)
        mode=dict(new_scalar_recoil_shape=shape,new_scalar_omega=[[.03,.02],[0.,0.]])
        b["episodes"].append(dict(T_R_GeV=tr,Tmax_GeV=tm,modes=[dict(copy.deepcopy(mode),steps=32,incoming_momentum_bins=42,epoch_order=["pre","post"]),dict(copy.deepcopy(mode),steps=64,incoming_momentum_bins=56,epoch_order=["pre","post"])]))
    return a,b


def bad_inputs(a,b):
    cases=[]
    def add(label,mutate):
        x,y=copy.deepcopy(a),copy.deepcopy(b)
        mutate(x,y)
        cases.append((label,x,y))
    add("missing pair",lambda x,y:y["episodes"].pop())
    add("extra pair",lambda x,y:y["episodes"].append(copy.deepcopy(y["episodes"][0])))
    add("extra prompt",lambda x,y:x["cases"].append(copy.deepcopy(x["cases"][0])))
    add("same TR different Tmax",lambda x,y:y["episodes"][0].update(Tmax_GeV=.02))
    add("different TR",lambda x,y:y["episodes"][0].update(T_R_GeV=.02))
    add("duplicate both",lambda x,y:(x["cases"].append(copy.deepcopy(x["cases"][0])),y["episodes"].append(copy.deepcopy(y["episodes"][0]))))
    add("empty both",lambda x,y:(x["cases"].clear(),y["episodes"].clear()))
    add("missing list",lambda x,y:y.pop("episodes"))
    add("reference mismatch",lambda x,y:y.update(reference_sha256="b"*64))
    add("reference missing",lambda x,y:y.pop("reference_sha256"))
    add("reference malformed both",lambda x,y:(x.update(reference_sha256="g"*64),y.update(reference_sha256="g"*64)))
    add("EOS mismatch",lambda x,y:y.update(eos_sha256="b"*64))
    add("bool temperatures",lambda x,y:(x["cases"][0].update(T_R_GeV=True),y["episodes"][0].update(T_R_GeV=True)))
    add("infinite temperatures",lambda x,y:(x["cases"][0].update(Tmax_GeV=float("inf")),y["episodes"][0].update(Tmax_GeV=float("inf"))))
    add("negative temperatures",lambda x,y:(x["cases"][0].update(T_R_GeV=-1),y["episodes"][0].update(T_R_GeV=-1)))
    add("huge integer temperatures",lambda x,y:(x["cases"][0].update(T_R_GeV=10**400),y["episodes"][0].update(T_R_GeV=10**400)))
    add("nonobject pair row",lambda x,y:y["episodes"].__setitem__(0,[]))
    add("same TR swapped Tmax",lambda x,y:(x["cases"][1].update(T_R_GeV=x["cases"][0]["T_R_GeV"]),y["episodes"][1].update(T_R_GeV=y["episodes"][0]["T_R_GeV"]),y["episodes"].reverse()))
    cases.append(("nonobject root",[],copy.deepcopy(b)))
    return cases


class LineageTests(unittest.TestCase):
    def setUp(self):
        self.tmp=tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.root=Path(self.tmp.name)
        self.eos=self.root/"eos"
        self.eos.write_text("synthetic EOS placeholder\n")
        self.prompt=self.root/"prompt.json"
        self.pair=self.root/"pair.json"
        self.a,self.b=inputs(self.eos)

    def run_case(self,a,b):
        self.prompt.write_text(json.dumps(a))
        self.pair.write_text(json.dumps(b))
        return audit.run(self.eos,self.prompt,self.pair)

    def test_admission_before_background(self):
        for label,a,b in bad_inputs(self.a,self.b):
            with self.subTest(label=label),patch.object(audit,"Background") as bg,patch.object(audit,"stream_bounds",return_value=STREAM) as stream:
                with self.assertRaises(ValueError):
                    self.run_case(a,b)
                bg.assert_not_called()
                stream.assert_not_called()

    def test_valid_archived_temperatures(self):
        with patch.object(audit,"Background"),patch.object(audit,"stream_bounds",return_value=STREAM) as stream:
            r=self.run_case(self.a,self.b)
        self.assertEqual(len(r["cases"]),2)
        self.assertEqual(stream.call_count,2)
        for row in r["cases"]:
            self.assertEqual(row["conditional_mixture_scalar_Omega_h2"],.15)
            self.assertEqual(row["pair_fraction_of_two_component_count"],.2)
            self.assertEqual(row["prompt_CDF"],CDF)
            self.assertEqual(row["pair_CDF"],CDF)

    def test_single_reversed_and_nonlabel_ratio(self):
        for kind in ("single","both reversed","nonlabel ratio"):
            a,b=copy.deepcopy(self.a),copy.deepcopy(self.b)
            if kind=="single":
                a["cases"].pop(); b["episodes"].pop()
            elif kind=="both reversed":
                a["cases"].reverse(); b["episodes"].reverse()
            else:
                a["cases"][1]["Tmax_GeV"]=b["episodes"][1]["Tmax_GeV"]=3*a["cases"][1]["T_R_GeV"]
            with self.subTest(kind=kind),patch.object(audit,"Background"),patch.object(audit,"stream_bounds",return_value=STREAM):
                r=self.run_case(a,b)
                self.assertEqual([(z["T_R_GeV"],z["Tmax_GeV"]) for z in r["cases"]],[(z["T_R_GeV"],z["Tmax_GeV"]) for z in a["cases"]])


if __name__=="__main__":
    unittest.main()
