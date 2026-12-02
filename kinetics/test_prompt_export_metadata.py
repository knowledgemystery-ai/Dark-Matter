"""Prompt exporter rejects conflicting producer metadata before numerical work."""
import copy
import json
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import export_finite_cooling_class_psd_reference as export

N="count_fraction_per_epoch_species_bin"
P="p_over_T_squared_fractional_number_moment_per_epoch_species_bin"


def case(tmax,tr):
    return {"Tmax_GeV":tmax,"T_R_GeV":tr,
            "species":[{"Omega_h2":1e-9},{"Omega_h2":.12}],
            N:[[[.25,.25],[.25,.25]],[[.25,.25],[.25,.25]]],
            P:[[[.25,.36],[.3025,.4225]],[[.25,.36],[.3025,.4225]]]}


def receipt(eos):
    return {"eos_sha256":export.checksum(eos),"anchor_temperature_GeV":export.TF,
            "species_order":["86 eV scalar","stable fermion"],
            "cases":[case(.01,.01),case(.05,.01)]}


class PromptMetadata(unittest.TestCase):
    def test_bad_metadata_refused_before_background_or_output(self):
        with tempfile.TemporaryDirectory() as temp:
            root=Path(temp); eos=root/"eos"; eos.write_text("synthetic EOS\n")
            source=root/"source.json"; out=root/"out"; out.mkdir()
            sentinel=out/"instant-scalar-sigma0.10.dat"; sentinel.write_bytes(b"previous")
            valid=receipt(eos); bad=[]
            for key,values in (("anchor_temperature_GeV",(None,.002,.0005,"0.001",True,float("nan"),float("inf"))),
                               ("species_order",(["stable fermion","86 eV scalar"],["86 eV scalar"],
                                ["86 eV scalar","stable fermion","extra"],None,"86 eV scalar, stable fermion"))):
                for value in values:
                    row=copy.deepcopy(valid); row[key]=value; bad.append((key,row))
                row=copy.deepcopy(valid); del row[key]; bad.append((key+" missing",row))
            for index in (0,1):
                for value in (True,False,0.,-1.,"1e-9",None,float("nan"),float("inf"),10**400):
                    row=copy.deepcopy(valid); row["cases"][index]["species"][0]["Omega_h2"]=value
                    bad.append((f"case {index} abundance",row))
                for mode in ("extra","short","missing","non-object"):
                    row=copy.deepcopy(valid); species=row["cases"][index]["species"]
                    if mode=="extra": species.append({"Omega_h2":.01})
                    elif mode=="short": species.pop()
                    elif mode=="missing": del species[1]["Omega_h2"]
                    else: species[1]=None
                    bad.append((f"case {index} species {mode}",row))
            bad.append(("root list",[]))
            for i,(label,raw) in enumerate(bad):
                with self.subTest(i=i,label=label):
                    source.write_text(json.dumps(raw,allow_nan=True))
                    with patch.object(export,"Background") as background:
                        with self.assertRaises(ValueError): export.write(eos,source,out,5200)
                        background.assert_not_called()
                    self.assertEqual({p.name:p.read_bytes() for p in out.iterdir()},{sentinel.name:b"previous"})

    def test_producer_metadata_admitted(self):
        raw={"anchor_temperature_GeV":export.TF,"species_order":["86 eV scalar","stable fermion"]}
        cases=[case(.01,.01),case(.05,.01)]
        cases[0]["species"][0]["Omega_h2"]=2.3635376480246177e-12
        cases[1]["species"][0]["Omega_h2"]=2.2325586277116858e-9
        for histories in (cases[:1],cases[1:],cases,list(reversed(cases))):
            self.assertIsNone(export.validate_prompt_metadata(raw,export.labeled_cases(histories)))


if __name__=="__main__":
    unittest.main()
