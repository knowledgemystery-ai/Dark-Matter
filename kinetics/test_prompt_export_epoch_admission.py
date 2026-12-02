"""Prompt-only PSD raw epoch admission, including optimized Python."""
import copy
import json
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import numpy as np
import export_finite_cooling_class_psd_reference as export

N = "count_fraction_per_epoch_species_bin"
P = "p_over_T_squared_fractional_number_moment_per_epoch_species_bin"


def case(tmax,tr):
    return {"Tmax_GeV":tmax,"T_R_GeV":tr,
            "species":[{"Omega_h2":1e-9},{"Omega_h2":.12}],
            N:[[[.25,.25],[.25,.25]],[[.25,.25],[.25,.25]]],
            P:[[[.25,.36],[.3025,.4225]],[[.25,.36],[.3025,.4225]]]}


class PromptEpochAdmission(unittest.TestCase):
    def test_valid_totals(self):
        c=case(.01,.01)
        for observed,key in zip(export.epoch_totals(c),(N,P)):
            np.testing.assert_array_equal(observed,np.sum(c[key],axis=0))

    def test_all_cases_preflight_before_background_or_writes(self):
        with tempfile.TemporaryDirectory() as temp:
            root=Path(temp)
            eos=root/"eos"; eos.write_text("synthetic EOS\n")
            source=root/"distribution.json"; out=root/"out"; out.mkdir()
            sentinel=out/"instant-scalar-sigma0.10.dat"; sentinel.write_bytes(b"previous")
            valid=[case(.01,.01),case(.05,.01)]
            for key in (N,P):
                for index in (0,1):
                    for mode in ("cancel","bool","extra_epoch","extra_species","shape","overflow"):
                        with self.subTest(key=key,index=index,mode=mode):
                            cases=copy.deepcopy(valid); t=cases[index][key]
                            if mode=="cancel": t[0][0][0]=-.125; t[1][0][0]=.625
                            elif mode=="bool": t[0][0][0]=False
                            elif mode=="extra_epoch": t.append(copy.deepcopy(t[0]))
                            elif mode=="extra_species":
                                for epoch in t: epoch.append(copy.deepcopy(epoch[0]))
                            elif mode=="shape":
                                for epoch in t:
                                    for bins in epoch: bins.append(.1)
                            elif mode=="overflow": t[0][0][0]=t[1][0][0]=1e308
                            source.write_text(json.dumps({"eos_sha256":export.checksum(eos),"anchor_temperature_GeV":export.TF,
                                                         "species_order":["86 eV scalar","stable fermion"],"cases":cases},allow_nan=False))
                            with patch.object(export,"Background") as background:
                                with self.assertRaises(ValueError): export.write(eos,source,out,5200)
                                background.assert_not_called()
                            self.assertEqual({p.name:p.read_bytes() for p in out.iterdir()},{sentinel.name:b"previous"})


if __name__=="__main__":
    unittest.main()
