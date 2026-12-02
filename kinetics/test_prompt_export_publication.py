"""Late numerical admission must not publish partial prompt PSD tables."""
import copy
import json
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import export_finite_cooling_class_psd_reference as export

N = "count_fraction_per_epoch_species_bin"
P = "p_over_T_squared_fractional_number_moment_per_epoch_species_bin"


def case(tmax,tr):
    return {"Tmax_GeV":tmax,"T_R_GeV":tr,
            "species":[{"Omega_h2":1e-9},{"Omega_h2":.12}],
            N:[[[.25,.25],[.25,.25]],[[.25,.25],[.25,.25]]],
            P:[[[.25,.36],[.3025,.4225]],[[.25,.36],[.3025,.4225]]]}


def snapshot(path):
    return (path.exists(), {p.name:p.read_bytes() for p in path.iterdir()} if path.exists() else {})


def scenario(root,mode,existing,number=2):
    eos=root/"eos"; eos.write_text("synthetic EOS\n")
    source=root/"distribution.json"; out=root/"out"
    cases=[case(.01,.01),case(.05,.01)][:number]
    if mode=="second_species_clip":
        for epoch in cases[0][P]: epoch[1][0]=0.
    if mode=="second_history_clip":
        for epoch in cases[1][P]: epoch[0][0]=0.
    if existing:
        out.mkdir()
        for label in ("instant","ratio5"):
            for species in ("scalar","stable"):
                for sigma in (.10,.14):
                    (out/f"{label}-{species}-sigma{sigma:.2f}.dat").write_bytes(b"previous")
        (out/"unrelated.txt").write_bytes(b"untouched")
    source.write_text(json.dumps({"eos_sha256":export.checksum(eos),"anchor_temperature_GeV":export.TF,
                                  "species_order":["86 eV scalar","stable fermion"],"cases":cases},allow_nan=False))
    before=snapshot(out)
    smooth=export.smooth
    calls=0
    def injected(*args):
        nonlocal calls
        calls+=1
        q,f=smooth(*args)
        if mode=="second_width_tail" and calls==2:
            f[-1]=2*f[-2]
        if mode=="last_width_moment" and calls==8:
            q=q*1.01
        return q,f
    class Background:
        gs0=3.91
        T0=export.TF
        def __init__(self,eos): pass
        def scale(self,T): return 1.
    receipt=None; error=None
    with patch.object(export,"Background",Background), patch.object(export,"conversion",return_value={"Omega_h2_per_GeV_times_yield":1.}), patch.object(export,"smooth",side_effect=injected):
        try:
            receipt=export.write(eos,source,out,5200)
        except ValueError as exc:
            error=str(exc)
    return before,snapshot(out),receipt,error,calls


class PromptPublication(unittest.TestCase):
    def test_late_numerical_refusal_preserves_destination(self):
        expected={"second_species_clip":("clipped number or squared momentum exceeds tolerance",2),
                  "second_history_clip":("clipped number or squared momentum exceeds tolerance",4),
                  "second_width_tail":("sampled spline positivity or decreasing tail failed",2),
                  "last_width_moment":("number or squared momentum drift exceeds tolerance",8)}
        for mode,(message,calls_expected) in expected.items():
            for existing in (False,True):
                with self.subTest(mode=mode,existing=existing), tempfile.TemporaryDirectory() as temp:
                    before,after,receipt,error,calls=scenario(Path(temp),mode,existing)
                    self.assertEqual(error,message)
                    self.assertIsNone(receipt)
                    self.assertEqual(calls,calls_expected)
                    self.assertEqual(after,before)

    def test_valid_publication_receipt_matches_files(self):
        for count in (1,2):
            for existing in (False,True):
                with self.subTest(count=count,existing=existing), tempfile.TemporaryDirectory() as temp:
                    root=Path(temp)
                    before,after,receipt,error,calls=scenario(root,"valid",existing,count)
                    self.assertIsNone(error)
                    self.assertEqual(calls,4*count)
                    self.assertEqual(len(receipt["components"]),4*count)
                    for record in receipt["components"]:
                        self.assertEqual(record["sha256"],export.checksum(root/"out"/record["file"]))
                    json.dumps(receipt,allow_nan=False)
                    if existing:
                        self.assertEqual(after[1]["unrelated.txt"],b"untouched")

if __name__=="__main__":
    unittest.main()
