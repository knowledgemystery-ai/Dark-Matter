"""Regression of existing input-integrity and numerical gates under Python -O."""
import hashlib
import json
from pathlib import Path
import shutil
import tempfile
import unittest
from unittest.mock import patch

import numpy as np
import prepare_finite_cooling_scalar_tracer_reference as target

FAULTS=("hash", "moment_limit", "moment_nan", "abundance_zero", "abundance_cap", "abundance_nan")


def digest(data):
    return hashlib.sha256(data).hexdigest()


def snapshot(out):
    return out.exists(), {p.name:p.read_bytes() for p in sorted(out.iterdir())} if out.exists() else {}


def exercise(module, root, pairmix, fault, position, existing):
    """Run real prepare and filesystem publication; replace only scanner dependency."""
    psd=root/"psd"
    out=root/"out"
    if psd.exists():
        shutil.rmtree(psd)
    if out.exists():
        shutil.rmtree(out)
    psd.mkdir()
    prefix="finite_cooling_pairmix_tracer" if pairmix else "finite_cooling_tracer"
    names=[f"{prefix}_instant_s10_sync",f"{prefix}_ratio5_s14_sync"]
    rows=[]
    tables=[]
    for i,(key,sigma) in enumerate((("instant",.10),("ratio5",.14))):
        tab=np.array([[.1,.5],[.3,.2],[1.,.01]])*(i+1)
        tables.append(tab)
        file=f"input{i}.dat"
        np.savetxt(psd/file,tab,fmt="%.16e")
        rows.append(dict(case=key,sigma_ln_q=sigma,species="scalar",file=file,
            sha256=digest((psd/file).read_bytes()),actual_fixed_count_Omega_h2=1e-10*(i+1)))
    # A non-scalar row is intentionally skipped under the existing contract.
    rows.insert(1,dict(species="stable"))
    bad=rows[0 if position==0 else 2]
    if fault=="hash":
        bad["sha256"]="0"*64
    elif fault.startswith("abundance_"):
        bad["actual_fixed_count_Omega_h2"]={"abundance_zero":0.,
            "abundance_cap":4e-9 if pairmix else 2.4e-9,"abundance_nan":float("nan")}[fault]
    source=dict(components=rows)
    if pairmix:
        source.update(pairs_sha256="1"*64,prompt_sha256="2"*64)
    manifest=root/"source.json"
    manifest.write_text(json.dumps(source))
    if existing:
        out.mkdir()
        (out/"untouched.txt").write_bytes(b"sentinel")
        for name in names:
            for ext in (".dat",".ini"):
                (out/(name+ext)).write_bytes((name+ext+" old").encode())
    before=snapshot(out)
    calls=[]
    def scan(path,n):
        i=int(path.stem[-1])
        calls.append([i,n])
        res=2e-6 if pairmix and i==0 and n==160 else 5e-7
        if i==position and fault.startswith("moment_"):
            res=1e-6 if fault=="moment_limit" else float("nan")
        g=dict(scale=2.,maximum_residual=res,energy_pressure_residual=[res,res],dilation_residual=[res,res])
        return dict(best=g,at_native_scale_1=dict(g,scale=1.))
    value=None
    error=None
    with patch.object(module,"scan",side_effect=scan):
        try:
            value=module.prepare(psd,manifest,out)
        except Exception as exc:
            error=type(exc).__name__
    after=snapshot(out)
    actual_hashes=[digest((psd/f"input{i}.dat").read_bytes()) for i in range(2)]
    changed=[k for k in sorted(set(before[1])|set(after[1])) if before[1].get(k)!=after[1].get(k)]
    return dict(error=error,published=value is not None,unchanged=before==after,
        changed=changed,files=after[1],value=value,calls=calls,actual_hashes=actual_hashes,
        names=names,tables=tables)


class PrepareGuardTests(unittest.TestCase):
    def test_existing_gates_before_any_publication(self):
        for pairmix in (False,True):
            for fault in FAULTS:
                for position in (0,1):
                    for existing in (False,True):
                        with self.subTest(pairmix=pairmix,fault=fault,position=position,existing=existing):
                            with tempfile.TemporaryDirectory() as d:
                                v=exercise(target,Path(d),pairmix,fault,position,existing)
                            self.assertEqual(v["error"],"ValueError")
                            self.assertFalse(v["published"])
                            self.assertTrue(v["unchanged"])
                            if fault=="hash":
                                self.assertNotIn(position,[c[0] for c in v["calls"]])

    def test_valid_batches_preserve_mode_and_hashes(self):
        for pairmix in (False,True):
            for existing in (False,True):
                with self.subTest(pairmix=pairmix,existing=existing):
                    with tempfile.TemporaryDirectory() as d:
                        v=exercise(target,Path(d),pairmix,"valid",0,existing)
                    self.assertIsNone(v["error"])
                    self.assertTrue(v["published"])
                    self.assertEqual(len(v["value"]["cases"]),2)
                    self.assertEqual(v["value"].get("first_order_pair_mixture",False),pairmix)
                    self.assertEqual(v["calls"],[[0,160],[0,320],[1,224]] if pairmix else [[0,160],[1,224]])
                    for i,row in enumerate(v["value"]["cases"]):
                        self.assertEqual(row["name"],v["names"][i])
                        self.assertEqual(row["input_sha256"],v["actual_hashes"][i])
                        self.assertEqual(row["remap_sha256"],digest(v["files"][row["name"]+".dat"]))
                        self.assertEqual(row["fixed_omega_h2"],1e-10*(i+1))
                        self.assertEqual(row["momentum_scale"],2. if pairmix or i else 1.)
                        if existing:
                            self.assertEqual(v["files"]["untouched.txt"],b"sentinel")


if __name__=="__main__":
    unittest.main()
