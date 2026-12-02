"""Finite-cooling consumer identity gate; only native scan is injected."""
import hashlib
import json
from pathlib import Path
import shutil
import tempfile
import unittest
from unittest.mock import patch

import numpy as np
import prepare_finite_cooling_scalar_tracer_reference as target


def digest(data):
    return hashlib.sha256(data).hexdigest()


def snapshot(out):
    return out.exists(), {p.name:p.read_bytes() for p in out.iterdir()} if out.exists() else {}


def exercise(module, root, mode, fault, existing):
    psd,out=root/"psd",root/"out"
    for p in (psd,out):
        if p.exists():
            shutil.rmtree(p)
    psd.mkdir()
    rows=[]
    for i,(tag,width) in enumerate((('instant',.10),('instant',.14),('ratio5',.10),('ratio5',.14))):
        file=f"input{i}.dat"
        np.savetxt(psd/file,np.array([[.1,.5],[.3,.2],[1.,.01]])*(i+1),fmt="%.16e")
        rows.append(dict(species="scalar",case=tag,sigma_ln_q=width,file=file,
                         sha256=digest((psd/file).read_bytes()),actual_fixed_count_Omega_h2=(i+1)*1e-10))
    # Preserve the existing contract: non-scalar rows are skipped.
    rows.insert(2,dict(species="stable"))
    source=dict(components=rows)
    if mode:
        source.update(pairs_sha256="1"*64,prompt_sha256="2"*64)
    if fault=="duplicate_identical":
        rows.append(dict(rows[0]))
    elif fault=="duplicate_distinct":
        rows[-1].update(case="instant",sigma_ln_q=.10)
    elif fault=="rounded_width":
        rows[-1].update(sigma_ln_q=.141)
    elif fault=="width_collision":
        rows[-1].update(sigma_ln_q=.101)
    elif fault=="unknown_history":
        rows[-1].update(case="ratio7")
    elif fault=="empty":
        rows.clear()
    elif fault=="stable_only":
        rows[:]=[dict(species="stable")]
    elif fault=="pairs_only":
        source["pairs_sha256"]="1"*64; source.pop("prompt_sha256",None)
    elif fault=="prompt_only_marker":
        source["prompt_sha256"]="2"*64; source.pop("pairs_sha256",None)
    elif fault=="single":
        rows[:]=[rows[-1]]
    elif fault=="reverse":
        rows.reverse()
    elif fault=="subset":
        rows[:]=[rows[1],rows[-1]]
    manifest=root/"source.json"
    manifest.write_text(json.dumps(source))
    if existing:
        out.mkdir()
        (out/"sentinel").write_bytes(b"unrelated")
        for prefix in ("finite_cooling_tracer","finite_cooling_pairmix_tracer"):
            for ext in ("dat","ini"):
                (out/f"{prefix}_instant_s10_sync.{ext}").write_bytes(b"old")
    before=snapshot(out)
    scans=[]
    def scan(path,n):
        scans.append((path.name,n))
        return dict(best=dict(scale=2.,maximum_residual=5e-7),
                    at_native_scale_1=dict(scale=1.,maximum_residual=5e-7))
    value=None; error=None
    with patch.object(module,"scan",side_effect=scan):
        try:
            value=module.prepare(psd,manifest,out)
            json.dumps(value,allow_nan=False)
        except Exception as exc:
            error=type(exc).__name__
    after=snapshot(out)
    cases=value["cases"] if value is not None else []
    stale=sum(r["remap_sha256"]!=digest(after[1][r["name"]+".dat"]) for r in cases)
    return dict(error=error,returned=value is not None,unchanged=before==after,scans=scans,
                value=value,files=after[1],stale=stale,
                duplicates=len(cases)-len({r["name"] for r in cases}))


BAD=("duplicate_identical","duplicate_distinct","rounded_width","width_collision",
     "unknown_history","empty","stable_only","pairs_only","prompt_only_marker")
GOOD=("full","single","reverse","subset")


class ManifestIdentityTests(unittest.TestCase):
    def test_reject_ambiguous_manifest_before_scan_or_write(self):
        for mode in (False,True):
            for fault in BAD:
                for existing in (False,True):
                    with self.subTest(mode=mode,fault=fault,existing=existing):
                        with tempfile.TemporaryDirectory() as d:
                            v=exercise(target,Path(d),mode,fault,existing)
                        self.assertEqual(v["error"],"ValueError")
                        self.assertFalse(v["returned"])
                        self.assertTrue(v["unchanged"])
                        self.assertEqual(v["scans"],[])

    def test_valid_subsets_and_order(self):
        for mode in (False,True):
            for fault,n in zip(GOOD,(4,1,4,2)):
                for existing in (False,True):
                    with self.subTest(mode=mode,fault=fault,existing=existing):
                        with tempfile.TemporaryDirectory() as d:
                            v=exercise(target,Path(d),mode,fault,existing)
                        self.assertIsNone(v["error"])
                        self.assertTrue(v["returned"])
                        self.assertEqual(len(v["value"]["cases"]),n)
                        self.assertEqual(v["value"].get("first_order_pair_mixture",False),mode)
                        self.assertEqual(v["duplicates"],0)
                        self.assertEqual(v["stale"],0)
                        if existing:
                            self.assertEqual(v["files"]["sentinel"],b"unrelated")


if __name__=="__main__":
    unittest.main()
