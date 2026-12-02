"""Manifest ambiguity and source-digest syntax, not source authentication."""
import hashlib
import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import numpy as np
import prepare_finite_cooling_scalar_tracer_reference as target


def digest(data):
    return hashlib.sha256(data).hexdigest()


def snapshot(out):
    return out.exists(), {p.name:p.read_bytes() for p in sorted(out.iterdir())} if out.exists() else {}


BAD_DUPLICATES=("components", "scope", "abundance", "escaped_abundance", "sha256",
                "file", "case", "species", "stable_nested", "source_marker")
BAD_DIGESTS=(None, False, 123, [], {}, "", "a"*63, "a"*65, "g"*64, "a"*64+"\n")
GOOD=("native", "minimal", "uppercase", "distinct_nested")
# Exploratory residual probes only; not permanent acceptance requirements.
RESIDUAL=("unbound_source", "swapped_table")


def exercise(module, root, pairmix, fault, existing):
    psd,out=root/"psd",root/"out"
    import shutil
    for p in (psd,out):
        if p.exists():
            shutil.rmtree(p)
    psd.mkdir()
    rows=[]
    for i,(key,sigma) in enumerate((("instant",.10),("ratio5",.14))):
        file=f"input{i}.dat"
        np.savetxt(psd/file,np.array([[.1,.5],[.3,.2],[1.,.01]])*(i+1),fmt="%.16e")
        rows.append(dict(case=key,sigma_ln_q=sigma,species="scalar",file=file,
                         sha256=digest((psd/file).read_bytes()),actual_fixed_count_Omega_h2=(i+1)*1e-10))
    rows.insert(1,dict(species="stable",extra={"count":1}))
    source=dict(components=rows,scope="synthetic",eos_sha256="a"*64)
    if pairmix:
        source.update(pairs_sha256="b"*64,prompt_sha256="c"*64)
    else:
        source.update(distribution_sha256="d"*64)
    if isinstance(fault,tuple):
        field,value=fault
        source[field]=value
    elif fault=="minimal":
        source.pop("eos_sha256")
        source.pop("distribution_sha256",None)
    elif fault=="uppercase":
        for field in source:
            if field.endswith("_sha256"):
                source[field]=source[field].upper()
    elif fault=="distinct_nested":
        rows[0]["extra"]={"count":2}
    elif fault=="unbound_source":
        source["eos_sha256"]="0"*64
    elif fault=="swapped_table":
        rows[0].update(file=rows[-1]["file"],sha256=rows[-1]["sha256"])
    raw=json.dumps(source)
    if fault=="components":
        raw=raw.replace('"components":', '"components": [], "components":',1)
    elif fault=="scope":
        raw=raw.replace('"scope":', '"scope": "other", "scope":',1)
    elif fault=="abundance":
        raw=raw.replace('"actual_fixed_count_Omega_h2":', '"actual_fixed_count_Omega_h2": 9e-10, "actual_fixed_count_Omega_h2":',1)
    elif fault=="escaped_abundance":
        raw=raw.replace('"actual_fixed_count_Omega_h2":', '"actual_fixed_count_Omega_h2": 9e-10, "actual_fixed_count_Omega_h\\u0032":',1)
    elif fault=="sha256":
        raw=raw.replace('"sha256":', '"sha256": "wrong", "sha256":',1)
    elif fault=="file":
        raw=raw.replace('"file":', '"file": "different.dat", "file":',1)
    elif fault=="case":
        raw=raw.replace('"case":', '"case": "ratio5", "case":',1)
    elif fault=="species":
        raw=raw.replace('"species":', '"species": "stable", "species":',1)
    elif fault=="stable_nested":
        raw=raw.replace('"count": 1', '"count": 1, "count": 1',1)
    elif fault=="source_marker":
        field="pairs_sha256" if pairmix else "distribution_sha256"
        raw=raw.replace(f'"{field}":', f'"{field}": "wrong", "{field}":',1)
    manifest=root/"manifest.json"
    manifest.write_text(raw)
    if existing:
        out.mkdir()
        (out/"sentinel").write_bytes(b"unrelated")
        prefix="finite_cooling_pairmix_tracer" if pairmix else "finite_cooling_tracer"
        for ext in ("dat","ini"):
            (out/f"{prefix}_instant_s10_sync.{ext}").write_bytes(b"old")
    before=snapshot(out)
    calls=[]
    def scan(path,n):
        calls.append((path.name,n))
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
    return dict(error=error,returned=value is not None,unchanged=before==after,
                calls=calls,value=value,files=after[1],raw=raw)


def faults(pairmix):
    fields=("eos_sha256","pairs_sha256","prompt_sha256") if pairmix else ("eos_sha256","distribution_sha256")
    return list(BAD_DUPLICATES)+[(key,value) for key in fields for value in BAD_DIGESTS]


class ManifestProvenanceTests(unittest.TestCase):
    def test_ambiguous_or_malformed_manifest_refused_before_scan_or_write(self):
        for pairmix in (False,True):
            for fault in faults(pairmix):
                for existing in (False,True):
                    with self.subTest(pairmix=pairmix,fault=fault,existing=existing):
                        with tempfile.TemporaryDirectory() as d:
                            v=exercise(target,Path(d),pairmix,fault,existing)
                        self.assertEqual(v["error"],"ValueError")
                        self.assertFalse(v["returned"])
                        self.assertTrue(v["unchanged"])
                        self.assertEqual(v["calls"],[])

    def test_valid_manifest_syntax_preserves_outputs(self):
        for pairmix in (False,True):
            for fault in GOOD:
                for existing in (False,True):
                    with self.subTest(pairmix=pairmix,fault=fault,existing=existing):
                        with tempfile.TemporaryDirectory() as d:
                            v=exercise(target,Path(d),pairmix,fault,existing)
                        self.assertIsNone(v["error"])
                        self.assertTrue(v["returned"])
                        self.assertEqual(len(v["value"]["cases"]),2)
                        self.assertEqual(v["value"].get("first_order_pair_mixture",False),pairmix)
                        for row in v["value"]["cases"]:
                            self.assertEqual(row["remap_sha256"],digest(v["files"][row["name"]+".dat"]))
                        if existing:
                            self.assertEqual(v["files"]["sentinel"],b"unrelated")


if __name__=="__main__":
    unittest.main()
