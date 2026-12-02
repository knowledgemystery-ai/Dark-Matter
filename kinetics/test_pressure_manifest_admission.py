"""Synthetic producer-contract and full CLI admission regression; no CLASS run."""
import contextlib
import io
import json
import math
import os
from pathlib import Path
import runpy
import sys
import tempfile
import unittest

import numpy as np

HERE = Path(__file__).resolve().parent
MODULE = HERE / 'archived_class_pressure_balanced_reference.py'
DENS = 'omega_h2_from_retained_rest_count'
COUNT = 'rest_number_per_today_Tgamma_cube'
ADVERSE = ('fine_label', 'standard_label', 'wrong_mass', 'wrong_count',
           'scalar_factor', 'missing_scalar', 'duplicate_key', 'negative_both',
           'bool_both', 'nonfinite_both', 'zero_count', 'string_both',
           'fine_scaled_psd', 'standard_scaled_psd', 'standard_grid',
           'density_disagreement', 'fine_extra_row', 'wrong_scalar_mass')
VALID = ('valid', 'within_tolerance', 'common_density_scale')
OUTPUTS = ('balanced-0.055.dat', 'audit.json', 'cdm_balanced_grid_sync.ini',
           'cdm_true_sync.ini', 'psd_balanced_sync.ini', 'psd_true_sync_base.ini',
           'psd_true_sync_fine.ini', 'psd_raw64_matched_sync.ini',
           'psd_raw256_matched_sync.ini', 'psd_raw128_matched_sync.ini',
           'psd_raw128_q2137_matched_sync.ini')


def fixture(root, kind):
    manifests = []
    for name, nodes in (('fine', 2000), ('standard', 1600)):
        sub = root/name; sub.mkdir()
        q = np.geomspace(1e-5, 20., nodes)
        f = np.exp(-2*q)
        if kind == 'within_tolerance' and name == 'standard':
            f *= 1+1e-6
        np.savetxt(sub/'stable.dat', np.c_[q,f], fmt='%.16e')
        q, f = np.loadtxt(sub/'stable.dat').T
        count = 4*math.pi*float(np.trapezoid(q*q*f,q))
        factor = .12/(4*math.pi*float(np.trapezoid(q*q*np.exp(-2*q),q))*20e6)
        # Use a shared synthetic factor; adjust the stable and scalar rows consistently.
        if name == 'standard' and kind == 'density_disagreement':
            factor *= 1.00001
        if kind == 'common_density_scale':
            factor *= 2
        rows = [dict(file='stable.dat', mass_eV=20e6, **{COUNT:count,DENS:count*20e6*factor}),
                dict(file='scalar.dat', mass_eV=86., **{COUNT:1e-3,DENS:1e-3*86*factor})]
        manifests.append(rows)
    a,b=manifests
    if kind=='fine_label': a[0]['file']='scalar.dat'
    if kind=='standard_label': b[0]['file']='scalar.dat'
    if kind=='wrong_mass': a[0]['mass_eV']=19e6
    if kind=='wrong_count': a[0][COUNT]*=2
    if kind=='scalar_factor': b[1][DENS]*=2
    if kind=='missing_scalar': b.pop()
    if kind=='negative_both': a[0][DENS]=b[0][DENS]=-.12
    if kind=='bool_both': a[0][DENS]=b[0][DENS]=True
    if kind=='nonfinite_both': a[0][DENS]=b[0][DENS]=float('inf')
    if kind=='zero_count': a[0][COUNT]=0.
    if kind=='string_both': a[0][DENS]=b[0][DENS]='0.12'
    if kind=='fine_extra_row': a.append(dict(a[1]))
    if kind=='wrong_scalar_mass': b[1]['mass_eV']=85.
    for name, rows in zip(('fine','standard'), manifests):
        sub=root/name
        text=json.dumps(dict(components=rows))
        if kind=='duplicate_key' and name=='fine':
            text=text.replace('"file": "stable.dat"','"file": "other.dat", "file": "stable.dat"',1)
        (sub/'manifest.json').write_text(text)
        if kind==name+'_scaled_psd' or (kind=='standard_grid' and name=='standard'):
            t=np.loadtxt(sub/'stable.dat')
            if kind=='standard_grid': t[700,0]=t[699,0]
            else: t[:,1]*=2
            np.savetxt(sub/'stable.dat',t,fmt='%.16e')
    out=root/'out'; out.mkdir()
    return out


def snapshot(out):
    return {p.name:p.read_bytes() for p in out.iterdir() if p.is_file()}


def execute(module,root,out):
    argv=sys.argv
    sys.argv=[str(module),str(out),'--fine-export',str(root/'fine'),
              '--standard-export',str(root/'standard'),'--audit',str(out/'audit.json')]
    try:
        with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()):
            runpy.run_path(str(module),run_name='__main__')
        return 'success'
    except Exception as exc:
        return type(exc).__name__
    finally:
        sys.argv=argv


def seed(out):
    for p in out.iterdir():
        if p.is_file(): p.unlink()
    for name in OUTPUTS:
        (out/name).write_bytes(('prior '+name+'\n').encode())
    return snapshot(out)


class PressureManifestAdmission(unittest.TestCase):
    def test_adverse_before_writes(self):
        for kind in ADVERSE:
            with self.subTest(kind=kind), tempfile.TemporaryDirectory() as d:
                root=Path(d); out=fixture(root,kind)
                before=seed(out)
                sources={str(p):p.read_bytes() for sub in ('fine','standard') for p in (root/sub).iterdir()}
                self.assertEqual(execute(MODULE,root,out),'ValueError')
                self.assertEqual(snapshot(out),before)
                self.assertEqual({p:Path(p).read_bytes() for p in sources},sources)
                self.assertEqual(set(x.name for x in out.iterdir()),set(OUTPUTS))

    def test_valid(self):
        for kind in VALID:
            with self.subTest(kind=kind), tempfile.TemporaryDirectory() as d:
                root=Path(d); out=fixture(root,kind)
                self.assertEqual(execute(MODULE,root,out),'success')
                self.assertEqual(set(snapshot(out)),set(OUTPUTS))
                with (out/'audit.json').open() as handle:
                    receipt=json.load(handle)
                json.dumps(receipt,allow_nan=False)
                self.assertLess(abs(receipt['q_moments_after_over_before'][1]-1.),6e-6)


def compare(old):
    result={}
    for kind in ADVERSE+VALID:
        with tempfile.TemporaryDirectory() as d:
            root=Path(d); out=fixture(root,kind)
            initial=seed(out)
            status_old=execute(old,root,out); old_files=snapshot(out)
            seed(out)
            status_new=execute(MODULE,root,out); new_files=snapshot(out)
            result[kind]={'old':status_old,'new':status_new,'old_changed':old_files!=initial,
                          'new_changed':new_files!=initial,'outputs_byte_exact':old_files==new_files}
    print(json.dumps(result,indent=2,allow_nan=False))


if __name__=='__main__':
    if len(sys.argv)==3 and sys.argv[1]=='--compare-old':
        compare(Path(sys.argv[2]).resolve())
    else:
        unittest.main()
