"""Full generation CLI synthetic regression; injected faults are not CLASS results."""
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
from unittest.mock import patch

import numpy as np
import archived_class_manual_momentum_gate_reference as manual

MODULE = Path(__file__).resolve().with_name('archived_class_pressure_balanced_reference.py')
OUTPUTS = ('balanced-0.055.dat', 'cdm_balanced_grid_sync.ini', 'cdm_true_sync.ini',
           'psd_balanced_sync.ini', 'psd_true_sync_base.ini', 'psd_true_sync_fine.ini',
           'psd_raw64_matched_sync.ini', 'psd_raw256_matched_sync.ini',
           'psd_raw128_matched_sync.ini', 'psd_raw128_q2137_matched_sync.ini')
ADVERSE = ('qmax20', 'qmax2137', 'late_nan', 'late_unserializable', 'config_write',
           'receipt_write', 'receipt_missing', 'receipt_directory', 'receipt_parent_missing',
           'config_directory', 'receipt_symlink', 'config_symlink', 'receipt_config_alias',
           'receipt_input_alias', 'receipt_input_hardlink', 'config_input_hardlink',
           'receipt_output_hardlink')
VALID = ('valid', 'external_receipt', 'relative_receipt')


def fixture(root, kind, seeded):
    for name, nodes in (('fine', 2000), ('standard', 1600)):
        sub = root/name
        sub.mkdir()
        q = np.geomspace(1e-5, 20., nodes)
        f = np.exp(-2*q)
        np.savetxt(sub/'stable.dat', np.c_[q,f], fmt='%.16e')
        q, f = np.loadtxt(sub/'stable.dat').T
        count = 4*math.pi*float(np.trapezoid(q*q*f,q))
        factor = .12/(count*20e6)
        rows = [dict(file='stable.dat', mass_eV=20e6, rest_number_per_today_Tgamma_cube=count,
                     omega_h2_from_retained_rest_count=count*20e6*factor),
                dict(file='scalar.dat', mass_eV=86., rest_number_per_today_Tgamma_cube=1e-3,
                     omega_h2_from_retained_rest_count=1e-3*86*factor)]
        (sub/'manifest.json').write_text(json.dumps(dict(components=rows)))
    out = root/'out'
    out.mkdir()
    receipt = out/'audit.json'
    if kind in ('external_receipt', 'relative_receipt'):
        (root/'receipts').mkdir()
        receipt = root/'receipts'/'audit.json'
    if seeded:
        for name in OUTPUTS:
            (out/name).write_bytes(('old '+name+'\n').encode())
        receipt.write_bytes(b'old receipt\n')
    def remove(p):
        if p.exists() or p.is_symlink():
            p.unlink()
    if kind == 'receipt_missing':
        receipt = None
    if kind == 'receipt_directory':
        remove(receipt); receipt.mkdir()
    if kind == 'receipt_parent_missing':
        receipt = root/'missing'/'audit.json'
    if kind == 'config_directory':
        p=out/'psd_raw128_matched_sync.ini'; remove(p); p.mkdir()
    if kind in ('receipt_symlink','config_symlink'):
        target=root/'external-sentinel'; target.write_bytes(b'untouched\n')
        p=receipt if kind=='receipt_symlink' else out/'psd_raw128_matched_sync.ini'
        remove(p); p.symlink_to(target)
    if kind == 'receipt_config_alias':
        receipt=out/'psd_raw128_matched_sync.ini'
    if kind == 'receipt_input_alias':
        receipt=root/'fine'/'manifest.json'
    if kind in ('receipt_input_hardlink','config_input_hardlink'):
        p=receipt if kind=='receipt_input_hardlink' else out/'psd_raw128_matched_sync.ini'
        remove(p); os.link(root/'fine'/'manifest.json',p)
    if kind == 'receipt_output_hardlink':
        p=out/'psd_raw128_matched_sync.ini'
        if not p.exists(): p.write_bytes(b'linked config\n')
        remove(receipt); os.link(p,receipt)
    if kind == 'relative_receipt':
        receipt=receipt.relative_to(root)
    return out,receipt


def snapshot(root):
    rows={}
    for p in root.rglob('*'):
        name=str(p.relative_to(root))
        if p.is_symlink(): rows[name]=('symlink',os.readlink(p))
        elif p.is_dir(): rows[name]=('dir',)
        else: rows[name]=('file',p.read_bytes())
    return rows


def execute(module,root,out,receipt,kind):
    argv,cwd=sys.argv,Path.cwd()
    original_audit=manual.audit
    original_write=Path.write_text
    trace=[]
    def audit(path,ns,qmax):
        late=ns==[128]
        trace.append((Path(path).name,list(ns),qmax))
        if late and ((kind=='qmax20' and qmax==20.) or
                     (kind=='qmax2137' and qmax>20.)):
            raise ValueError('injected late qmax rejection')
        value=original_audit(path,ns,qmax)
        if late and qmax>20.:
            if kind=='late_nan': value['injected']=float('nan')
            if kind=='late_unserializable': value['injected']=object()
        return value
    def write_text(path,*args,**kwargs):
        if ((kind=='config_write' and path.name=='psd_raw128_matched_sync.ini') or
            (kind=='receipt_write' and path.name=='audit.json')):
            raise OSError('injected staging/write failure')
        return original_write(path,*args,**kwargs)
    try:
        os.chdir(root)
        sys.argv=[str(module),str(out),'--fine-export',str(root/'fine'),
                  '--standard-export',str(root/'standard')]
        if receipt is not None: sys.argv+=['--audit',str(receipt)]
        with patch.object(manual,'audit',audit), patch.object(Path,'write_text',write_text), \
                contextlib.redirect_stdout(io.StringIO()) as stdout, contextlib.redirect_stderr(io.StringIO()):
            try:
                runpy.run_path(str(module),run_name='__main__')
                status='success'
            except Exception as exc:
                status=type(exc).__name__
        return status,stdout.getvalue(),trace
    finally:
        sys.argv=argv
        os.chdir(cwd)


def one(module,root,kind,seeded):
    out,receipt=fixture(root,kind,seeded)
    before=snapshot(root)
    status,stdout,trace=execute(module,root,out,receipt,kind)
    after=snapshot(root)
    return dict(status=status,stdout=stdout,changed=before!=after,trace=trace,
                changed_paths=sorted(k for k in set(before)|set(after) if before.get(k)!=after.get(k))),after


def compare(old):
    rows={}
    # Reuse exact absolute paths for byte comparison of config text.
    import shutil
    with tempfile.TemporaryDirectory() as d:
        root=Path(d)/'fixture'
        for seeded in (False,True):
            for kind in ADVERSE+VALID:
                root.mkdir(); a,af=one(old,root,kind,seeded); shutil.rmtree(root)
                root.mkdir(); b,bf=one(MODULE,root,kind,seeded); shutil.rmtree(root)
                rows[f'{kind}:{seeded}']={'old':a,'new':b,'byte_exact':af==bf}
    return rows


class PressurePublicationPreflight(unittest.TestCase):
    def test_refusal_preserves_tree(self):
        for seeded in (False,True):
            for kind in ADVERSE:
                with self.subTest(kind=kind,seeded=seeded), tempfile.TemporaryDirectory() as d:
                    result,_=one(MODULE,Path(d),kind,seeded)
                    self.assertNotEqual(result['status'],'success')
                    self.assertFalse(result['changed'])
                    self.assertEqual(result['stdout'],'')
    def test_valid_paths(self):
        for kind in VALID:
            with self.subTest(kind=kind), tempfile.TemporaryDirectory() as d:
                root=Path(d); out,receipt=fixture(root,kind,True)
                status,stdout,trace=execute(MODULE,root,out,receipt,kind)
                self.assertEqual(status,'success')
                self.assertEqual(stdout,'')
                self.assertEqual(len(trace),4)
                receipt=receipt if receipt.is_absolute() else root/receipt
                result=json.loads(receipt.read_text())
                self.assertEqual(len(result['qmax_phase_controls']),2)
                self.assertTrue(all((out/name).is_file() for name in OUTPUTS))
                self.assertIn(str(out/'balanced-0.055.dat'),(out/'psd_balanced_sync.ini').read_text())
                self.assertFalse(any('.pressure-' in str(p) for p in root.rglob('*')))


if __name__=='__main__':
    if len(sys.argv)==3 and sys.argv[1]=='--compare-old':
        print(json.dumps(compare(Path(sys.argv[2]).resolve()),indent=2,allow_nan=False))
    else:
        unittest.main()
