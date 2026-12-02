"""Synthetic full CLI tests; no native CLASS solver or historical run implied."""
import json, os, subprocess, sys, tempfile, unittest
from pathlib import Path
import numpy as np
from archived_class_manual_momentum_gate_reference import audit

SCRIPT=Path(__file__).with_name('class_native_dilation_audit_reference.py')
ADVERSE=('wrong_nodes','zero_nodes','duplicate_marker','missing_marker','bad_factor',
         'negative_factor','nonfinite_factor','wrong_residual','changed_background',
         'background_shape','infinite_background','empty_background','different_grid',
         'empty_interval','underflow_ratio','overflow_ratio')
VALID=('valid64','valid128','valid_pair')


def run(case,script=SCRIPT,optimized=None):
    with tempfile.TemporaryDirectory() as d:
        root=Path(d); table=root/'stable.dat'
        q=np.geomspace(1e-6,40.,10001)
        np.savetxt(table,np.c_[q,np.exp(-2*q)])
        nodes=[64,128] if case=='valid_pair' else [128] if case=='valid128' else [64]
        residuals=audit(table,nodes,20.)['results']
        k=np.array([.01,.02,.1,1.,2.,3.]); bg=np.array([[1.,2.],[3.,4.]])
        for n,row in zip(nodes,residuals,strict=True):
            raw=f'psd_raw{n}_matched_sync'; patched=f'psd_dilation{n}_sync'
            d0=row['dilation_integral_by_parts_residual'][0]; c=1/(1+d0); marker_n=n
            if case=='wrong_nodes': marker_n=n+1
            if case=='zero_nodes': marker_n=0
            if case=='bad_factor': c*=1.01
            if case=='negative_factor': d0,c=-2.,-1.
            if case=='nonfinite_factor': c=float('inf')
            if case=='wrong_residual': d0+=.01; c=1/(1+d0)
            marker=f'DILATION_DIAGNOSTIC n={marker_n} raw_residual={d0:+.14e} factor={c:.14e}\n'
            if case=='duplicate_marker': marker+=marker
            if case=='missing_marker': marker='no marker\n'
            (root/(patched+'.log')).write_text(marker)
            b0=bg.copy(); b1=bg.copy()
            if case=='changed_background': b1[0,0]+=1.
            if case=='background_shape': b0=np.array([[1.,2.]]);b1=b0.T
            if case=='infinite_background': b0[0,0]=b1[0,0]=np.inf
            if case=='empty_background': b0=b1=np.empty((0,2))
            for label,b in ((raw,b0),(patched,b1)):
                np.savetxt(root/(label+'_00_background.dat'),b)
            for i,z in enumerate((0,5),1):
                for label,pk in ((raw,1.01),(patched,1.0001),('cdm_balanced_grid_sync',1.)):
                    grid=k.copy()
                    if case=='different_grid' and label==patched: grid[2]*=1.1
                    if case=='empty_interval' and label.startswith('cdm'): grid=np.array([.001,.002,.003,.004,.005,.006])
                    if case=='underflow_ratio': pk=1e200 if label.startswith('cdm') else 1e-200
                    if case=='overflow_ratio': pk=1e-200 if label.startswith('cdm') else 1e200
                    np.savetxt(root/f'{label}_00_z{i}_pk.dat',np.c_[grid,np.full(len(grid),pk)],
                               header=f'Matter power spectrum P(k) at redshift z={z}')
        if optimized is None: optimized=bool(sys.flags.optimize)
        cmd=[sys.executable]+(['-O'] if optimized else [])+[str(script),str(root),str(table),'--nodes']+list(map(str,nodes))
        return subprocess.run(cmd,capture_output=True,text=True,env={**os.environ,'OPENBLAS_NUM_THREADS':'1','OMP_NUM_THREADS':'1'},timeout=30)


class NativeDilationAdmissionTests(unittest.TestCase):
    def test_rejects_invalid_control_receipts(self):
        for case in ADVERSE:
            with self.subTest(case=case):
                r=run(case)
                self.assertNotEqual(r.returncode,0,r.stdout)
                self.assertEqual(r.stdout,'')
                self.assertIn('ValueError',r.stderr)

    def test_valid_controls(self):
        for case in VALID:
            with self.subTest(case=case):
                r=run(case)
                self.assertEqual(r.returncode,0,r.stderr)
                rows=json.loads(r.stdout)['restricted_cases']
                self.assertEqual([row['nodes'] for row in rows], [64,128] if case=='valid_pair' else [128] if case=='valid128' else [64])
                self.assertTrue(all(row['identical_background_array'] for row in rows))
                self.assertTrue(all(len(row['rows'])==2 for row in rows))

if __name__=='__main__':
    unittest.main()
