import tempfile,json,warnings
from pathlib import Path
import numpy as np
import unittest
import archived_class_manual_momentum_gate_reference as audit_module

def run(m,case):
    with tempfile.TemporaryDirectory() as d:
        p=Path(d)/'psd.dat';q=np.geomspace(1e-5,100,10001);f=np.exp(-q);ns=[128,256];qmax=96.
        if case=='wide3': q*=3.
        elif case=='wide5': q*=5.
        elif case=='wide10': q*=10.
        elif case=='finite_cutoff': qmax=3.
        elif case=='negative_f': f[100]*=-1
        elif case=='zero_f': f[100]=0.
        elif case=='flat_tail': f[-1]=f[-2]
        elif case=='increasing_tail': f[-1]=2*f[-2]
        elif case=='negative_qmax': qmax=-1.
        elif case=='zero_qmax': qmax=0.
        elif case=='duplicate_q': q[100]=q[99]
        elif case=='negative_q': q[0]=-q[0]
        elif case=='nan_f': f[100]=np.nan
        elif case=='zero_nodes': ns=[0]
        elif case=='fractional_nodes': ns=[128.5]
        elif case=='valid_wide2': q*=2.
        elif case=='valid_scaled': f*=1e-8
        np.savetxt(p,np.c_[q,f]);
        with warnings.catch_warnings():
            warnings.simplefilter('ignore',RuntimeWarning)
            try:
                r=m.audit(p,ns,qmax)
                try: json.dumps(r,allow_nan=False);strict=True
                except ValueError: strict=False
                return {'returned':True,'strict':strict,'receipt':r}
            except Exception as e: return {'returned':False,'error':type(e).__name__,'message':str(e)}

class ManualQuadratureAdmissionTests(unittest.TestCase):
    def test_rejects_invalid_inputs(self):
        for case in ['wide5','wide10','finite_cutoff','negative_f','zero_f','flat_tail','increasing_tail','negative_qmax','zero_qmax','duplicate_q','negative_q','nan_f','zero_nodes','fractional_nodes']:
            with self.subTest(case=case):
                r=run(audit_module,case)
                self.assertFalse(r['returned'],r)
                self.assertEqual(r['error'],'ValueError',r)

    def test_valid_controls(self):
        for case in ['valid','valid_wide2','wide3','valid_scaled']:
            with self.subTest(case=case):
                r=run(audit_module,case)
                self.assertTrue(r['returned'],r)
                self.assertTrue(r['strict'])
                self.assertEqual(len(r['receipt']['results']),2)

if __name__=='__main__':
    unittest.main()
