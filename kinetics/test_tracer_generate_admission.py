import json, tempfile, warnings
from pathlib import Path
import numpy as np
import unittest
import archived_class_scalar_tracer_reference as tracer

def run(m,case):
    with tempfile.TemporaryDirectory() as d:
        p=Path(d); fine=p/'fine';out=p/'out';fine.mkdir();out.mkdir()
        q=np.geomspace(1e-5,100,10001); f=np.exp(-q);stable=.118;omega=3e-10
        if case=='negative_stable': stable=-.118
        elif case=='negative_scalar': omega=-3e-10
        elif case=='infinite_stable': stable=float('inf')
        elif case=='too_large_fraction': omega=1e-5
        elif case=='zero_stable': stable=0.;omega=1e-18
        elif case=='zero_scalar': omega=0.
        elif case=='negative_small_stable': stable=-5e-9;omega=1e-18
        elif case=='underflow_fraction': stable=1e308;omega=5e-324
        elif case=='irregular_grid': q[5000]*=1+1e-6
        elif case=='zero_f': f[100]=0.
        elif case=='negative_f': f[100]*=-1
        elif case=='duplicate_q': q[100]=q[99]
        elif case=='nan_f': f[100]=float('nan')
        elif case=='inf_q': q[-1]=float('inf')
        elif case=='normalization_underflow': f*=1e-320; f=np.maximum(f,np.nextafter(0.,1.))
        elif case=='pressure_gate': q=np.geomspace(1e-5,3,10001); f=np.exp(-q)
        elif case=='valid_scaled': f*=1e-8;omega=1e-12
        elif case=='valid_other_grid': q=np.geomspace(1e-6,90,12001);f=np.exp(-q)
        np.savetxt(fine/'scalar.dat',np.c_[q,f])
        with np.errstate(all='ignore'):
            scalar_count=float(4*np.pi*np.trapezoid(q*q*f,q))
        # The fixtures model relative count-to-density consistency, not a physical abundance.
        if np.isfinite(scalar_count) and scalar_count>0 and 0<stable<1e100 and 1e-100<omega<1e100:
            stable_count=scalar_count*(stable/omega)*(86./20e6)
        else:
            stable_count=1.
        (fine/'manifest.json').write_text(json.dumps({'components':[
            {'file':'stable.dat','mass_eV':20e6,'rest_number_per_today_Tgamma_cube':stable_count,'omega_h2_from_retained_rest_count':stable},
            {'file':'scalar.dat','mass_eV':86.,'rest_number_per_today_Tgamma_cube':scalar_count,'omega_h2_from_retained_rest_count':omega}]}))
        with warnings.catch_warnings():
            warnings.simplefilter('ignore',RuntimeWarning)
            try:
                r=m.generate(fine,out)
                try: json.dumps(r,allow_nan=False);strict=True
                except ValueError: strict=False
                files={x.name:x.read_text().replace(str(p),'ROOT') for x in out.iterdir()}
                return dict(returned=True,strict=strict,files=len(files),fraction=r['scalar_fraction_of_dark_density'],cdm=stable+1e-8-omega,receipt=r,contents=files)
            except Exception as e:
                return dict(returned=False,error=type(e).__name__,message=str(e),files=len(list(out.iterdir())))

class GenerateAdmissionTests(unittest.TestCase):
    def test_invalid_inputs_leave_no_outputs(self):
        cases=['negative_stable','negative_scalar','infinite_stable','too_large_fraction','zero_stable','zero_scalar','negative_small_stable','underflow_fraction','irregular_grid','zero_f','negative_f','duplicate_q','nan_f','inf_q','normalization_underflow','pressure_gate']
        for case in cases:
            with self.subTest(case=case):
                result=run(tracer,case)
                self.assertFalse(result['returned'],result)
                self.assertEqual(result['error'],'ValueError',result)
                self.assertEqual(result['files'],0,result)

    def test_regular_controls(self):
        for case in ['valid','valid_scaled','valid_other_grid']:
            with self.subTest(case=case):
                result=run(tracer,case)
                self.assertTrue(result['returned'],result)
                self.assertTrue(result['strict'])
                self.assertEqual(result['files'],8)
                self.assertGreater(result['fraction'],0.)
                self.assertLess(result['fraction'],3e-9)
                self.assertGreater(result['cdm'],0.)
                self.assertLess(abs(result['receipt']['smoothing_moment_ratios_upto4'][2]-1),6e-6)

if __name__=='__main__':
    unittest.main()
