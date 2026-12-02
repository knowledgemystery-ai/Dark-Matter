"""Counterfactual fraction density-partition admission; synthetic PSD and spectra."""
import json
import math
import tempfile
import unittest
from pathlib import Path

import numpy as np

import class_archived_scalar_fraction_counterfactual_reference as fraction
import archived_class_scalar_tracer_reference as tracer

ADVERSE=(1e-25,1e-11,1e-9,1e-8,math.nextafter(1e-8,math.inf))
VALID=(2e-8,.118)


def fixture(fine,stable):
    q=np.geomspace(1e-5,100.,10001)
    f=np.exp(-q)
    np.savetxt(fine/'scalar.dat',np.c_[q,f],fmt="%.16e")
    count=float(4*np.pi*np.trapezoid(q*q*f,q))
    scalar=3e-10*(stable/.118)
    (fine/'manifest.json').write_text(json.dumps({'components':[
        {'file':'stable.dat','mass_eV':20e6,
         'rest_number_per_today_Tgamma_cube':count*(.118/3e-10)*(86./20e6),
         'omega_h2_from_retained_rest_count':stable},
        {'file':'scalar.dat','mass_eV':86.,
         'rest_number_per_today_Tgamma_cube':count,
         'omega_h2_from_retained_rest_count':scalar}]}))


def snapshot(folder):
    return {p.name:p.read_bytes() for p in folder.iterdir() if p.is_file()}


def fields(path):
    return dict(l.split(' = ',1) for l in path.read_text().splitlines() if ' = ' in l)


def spectra(out):
    k=np.geomspace(.01,20.,101)
    for i,z in enumerate((0,5,20),1):
        for a in fraction.FRACTIONS:
            for raw in (False,True):
                case=fraction.case_name(a,raw)
                power=np.ones_like(k) if a=='000' else 1/(1+k/.3)
                np.savetxt(out/f'{case}_00_z{i}_pk.dat',np.c_[k,power])
                header=f'redshift z={z}\n1:k (h/Mpc) 2:d_b 3:d_cdm'
                table=np.c_[k,-np.ones_like(k),-np.ones_like(k)]
                if a!='000':
                    header+=' 4:d_ncdm[0]'
                    table=np.c_[table,-np.ones_like(k)]
                np.savetxt(out/f'{case}_00_z{i}_tk.dat',table,header=header)
            if a in ('050','all'):
                np.savetxt(out/f'scalar_fraction_{a}_raw_short_00_z{i}_pk.dat',np.c_[k,power])


class FractionDensityPartition(unittest.TestCase):
    def test_prepare_refuses_collisions_before_any_publication(self):
        for stable in ADVERSE:
            with self.subTest(stable=stable), tempfile.TemporaryDirectory() as td:
                fine=Path(td)/'fine';out=Path(td)/'out';fine.mkdir();out.mkdir()
                fixture(fine,stable)
                (out/'scalar_fraction_all_smooth.ini').write_text('prior')
                (out/'unrelated.txt').write_text('unchanged')
                before=snapshot(out);inputs=snapshot(fine)
                with self.assertRaisesRegex(ValueError,'resolve the retained|clamped or not distinct'):
                    fraction.prepare(out,fine)
                self.assertEqual(snapshot(out),before)
                self.assertEqual(snapshot(fine),inputs)

    def test_valid_prepare_and_standalone_tracer(self):
        for stable in VALID:
            with self.subTest(stable=stable), tempfile.TemporaryDirectory() as td:
                fine=Path(td)/'fine';out=Path(td)/'out';fine.mkdir();out.mkdir()
                fixture(fine,stable)
                receipt=fraction.prepare(out,fine)
                om=receipt['dark_density_omega_h2']
                actual=receipt['actual_scalar_fractions']
                self.assertEqual(len(snapshot(out)),18)
                self.assertEqual(len(set(actual.values())),6)
                for a,f in fraction.FRACTIONS.items():
                    c=max(om*(1-f),1e-8);s=om-c
                    names=[fraction.case_name(a)]
                    if a in ('001','010'): names.append(fraction.case_name(a,True))
                    if a in ('050','all'): names.append(f'scalar_fraction_{a}_raw_short')
                    for n in names:
                        d=fields(out/(n+'.ini'))
                        self.assertEqual(d['omega_cdm'],f'{c:.17g}')
                        self.assertEqual(float(d.get('omega_ncdm','0')),s)
                    self.assertEqual(actual[a],s/om)
        with tempfile.TemporaryDirectory() as td:
            fine=Path(td)/'fine';out=Path(td)/'out';fine.mkdir();out.mkdir()
            fixture(fine,1e-11)
            self.assertGreater(tracer.generate(fine,out)['scalar_fraction_of_dark_density'],0.)
            self.assertEqual(len(snapshot(out)),8)

    def test_analysis_collisions_and_nominal_scope(self):
        with tempfile.TemporaryDirectory() as td:
            fine=Path(td)/'fine';out=Path(td)/'out';fine.mkdir();out.mkdir()
            spectra(out)
            codes=['0002','001','010','050','all']
            for stable in ADVERSE:
                with self.subTest(stable=stable):
                    fixture(fine,stable)
                    with self.assertRaisesRegex(ValueError,'resolve the retained|clamped or not distinct'):
                        fraction.analyze(out,codes,['001','010'],fine)
            fixture(fine,1e-11)
            # A single clamped non-all label must also be refused.
            with self.assertRaisesRegex(ValueError,'clamped or not distinct'):
                fraction.analyze(out,['050'],[],fine)
            # An explicitly floor-limited all-only analysis can still be useful.
            r=fraction.analyze(out,['all'],[],fine)
            self.assertLess(r['rows'][0]['cases'][fraction.case_name('all')]['actual_scalar_fraction'],.002)
            self.assertIn('not necessarily close to unit',r['scope'])
            fixture(fine,.118)
            r=fraction.analyze(out,codes,['001','010'],fine)
            self.assertEqual(len(r['rows']),3)
            self.assertEqual(len(r['rows'][0]['cases']),7)
            self.assertIn('not verified CLASS run provenance',r['scope'])
            comparison=fraction.check_large_fraction(out,['050','all'])
            self.assertIn('nominal file tags',comparison['scope'])
            self.assertIn('does not verify their realized scalar fractions',comparison['scope'])


if __name__=='__main__':
    unittest.main()
