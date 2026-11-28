import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

import numpy as np

import finite_mass_qed_native_third_candidate_complete as mod


def fixture(order):
    plan=dict(omega=2.,scalar_mass=1.,sign_layout=[2,1],authorized_scope=[.0015,.004],
              observed_outer_meshes=[[4,8,8],[6,12,12]],output_azimuth=34,
              archive='old',independent_fine_certificate_sha256='exact-fine',
              geometry_proxy_archive_sha256='geometry',four_control_hashes={'a':'b'})
    limits=[[1,2],[2,3],[3,4]]
    archive=[]
    for j,q in enumerate(limits):
        s=-1 if j<2 else 1
        energy=2+s/2
        n=np.array([3.,1.,2.])
        t=dict(panel=j,grid='third',limits=q,outer_rule=plan['observed_outer_meshes'][order-1],
               effective_azimuth=34,branch='third-candidate-three-heavy-node',sign_of_scalar_transfer=s,
               source_sha256=mod.FROZEN_WORKER,source_scope_sha256='old',
               independently_accepted_fine_receipt_sha256='exact-fine',
               geometry_proxy_archive_sha256='geometry',four_method_control_sha256={'a':'b'},
               number_scalar_energy_and_centered_coefficients=[n.tolist(),(energy*n).tolist(),((energy-1)*n).tolist()],
               independently_accumulated_charge_energy_coefficients=((2-energy)*n).tolist())
        archive.append((f'third-candidate-{order}-{j:03d}.json',json.dumps(t,sort_keys=True).encode()+b'\n'))
    return archive,limits,plan


class ThirdFullGate(unittest.TestCase):
    def test_matches_exact_archives_and_both_charge_signs(self):
        with patch.object(mod,'COUNT',3),patch.object(mod,'CUT',2),TemporaryDirectory() as d:
            root=Path(d); results=[]
            for m in (1,2):
                x,Q,p=fixture(m)
                for k,v in x:
                    (root/k).write_bytes(v)
                dst=root/f'old-{m}.tar.gz'
                self.assertEqual(mod.pack(root,dst,m)['records'],3)
                self.assertEqual(mod.records(dst,m),x)
                u,c,z=mod.validated(mod.records(dst,m),Q,p,m)
                np.testing.assert_array_equal(c,[1.5,.5,1.])
                np.testing.assert_array_equal(z,[[3.,1.,2.],[-1.5,-.5,-1.]])
                results.append((u,c,z))
            self.assertTrue(mod.compare(*results)['accepted_candidate_pair'])
            (root/'third-candidate-1-001.json').unlink()
            with self.assertRaisesRegex(ArithmeticError,'no partial'):
                mod.records(root,1)

    def test_independently_rejects_changed_source_and_wrong_kinematic_signs(self):
        with patch.object(mod,'COUNT',3),patch.object(mod,'CUT',2):
            x,Q,p=fixture(1)
            name,old=x[-1]
            for k,value,message in (
                ('source_sha256','wrong','provenance'),('independently_accumulated_charge_energy_coefficients',[3,1,2],'side sign'),
                ('number_scalar_energy_and_centered_coefficients',[[3,1,2],[3,1,2],[3,1,2]],'energy checks')):
                a=json.loads(old);a[k]=value
                u=x[:-1]+[(name,json.dumps(a).encode())]
                with self.assertRaisesRegex(ArithmeticError,message):
                    mod.validated(u,Q,p,1)


if __name__=='__main__':
    unittest.main()
