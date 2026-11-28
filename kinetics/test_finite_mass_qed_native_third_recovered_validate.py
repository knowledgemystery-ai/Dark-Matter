from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
import json

from finite_mass_qed_native_third_recovered_validate import records, pack, expected_name, verify, BRANCH, OLD_WORKER


class RecoveredValidator(unittest.TestCase):
    def test_partial_scope_cannot_be_mistaken_for_full(self):
        with TemporaryDirectory() as d:
            p=Path(d)
            for q in (3,329):
                (p/expected_name(1,q)).write_text('{}')
            t=p/'scope.tar.gz'
            self.assertEqual(pack(p,t,1,True)['count'],2)
            self.assertEqual(len(records(t,1,(3,329))),2)
            with self.assertRaises(ArithmeticError):
                records(p,1,range(336))

    def test_verify_rejects_impersonated_branch(self):
        a={'omega':2.,'scalar_mass':1.,'observed_outer_meshes':[[4,8,8],[6,12,12]],'independent_fine_certificate_sha256':'fine'}
        t={'legacy_recipe':a,'legacy_admission_sha256':'base'}
        m=dict(panel=0,grid='third',limits=[.1,.2],outer_rule=[4,8,8],effective_azimuth=34,branch=BRANCH,
               sign_of_scalar_transfer=-1,legacy_admission_sha256='base',recovered_admission_sha256='rec',
               immutable_evaluator_sha256=OLD_WORKER,recovery_worker_sha256='worker',fine_source_sha256='fine',
               number_scalar_energy_and_centered_coefficients=[[2,1,1],[3,1.5,1.5],[1,.5,.5]],
               independently_accumulated_charge_energy_coefficients=[1,.5,.5])
        def v(): return verify((expected_name(1,0),json.dumps(m).encode()),1,0,[[.1,.2]],t,'rec','worker')
        v()
        m['branch']='third-candidate-three-heavy-node'
        with self.assertRaises(ArithmeticError):v()
