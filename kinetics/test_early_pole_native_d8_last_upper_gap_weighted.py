from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
import numpy as np

from early_pole_native_d8_last_upper_gap_weighted import gate, work
from early_pole_native_d8_last_upper_gap_canary import canary, PLAN_SHA
from early_pole_native_d8_last_upper_gap_pack import MESHES, INDICES, run
from early_pole_native_d8_planned_upper_real import save


class FinalGapGate(unittest.TestCase):
    def setUp(self):
        n=np.array([3.,1.,2.])
        c=n*0.06
        e=.9*n+c
        self.x=np.stack([n,e,c],axis=0)[None,:,:]*np.arange(1,9)[:,None,None]

    def test_unchanged_paired_threshold_and_shape(self):
        self.assertEqual(gate(self.x,self.x,.9),0.)
        self.assertAlmostEqual(gate(self.x,self.x/1.00005,.9),.00005)
        with self.assertRaisesRegex(ArithmeticError,'Underresolved'):
            gate(self.x,self.x/1.00007,.9)
        with self.assertRaisesRegex(ArithmeticError,'cover all panels'):
            gate(self.x,self.x[:7],.9)

    def test_independent_affine_and_centered_closure(self):
        for i,j in ((0,2),(1,0)):
            t=self.x.copy()
            t[0,i,j] *= 1.00001
            with self.assertRaisesRegex(ArithmeticError,'Positive affine'):
                gate(self.x,t,.9)

    def test_no_compute_or_new_scratch_without_prior_and_canary(self):
        with TemporaryDirectory() as d:
            p=Path(d)
            with self.assertRaises(FileNotFoundError):
                canary(p,p/'canary_target',p/'previous_nodes',p/'previous_receipt',False)
            self.assertFalse((p/'canary_target').exists())
            with self.assertRaises(FileNotFoundError):
                work(p,p/'worker_target',p/'previous_nodes',p/'previous_receipt',p/'canary_dir',p/'canary_receipt',1)
            self.assertFalse((p/'worker_target').exists())

    def test_exact_custody_and_incomplete_rejection(self):
        for mesh in (1,2):
            with TemporaryDirectory() as d:
                p=Path(d)
                a=p/'source'
                a.mkdir()
                for j in INDICES:
                    for i in range(MESHES[mesh][0]):
                        contract=dict(exact_scope='D8-last-upper-gap-only',plan_sha256=PLAN_SHA,
                                      mesh=MESHES[mesh],panel=j,node=i)
                        save(a/f'upper-{j:03d}-{i:02d}.json',dict(contract=contract,angle=[4,1,3]))
                self.assertEqual(run('pack',a,p/'binary.gz',mesh),
                                 run('unpack',p/'binary.gz',p/'restored',mesh))
                for f in a.iterdir():
                    self.assertEqual(f.read_bytes(),(p/'restored'/f.name).read_bytes())
                (a/'upper-149-00.json').unlink()
                with self.assertRaisesRegex(ArithmeticError,'filenames'):
                    run('pack',a,p/'incomplete.gz',mesh)
                self.assertFalse((p/'incomplete.gz').exists())


if __name__=='__main__':
    unittest.main()
