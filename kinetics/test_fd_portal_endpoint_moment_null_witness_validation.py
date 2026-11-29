"""Fail-closed controls for the endpoint moment-null witness input contract."""
import copy
import gzip
import json
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest import TestCase

import numpy as np
from scipy.special import expit

from fd_portal_endpoint_moment_null_witness import perturbation, run


def fixture(n=512):
    q=np.linspace(0,64,n+1)
    v=1e-7+q*q
    f=expit(-.3-.7*q)
    return dict(radial=n,q_max=64.,multipliers=[1.],channels="both",stop_visible_chart_temperature=.0098,
                endpoint_profile=dict(comoving_pivots=q.tolist(),control_volume=v.tolist(),
                    reference_grid_occupation=f.tolist(),
                    frozen_trajectory=dict(cell_number_increment=(v*f*.0009).tolist()),
                    trajectories=[dict(cell_number_increment=(v*f*.001).tolist())],
                    fermion_mass=.02,dark_chart_D0=.030285225268024005,
                    terminal_expansion=1.6732262724373363,observable_expansion=1.5850888942534611))


def execute(x):
    with TemporaryDirectory() as d:
        p=Path(d)/"profile.json.gz"
        p.write_bytes(gzip.compress(json.dumps(x).encode(),mtime=0))
        return run(p,512)


class TestWitnessInputValidation(TestCase):
    def setUp(self):
        self.x=fixture()
        self.e=self.x["endpoint_profile"]

    def test_valid_control(self):
        a=execute(self.x)
        self.assertGreater(a["warm_half_spread"],0.)
        self.assertLess(a["maximum_scaled_null_residual"],2e-12)

    def test_reversed_pivots(self):
        q=self.e["comoving_pivots"]
        q[80],q[81]=q[81],q[80]
        with self.assertRaisesRegex(ValueError,"ordered radial grid"):
            execute(self.x)

    def test_negative_volume(self):
        self.e["control_volume"][80]*=-1
        with self.assertRaisesRegex(ValueError,"positive control volumes"):
            execute(self.x)

    def test_wrong_endpoint(self):
        self.x["stop_visible_chart_temperature"]=.007
        with self.assertRaisesRegex(ValueError,"9.8 MeV"):
            execute(self.x)

    def test_wrong_observable(self):
        self.e["observable_expansion"]=self.e["terminal_expansion"]+.1
        with self.assertRaisesRegex(ValueError,"terminal expansion"):
            execute(self.x)

    def test_extra_trajectory(self):
        self.e["trajectories"].append(copy.deepcopy(self.e["trajectories"][0]))
        with self.assertRaisesRegex(ValueError,"one live trajectory"):
            execute(self.x)

    def test_wrong_grid_size(self):
        for k in ("comoving_pivots","control_volume","reference_grid_occupation"):
            del self.e[k][80]
        del self.e["frozen_trajectory"]["cell_number_increment"][80]
        del self.e["trajectories"][0]["cell_number_increment"][80]
        with self.assertRaisesRegex(ValueError,"ordered radial grid"):
            execute(self.x)

    def test_wrong_radial_cap(self):
        self.e["comoving_pivots"][-1]=65.
        with self.assertRaisesRegex(ValueError,"ordered radial grid"):
            execute(self.x)

    def test_nonfinite_input(self):
        self.e["reference_grid_occupation"][80]=float("nan")
        with self.assertRaisesRegex(ValueError,"ordered radial grid"):
            execute(self.x)

    def test_noninterior_reference(self):
        self.e["reference_grid_occupation"][80]=0.
        with self.assertRaisesRegex(ValueError,"interior reference"):
            execute(self.x)

    def test_zero_feedback_denominator(self):
        self.e["frozen_trajectory"]=copy.deepcopy(self.e["trajectories"][0])
        with self.assertRaisesRegex(ArithmeticError,"denominators"):
            execute(self.x)

    def test_direct_perturbation_rejects_reversed_pivots(self):
        q=np.array([0.,2.,1.,3.]);v=np.ones_like(q);f=expit(-q)
        with self.assertRaisesRegex(ValueError,"ordered pivots"):
            perturbation(q,v,f,np.ones((4,len(q))))
