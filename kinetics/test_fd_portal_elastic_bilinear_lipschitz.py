import json
from io import BytesIO
from pathlib import Path
from unittest import TestCase
import numpy as np


class TestMomentumSlope(TestCase):
    def test_independent_physical_slope_and_heat_constraints(self):
        p=Path(__file__).parent/'results'
        a=json.loads((p/'fd-portal-elastic-bilinear-lipschitz-2026-11-29.json').read_bytes())
        h=[]
        for key in ('collocation','midpoint'):
            b=b''.join(f.read_bytes() for f in sorted(p.glob(f'fd-portal-elastic-combined-heat-{key}-*.npz.part*')))
            with np.load(BytesIO(b),allow_pickle=False) as r:
                h.append(r['bilinear'])
        R=np.concatenate(h)
        self.assertEqual(len(R),a['heat_samples'])
        x=np.asarray(a['edges'])
        k=np.arange(len(x))
        for v in a['results']:
            c=np.asarray(v['witness'])
            self.assertTrue(np.all(abs(c)<=1.))
            self.assertLess(np.max(abs(.01*R@c)),1e-10)
            y=c.reshape(3,len(x),len(x))
            symmetric=y[:,np.minimum(k[:,None],k[None,:]),np.maximum(k[:,None],k[None,:])]
            dx=np.diff(symmetric,axis=1)/np.diff(x)[None,:,None]
            dy=np.diff(symmetric,axis=2)/np.diff(x)[None,None,:]
            self.assertLessEqual(.01*max(np.max(abs(dx)),np.max(abs(dy))),v['physical_rate_slope']+1e-10)
        self.assertTrue(np.all(np.diff([v['warm_fraction'] for v in a['results']])>0))
