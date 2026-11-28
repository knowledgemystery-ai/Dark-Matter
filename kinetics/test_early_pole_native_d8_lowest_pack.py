import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

import early_pole_native_d8_lowest_pack as m
from early_pole_native_d8_planned_upper_real import wire


class ExactLowestCustody(unittest.TestCase):
    def test_complete_only(self):
        self.assertEqual([len(m.names(k)) for k in (1,2)],[144,288])
        with patch.object(m,'PANELS',(0,1)),TemporaryDirectory() as p:
            d=Path(p); s=d/'src';s.mkdir()
            for j in m.PANELS:
                for i in range(4):
                    c=dict(panel=j,node=i,mesh=[4,6,10,18],exact_scope='D8-lowest-weighted-only',
                           plan_sha256=m.PLAN,canary_sha256=m.CANARY,preceding_contiguous_scope_sha256=m.JOIN)
                    r=dict(contract=c,angle=[3,1,2])
                    (s/f'upper-{j:03d}-{i:02d}.json').write_bytes(wire(dict(record=r,sha256=m.h(wire(r))))+b'\n')
            a=m.pack(s,d/'mesh.gz',1)
            b=m.unpack(d/'mesh.gz',d/'mesh',1)
            self.assertEqual(a,b)
            self.assertEqual([p.read_bytes() for p in sorted(s.iterdir())],
                             [p.read_bytes() for p in sorted((d/'mesh').iterdir())])
            (s/'upper-000-00.json').unlink()
            with self.assertRaisesRegex(ArithmeticError,'missing'):
                m.pack(s,d/'invalid.gz',1)

    def test_frozen_lower_plan_matches_exact_join_boundary(self):
        p=Path(__file__).parent/'results'/'early-pole-native-d8-lowest-geometry-plan-2026-11-28.json'
        a=json.loads(p.read_bytes())
        self.assertEqual(m.h(p.read_bytes()),m.PLAN)
        self.assertEqual(a['q'],[1e-6,3e-6])
        self.assertEqual(a['panel_ids'],list(m.PANELS))
        self.assertEqual(a['coarse_canary_original_id'],18)


if __name__=='__main__':
    unittest.main()
