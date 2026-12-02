"""The archived PSD bridge needs the late EOS, not the warm-only extract."""
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

import numpy as np
from archived_collisionless_streaming_reference import Background

T=0.00033147810898904507
LATE=np.array([[0.,3.93094,3.38],[1e-6,3.93094,3.38],
               [T,9.254944841942509,9.5],[.00925767,10.75,10.75],
               [1.05163,60.,60.]])
WARM=np.array([[.00925767,10.75,10.75],[.02,10.75,10.75],
               [.05,12.,12.],[1.05163,60.,60.]])


def fixtures():
    entropy=LATE.copy(); entropy[0,1]=4.
    radiation=LATE.copy(); radiation[0,2]=3.4
    return {"late":LATE,"warm":WARM,"late_entropy_mismatch":entropy,
            "late_radiation_mismatch":radiation}


def observations():
    result={}
    with TemporaryDirectory() as d:
        for name,table in fixtures().items():
            path=Path(d)/"eos.dat"
            np.savetxt(path,table)
            try:
                b=Background(path)
                result[name]={"status":"returned","a":float(b.scale(T)),
                              "gs0":float(b.gs0),"gr0":float(b.gr0)}
            except Exception as exc:
                result[name]={"status":type(exc).__name__,"message":str(exc)}
    if result["warm"]["status"]=="returned":
        result["warm"]["relative_number_factor"]=(result["warm"]["a"]/result["late"]["a"])**3
    return result


class LateEOSAdmission(unittest.TestCase):
    def test_invalid_late_table_rejected(self):
        with TemporaryDirectory() as d:
            for name,table in fixtures().items():
                if name=="late":
                    continue
                with self.subTest(name=name):
                    path=Path(d)/"eos.dat"
                    np.savetxt(path,table)
                    with self.assertRaisesRegex(ValueError,"late EOS"):
                        Background(path)

    def test_valid_late_table(self):
        with TemporaryDirectory() as d:
            path=Path(d)/"eos.dat"
            np.savetxt(path,LATE)
            b=Background(path)
            expected=b.T0/T*(LATE[0,1]/LATE[2,1])**(1/3)
            self.assertAlmostEqual(float(b.scale(T))/expected,1.,places=14)
            self.assertEqual(b.gs0,LATE[0,1])
            self.assertEqual(b.gr0,LATE[0,2])


if __name__=="__main__":
    import sys
    if sys.argv[1:]==["--observations"]:
        print(json.dumps(observations(),allow_nan=False,sort_keys=True))
    else:
        unittest.main()
