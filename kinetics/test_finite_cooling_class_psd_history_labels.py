"""Validate finite-cooling history filenames and manifest identity in both modes."""
import json
import math
from pathlib import Path
import tempfile
import unittest

import export_finite_cooling_class_psd_reference as export


def case(tmax,tr,scalar=1e-9):
    # Synthetic distributions, not evidence of a physical production history.
    return dict(Tmax_GeV=tmax,T_R_GeV=tr,
                species=[dict(Omega_h2=scalar),dict(Omega_h2=.12)],
                count_fraction_per_epoch_species_bin=[[[.2,.3],[.1,.4]],[[.2,.3],[.2,.3]]],
                p_over_T_squared_fractional_number_moment_per_epoch_species_bin=[
                    [[.2,.3*1.2**2],[.1*1.1**2,.4*1.3**2]],
                    [[.2,.3*1.2**2],[.2*1.1**2,.3*1.3**2]]])


class HistoryLabels(unittest.TestCase):
    def setUp(self):
        tmp=tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root=Path(tmp.name)
        self.eos=self.root/"eos.dat"
        self.eos.write_text("0 3.93 3.38\n1e-5 3.93 3.38\n1e-4 4.8 4.3\n1e-3 10.5 10.5\n")
        self.out=self.root/"out"
        self.raw=dict(eos_sha256=export.checksum(self.eos),anchor_temperature_GeV=export.TF,
                      species_order=["86 eV scalar","stable fermion"],cases=[])

    def run_export(self,cases):
        self.raw["cases"]=cases
        source=self.root/"distribution.json"
        source.write_text(json.dumps(self.raw))
        return export.write(self.eos,source,self.out,5200)

    def check_valid(self,cases,labels):
        result=self.run_export(cases)
        rows=result["components"]
        self.assertEqual([r["case"] for r in rows],[v for v in labels for _ in range(4)])
        files=[r["file"] for r in rows]
        self.assertEqual(len(set(files)),4*len(labels))
        self.assertEqual(set(files),{p.name for p in self.out.glob("*.dat")})
        for r in rows:
            self.assertEqual(export.checksum(self.out/r["file"]),r["sha256"])

    def check_rejected(self,cases,pattern):
        self.out.mkdir(exist_ok=True)
        sentinel=self.out/"instant-scalar-sigma0.10.dat"
        sentinel.write_bytes(b"existing output must not change\n")
        before={p.name:p.read_bytes() for p in self.out.iterdir()}
        with self.assertRaisesRegex(ValueError,pattern):
            self.run_export(cases)
        self.assertEqual({p.name:p.read_bytes() for p in self.out.iterdir()},before)

    def test_valid_archived_temperatures(self):
        tr1=.009019069895524137
        tr5=.006236182402767521
        self.check_valid([case(tr1,tr1),case(.031180912013837606,tr5)],["instant","ratio5"])

    def test_valid_single_instant(self):
        self.check_valid([case(.01,.01)],["instant"])

    def test_valid_single_ratio5(self):
        self.check_valid([case(.05,.01)],["ratio5"])

    def test_valid_reversed(self):
        self.check_valid([case(.05,.01),case(.01,.01)],["ratio5","instant"])

    def test_unsupported_ratio(self):
        self.check_rejected([case(.01,.01),case(.05,.01),case(.03,.01,2e-9)],"unsupported finite-cooling history")

    def test_duplicate_instant(self):
        self.check_rejected([case(.01,.01),case(.02,.02,2e-9)],"duplicate finite-cooling history label: instant")

    def test_duplicate_ratio5(self):
        self.check_rejected([case(.05,.01),case(.10,.02,2e-9)],"duplicate finite-cooling history label: ratio5")

    def test_other_invalid_ratios(self):
        for tmax,tr in [(.005,.01),(.02,.01),(math.nextafter(.05,math.inf),.01)]:
            with self.subTest(tmax=tmax,tr=tr):
                self.check_rejected([case(.01,.01),case(tmax,tr)],"unsupported finite-cooling history")

    def test_invalid_temperature_metadata(self):
        for tmax,tr in [(0.,0.),(-.01,-.01),(math.nan,.01),(math.inf,.01),(.05,0.),(".05",.01),(True,True),(10**400,1)]:
            with self.subTest(tmax=tmax,tr=tr):
                self.check_rejected([case(.01,.01),case(tmax,tr)],"positive finite numbers")
        bad=case(.05,.01)
        del bad["T_R_GeV"]
        self.check_rejected([case(.01,.01),bad],"positive finite numbers")

    def test_empty_cases(self):
        self.check_rejected([],"nonempty list")

    def test_bad_cases_type(self):
        self.check_rejected({},"nonempty list")


if __name__=="__main__":
    unittest.main()
