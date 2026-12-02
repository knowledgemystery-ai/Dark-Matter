"""Guard tracer/fraction publication against static path conflicts, without CLASS."""
import os
import tempfile
import unittest
from pathlib import Path

import archived_class_scalar_tracer_reference as tracer
import class_archived_scalar_fraction_counterfactual_reference as fraction
from test_class_scalar_fraction_prepare_paths import fixture

TRACER=("scalar-balanced.dat","scalar_tracer_smooth128_sync.ini",
        "scalar_tracer_smooth256_sync.ini","scalar_tracer_raw384_sync.ini",
        "scalar_tracer_raw160_q638_sync.ini","scalar_tracer_raw160_q638_wide_sync.ini",
        "scalar_tracer_smooth128_wide_sync.ini","scalar_tracer_smooth128_wide_delayed_sync.ini")
FRACTION=("scalar_fraction_000_smooth.ini","scalar_fraction_0002_smooth.ini",
          "scalar_fraction_001_smooth.ini","scalar_fraction_001_raw.ini",
          "scalar_fraction_010_smooth.ini","scalar_fraction_010_raw.ini",
          "scalar_fraction_050_smooth.ini","scalar_fraction_all_smooth.ini",
          "scalar_fraction_050_raw_short.ini","scalar_fraction_all_raw_short.ini")


def snapshot(root):
    result={}
    for p in root.iterdir():
        if p.is_symlink():
            result[p.name]=("symlink",os.readlink(p))
        elif p.is_file():
            result[p.name]=("file",p.read_bytes(),p.stat().st_ino)
        elif p.is_dir():
            result[p.name]=("directory",)
        else:
            result[p.name]=("nonregular",p.lstat().st_mode)
    return result


def setup(root,names):
    fine,out=root/"fine",root/"out"
    fine.mkdir(); out.mkdir(); fixture(fine)
    (fine/"stable.dat").write_bytes(b"separate stable export")
    for name in names:
        (out/name).write_bytes(("prior:"+name).encode())
    (out/"unrelated.txt").write_bytes(b"keep")
    return fine,out


class PublicationPathsTest(unittest.TestCase):
    def refuse(self,mode,names,target,kind,source=None):
        with tempfile.TemporaryDirectory() as tmp:
            fine,out=setup(Path(tmp),names)
            path=out/target
            path.unlink()
            if kind=="directory": path.mkdir()
            elif kind=="fifo": os.mkfifo(path)
            elif kind=="symlink": path.symlink_to(fine/source)
            elif kind=="hardlink": os.link(fine/source,path)
            elif kind=="crosslink": os.link(out/source,path)
            before,inputs=snapshot(out),snapshot(fine)
            with self.assertRaises(ValueError):
                if mode=="tracer": tracer.generate(fine,out)
                else: fraction.prepare(out,fine)
            self.assertEqual(snapshot(out),before)
            self.assertEqual(snapshot(fine),inputs)

    def test_every_destination_directory(self):
        for mode,names in (("tracer",TRACER),("fraction",TRACER+FRACTION)):
            for target in names:
                with self.subTest(mode=mode,target=target):
                    self.refuse(mode,names,target,"directory")

    def test_aliases_and_nonregular_targets(self):
        for mode,names in (("tracer",TRACER),("fraction",TRACER+FRACTION)):
            for source in ("scalar.dat","stable.dat","manifest.json"):
                for kind in ("symlink","hardlink"):
                    with self.subTest(mode=mode,source=source,kind=kind):
                        self.refuse(mode,names,names[-1],kind,source)
            with self.subTest(mode=mode,kind="dangling"):
                self.refuse(mode,names,names[-1],"symlink","missing.dat")
            with self.subTest(mode=mode,kind="crosslink"):
                self.refuse(mode,names,names[-1],"crosslink",names[0])
            if hasattr(os,"mkfifo"):
                with self.subTest(mode=mode,kind="fifo"):
                    self.refuse(mode,names,names[-1],"fifo")

    def test_valid_existing_outputs(self):
        for mode,names in (("tracer",TRACER),("fraction",TRACER+FRACTION)):
            with self.subTest(mode=mode),tempfile.TemporaryDirectory() as tmp:
                fine,out=setup(Path(tmp),names)
                inputs=snapshot(fine)
                result=tracer.generate(fine,out) if mode=="tracer" else fraction.prepare(out,fine)
                self.assertEqual(set(p.name for p in out.iterdir()),set(names)|{"unrelated.txt"})
                self.assertEqual((out/"unrelated.txt").read_bytes(),b"keep")
                self.assertEqual(snapshot(fine),inputs)
                self.assertTrue((out/"scalar-balanced.dat").read_bytes().startswith(b"9."))
                json_result=result["dark_density_omega_h2"]
                self.assertAlmostEqual(json_result,.11800001)


if __name__=="__main__":
    unittest.main()
