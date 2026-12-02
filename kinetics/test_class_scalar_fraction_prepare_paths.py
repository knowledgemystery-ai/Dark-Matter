"""Regression for field-scoped scalar-fraction config generation, without CLASS."""
import json
import tempfile
import unittest
from pathlib import Path

import numpy as np
import class_archived_scalar_fraction_counterfactual_reference as fraction


def fixture(fine):
    q=np.geomspace(1e-5,100.,10001)
    f=np.exp(-q)
    np.savetxt(fine/"scalar.dat",np.c_[q,f],fmt="%.16e")
    count=float(4*np.pi*np.trapezoid(q*q*f,q))
    (fine/"manifest.json").write_text(json.dumps({"components":[
        {"file":"stable.dat","mass_eV":20e6,
         "rest_number_per_today_Tgamma_cube":count*(.118/3e-10)*(86./20e6),
         "omega_h2_from_retained_rest_count":.118},
        {"file":"scalar.dat","mass_eV":86.,
         "rest_number_per_today_Tgamma_cube":count,
         "omega_h2_from_retained_rest_count":3e-10}]}))


class FractionPreparePathsTest(unittest.TestCase):
    def test_actual_generator_paths(self):
        scenarios=(
            ("plain","out","fine"),
            ("tracer_prefix","scalar_tracer_smooth128_wide_sync_output","fine"),
            ("short_prefix","scalar_fraction_050_smooth_output","fine"),
            ("both_prefixes","scalar_tracer_smooth128_wide_sync_scalar_fraction_all_smooth_out","fine"),
            ("literal_backslash","out",r"fine\temp"),
            ("numeric_key_in_path","ncdm_N_momentum_bins = 128_out","fine"),
            ("cold_key_in_path","omega_cdm = out","fine"),
        )
        with tempfile.TemporaryDirectory() as directory:
            for label,od,fd in scenarios:
                with self.subTest(label=label):
                    if label=="literal_backslash" and Path(fd).name!=fd:
                        continue  # this is a literal filename character on POSIX
                    root=Path(directory)/label
                    out,fine=root/od,root/fd
                    out.mkdir(parents=True); fine.mkdir(); fixture(fine)
                    inputs={p.name:p.read_bytes() for p in fine.iterdir()}
                    receipt=fraction.prepare(out,fine)
                    paths=[Path(p) for p in receipt["generated_inputs"]]
                    self.assertEqual(len(paths),10)
                    self.assertEqual(len(set(paths)),10)
                    self.assertEqual(len(list(out.iterdir())),18)
                    for p in paths:
                        with self.subTest(case=p.stem):
                            case=p.stem
                            fields=dict(line.split(" = ",1) for line in p.read_text().splitlines())
                            self.assertEqual(fields["root"],f"{out}/{case}_")
                            om=receipt["dark_density_omega_h2"]
                            code=case.split("_")[2]
                            if code=="000":
                                self.assertEqual(fields["omega_cdm"],f"{om:.17g}")
                                self.assertNotIn("N_ncdm",fields)
                                self.assertEqual(fields["k_min_tau0"],"100")
                                continue
                            raw="_raw" in case
                            psd=fine/"scalar.dat" if raw else out/"scalar-balanced.dat"
                            self.assertEqual(fields["ncdm_psd_filenames"],str(psd))
                            self.assertTrue(Path(fields["ncdm_psd_filenames"]).is_file())
                            c=max(om*(1-fraction.FRACTIONS[code]),1e-8)
                            expected={
                                "omega_cdm":f"{c:.17g}","omega_ncdm":f"{om-c:.17g}",
                                "ncdm_N_momentum_bins":"160" if raw else "128",
                                "ncdm_maximum_q":"63.8376753507014" if raw else "96",
                                "l_max_ncdm":"14" if raw else "10",
                                "ncdm_fluid_trigger_tau_over_tau_k":"20" if raw else "12",
                                "P_k_max_h/Mpc":"1" if case.endswith("_short") else "12",
                                "k_per_decade_for_pk":"25" if case.endswith("_short") else "14",
                            }
                            for key,value in expected.items():
                                self.assertEqual(fields[key],value,key)
                    self.assertEqual({p.name:p.read_bytes() for p in fine.iterdir()},inputs)

    def test_field_admission(self):
        replace=fraction._replace_config_field
        original="root = /a/omega_cdm = path\nomega_cdm = 0.1\n"
        self.assertEqual(replace(original,"omega_cdm","0.2","0.1"),
                         "root = /a/omega_cdm = path\nomega_cdm = 0.2\n")
        for bad in ("root = /a/omega_cdm = path\n",
                    original+"omega_cdm = 0.3\n",
                    original+"omega_cdm = 0.1\n",
                    original.replace("omega_cdm = 0.1","omega_cdm = 0.4")):
            with self.subTest(bad=bad),self.assertRaises(ValueError):
                replace(bad,"omega_cdm","0.2","0.1")


if __name__=="__main__":
    unittest.main()
