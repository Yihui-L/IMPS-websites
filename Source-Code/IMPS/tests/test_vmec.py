"""Isolated VMEC coupling contract tests; does not need a native solver."""
import tempfile
import unittest
from pathlib import Path
import f90nml
import numpy as np
from imps import vmec


class VmecInputs(unittest.TestCase):
    def test_fixed_boundary_only(self):
        for flag, expected in (("T", False), ("F", True)):
            with self.subTest(flag=flag), tempfile.TemporaryDirectory() as tmp:
                path = Path(tmp) / "input.test"
                path.write_text(f"&INDATA\n LFREEB={flag}\n/\n")
                if expected:
                    self.assertIn("indata", f90nml.reads(vmec._input({"template": path})[0]))
                else:
                    with self.assertRaisesRegex(ValueError, "fixed boundary"):
                        vmec._input({"template": path})

    def test_asymmetric_boundary_rejected_early(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "input.asymmetric"
            path.write_text("&INDATA\n LFREEB=F, LASYM=T\n/\n")
            with self.assertRaisesRegex(ValueError, "stellarator symmetry"):
                vmec._input({"template": path})

    def test_pressure_replaces_table_not_current_or_boundary(self):
        source = (Path(__file__).resolve().parents[1] / "examples/input.w7x_imps").read_text()
        s = np.linspace(0,1,15)
        p = 20000*(1-s)**1.5
        old = f90nml.reads(source)["indata"]
        new = f90nml.reads(vmec._profile_override(source, s,p))["indata"]
        for key in ("rbc", "zbs", "raxis_cc", "zaxis_cs", "phiedge", "ncurr", "curtor", "ac", "lfreeb"):
            self.assertEqual(old[key], new[key], key)
        self.assertEqual(new["pmass_type"], "line_segment")
        np.testing.assert_array_equal(new["am_aux_s"][:len(s)], s)
        np.testing.assert_array_equal(new["am_aux_f"][:len(s)], p)
        self.assertTrue(np.all(np.asarray(new["am_aux_s"][len(s):]) == -1))

    def test_partial_domain_and_bad_profile_rejected(self):
        for radial, pressure in (([0,.2,.4,.7], [10,6,3,2]),
                                  ([0,.1,.1,1], [10,6,3,2]),
                                  ([0,.1,.4,1], [10,-1,3,0]),
                                  ([0,.1,.4,1], [10,6,float("nan"),0])):
            with self.assertRaises(ValueError):
                vmec._profile_override("&INDATA\n/\n", radial, pressure)
