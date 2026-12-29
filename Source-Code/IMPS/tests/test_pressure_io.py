"""Small manufactured NetCDF records for the standalone pressure exporter."""
import importlib.util
from pathlib import Path
import tempfile
import unittest

import f90nml
from netCDF4 import Dataset
import numpy as np

from imps.coupling import J_PER_KEV

ROOT = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location("pressure_io", ROOT/"modules/IMPS-IO/pressure.py")
pressure = importlib.util.module_from_spec(spec)
spec.loader.exec_module(pressure)


class PressureExchange(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.base = Path(temp.name).resolve()
        self.eq = self.base/"wout.nc"
        self.tr = self.base/"transport.nc"
        self.case = self.base/"case.toml"
        self.out = self.base/"fresh"/"input.next"
        (self.base/"input.initial").write_text(
            "&INDATA\n LFREEB=F, NFP=5, PHIEDGE=-1.0, CURTOR=123.0\n/\n")
        self.case.write_text("""
[workflow]
pressure_relaxation=0.1
[equilibrium]
backend="vmec_fixed"
template="input.initial"
[transport]
backend="t3d"
[pressure]
grid_points=9
axis="flat_to_first_node"
outer="pchip_to_edge"
edge_pressure_pa=0
""")
        with Dataset(self.eq, "w") as d:
            d.createDimension("s", 4)
            for key in ("ier_flag", "lfreeb__logical__", "lasym__logical__", "fsqr", "fsqz", "fsql"):
                d.createVariable(key, "f8")[...] = 0
            d.createVariable("nfp", "i4")[...] = 5
            d.createVariable("ftolv", "f8")[...] = 1e-8
            d.createVariable("phi", "f8", ("s",))[:] = np.linspace(0, -1, 4)
            for key in ("vp", "presf", "iotaf", "rmnc", "zmns"):
                d.createVariable(key, "f8", ("s",))[:] = 1
        with Dataset(self.tr, "w") as d:
            d.inputs = (ROOT/"examples/t3d_fixed.in").read_text()
            for key, size in (("one", 1), ("pair", 2), ("empty", 0), ("radius", 9), ("face", 8)):
                d.createDimension(key, size)
            ti, grid, geo, sp, norm = [d.createGroup(k) for k in ("time","grid","geo","species","norms")]
            ti.createVariable("t_geometry_file", str, ("one",))[0] = str(self.eq)
            for key, value in (("t_iter_idx", 0), ("t_diagnostics_valid", 1), ("t_step_idx", 3), ("t", 1)):
                ti.createVariable(key, "f8", ("one",))[:] = value
            ti.createVariable("t_G_fac", "f8", ("one","radius"))[:] = 1
            grid.createVariable("flux_label", str)[...] = "torflux"
            grid.createVariable("rho", "f8", ("radius",))[:] = np.linspace(.7/17, .7, 9)
            grid.createVariable("drho", "f8")[...] = 1.4/17
            geo.createVariable("a_minor", "f8")[...] = 1
            norm.createVariable("t_ref", "f8")[...] = 1
            norm.createVariable("P_ref_MWm3", "f8")[...] = 1
            sp.createVariable("T_evolve_species", str, ("one",))[0] = "hydrogen"
            sp.createVariable("n_evolve_species", str, ("empty",))
            names = sp.createVariable("species_types", str, ("pair",))
            tags = sp.createVariable("species_tags", str, ("pair",))
            for j, tag in enumerate(("i", "e")):
                names[j] = ("hydrogen", "electron")[j]
                tags[j] = tag
                sp.createVariable("n_"+tag, "f8", ("one","radius"))[:] = .3
                sp.createVariable("T_"+tag, "f8", ("one","radius"))[:] = 2+j
            sp.createVariable("Q_MW_i", "f8", ("one","face"))[:] = 0
            sp.createVariable("Sp_tot_i", "f8", ("one","radius"))[:] = 0
            sp.createVariable("Sp_tot_int_MW_i", "f8", ("one",))[:] = 0

    def export(self):
        return pressure.prepare_pressure(self.tr, self.eq, self.case, self.out)

    def test_unrelaxed_pressure_preserve_current_and_never_overwrite(self):
        nml = f90nml.read(self.export())["indata"]
        self.assertEqual(nml["curtor"], 123.)
        self.assertEqual(nml["am_aux_f"][8], 0.)
        self.assertAlmostEqual(nml["am_aux_f"][0], 3e19 * (2+3) * J_PER_KEV)
        with self.assertRaises(FileExistsError):
            self.export()

    def test_reject_different_geometry(self):
        with Dataset(self.tr, "a") as d:
            d["time/t_geometry_file"][0] = "other.nc"
        with self.assertRaisesRegex(ValueError, "frozen VMEC"):
            self.export()
        self.assertFalse(self.out.exists())

    def test_reject_local_imbalance_even_when_globally_balanced(self):
        with Dataset(self.tr, "a") as d:
            d["species/Q_MW_i"][0, 2] = .001
        with self.assertRaisesRegex(ValueError, "steady state"):
            self.export()
        self.assertFalse(self.out.exists())
