"""Small public helpers that are independent of the transport loop."""
import unittest

import numpy as np

from t3d.Geometry import Geometry
from t3d.Grid import Grid
from t3d.Profiles import GridProfile
from t3d.Species import SpeciesDict
from t3d.trinity_lib import TrinNormalizations


class TestSpeciesHelpers(unittest.TestCase):
    def setUp(self):
        self.grid = Grid({"grid": {"N_radial": 5}})
        self.inputs = dict(species=[dict(type="deuterium"), dict(type="tritium"),
                                    dict(type="electron", qneut_species=True)])
        self.sp = SpeciesDict(self.inputs, self.grid)

    def initialize(self, sp):
        geo = Geometry({"geometry": {"AspectRatio": 4.}}, sp.grid)
        sp.init_profiles_and_sources(geo, TrinNormalizations(m_ref=sp.ref_species.mass))

    def test_remove_copy_counts_and_charge_constraint_survive_initialization(self):
        subset = self.sp.remove("tritium")
        self.assertEqual(self.sp.N_species, 3)
        self.assertIn("tritium", self.sp.electron.dSp_dT)
        self.assertEqual(self.sp.sidx_electron, 2)
        self.assertIsNot(subset.electron, self.sp.electron)
        self.assertEqual((subset.N_species, subset.sidx_electron), (2, 1))
        self.assertEqual((subset.N_dens_profiles, subset.N_temp_profiles,
                          subset.N_profiles, subset.evolve_count), (1, 2, 3, 3))
        self.assertFalse(subset.other_ions_dict)
        self.assertIs(subset.qneut_species, subset.electron)
        for item in subset.get_species_list():
            for field in ("dSn_dn", "dSp_dT", "dqflux_dkn", "dheat_dkT"):
                self.assertEqual(set(getattr(item, field)), set(subset.species_dict))
        self.initialize(subset)
        np.testing.assert_array_equal(subset.electron.n().profile, subset["deuterium"].n().profile)
        subset.get_profs_from_vec(subset.get_vec_from_profs())

    def test_remove_in_place_updates_link_lists_roles_and_first_ion(self):
        self.inputs["species"][0].update(adiabatic=True, impurity=True,
                                         density=dict(equal_to="tritium"),
                                         temperature=dict(equal_to="tritium"))
        self.inputs["species"][1].update(bulk=True)
        sp = SpeciesDict(self.inputs, self.grid)
        self.assertIs(sp.remove("deuterium", in_place=True), sp)
        self.assertEqual(sp.first_ion_type, "tritium")
        self.assertEqual(sp.sidx_electron, 1)
        self.assertFalse(sp.has_adiabatic_species)
        self.assertFalse(hasattr(sp, "adiabatic_species"))
        self.assertIsNone(sp.impurity)
        self.assertEqual((sp.n_equalto_keys, sp.T_equalto_keys), ([], []))

    def test_unsafe_removal_is_atomic(self):
        self.inputs["species"][0]["temperature"] = dict(init_to="tritium")
        linked = SpeciesDict(self.inputs, self.grid)
        self.initialize(self.sp)
        for sp, key in ((linked, "tritium"), (linked, "deuterium"), (linked, "electron"),
                        (self.sp, "tritium")):
            with self.subTest(key=key):
                before = list(sp.get_species_list())
                with self.assertRaises(ValueError):
                    sp.remove(key, in_place=True)
                self.assertEqual(list(sp.get_species_list()), before)
                self.assertEqual(sp.sidx_electron, 2)
                self.assertEqual(sp.N_profiles, 5)

    def test_removing_charge_link_cannot_silently_break_neutrality(self):
        for item in self.inputs["species"][:2]:
            item["density"] = dict(equal_to=".5*electron")
        del self.inputs["species"][-1]["qneut_species"]
        sp = SpeciesDict(self.inputs, self.grid)
        self.assertIsNone(sp.qneut_species)
        with self.assertRaisesRegex(ValueError, "quasineutral"):
            sp.remove("tritium", in_place=True)
        self.assertEqual(sp.N_species, 3)

    def test_drop_order_normalization_and_unknown_species(self):
        self.assertEqual(self.sp.get_types_ion_electron(), ["ion", "ion", "electron"])
        np.testing.assert_allclose(self.sp.get_masses(drop="electron"), [2., 3.])
        np.testing.assert_allclose(self.sp.get_masses(True, drop="deuterium"),
                                   [1.5, self.sp.electron.mass/2.])
        np.testing.assert_allclose(self.sp.get_charges(True, drop="tritium"), [1., -1.])
        for get in (self.sp.get_masses, self.sp.get_charges):
            with self.assertRaisesRegex(ValueError, "drop"):
                get(drop="missing")

    def test_total_thermal_pressure_pa_and_profile_copy(self):
        self.initialize(self.sp)
        ion = self.sp["tritium"]
        p = GridProfile(np.arange(1., 6.), self.grid)
        ion.set_p(p)
        p[0] = 100.
        self.assertEqual(ion.p()[0], 1.)
        total = sum(s.n().profile*s.T().profile for s in self.sp.get_species_list())
        np.testing.assert_allclose(self.sp.get_pressure_SI(), total*1.602176634e4)
        ion.set_p(3.)
        self.assertIsInstance(ion.p(), GridProfile)
        np.testing.assert_array_equal(ion.p().profile, 3.)
        other = Grid({"grid": {"N_radial": 5, "rho_edge": .5}})
        for invalid in (np.nan, -1., [1., 1.], GridProfile(2., other)):
            with self.assertRaises(ValueError):
                ion.set_p(invalid)
            np.testing.assert_array_equal(ion.p().profile, 3.)
        ion.p_prof = GridProfile(2., other)
        with self.assertRaises(ValueError):
            self.sp.get_pressure_SI()

    def test_source_partials_validate_every_row_before_accumulating(self):
        arr = 1. + np.arange(15).reshape(3, 5)
        for method, name in ((self.sp.add_dS_dn, "dn"), (self.sp.add_dS_dT, "dT")):
            for invalid in (arr[:2], arr[:, :-1], np.r_[arr, arr[:1]], arr*np.nan):
                with self.assertRaises(ValueError):
                    method("deuterium", arr, invalid)
                for item in self.sp.get_species_list():
                    np.testing.assert_array_equal(getattr(item, "dSn_"+name)["deuterium"].profile, 0.)
            for _ in range(2):
                method("deuterium", arr, -2*arr)
            for i, item in enumerate(self.sp.get_species_list()):
                np.testing.assert_array_equal(getattr(item, "dSn_"+name)["deuterium"].profile, 2*arr[i])
                np.testing.assert_array_equal(getattr(item, "dSp_"+name)["deuterium"].profile, -4*arr[i])
