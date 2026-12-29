"""Dimensional and channel checks for the built-in and prescribed flux paths."""
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace
import unittest
from unittest.mock import patch

import numpy as np

from t3d.FluxModels import FluxModelDict
from t3d.Geometry import Geometry
from t3d.Import import Import
from t3d.Profiles import FluxProfile, GridProfile
from t3d.TrinityIO import Input
from t3d.flux_models.ChangHintonNeoclassical import ChangHintonNeo_FluxModel
from t3d.flux_models.PowerBalance import PowerBalance_FluxModel
from t3d.flux_models.RR import RechesterRosenbluth
from t3d.inverse import _covers
from t3d.trinity_lib import TrinNormalizations, TrinityEngine
from tests.unit.test_discrete_jacobian import fixture


TESTS = Path(__file__).resolve().parents[1]


class TestFluxAudit(unittest.TestCase):
    def miller(self):
        sp, _, _, _ = fixture(ions=["deuterium", "tritium"])
        sp.grid.flux_label = "rminor"
        inputs = Input(TESTS/"unit/test-geometry-miller.in").input_dict
        inputs["import"]["file"] = str(TESTS/"data/pr08_jet_42982_2d.dat")
        geo = Geometry(inputs, sp.grid, imported=Import(inputs, sp.grid))
        self.set_reference(sp, geo, "deuterium")
        return sp, geo

    @staticmethod
    def set_reference(sp, geo, key, sqrt2=False):
        sp.ref_species = sp[key]
        sp.norms = TrinNormalizations(geo.Btor, sp.ref_species.mass, geo.a_minor, sqrt2)
        for s in sp.get_species_list():
            s.norms = sp.norms

    @staticmethod
    def chang(sp, geo, inverse=True):
        sp.clear_fluxes()
        model = ChangHintonNeo_FluxModel({}, sp.grid, SimpleNamespace(inverse_mode=inverse))
        model.compute_fluxes(sp, geo, sp.norms)
        ion = sp[sp.first_ion_type]
        return (1.5 * ion.Fp_plus(sp.ref_species, geo).profile
                * sp.norms.P_ref_MWm3 * sp.norms.a_meters**3)

    def test_chang_signed_q_and_primary_ion_only(self):
        sp, geo = self.miller()
        geo.qsf = FluxProfile(np.abs(geo.qsf.profile), sp.grid)
        with patch.object(sp, "get_grads_on_flux_grid", wraps=sp.get_grads_on_flux_grid) as probe:
            positive = self.chang(sp, geo)
            self.assertEqual(probe.call_count, 1)
        self.assertTrue(np.all(positive > 0))
        geo.qsf = -geo.qsf
        negative = self.chang(sp, geo, inverse=False)
        np.testing.assert_allclose(negative, positive, rtol=1e-13)
        for item in sp.get_species_list():
            np.testing.assert_array_equal(item.pflux.profile, 0.)
            if item.type != sp.first_ion_type:
                np.testing.assert_array_equal(item.qflux.profile, 0.)
        self.assertTrue(np.all(sp["deuterium"].dqflux_dkT["deuterium"].profile > 0.))

    def test_chang_evaluates_local_radius_not_lcfs(self):
        sp, geo = self.miller()
        initial = self.chang(sp, geo)
        geo.AspectRatio *= 1.08
        np.testing.assert_allclose(self.chang(sp, geo), initial, rtol=1e-13)
        geo.rmaj[3] *= 1.08
        change = self.chang(sp, geo) - initial
        self.assertNotEqual(change[3], 0.)
        np.testing.assert_array_equal(np.delete(change, 3), 0.)

    def test_chang_dimensional_power_independent_of_reference(self):
        sp, geo = self.miller()
        expected = self.chang(sp, geo)
        for reference in ("deuterium", "tritium", "electron"):
            for sqrt2 in (False, True):
                with self.subTest(reference=reference, sqrt2=sqrt2):
                    self.set_reference(sp, geo, reference, sqrt2)
                    np.testing.assert_allclose(self.chang(sp, geo), expected, rtol=3e-13)

    def test_chang_poloidal_gyroradius_at_fixed_collision_frequency(self):
        sp, geo = self.miller()
        ion = sp[sp.first_ion_type]
        # Isolate the squared poloidal orbit width from the Z dependence
        # of nu_ii and from any quasineutral gradient reconstruction.
        rate = ion.collision_frequency(ion)
        gradients = sp.get_grads_on_flux_grid()
        with patch.object(ion, "collision_frequency", return_value=rate), \
                patch.object(sp, "get_grads_on_flux_grid", return_value=gradients):
            unit_charge = self.chang(sp, geo)
            ion.Z = 2.
            np.testing.assert_allclose(self.chang(sp, geo), unit_charge / 4, rtol=1e-13)

    def test_chang_invalid_geometry_fails_before_accumulation(self):
        sp, geo = self.miller()
        for name, value in (("qsf", 0.), ("qsf", np.nan), ("rmaj", sp.grid.midpoints[1]),
                            ("rmajor_prime", np.inf)):
            with self.subTest(name=name, value=value):
                field = getattr(geo, name)
                previous = field[1]
                field[1] = value
                with self.assertRaisesRegex(ValueError, "Chang-Hinton"):
                    self.chang(sp, geo)
                np.testing.assert_array_equal(sp["deuterium"].qflux.profile, 0.)
                field[1] = previous

    def test_rr_signed_cubic_only_electron_no_inverse_probes(self):
        sp, geo = self.miller()
        model = RechesterRosenbluth({}, sp.grid, SimpleNamespace(inverse_mode=True))
        base = sp.get_grads_on_flux_grid()
        first = base[1][sp.sidx_electron].copy()
        sp.clear_fluxes()
        model.compute_fluxes(sp, geo, sp.norms)
        q0 = sp.electron.qflux.profile.copy()
        self.assertTrue(np.all(q0 < 0.))
        sp.clear_fluxes()
        base[1][sp.sidx_electron] = -2*first
        with patch.object(sp, "get_grads_on_flux_grid", return_value=base) as probe:
            model.compute_fluxes(sp, geo, sp.norms)
            probe.assert_called_once_with()
        np.testing.assert_allclose(sp.electron.qflux.profile, -8*q0, rtol=1e-13)
        for item in sp.get_species_list():
            np.testing.assert_array_equal(item.pflux.profile, 0.)
            if item is not sp.electron:
                np.testing.assert_array_equal(item.qflux.profile, 0.)

    def test_rr_invalid_coefficients_and_disabled_path(self):
        sp, geo = self.miller()
        for alpha in (True, False, [1.0], "1.0", -1.0, np.nan, np.inf):
            with self.subTest(alpha=alpha), self.assertRaisesRegex(ValueError, "alpha_rr"):
                RechesterRosenbluth({"alpha_rr": alpha}, sp.grid, None)
        sp.clear_fluxes()
        model = RechesterRosenbluth({"alpha_rr": 0.}, sp.grid, None)
        with patch.object(sp, "get_profiles_on_flux_grid", side_effect=AssertionError):
            model.compute_fluxes(sp, geo, sp.norms)
        np.testing.assert_array_equal(sp.electron.qflux_labeled["RR"].profile, 0.)
        self.assertFalse(_covers(model, sp, "power", "electron"))

    def test_rr_rejects_nonfinite_flux_before_accumulation(self):
        sp, geo = self.miller()
        model = RechesterRosenbluth({}, sp.grid, SimpleNamespace(inverse_mode=True))
        gradients = sp.get_grads_on_flux_grid()
        gradients[1][sp.sidx_electron, 2] = 1.e200
        sp.clear_fluxes()
        with patch.object(sp, "get_grads_on_flux_grid", return_value=gradients), \
                np.errstate(over="ignore"), self.assertRaises(FloatingPointError):
            model.compute_fluxes(sp, geo, sp.norms)
        np.testing.assert_array_equal(sp.electron.qflux.profile, 0.)

    def test_power_balance_miller_signed_sources_no_fixed_edge_contribution(self):
        sp, geo = self.miller()
        sp.clear_fluxes()
        g, norms = sp.grid, sp.norms
        for i, item in enumerate(sp.get_species_list()):
            channel = (i+1) * np.cos(8*g.rho)
            channel[-1] = 1.e15
            item.Sn = GridProfile(channel/norms.Sn_ref_SI20, g)
            item.Sp = GridProfile(-2*channel/norms.P_ref_MWm3, g)
        model = PowerBalance_FluxModel({}, g, None)
        model.compute_fluxes(sp, geo, norms)
        volume = g.drho * geo.a_minor**3 * geo.area_grid.profile[:-1] / geo.grho_grid.profile[:-1]
        for i, item in enumerate(sp.get_species_list()):
            cumulative = np.cumsum((i+1) * np.cos(8*g.rho[:-1]) * volume)
            particles = item.Fn_plus(sp.ref_species, geo).profile * norms.Sn_ref_SI20 * geo.a_minor**3
            power = 1.5 * item.Fp_plus(sp.ref_species, geo).profile * norms.P_ref_MWm3 * geo.a_minor**3
            np.testing.assert_allclose(power, -2*cumulative, atol=1e-12)
            np.testing.assert_allclose(particles, cumulative if item.evolve_density else 0., atol=1e-12)

    def test_legacy_label_cannot_be_only_spaces(self):
        sp, _, _, _ = fixture()
        with self.assertRaisesRegex(ValueError, "label"):
            FluxModelDict({"model": [{"model": "RR", "label": "  "}]}, sp.grid, None)

    def test_inverse_file_skip_excluded_forward_heat_channel(self):
        doc = Input(TESTS/"regression/modular-file-balance.in")
        data = doc.input_dict
        # H temperature remains a forward variable, but this snapshot has no
        # H flux column. Its gradient can still affect a coupled ion closure.
        data["framework"]["inverse"] = dict(enabled=True, power_species=[],
                                              particle_species=["electron"])
        data["source"]["file"]["file"] = str(TESTS/"regression/modular-heating.dat")
        rates = np.array([.2, -.35, .55, .48])
        with TemporaryDirectory() as tmp:
            path = Path(tmp)/"particle.in"
            table = Path(tmp)/"rates.dat"
            np.savetxt(table, np.column_stack((np.arange(1, 5)*.2, rates)))
            flux = data["flux"]["file"]
            flux.update(file=str(table), columns=["rho", "Gam_e"])
            flux["species"]["electron"] = dict(particle=dict(keys=["Gam_e"]))
            doc.write(path, overwrite=True)
            engine = TrinityEngine(str(path))
            self.assertIn("hydrogen", engine.species.T_evolve_keys)
            result = engine.evolve_profiles()
            self.assertEqual(list(result["channels"]), [("particle", "electron")])
            channel = result["channels"]["particle", "electron"]
            np.testing.assert_allclose(channel["throughput_out"], rates)
            np.testing.assert_allclose(channel["shell_required_external"], np.diff(np.r_[0., rates]))
