"""Forward transport must conserve interspecies exchanges at each radius."""
import unittest

import numpy as np

from t3d.Profiles import FluxProfile, GridProfile
from tests.unit.test_discrete_jacobian import fixture


class TestForwardSpecies(unittest.TestCase):
    def test_nearly_equal_temperatures_exchange_opposite_power(self):
        sp, geo, physics, _ = fixture(evolve_density=False, collisions=True)
        ion, electron = sp['deuterium'], sp.electron
        ion.set_T(GridProfile(3., sp.grid))
        electron.set_T(GridProfile(np.nextafter(3., np.inf), sp.grid))
        physics.compute_sources(sp, geo, sp.norms)
        expected = 1.5*ion.n().profile*ion.nu_equil(electron).profile*np.spacing(3.)
        self.assertTrue(np.all(expected > 0.))
        np.testing.assert_allclose(ion.Sp.profile, expected, rtol=1.e-15, atol=0.)
        np.testing.assert_array_equal(ion.Sp.profile, -electron.Sp.profile)
        np.testing.assert_allclose(1.5*ion.coll_eq(sp).profile, expected, rtol=1.e-15, atol=0.)

    def test_mixed_species_exchange_and_fixed_temperature_reservoir(self):
        sp, geo, physics, _ = fixture(ions=['deuterium', 'tritium'], collisions=True)
        ions = (sp['deuterium'], sp['tritium'])
        ions[0].set_T(GridProfile(1., sp.grid))
        ions[1].set_T(GridProfile(2., sp.grid))
        sp.electron.set_T(GridProfile(6., sp.grid))
        physics.compute_sources(sp, geo, sp.norms)
        full = {s.type: s.Sp.profile.copy() for s in sp.get_species_list()}
        np.testing.assert_allclose(sum(full.values()), 0., atol=1.e-14*max(
            np.max(np.abs(power)) for power in full.values()))
        for s in sp.get_species_list():
            np.testing.assert_allclose(full[s.type], 1.5*s.coll_eq(sp).profile, rtol=1.e-13)
        for fixed in (ions[0], sp.electron):
            with self.subTest(fixed=fixed.type):
                sp.T_evolve_keys = [k for k in full if k != fixed.type]
                physics.compute_sources(sp, geo, sp.norms)
                np.testing.assert_array_equal(fixed.Sp.profile, 0.)
                np.testing.assert_array_equal(fixed.Sp_labeled['coll'].profile, 0.)
                for key in sp.T_evolve_keys:
                    np.testing.assert_allclose(sp[key].Sp.profile, full[key], rtol=1.e-13)

    def test_signed_turbulent_heating_cancels_on_grid(self):
        sp, geo, physics, _ = fixture(evolve_density=False, turbulent_exchange=True)
        ion, electron = sp['deuterium'], sp.electron
        # The fourth-order stencil undershoots next to this peak. Applying
        # a positivity fallback to only one channel creates a net source.
        face = np.array([1., 1., 30., 1., 1., 1., 1., 1.])
        ion.heat = FluxProfile(face, sp.grid)
        electron.heat = FluxProfile(-face, sp.grid)
        physics.compute_sources(sp, geo, sp.norms)
        self.assertTrue(np.any(ion.Sp.profile != 0.))
        np.testing.assert_array_equal(ion.Sp.profile, -electron.Sp.profile)

    def test_flux_reset_discards_previous_model_diagnostics(self):
        sp, _, _, _ = fixture()
        face = np.ones((sp.N_species, sp.N_radial-1))
        sp.add_flux(face, 2*face, -face, label='previous')
        sp.clear_fluxes()
        sp.add_flux(3*face, 4*face, label='current')
        for s in sp.get_species_list():
            for channel in ('pflux', 'qflux', 'heat'):
                labels = getattr(s, channel+'_labeled')
                self.assertEqual(set(labels), {'current'})
                np.testing.assert_array_equal(labels['current'].profile, getattr(s, channel).profile)
