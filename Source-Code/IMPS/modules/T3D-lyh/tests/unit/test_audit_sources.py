"""Independent tests of the transport species, profiles and built-in sources."""

from copy import deepcopy
import unittest
from unittest.mock import patch

import numpy as np
from scipy.constants import elementary_charge, epsilon_0, proton_mass
from scipy.integrate import quad

from t3d.Physics import Physics
from t3d.Profiles import GridProfile
from t3d.Species import Species, SpeciesDict
from tests.unit import test_source_physics_io


class SourceAudit(unittest.TestCase):
    def setUp(self):
        self.f = test_source_physics_io.TestSourcePhysicsAndOutput()
        self.f.setUp()

    def mixture(self, *cfg):
        sp = SpeciesDict({'species': cfg}, self.f.grid)
        sp.init_profiles_and_sources(self.f.geo, self.f.norms)
        return sp

    def test_separatrix_is_distinct_from_the_computational_boundary(self):
        f = self.f
        cfg = dict(type='electron', density=dict(core=2., sep=0.),
                   temperature=dict(core=8., sep=0.))
        sp = self.mixture(cfg, dict(type='hydrogen'))
        shape = 1. - f.grid.rho**2
        np.testing.assert_allclose(sp.electron.n().profile, 2.*shape)
        np.testing.assert_allclose(sp.electron.T().profile, 8.*shape)
        physics = f.physics(Zeff=dict(core=3., sep=0.))
        np.testing.assert_allclose(physics.Zeff_prof.profile, 3.*shape)

    def test_three_analytic_fields_do_not_share_mutable_input(self):
        cfg = dict(shape='exponential', coefs=[3., 1.])
        snapshot = deepcopy(cfg)
        sp = self.mixture(dict(type='electron', density=cfg, temperature=cfg), dict(type='hydrogen'))
        phy = self.f.physics(Zeff=cfg)
        self.assertEqual(cfg, snapshot)
        for prof in (sp.electron.n(), sp.electron.T(), phy.Zeff_prof):
            np.testing.assert_allclose(prof.profile, 3.*np.exp(-self.f.grid.rho**2))

    def test_profiles_type_checks_and_ignored_typo(self):
        for table in ('density', 'temperature'):
            for value in [{'evolve': 'false'}, {'evolv': False}, {'core': True},
                          {'edge': [1.]}, {'import': 1}, {'coefs': [2., np.nan]},
                          {'shape': 'gaussian', 'width': -1., 'height': 2.},
                          {'alpha': np.inf}, {'lineavg': 0.}, {'shape': 'custom', 'func': 'x=3'}]:
                with self.subTest(table=table, value=value), self.assertRaises(ValueError):
                    self.mixture({'type': 'electron', table: value}, dict(type='hydrogen'))

    def test_missing_reader_is_a_configuration_error(self):
        for field in ('density', 'temperature', 'density_source', 'pressure_source'):
            with self.subTest(field=field), self.assertRaisesRegex(ValueError, 'import'):
                self.mixture({'type': 'electron', field: {'import': True}}, dict(type='hydrogen'))
        with self.assertRaisesRegex(ValueError, 'import'):
            self.f.physics(Zeff={'import': True})

    def test_invalid_species_roles_and_repeated_declarations(self):
        for field in ('bulk', 'adiabatic', 'use_as_reference', 'impurity', 'qneut_species'):
            with self.subTest(field=field), self.assertRaises(ValueError):
                Species({'type': 'hydrogen', field: 'false'}, self.f.grid)
        for role in ('bulk', 'adiabatic', 'use_as_reference'):
            with self.subTest(role=role), self.assertRaises(ValueError):
                SpeciesDict({'species': [dict(type='electron'), {'type': 'hydrogen', role: True},
                                         {'type': 'tritium', role: True}]}, self.f.grid)
        with self.assertRaises(ValueError):
            SpeciesDict({'species': [dict(type='electron', bulk=True), dict(type='hydrogen')]}, self.f.grid)

    def test_source_and_relu_scalar_parameters(self):
        for key, val in [('density_relu_flux', dict(slope=True)),
                         ('pressure_relu_flux', dict(critical_gradient1=[1.])),
                         ('aux_power_source', dict(integrated=True)),
                         ('aux_particle_source', dict(width=1., height=[3.])),
                         ('aux_particle_source', {'import': 'false'}),
                         ('density_source', {'keys': ['n']})]:
            with self.subTest(key=key, val=val), self.assertRaises(ValueError):
                Species({'type': 'electron', key: val}, self.f.grid)
        with self.assertRaises(ValueError):
            Species(dict(type='hydrogen', pressure_source={'height': 2.},
                         aux_power_source={'height': 1.}), self.f.grid)
        with patch('t3d.Species.warn') as warning:
            Species(dict(type='hydrogen', pressure_relu_flux={'slope0': 2.}), self.f.grid)
            self.assertIn('slope0', warning.call_args.args[0])

    def test_invalid_physics_and_zeff_controls(self):
        for values in [dict(collisions='false'), dict(alpha_efficiency=True), dict(f_tritium=[.5]),
                       dict(f_helium=False), dict(Zeff=True), dict(Zeff={'from_species': 'false'}),
                       dict(Zeff={'shape': 'gaussian', 'width': True}), dict(Zeff={'lineavg': 0.}),
                       dict(Zeff={'coefs': [False]}), dict(Zeff={'improt': True}),
                       dict(Zeff={'from_species': True, 'import': True})]:
            with self.subTest(values=values), self.assertRaises(ValueError):
                self.f.physics(**values)

    def test_initialized_pressure_is_after_all_constraints(self):
        sp = self.mixture(dict(type='electron'), dict(type='deuterium'),
                          dict(type='tritium', density={'equal_to': '.25*electron'},
                               temperature={'equal_to': '0.8*deuterium'}))
        expected = {s.type: s.p().profile.copy() for s in sp.get_species_list()}
        trial = sp.get_vec_from_profs() * 1.01
        sp.get_profs_from_vec(trial)
        for s in sp.get_species_list():
            np.testing.assert_allclose(s.p_init.profile, expected[s.type])

    def test_vector_size_is_checked_before_mutation(self):
        sp = self.f.species()
        y = sp.get_vec_from_profs()
        for bad in (2.*y[:-1], np.r_[2.*y, 1.], y[:, None]):
            with self.subTest(shape=bad.shape), self.assertRaises(ValueError):
                sp.get_profs_from_vec(bad)
            np.testing.assert_array_equal(sp.get_vec_from_profs(), y)

    def test_trial_profile_reset_does_not_alias_fixed_input(self):
        sp = self.f.species()
        n = sp.electron.n().profile.copy()
        scratch = sp.profile_scratch()
        scratch.get_profs_from_vec(sp.get_vec_from_profs())
        scratch.electron.n()[0] *= 2
        sp.get_profs_from_vec(sp.get_vec_from_profs())
        np.testing.assert_array_equal(sp.electron.n().profile, n)

    def test_invalid_face_contributions_preserve_accumulators(self):
        sp = self.f.species()
        a = np.ones((sp.N_species, sp.N_radial-1))
        bad = a.copy()
        bad[-1, 0] = np.nan
        key = sp.T_evolve_keys[0]
        for fail in (lambda: sp.add_flux(a, bad, label='bad'),
                     lambda: sp.add_flux(a[:-1], a, label='bad'),
                     lambda: sp.add_dflux_dkT(key, a, a, bad)):
            with self.assertRaises(ValueError):
                fail()
            for s in sp.get_species_list():
                self.assertFalse(s.pflux_labeled)
                np.testing.assert_array_equal(s.pflux.profile, 0.)
                np.testing.assert_array_equal(s.dpflux_dkT[key].profile, 0.)

    def test_nrl_electron_ion_logarithm_three_regimes_and_reciprocity(self):
        # NRL Plasma Formulary 2019, p. 34, (b), temperatures in eV, n in cm^-3.
        sp = self.mixture(dict(type='electron', density=dict(core=1., edge=1.)),
                          dict(type='argon'))
        e, ion = sp.electron, sp.bulk_ion
        Te = np.array([.1, 500., 2000., 4000., 10000.])
        Ti = 2.e4
        e.set_T(GridProfile(Te/1.e3, self.f.grid))
        ion.set_T(GridProfile(Ti/1.e3, self.f.grid))
        expected = np.r_[16.-np.log(np.sqrt(1.e14/18.)*Ti**-1.5*18.**2*ion.mass),
                         23.-np.log(1.e7*18.*Te[1:3]**-1.5),
                         24.-np.log(1.e7/Te[3:])]
        np.testing.assert_allclose(e.logLambda(ion), expected, rtol=2.e-15)
        np.testing.assert_array_equal(e.logLambda(ion), ion.logLambda(e))
        np.testing.assert_allclose(e.coll_eq_pair(ion).profile, -ion.coll_eq_pair(e).profile, rtol=4.e-15)
        self.assertTrue(np.all(e.coll_eq_pair(ion).profile > 0.))

    def test_high_temperature_dt_logarithm_unchanged(self):
        sp = self.f.species()
        for ion in (sp['deuterium'], sp['tritium']):
            np.testing.assert_array_equal(ion.logLambda(sp.electron), 24. - np.log(1.e7/1.e4))

    def test_alpha_pressure_is_isotropic_steady_slowing_down_moment(self):
        # Independent quadrature of p=(2/3) integral E*(dN/dv) dv,
        # dN/dv = source_rate*tau_s*v^2/(v^3 + vc^3).
        sp = self.f.species()
        f = self.f
        physics = f.physics(alpha_efficiency=.4)
        e = sp.electron
        e.set_T(GridProfile([1., 5., 10., 20., 40.], f.grid))
        deposited = physics.compute_total_alpha_heating(sp).profile * 1.e6
        tau = (3.*4.*proton_mass * (1000.*e.T().profile*elementary_charge)**1.5
               / (4.*np.sqrt(2.*np.pi*proton_mass*e.mass)*4.
                  * (elementary_charge**2/(4.*np.pi*epsilon_0))**2 * 1.e20
                  * (24.-np.log(1.e7/(1000.*e.T().profile)))))
        critical = 4.*14.8*e.T().profile*(.45/2.+.55/3.)**(2./3.)
        # Integrate directly in v/v_birth to avoid using the analytic partition.
        factor = [quad(lambda v: v**4/(v**3+(Ec/3500.)**1.5), 0., 1.,
                       epsabs=1.e-13)[0] for Ec in critical]
        p_si = physics.compute_alpha_pressure(sp).profile * f.norms.p_ref
        np.testing.assert_allclose(p_si, 2./3.*deposited*tau*factor, rtol=1.e-12)
        heat_e = physics.compute_alpha_heating(e, sp).profile * f.norms.P_ref_MWm3 * 1.e6
        np.testing.assert_allclose(3.*p_si/tau, heat_e, rtol=1.e-12)

    def test_custom_initialization_does_not_mutate_grid_and_is_repeatable(self):
        f = self.f
        grid = f.grid.rho.copy()
        density = dict(shape='custom', func='def init(rho):\n    rho[:] = 2.\n    return rho')
        sp = self.mixture(dict(type='electron', density=density), dict(type='hydrogen'))
        np.testing.assert_array_equal(f.grid.rho, grid)
        sp.init_profiles_and_sources(f.geo, f.norms)
        np.testing.assert_array_equal(sp.electron.n().profile, 2.)
        np.testing.assert_array_equal(f.grid.rho, grid)

    def test_reinitialization_does_not_dilute_background_twice(self):
        f = self.f
        sp = self.mixture(dict(type='electron'), dict(type='hydrogen', density={'equal_to':'electron'}),
                          dict(type='carbon', Zeff=1.7))
        before = sp.get_vec_from_profs()
        sp.init_profiles_and_sources(f.geo, f.norms)
        np.testing.assert_array_equal(sp.get_vec_from_profs(), before)
        np.testing.assert_allclose(sp.Zeff().profile, 1.7)

    def test_independent_profile_and_gradient_probe_domains(self):
        sp = self.mixture(dict(type='electron'), dict(type='hydrogen'))
        base = sp.get_vec_from_profs()
        n, T, dn = sp.get_profiles_on_grid(pert_n='electron', rel_step=.02)
        np.testing.assert_allclose(dn[:-1], .02*sp.electron.n().profile[:-1])
        self.assertEqual(dn[-1], 0.)
        np.testing.assert_array_equal(n[0], n[1])
        np.testing.assert_allclose(n[0]*T[0], sp.electron.p().profile)
        np.testing.assert_array_equal(sp.get_vec_from_profs(), base)
        for step in (True, 0., 1.e-100, np.nan):
            with self.subTest(step=step), self.assertRaises(ValueError):
                sp.get_profiles_on_grid(pert_n='electron', pert_idx=0, rel_step=step)
        with self.assertRaises(ValueError):
            sp.get_profiles_on_grid(pert_T='hydrogen', pert_idx=-1)
        with self.assertRaises(ValueError):
            sp.get_grads_on_flux_grid(pert_n='hydrogen')

    def test_invalid_collision_domain_does_not_reverse_energy_exchange(self):
        sp = self.mixture(dict(type='electron', density=dict(core=1., edge=1.)),
                          dict(type='tungsten', temperature=dict(core=.001, edge=.001)))
        with self.assertRaisesRegex(ValueError, 'Coulomb logarithm'):
            sp.bulk_ion.collision_frequency(sp.bulk_ion)

    def test_reactivity_single_temperature_and_invalid_temperatures(self):
        f = self.f
        phy = f.physics()
        xs = phy.xs['D-T']
        self.assertAlmostEqual(phy.get_reactivity(xs, 10.)*1.e16, 1.136165, delta=.003)
        for temp in ([0.], [1., np.nan], [-1.]):
            with self.subTest(temp=temp), self.assertRaises(ValueError):
                phy.get_reactivity(xs, np.asarray(temp))

    def test_invalid_temperature_overflow_is_not_physical(self):
        sp = self.f.species()
        sp.electron.n()[0] = 1.e-250
        sp.electron.p()[0] = 1.e200
        self.assertFalse(sp.profiles_are_physical())

    def test_gaussian_profile_with_no_resolvable_mass_is_rejected(self):
        for field in ('density', 'temperature'):
            with self.subTest(field=field), self.assertRaisesRegex(ValueError, 'radial weight'):
                self.mixture({'type':'electron', field:dict(shape='gaussian', center=2.,
                                                            width=.001, integrated=1.)},
                             dict(type='hydrogen'))

    def test_mavrin_all_elemental_curves_and_temperature_windows(self):
        f = self.f
        phy = f.physics(alpha_heating=False, radiation=True)
        # The constant coefficient is log10 Lz at Te = 1 keV.
        anchors = dict(helium=-35.551, lithium=-35.115, beryllium=-34.765,
                       carbon=-34.174, nitrogen=-33.899, oxygen=-33.640,
                       neon=-33.290, argon=-32.530, krypton=-31.399,
                       xenon=-31.113, tungsten=-30.374)
        for name, log_rate in anchors.items():
            sp = self.mixture(dict(type='electron', density=dict(core=1., edge=1.)),
                              dict(type=name, density=dict(core=1.e-6, edge=1.e-6)),
                              dict(type='hydrogen', qneut_species=True))
            for temps in ([.05, .1, 1., 99., 100.], [.2, .4, .55, .8, 1.4],
                          [1.6, 2.2, 2.4, 2.8, 3.5], [4.1, 5.1, 7., 10.1, 15.]):
                sp.electron.set_T(GridProfile(temps, f.grid))
                loss = phy.compute_radiation(sp.electron, sp).profile * f.norms.P_ref_MWm3
                mask = (np.array(temps) >= .1) & (np.array(temps) < 100.)
                self.assertTrue(np.isfinite(loss).all())
                self.assertTrue((loss[mask] > 0).all())
                np.testing.assert_array_equal(loss[~mask], 0.)
                if 1. in temps:
                    self.assertAlmostEqual(np.log10(loss[2] / 1.e28), log_rate)
            np.testing.assert_array_equal(phy.compute_radiation(sp[name], sp).profile, 0.)

    def test_sudo_ratios_use_the_same_shells_as_feedback(self):
        from types import SimpleNamespace
        from t3d.Time import Time
        f = self.f
        for mode in ('line', 'vol'):
            for fixed in (False, True):
                with self.subTest(mode=mode, fixed=fixed):
                    sp = self.mixture(dict(type='electron', density=dict(core=1.3, edge=.2),
                                           temperature=dict(evolve=not fixed)),
                                      dict(type='deuterium', aux_power_source=dict(integrated=5.)))
                    phy = f.physics(scale_density_to='.6 * sudo_'+mode, bremsstrahlung=True)
                    phy.scale_to_sudo_density(sp)
                    phy.compute_sources(sp, f.geo, f.norms)
                    t = Time(f.inputs)
                    t.diagnostics_current = True
                    logger = f.logger(sp, phy, t)
                    logger.save(sp, SimpleNamespace(), t)
                    self.assertAlmostEqual(logger.log['f_sudo_'+mode][-1], .6, places=12)
                    # Keep the initial-profile average diagnostic over all nodes.
                    self.assertAlmostEqual(logger.log['n_lineavg_e'][-1], np.mean(sp.electron.n().profile))

    def test_source_dispatch_rejects_invalid_labels_before_initialization(self):
        from t3d.SourceModels import SourceModelDict
        # Only the registry is exercised. Invalid labels must be rejected
        # before resolving any executable, template or output directory.
        for label in ('tot', 'aux', 'coll', ' ', 'bad/tag', 3):
            with self.subTest(label=label), self.assertRaisesRegex(ValueError, 'source label'):
                SourceModelDict({'source': dict(source='BEAMS3D', label=label)}, self.f.grid, None)
        entry = dict(source='BEAMS3D', label='beam')
        with self.assertRaisesRegex(ValueError, 'source label'):
            SourceModelDict({'source': [entry, entry]}, self.f.grid, None)
        for entries in ([{}], [dict(source=[])], [True], [dict(source='unknown')]):
            with self.subTest(entries=entries), self.assertRaises(ValueError):
                SourceModelDict({'source': entries}, self.f.grid, None)

    def test_iss04_uses_density_in_1e19_and_requires_transform(self):
        f = self.f
        sp = self.mixture(dict(type='electron', density=dict(core=1.2, edge=.3)),
                          dict(type='hydrogen', aux_power_source=dict(integrated=3.)))
        phy = f.physics(alpha_heating=False)
        phy.compute_sources(sp, f.geo, f.norms)
        f.geo.iota23 = -.65
        n19 = 10.*np.average(sp.electron.n().profile)
        expected = .134*4.**.64*3.**(-.61)*n19**.54*2.**.84*.65**.41
        self.assertAlmostEqual(phy.compute_ISS04(sp), expected, places=12)
        f.geo.iota23 = 0.
        self.assertTrue(np.isnan(phy.compute_ISS04(sp)))
