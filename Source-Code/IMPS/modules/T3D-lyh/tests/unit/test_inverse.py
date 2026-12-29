"""Steady inverse balances and comparison to independent dimensional formulas."""
import csv
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace
import unittest
from unittest.mock import patch

from netCDF4 import Dataset
import numpy as np

from t3d.TrinityIO import Input
from t3d.trinity_lib import TrinityEngine

TESTS = Path(__file__).resolve().parents[1]


class TestInverse(unittest.TestCase):
    def setUp(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.base = self.root / 'balance'
        self.doc = Input(TESTS / 'regression/modular-file-balance.in')
        self.data = self.doc.input_dict
        self.frame = self.data['framework']
        self.options = self.frame['inverse'] = dict(enabled=True)
        for key in ('flux', 'source'):
            file = self.data[key]['file']
            file['file'] = str(TESTS.parent / file['file'])

    def engine(self):
        path = self.base.with_suffix('.toml')
        self.doc.write(path, overwrite=True)
        return TrinityEngine(str(path))

    def test_file_balance_both_formats_and_no_forward_side_effects(self):
        e = self.engine()
        y = e.species.get_vec_from_profs().copy()
        with patch.object(e.solver, 'solve', side_effect=AssertionError), \
                patch.object(e.solver, 'psimat', side_effect=AssertionError), \
                patch.object(e.geometry, 'update_equilibrium', side_effect=AssertionError):
            result = e.evolve_profiles()
        self.assertEqual(e.time.step_idx, 0)
        np.testing.assert_array_equal(y, e.species.get_vec_from_profs())
        self.assertEqual(set(result['channels']), {('power', 'hydrogen')})
        power = result['channels']['power', 'hydrogen']
        np.testing.assert_allclose(power['required_total'], .1, atol=1e-14)
        np.testing.assert_allclose(power['required_external'], .1, atol=1e-14)
        np.testing.assert_allclose(power['aux'], .1, atol=1e-14)
        np.testing.assert_allclose(power['additional'], 0., atol=1e-14)
        self.assertAlmostEqual(power['cumulative_required_external'][-1], 1.7332604465017087)
        self.assertEqual({f.name for f in self.root.iterdir()},
                         {'balance.toml', 'balance.inverse.nc', 'balance.inverse.csv'})
        with self.base.with_suffix('.inverse.csv').open() as f:
            rows = list(csv.DictReader(f))
        self.assertEqual(len(rows), 4)
        self.assertEqual(rows[0]['source_unit'], 'MW m-3')
        with Dataset(self.base.with_suffix('.inverse.nc')) as ds:
            self.assertNotIn('time', ds.groups)
            self.assertEqual(ds['profiles/electron/T_keV'].size, 5)
            for name, values in power.items():
                np.testing.assert_array_equal(ds['power/hydrogen/'+name][:], values)
                np.testing.assert_array_equal([float(r[name]) for r in rows], values)

    def test_signed_face_rates_and_selected_particle_equation(self):
        rate = np.array([.2, -.35, .55, .48])
        faces = np.arange(1, 5)*.2
        table = self.root / 'faces.dat'
        np.savetxt(table, np.column_stack((faces, rate, 2*rate)))
        flux = self.data['flux']['file']
        flux.update(file=str(table), columns=['rho', 'Gam_e', 'Q_H'])
        flux['species']['electron'] = dict(particle=dict(keys=['Gam_e']))
        self.options.update(particle_species=['electron'], write_csv=False)
        for subset in (False, True):
            if subset:
                self.options.update(power_species=[])
            result = self.engine().evolve_profiles()
            self.assertEqual(('power', 'hydrogen') in result['channels'], not subset)
            particle = result['channels']['particle', 'electron']
            shell = 2*np.pi**2 * 4 * .7**3 * np.diff(np.r_[0., faces**2])
            np.testing.assert_allclose(result['shell']['volume_m3'], shell)
            np.testing.assert_allclose(particle['additional'], np.diff(np.r_[0., rate])/shell)
            np.testing.assert_allclose(particle['cumulative_required_external'], rate)
            if not subset:
                power = result['channels']['power', 'hydrogen']
                np.testing.assert_allclose(power['required_total'], 2*particle['required_total'])
                np.testing.assert_allclose(power['additional'], power['required_total'] - .1)
        self.assertFalse(self.base.with_suffix('.inverse.csv').exists())

    def test_w7x_single_base_evaluation_fixed_electron_reservoir(self):
        self.doc = Input(TESTS/'regression/inverse-w7x-relu.in')
        frame = self.doc.input_dict['framework']
        frame['geometry']['geo_file'] = str(TESTS/'data/wout_w7x.nc')
        frame['inverse']['write_netcdf'] = False
        e = self.engine()
        with patch.object(e.species, 'get_grads_on_flux_grid', wraps=e.species.get_grads_on_flux_grid) as grads:
            result = e.evolve_profiles()
        grads.assert_called_once_with()
        self.assertEqual(e.time.step_idx, 0)
        self.assertFalse(self.base.with_suffix('.inverse.nc').exists())
        self.assertEqual(len(result['channels']), 1)
        self.assertAlmostEqual(result['shell']['rho_out'][-1], .6588235294117646)
        power = result['channels']['power', 'hydrogen']
        self.assertAlmostEqual(power['throughput_out'][-1], .32631618789233524, places=10)
        self.assertAlmostEqual(result['shell']['volume_m3'] @ power['coll'], 1.6571148371128144, places=10)
        self.assertAlmostEqual(power['cumulative_required_external'][-1], -1.330798649220479, places=10)
        np.testing.assert_allclose(power['additional'], power['required_external'], atol=1e-13)

    def uniform(self, ion='hydrogen', Ti=1., Te=2., **terms):
        self.data['flux'] = {'builtin': {'ReLU': {}}}
        del self.data['source']['file']
        self.data['source']['builtin'].update(terms)
        self.frame['species'][0]['type'] = ion
        for sp, T in zip(self.frame['species'], (Ti, Te)):
            sp.update(density=dict(core=1., edge=1., evolve=False),
                      temperature=dict(core=T, edge=T, evolve=False))
        self.options.update(power_species=[ion, 'electron'])

    def test_collision_pair_and_bremsstrahlung(self):
        self.uniform(collisions=True, bremsstrahlung=True)
        ch = self.engine().evolve_profiles()['channels']
        h, el = ch['power', 'hydrogen'], ch['power', 'electron']
        np.testing.assert_allclose(h['coll'], 1.31587078914, rtol=1e-9)
        np.testing.assert_array_equal(h['coll'], -el['coll'])
        np.testing.assert_allclose(el['radiation'], -.00535*np.sqrt(2))
        np.testing.assert_allclose(el['required_external']+h['required_external'], -el['radiation'], atol=1e-13)

    def test_impurity_radiation_priority_and_warning(self):
        self.uniform(radiation=True, bremsstrahlung=True)
        with patch('t3d.inverse.warn') as warn:
            ch = self.engine().evolve_profiles()['channels']
        self.assertIn('Mavrin', str(warn.call_args_list))
        np.testing.assert_array_equal(ch['power', 'electron']['radiation'], 0.)

    def test_deposited_alpha_only(self):
        self.uniform('deuterium', Ti=10., Te=10., alpha_heating=True, alpha_efficiency=.6)
        ch = self.engine().evolve_profiles()['channels']
        alpha = sum(c['alpha'] for c in ch.values())
        np.testing.assert_allclose(alpha, .6*5.6e-13*.25e40*1.13665507e-22*1e-6, rtol=1e-7)
        np.testing.assert_allclose(sum(c['required_external'] for c in ch.values()), -alpha, atol=1e-12)

    def test_program_deposition_and_signed_turbulent_exchange(self):
        self.uniform(turbulent_exchange=True)
        e = self.engine()

        def collect_fluxes(sp, geo, norms):
            heat = np.array([np.ones(4), -np.ones(4)])
            sp.add_flux(np.zeros_like(heat), np.zeros_like(heat), heat, label='test')

        def collect_source(sp, geo, norms):
            power = np.full((2, 5), .05/norms.P_ref_MWm3)
            sp.add_source(np.zeros_like(power), power, label='beam')

        e.source_models._sources['beam'] = SimpleNamespace(
            label='beam', compute_sources=lambda *args: None, collect_results=collect_source)
        with patch.object(e.flux_models['ReLU'], 'collect_results', collect_fluxes):
            ch = e.evolve_profiles()['channels']
        h, el = ch['power', 'hydrogen'], ch['power', 'electron']
        self.assertTrue((h['turbulent_exchange'] > 0).all())
        np.testing.assert_allclose(h['turbulent_exchange'], -el['turbulent_exchange'])
        for c in (h, el):
            np.testing.assert_allclose(c['program'], .05)
            np.testing.assert_allclose(c['additional'], -c['turbulent_exchange']-.05, atol=1e-13)

    def test_selection_does_not_change_implicit_quasineutral_species(self):
        self.uniform()
        h, el = self.frame['species']
        del h['qneut_species']
        h['density'] = dict(core=.5, edge=.5, evolve=True)
        self.frame['species'].insert(1, dict(type='deuterium',
                                          density=dict(core=.3, edge=.3, evolve=False),
                                          temperature=dict(core=1., edge=1., evolve=False)))
        self.options['particle_species'] = ['deuterium']
        e = self.engine()
        self.assertEqual(e.species.qneut_species.type, 'hydrogen')
        self.assertEqual(e.species.n_evolve_keys, ['deuterium'])
        result = e.evolve_profiles()
        np.testing.assert_allclose(result['profiles']['hydrogen'][0], .7)
        np.testing.assert_allclose(result['profiles']['deuterium'][0], .3)

    def test_output_filter_preserves_coupled_input_gradients(self):
        self.data['flux'] = {'builtin': {'ReLU': {}}}
        self.frame['species'][1]['temperature']['evolve'] = True
        both = self.engine()
        self.options.update(power_species=['hydrogen'])
        one = self.engine()
        for first, second in zip(both.species.get_grads_on_flux_grid(), one.species.get_grads_on_flux_grid()):
            np.testing.assert_array_equal(first, second)
        self.assertEqual(list(one.evolve_profiles()['channels']), [('power', 'hydrogen')])

    def test_supplement_does_not_cover_missing_channels(self):
        self.data['flux'] = {'builtin': {'RR': {}}}
        with self.assertRaisesRegex(ValueError, 'No applicable power'):
            self.engine()
        self.options.update(power_species=['electron'], particle_species=['electron'])
        with self.assertRaisesRegex(ValueError, 'No applicable particle'):
            self.engine()

    def test_invalid_inverse_targets(self):
        for kwargs, message in [
                (dict(particle_species=['hydrogen']), 'independent particle'),
                (dict(power_species=['electron']), 'No applicable'),
                (dict(power_species=[]), 'independent equation'),
                (dict(power_species=['ion']), 'Unknown'),
                (dict(power_species='hydrogen'), 'unique species'),
                (dict(enabled=1), 'boolean'),
                (dict(write_csv=False, write_netcdf=False), 'output format')]:
            with self.subTest(kwargs=kwargs), self.assertRaisesRegex(ValueError, message):
                self.frame['inverse'] = dict(self.options, **kwargs)
                self.engine()

    def test_circular_missing_and_profile_changing_closures(self):
        for flux, message in [({}, 'needs at least one'), ({'builtin': {'PowerBalance': {}}}, 'PowerBalance')]:
            with self.subTest(flux=flux), self.assertRaisesRegex(ValueError, message):
                self.data['flux'] = flux
                self.engine()
        self.frame['feedback'] = dict(scale_density_to='sudo_line')
        with self.assertRaisesRegex(ValueError, 'scale_density_to'):
            self.engine()

    def test_off_preserves_forward_solver_and_outputs(self):
        self.frame['solver']['rms_converged'] = 0.
        self.options.update(enabled=False, power_species=[])
        e = self.engine()
        e.evolve_profiles()
        self.assertEqual(e.time.step_idx, 2)
        self.assertTrue(self.base.with_suffix('.nc').is_file())
        self.assertFalse(list(self.root.glob('*.inverse.*')))
