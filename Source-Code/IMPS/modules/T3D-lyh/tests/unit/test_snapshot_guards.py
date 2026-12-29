"""Cross-check diagnostic provenance and Zeff import for frozen-profile balances."""
from collections import defaultdict
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace
import unittest
from unittest.mock import patch

import numpy as np
from netCDF4 import Dataset

from t3d.Grid import Grid
from t3d.Import import Import


class TestSnapshotGuards(unittest.TestCase):
    def setUp(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.grid = Grid(dict(grid=dict(N_radial=4, rho_edge=.7)))
        self.names = dict(species_types=['electron', 'deuterium'], species_tags=['e', 'D_main'],
                          n_evolve_species=['electron'], T_evolve_species=['deuterium'],
                          flux_model_labels=['ion_model'])
        self.raw = dict(grid=dict(rho=self.grid.rho), t_diagnostics_valid=[1],
                        norms=dict(P_ref_MWm3=2., Sn_ref_SI20=4.),
                        Q_MW_e=[[0.]*3], Q_MW_D_main=[[0.]*3], Gam_SI20_e=[[0.]*3],
                        Gam_SI20_D_main=[[0.]*3], Q_ion_model_MW_e=[[0.]*3],
                        Q_ion_model_MW_D_main=[[.2, -.1, .5]], **self.names)

    def snapshot(self, values):
        path = self.root / 'in.npy'
        np.save(path, values)
        return Import({'import': dict(type='trinity', file=str(path))}, self.grid)

    def ascii(self, rows):
        path = self.root / 'in.dat'
        np.savetxt(path, rows)
        return Import({'import': dict(type='ascii', columns=['rho', 'Zeff'], file=str(path))}, self.grid)

    def test_fixed_particle_and_energy_placeholders_are_not_measurements(self):
        reader = self.snapshot(self.raw)
        np.testing.assert_array_equal(reader.get_particle_flux(tag='e'), 0.)
        np.testing.assert_array_equal(reader.get_heat_flux(tag='D_main'), 0.)
        np.testing.assert_allclose(reader.get_heat_flux(keys='Q_ion_model_MW_D_main'), [.2, -.1, .5])
        with self.assertRaisesRegex(ValueError, 'inactive particle'):
            reader.get_particle_flux(tag='D_main')
        with self.assertRaisesRegex(ValueError, 'inactive heat'):
            reader.get_heat_flux(tag='e')
        # Explicit keys must be checked against *their own* original equation.
        with self.assertRaisesRegex(ValueError, 'inactive heat'):
            reader.get_heat_flux(keys='Q_ion_model_MW_e', tag='D_main')

    def test_empty_active_list_differs_from_legacy_file(self):
        with self.assertRaisesRegex(ValueError, 'inactive particle'):
            self.snapshot(dict(self.raw, n_evolve_species=[])).get_particle_flux(tag='e')
        old = defaultdict(list, grid=self.raw['grid'], Q_MW_D_main=[[1., 2., 3.]])
        np.testing.assert_allclose(self.snapshot(old).get_heat_flux(tag='D_main'), [1., 2., 3.])

    def test_nc_metadata_and_zeff_frame(self):
        path = self.root / 'state.nc'
        with Dataset(path, 'w') as nc:
            nc.createDimension('node', 4)
            nc.createDimension('face', 3)
            nc.createDimension('time', 2)
            nc.createGroup('grid').createVariable('rho', 'f8', ('node',))[:] = self.grid.rho
            group = nc.createGroup('species')
            for key, values in self.names.items():
                group.createDimension(key+'_count', len(values))
                arr = group.createVariable(key, str, (key+'_count',))
                for j, value in enumerate(values):
                    arr[j] = value
            group.createVariable('Zeff', 'f8', ('time', 'node'))[:] = [np.ones(4), 2+self.grid.rho]
            group.createVariable('Q_MW_e', 'f8', ('time', 'face'))[:] = 0.
            group.createVariable('Q_MW_D_main', 'f8', ('time', 'face'))[:] = 0.
        reader = Import({'import': dict(type='trinity', file=str(path), frame=-1)}, self.grid)
        np.testing.assert_allclose(reader.get_Zeff(), 2+self.grid.rho)
        np.testing.assert_allclose(reader.get_heat_flux(tag='D_main'), 0.)
        with self.assertRaisesRegex(ValueError, 'inactive heat'):
            reader.get_heat_flux(tag='e')

    def test_bp_string_attributes_and_custom_zeff_key(self):
        attrs = {'species/'+k: v for k, v in self.names.items()}
        data = {'grid/rho': self.grid.rho, 'species/Z_effective': np.full((1, 4), 1.6),
                'species/Gam_SI20_D_main': np.zeros((1, 3))}
        bp = SimpleNamespace(available_attributes=lambda: attrs, read_attribute=attrs.__getitem__,
                             available_variables=lambda: data, read=data.__getitem__, close=lambda: None)
        with patch('t3d.Import.adios2.FileReader', return_value=bp):
            reader = Import({'import': dict(type='trinity', file='case.bp')}, self.grid)
            np.testing.assert_allclose(reader.get_Zeff(key='Z_effective'), 1.6)
            with self.assertRaisesRegex(ValueError, 'inactive particle'):
                reader.get_particle_flux(tag='D_main')

    def test_sources_require_normalized_volume_densities(self):
        profile = [[1.]*4]
        values = dict(self.raw, Sp_aux_D_main=profile, Sn_aux_e=profile, T_e=profile,
                      Sp_aux_cumint_MW_D_main=profile, Sn_aux_cumint_SI20_e=profile)
        reader = self.snapshot(values)
        np.testing.assert_allclose(reader.get_pressure_source(tag='D_main'), 2.)
        np.testing.assert_allclose(reader.get_density_source(tag='e'), 4.)
        for bad in ('Sn_aux_e', 'T_e', 'Sp_aux_cumint_MW_D_main', 'Sp_aux_int_MW_D_main'):
            with self.subTest(key=bad), self.assertRaisesRegex(ValueError, 'volume source'):
                reader.get_pressure_source(keys=bad)
        with self.assertRaisesRegex(ValueError, 'volume source'):
            reader.get_density_source(keys='Sn_aux_cumint_SI20_e')
        values['t_diagnostics_valid'] = [0]
        with self.assertRaisesRegex(ValueError, 'unavailable at frame'):
            self.snapshot(values).get_pressure_source(tag='D_main')

    def test_ascii_zeff_and_unique_source_keys(self):
        reader = self.ascii([[0., 1.], [1., 3.]])
        np.testing.assert_allclose(reader.get_Zeff(), 1+2*self.grid.rho)
        with self.assertRaisesRegex(ValueError, 'Missing ASCII Zeff'):
            reader.get_Zeff(key='nothing')
        for keys in ('rho', ['Zeff', 'Zeff']):
            with self.subTest(keys=keys), self.assertRaisesRegex(ValueError, 'unique data columns'):
                reader.get_pressure_source(keys=keys)

    def test_zeff_invalid_and_uncovered_profiles(self):
        for points in ([[0., 0.], [1., 2.]], [[0., 1.], [1., np.nan]],
                       [[0., 1.], [.2, 2.]], [[1., 1.], [0., 2.]], [[-.2, 1.], [1., 2.]]):
            with self.subTest(points=points), self.assertRaises(ValueError):
                self.ascii(points).get_Zeff()
        with self.assertRaisesRegex(ValueError, 'positive'):
            self.snapshot(dict(self.raw, Zeff=[[1., -.2, 1., 1.]])).get_Zeff()
