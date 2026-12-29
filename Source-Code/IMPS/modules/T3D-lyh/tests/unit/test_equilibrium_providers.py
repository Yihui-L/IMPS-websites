"""Input, geometry and restart contracts independent of a local DESC installation."""
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace
from unittest.mock import patch
import sys
import unittest

import numpy as np
from netCDF4 import Dataset

from t3d.Geometry import Geometry
from t3d.Grid import Grid
from t3d.TrinityIO import Input
from t3d.geometry_models.DESC import DescHandler, _select_equilibrium, _radial
from t3d.geometry_models.VMEC import VmecReader
from t3d.trinity_lib import TrinityEngine


ROOT = Path(__file__).resolve().parents[2]
WOUT = ROOT/'tests/data/wout_w7x.nc'
QH = ROOT/'tests/data/desc_QH.h5'


class TestEquilibriumProviders(unittest.TestCase):
    def setUp(self):
        self.grid = Grid({'grid': dict(N_radial=9, rho_edge=.73)})

    def test_family_and_nonfamily(self):
        class Single:
            def __len__(self):
                return 50  # A length alone must never imply a family.

        class Family(list):
            pass

        one, two = Single(), Single()
        mod = SimpleNamespace(Equilibrium=Single, EquilibriaFamily=Family)
        with patch.dict(sys.modules, {'desc.equilibrium': mod}):
            self.assertEqual(_select_equilibrium(one, -1), (one, 0, 1))
            seq = Family([one, two])
            for index, actual in [(0, 0), (1, 1), (-1, 1), (-2, 0)]:
                self.assertEqual(_select_equilibrium(seq, index), (seq[actual], actual, 2))
            for value, index in [(one, 1), (seq, -3), (seq, 2), ([], -1),
                                 (dict(eq=one), 0), ([one, object()], -1)]:
                with self.assertRaises(ValueError):
                    _select_equilibrium(value, index)

    def test_bad_selection_is_rejected_before_desc_import(self):
        for value in [True, '0', .1, None]:
            with self.assertRaisesRegex(ValueError, 'desc_index'):
                Geometry({'geometry': dict(geo_option='desc', geo_file=QH, desc_index=value)}, self.grid)
        with self.assertRaisesRegex(ValueError, 'desc_index'):
            Geometry({'geometry': dict(geo_option='vmec', geo_file=WOUT, desc_index=0)}, self.grid)
        with self.assertRaisesRegex(ValueError, 'desc_index'):
            DescHandler(WOUT, index=2)
        with self.assertRaisesRegex(ValueError, 'HDF5'):
            DescHandler(ROOT/'tests/regression/modular-desc-qh.in')
        with self.assertRaises(FileNotFoundError):
            DescHandler(ROOT/'tests/data/missing.h5')

    def test_wout_validation_shared_by_direct_and_fit_paths(self):
        with TemporaryDirectory() as td:
            for key in ('lrfp__logical__', 'ier_flag'):
                file = Path(td)/(key+'.nc')
                with Dataset(file, 'w') as nc:
                    nc.createVariable(key, 'i4').assignValue(1)
                for reader in (VmecReader, DescHandler):
                    with self.assertRaisesRegex(ValueError, key.split('__')[0]):
                        reader(file)

    def test_radial_data_checks(self):
        rho = np.array([0., .1, 1.])
        _radial('V_r', rho, rho, allow_axis_zero=True)
        for data in [[0., 0., 1.], [0., -1., 1.], [0., np.nan, 1.], [0., 1.], [[0., .1, 1.]]]:
            with self.assertRaisesRegex(ValueError, 'V_r'):
                _radial('V_r', data, rho, allow_axis_zero=True)

    @staticmethod
    def table(path, *, rho, index, device, use_vmec_format):
        # Circular torus R=5, a=0.5. Use an unpicklable field to ensure restart
        # data never needs to reconstruct the DESC solver or JAX device.
        a, R = .5, 5.
        area = 4*np.pi**2*R*a*rho
        return SimpleNamespace(source='desc_hdf5', index=index % 3, count=3, nfp=1,
                               rho=rho, area=area, dVdrho=area*a, iota23=-.6,
                               volume=2*np.pi**2*R*a*a, volavgB=2.5,
                               aminor=a, Rmajor=R, B0=3., B_ref=2., phi=-2*np.pi*a*a,
                               out_vmec=None, desc_eq=lambda: None)

    def test_nodes_faces_and_scaling(self):
        cfg = dict(geometry=dict(geo_option='desc', geo_file=QH, desc_index=-2))
        scales = dict(enabled=True, L_def='major', R_major=10., a_minor=9., B_def='volavgB',
                      volavgB=5., Ba=1.)
        with patch('t3d.Geometry.DescHandler', side_effect=self.table):
            base = Geometry(dict(cfg, rescale=dict(scales, enabled=False)), self.grid)
            scaled = Geometry(dict(cfg, rescale=scales), self.grid)
            axis = Geometry(dict(cfg, rescale=dict(scales, B_def='vmecB0', vmecB0=9.)), self.grid)
        self.assertEqual(base.equilibrium_index, 1)
        np.testing.assert_array_equal(base.DescHandler.rho,
                                      np.union1d(self.grid.midpoints, self.grid.rho))
        self.assertEqual((base.a_minor, base.Btor), (.5, 2.))
        self.assertEqual((scaled.a_minor, scaled.Btor, scaled.R_major), (1., 4., 10.))
        self.assertEqual((axis.B0, axis.Btor), (9., 6.))
        np.testing.assert_allclose(base.G_fac.profile, scaled.G_fac.profile)
        for g in (base, scaled):
            np.testing.assert_allclose(g.dVdrho_grid.profile, g.a_minor**3/g.G_fac.profile)
            np.testing.assert_allclose(g.dVdrho.profile, 2*g.volume*self.grid.midpoints)
            np.testing.assert_allclose(g.grho.profile, 1.)

    def test_reinitialization_and_gx_family_guard(self):
        from t3d.flux_models.GX import GX_FluxModel
        g = dict(geo_option='desc', geo_file=QH, desc_index=0)
        scale = dict(enabled=True, B_def='volavgB', volavgB=3., B_mult=2., L_mult=1.5)
        with patch('t3d.Geometry.DescHandler', side_effect=self.table):
            geo = Geometry(dict(geometry=g, rescale=scale), self.grid)
        for _ in range(3):
            self.assertAlmostEqual(geo.volavgB, 6.)
            np.testing.assert_allclose(geo.dVdrho.profile, 2*geo.volume*self.grid.midpoints)
            geo.init_geometry()
        with self.assertRaisesRegex(ValueError, "non-final"):
            GX_FluxModel._geometry_token(geo)
        geo.equilibrium_index = 2
        self.assertIsNotNone(GX_FluxModel._geometry_token(geo))

    def test_desc_io_and_forward_inverse_metadata(self):
        import adios2
        with TemporaryDirectory() as td, patch('t3d.Geometry.DescHandler', side_effect=self.table):
            inp = Input(ROOT/'tests/regression/modular-desc-qh.in')
            cfg = inp.input_dict['framework']
            cfg['geometry'].update(geo_file=str(QH), desc_index=1)
            cfg['time']['N_steps'] = 0
            for inverse in (False, True):
                cfg['inverse']['enabled'] = inverse
                path = Path(td)/('inverse.in' if inverse else 'forward.in')
                inp.write(path)
                engine = TrinityEngine(path)
                result = engine.evolve_profiles()
                meta = engine.geometry.equilibrium_metadata()
                self.assertEqual(meta['desc_index'], 1)
                self.assertEqual(meta['desc_count'], 3)
                with Dataset(path.with_suffix('.inverse.nc' if inverse else '.nc')) as nc:
                    for key, val in meta.items():
                        self.assertEqual(nc.getncattr(key), val)
                if inverse:
                    self.assertEqual(meta, result['equilibrium'])
                    continue
                data = np.load(path.with_suffix('.log.npy'), allow_pickle=True).item()
                self.assertEqual(data['equilibrium'], meta)
                self.assertFalse(hasattr(data['geo_obj'], 'DescHandler'))
                self.assertTrue(hasattr(engine.geometry, 'DescHandler'))
                with adios2.FileReader(str(path.with_suffix('.bp'))) as reader:
                    self.assertEqual(reader.read_attribute('desc_index'), 1)
                    self.assertEqual(reader.read_attribute('geometry_provider'), 'desc')

    def test_vmec_requires_no_desc(self):
        with patch.dict(sys.modules, {'desc': None}):
            g = Geometry({'geometry': dict(geo_option='vmec', geo_file=WOUT)}, self.grid)
            self.assertEqual(g.equilibrium_metadata()['equilibrium_format'], 'vmec_wout')
            with self.assertRaisesRegex(ModuleNotFoundError, 'desc-opt'):
                DescHandler(QH)
