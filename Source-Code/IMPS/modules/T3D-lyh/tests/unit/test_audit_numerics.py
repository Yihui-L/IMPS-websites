"""Independent geometry, flux and time checks for both T3D paths."""
import os
import sys
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace
from unittest.mock import Mock, patch

import numpy as np
from netCDF4 import Dataset

from t3d.Geometry import Geometry
from t3d.Grid import Grid
from t3d.Profiles import FluxProfile, GridProfile
from t3d.Time import Time
from t3d.flux_models.ReLU import ReLU_FluxModel
from t3d.geometry_models.DESC import DescHandler
from t3d.geometry_models.VMEC import VmecReader, VmecRunner
from tests.unit.test_discrete_jacobian import fixture, finite_column
from tests.unit import test_numeric_constraints as constraints


WOUT = Path(__file__).resolve().parents[1] / 'data' / 'wout_w7x.nc'


class TestGridAndTime(unittest.TestCase):
    def test_scalar_and_switch_contracts(self):
        for edge in (True, [0.7], '0.7', 5e-324):
            with self.assertRaises(ValueError):
                Grid({'grid': {'rho_edge': edge}})
        for options in ({'use_SI': 'false'}, {'dtau': True}, {'alpha': False},
                        {'newton_threshold': [0.01]}, {'rms_converged': True}):
            with self.subTest(options=options), self.assertRaises(ValueError):
                Time({'time': options})
        t = Time({'time': {'use_SI': True, 'dtau': 1.e-250}})
        with self.assertRaises(ValueError):
            t.normalize_inputs(1.e250)
        self.assertEqual(t.dtau, 1.e-250)

    def test_variable_step_exact_quadratic(self):
        t = Time({'time': {'dtau': .2, 'use_SI': True}})
        t.normalize_inputs(.5)
        t.dtau_previous_accepted = .7
        x = np.array([t.dtau, 0., -t.dtau_previous_accepted])
        coef = np.array([t.d1(3), t.d0(3), t.dm1(3)])
        self.assertAlmostEqual(coef @ (2*x*x-3*x+4), 4*t.dtau-3)

    def test_polynomial_gradients(self):
        for n in (3, 4, 11):
            g = Grid({'grid': {'N_radial': n}})
            f = GridProfile(1.+g.rho**2, g)
            for fn in (f.gradient_4pt, f.gradient_5pt, f.gradient_as_FluxProfile):
                grad = fn()
                np.testing.assert_allclose(grad.profile, 2.*grad.rho, atol=1.e-12)
            np.testing.assert_allclose(f.toFluxProfile().profile, 1.+g.midpoints**2, atol=1.e-14)

    def test_signed_flux_and_positive_metric_have_different_limiters(self):
        sp, _, _, _ = fixture()
        f = FluxProfile([1., 6., 1., 1., 1., 1., 4., 1.], sp.grid)
        self.assertTrue(np.all(f.toGridProfile().profile > 0))
        signed = f.toGridProfile(positive=False).profile
        self.assertEqual(signed[0], 0.)
        self.assertLess(signed[-1], 0.)
        s = sp[sp.n_evolve_keys[0]]
        s.prescribed_fluxes['file'] = (f, f)
        for fn in (s.Fn_grid, s.Fp_grid):
            np.testing.assert_array_equal(fn(sp.ref_species, None, 'file').profile, signed)


class TestGeometryAudit(unittest.TestCase):
    def test_half_cell_and_flux_quadratures(self):
        for n in (3, 5, 19):
            g = Grid({'grid': {'N_radial': n, 'rho_edge': .71}})
            geo = Geometry({'geometry': {'AspectRatio': 5.},
                            'rescale': {'enabled': True, 'a_minor': 1.7}}, g)
            f = GridProfile(1., g)
            self.assertAlmostEqual(geo.line_integrate(f), geo.a_minor*g.rho_edge)
            full = geo.volume_integrate(f, profile=True)
            active = geo.volume_integrate(f, profile=True, active=True)
            np.testing.assert_allclose(full.profile, geo.volume*np.r_[g.midpoints, g.rho_edge]**2)
            np.testing.assert_allclose(full.profile[:-1], active.profile[:-1])
            self.assertAlmostEqual(active[-1], geo.volume*g.midpoints[-1]**2)
            faces = geo.volume_integrate(FluxProfile(1., g), profile=True)
            np.testing.assert_allclose(faces.profile, geo.volume*g.midpoints**2)
            other = GridProfile(1., Grid({'grid': {'N_radial': n}}))
            for fn in (geo.line_integrate, geo.line_average):
                with self.assertRaises(ValueError):
                    fn(other)

    def test_geometry_validation_precedes_external_jobs(self):
        g = Grid({})
        prep = Mock()
        models = SimpleNamespace(get_models_list=lambda: [SimpleNamespace(make_booz=prep)])
        for settings in ({'L_def': 'majro'}, {'L_def': 'major'}, {'B_def': 'vmecB0'},
                         {'B_mult': True}, {'L_mult': -1.}, {'L_mult': 0.}, {'B_mult': [2]}):
            with self.subTest(settings=settings), self.assertRaises(ValueError):
                Geometry({'geometry': {'geo_option': 'vmec', 'geo_file': str(WOUT)},
                          'rescale': dict(settings, enabled=True)}, g, models)
        prep.assert_not_called()
        for key in ('import', 'desc_use_vmec_format', 'update_equilibrium', 'evolve_equilibrium'):
            with self.assertRaises(ValueError):
                Geometry({'geometry': {key: 'false'}}, g)
        cfg = {'geometry': {'AspectRatio': 5.},
               'rescale': {'enabled': True, 'a_minor': 2., 'R_major': 15., 'L_def': 'major'}}
        self.assertEqual(Geometry(cfg, g).a_minor, 3.)

    def test_positive_hollow_integrand_never_gives_negative_axis_volume(self):
        g = Grid({})
        geo = Geometry({}, g)
        f = GridProfile(g.rho**2, g)
        total = geo.volume_integrate(f, profile=True, interpolate=True)
        self.assertGreater(total[0], 0.)
        self.assertTrue(np.all(np.diff(total.profile) > 0))

    def test_geqdsk_reference_scales(self):
        g = Grid({'grid': {'flux_label': 'rminor'}})
        def provide(geo):
            geo.Btor_eq, geo.a_minor_eq, geo.R_major_eq = 2., .5, 4.
            geo.area, geo.grho = FluxProfile(g.midpoints, g), FluxProfile(1., g)
        model = SimpleNamespace(get_gx_eqdsk_geometry=provide)
        geo = Geometry({'geometry': {'geo_option': 'geqdsk'},
                        'rescale': {'enabled': True, 'B_mult': 2., 'L_mult': 3.}},
                       g, SimpleNamespace(get_models_list=lambda: [model]))
        self.assertEqual((geo.B0, geo.Btor, geo.R_major), (4., 4., 6.))
        np.testing.assert_allclose(geo.B_ref.profile, 4.)
        np.testing.assert_allclose(geo.a_ref.profile, 1.5)

    def test_desc_flux_reference_does_not_depend_on_local_axis_field(self):
        # Use an actual signed VMEC flux and radius to exercise the conversion.
        vmec = VmecReader(WOUT)
        values = {'S(r)': vmec.area, 'V_r(r)': vmec.dVdrho, '|B|': [9.],
                  '<|B|>': [3.], 'iota': [.7], 'a': vmec.aminor, 'R0': vmec.Rmajor,
                  'V': vmec.volume, '<|B|>_rms': vmec.volavgB}
        eq = SimpleNamespace(NFP=vmec.nfp, compute=lambda key, **kw:
                             {k: values[k] for k in (key if isinstance(key, list) else [key])})
        desc = DescHandler.__new__(DescHandler)
        desc.desc_grid = desc.rho = vmec.rho
        with patch.dict(sys.modules, {'desc.grid': SimpleNamespace(LinearGrid=Mock())}):
            for sign in (1., -1.):
                eq.Psi = sign*vmec.phi[-1]
                desc.get_geometry(eq)
                self.assertAlmostEqual(desc.B_ref, vmec.Ba_vmec)
                self.assertEqual(desc.B0, 3.)
            eq.Psi = 0.
            with self.assertRaises(ValueError):
                desc.get_geometry(eq)

    def test_vmec_lambda_full_mesh_and_multiple_windings(self):
        vmec = VmecReader(WOUT)
        j, zeta = vmec.ns//2, .32
        lmns = .5*(vmec.lmns[j]+vmec.lmns[j+1])
        for target in (-11., -4., 0., 1.5, 6., 9., 16.):
            theta = vmec.invertTheta(target, zeta, s_idx=j)
            value = lmns @ np.sin(vmec.xm*theta-vmec.xn*zeta)
            self.assertAlmostEqual(theta+value, target, places=12)
            self.assertAlmostEqual(vmec.getLambda(theta, zeta, j), value)
        x, y, z = vmec.getSurfaceMesh(full_torus=True, s_idx=j)
        self.assertEqual(x.shape, vmec.Lambda.shape)
        np.testing.assert_allclose(vmec.Lambda[:10], vmec.Lambda[10:20])

    def test_simple_torus_recomputes_geometry_and_saved_cloud(self):
        vmec = VmecReader(WOUT)
        R, a = 5., .7
        vmec.overwrite_simple_torus(R, a)
        np.testing.assert_allclose(vmec.area, 4*np.pi**2*R*a*vmec.rho, atol=1.e-13)
        np.testing.assert_allclose(vmec.dVdrho, 4*np.pi**2*R*a**2*vmec.rho)
        self.assertEqual(vmec.getLambda(.5, .3), 0.)
        vmec.get_surface(-1, save_cloud=True)
        self.assertEqual(len(vmec.A_cloud), 1)
        self.assertEqual(len(vmec.r_cloud), 1)

    def test_corrupt_wout_rejected_before_surface_quadrature(self):
        with Dataset(WOUT) as raw:
            cases = {'ier_flag': np.array([2]), 'phi': np.zeros(len(raw.variables['phi'])),
                     'gmnc': np.array(raw.variables['gmnc'][:]), 'lmns': np.zeros((2, 2))}
            cases['gmnc'][2, 0] *= -1
            for key, bad in cases.items():
                fake = Mock(variables={**raw.variables, key: bad})
                with self.subTest(key=key), patch('netCDF4.Dataset', return_value=fake):
                    with self.assertRaises(ValueError):
                        VmecReader('unused.nc')
                fake.close.assert_called_once()

    def test_high_mode_area_quadrature_uses_same_angles_on_both_paths(self):
        v = VmecReader.__new__(VmecReader)
        v.ns, v.nfp, v.warp_device = 2, 5, None
        v.xm, v.xn = np.array([0., 1., 32.]), np.zeros(3)
        v.rmnc = np.array([[5., 0., 0.], [5., 1., .02]])
        v.zmns = np.array([[0., 0., 0.], [0., 1., 0.]])
        v.dVdrho = np.array([0., 1.])
        v.compute_area_grad_rho(N_theta=32)
        alias = v.area[-1]
        v.compute_area_grad_rho(N_theta=1024)
        fine = v.area[-1]
        self.assertGreater(abs(alias/fine-1), .04)
        v.compute_area_grad_rho()
        self.assertLess(abs(v.area[-1]/fine-1), 5.e-5)
        # Verify the GPU dispatch contract without emulating GPU arithmetic.
        v.xn[-1] = 20*v.nfp
        v.compute_area_grad_rho()
        expected = v.area_quadrature
        self.assertEqual(expected, (129, 81))
        capture = Mock(return_value=np.ones((v.ns, np.prod(expected))))
        v.warp_device = "cuda:0"
        with patch.dict(sys.modules, {'t3d.geometry_models._warp_area': SimpleNamespace(area_elements=capture)}):
            v.compute_area_grad_rho()
        _, theta, phi = capture.call_args.args
        np.testing.assert_allclose(theta, np.arange(129)*2*np.pi/129)
        np.testing.assert_allclose(phi, np.arange(81)*2*np.pi/(81*v.nfp))

    def test_vmec_runner_isolates_one_output_and_refuses_stale_results(self):
        comm = SimpleNamespace(rank=0, bcast=lambda v, root: v, py2f=lambda: 1)
        def run(*args):
            Path('wout_case.nc').touch()
        modules = {'mpi4py': SimpleNamespace(MPI=SimpleNamespace(COMM_WORLD=comm)),
                   'vmec': SimpleNamespace(runvmec=Mock(side_effect=run))}
        with TemporaryDirectory() as root, patch.dict(sys.modules, modules):
            cwd = os.getcwd()
            os.chdir(root)
            try:
                path = Path('output directory')
                cfg = Path('input.case')
                cfg.write_text('&indata\n nfp = 5\n/\n')
                unrelated = Path('case.notes')
                unrelated.touch()
                runner = VmecRunner(cfg, SimpleNamespace(path=path))
                runner.run(cfg)
                self.assertTrue((path / 'wout_case.nc').is_file())
                self.assertTrue(unrelated.is_file())
                self.assertTrue(cfg.is_file())
                with self.assertRaisesRegex(RuntimeError, "already exists"):
                    runner.run(cfg)
                modules['vmec'].runvmec.assert_called_once()
            finally:
                os.chdir(cwd)


class TestTransportAudit(unittest.TestCase):
    def test_projected_density_jacobian_and_limited_face(self):
        for steep in (False, True):
            sp, geo, _, solver = constraints.TestFaceChargeConstraints().make_mixture(steep)
            for s in sp.get_species_list():
                s.p_relu_critical_gradient0 = s.p_relu_critical_gradient1 = 0.
                s.p_relu_flux_slope = .6
            models = [ReLU_FluxModel({'D_neo': d, 'label': str(d)}, sp.grid, None)
                      for d in (.08, .13)]

            def rhs():
                sp.clear_fluxes()
                for m in models:
                    m.compute_fluxes(sp, geo, sp.norms)
                return solver.spatial_residual(sp)

            rhs()
            jac = solver.psimat(sp)
            for col in (0, 1, 4, 12, 15):
                with self.subTest(steep=steep, col=col):
                    np.testing.assert_allclose(jac[:, col], finite_column(sp, rhs, col),
                                               rtol=3.e-7, atol=4.e-6)
            self.assertTrue(sp.relu_coupling)
            sp.clear_fluxes()
            self.assertFalse(sp.relu_coupling)

    def test_reference_jacobian_ignores_constant_auxiliary_offset(self):
        sp, geo, physics, solver = fixture(collisions=True)
        jac = solver.psimat(sp)
        self.assertGreater(np.max(np.abs(jac)), 0.)
        for item in sp.get_species_list():
            item.Sp_labeled['aux'] = GridProfile(1.e25, sp.grid)
        np.testing.assert_allclose(solver.psimat(sp), jac)
        self.assertEqual(sp.electron.Sp_labeled['aux'][0], 1.e25)

    def test_relu_scalar_inputs_and_finite_response(self):
        sp, geo, _, _ = fixture()
        for name in ('D_neo', 'noise', 'power'):
            for bad in (True, [1.], '1.'):
                with self.assertRaises(ValueError):
                    ReLU_FluxModel({name: bad}, sp.grid, None)
        sp.electron.p_relu_critical_gradient0 = 0.
        sp.electron.p_relu_flux_slope = 1.
        sp.electron.p().profile[-2] = 1.e3
        with self.assertRaises(FloatingPointError):
            ReLU_FluxModel({'power': 1000}, sp.grid, None).compute_fluxes(sp, geo, sp.norms)
        self.assertFalse(sp.electron.qflux_labeled)
