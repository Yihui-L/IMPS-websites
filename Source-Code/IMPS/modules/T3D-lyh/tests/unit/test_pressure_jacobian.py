"""Compare both pressure paths to independent two-sided residual probes."""
import os
from types import SimpleNamespace
import unittest

import numpy as np

from t3d.Grid import Grid
from t3d.Profiles import FluxProfile, GridProfile
from t3d.Solver import TransportSolver
from t3d.Species import SpeciesDict
from t3d.flux_models.ReLU import ReLU_FluxModel
from tests.unit.test_discrete_jacobian import fixture


def problem(n, two, limiter):
    _, _, physics, _ = fixture(evolve_density=False, collisions=True)
    grid = Grid({'grid': {'N_radial': n}})
    sp = SpeciesDict({'species': [
        {'type': 'hydrogen', 'density': {'evolve': False}},
        {'type': 'electron', 'density': {'evolve': False}, 'temperature': {'evolve': two}}
    ]}, grid)
    sp.norms = SimpleNamespace(t_ref=.043)
    geo = SimpleNamespace(G_fac=GridProfile(1.1-grid.rho, grid),
                          area=FluxProfile(2.*grid.midpoints, grid), Btor=2.7)
    physics.grid, physics.geo, physics.norms = grid, geo, sp.norms
    for s in sp.get_species_list():
        s.norms = sp.norms
        s.n_prof = GridProfile(.35-.04*grid.rho, grid)
        s.n_init = GridProfile(s.n_prof.profile, grid)
        s.T_init = GridProfile((5. if s is sp.electron else 1.)-.42*grid.rho**2, grid)
        s.p_prof = s.n()*s.T_init
    if limiter:
        sp.ref_species.p().profile[2] *= 20
    sp.clear_fluxes()
    ReLU_FluxModel({'D_neo': .21}, grid, None).compute_fluxes(sp, geo, sp.norms)
    if two:
        sp.electron.dqflux_dkT['hydrogen'] = FluxProfile(.7+grid.midpoints, grid)
    physics.compute_sources(sp, geo, sp.norms)
    return sp, TransportSolver(grid, sp, geo, physics)


class TestPressureJacobian(unittest.TestCase):
    def check_backend(self, backend):
        for n, two, limited in [(3, False, False), (4, True, False),
                                (9, True, True), (17, True, False), (33, False, False)]:
            with self.subTest(n=n, two=two, limited=limited):
                sp, solver = problem(n, two, limited)
                y = sp.get_vec_from_profs()
                solver.jacobian_backend = backend
                first = solver.psimat(sp)
                snapshot = first.copy()
                for factor in (1., 1.01):
                    sp.ref_species.p().profile[:-1] *= factor
                    jac = solver.psimat(sp)
                    ref = solver._reference_psimat(sp)
                    self.assertEqual(solver.active_backend, backend)
                    self.assertEqual(jac.dtype, np.float64)
                    np.testing.assert_allclose(jac, ref, rtol=3e-6, atol=3e-6)
                    np.testing.assert_array_equal(jac[n-1::n], 0.)
                    np.testing.assert_array_equal(jac[:, n-1::n], 0.)
                np.testing.assert_array_equal(first, snapshot)
                sp.get_profs_from_vec(y)
                solver.external_source_jacobian = np.eye(y.size)*.2
                np.testing.assert_allclose(solver.psimat(sp), first-.2*np.eye(y.size), atol=1.e-12)

    def test_numpy(self):
        self.check_backend('numpy')

    @unittest.skipUnless(os.getenv('T3D_TEST_WARP') == '1', 'Set T3D_TEST_WARP=1 on a CUDA host')
    def test_warp(self):
        self.check_backend('warp')

    def test_dispatch(self):
        for key, value in [('jacobian_backend', 'nump'), ('warp_device', 'cpu')]:
            with self.assertRaises(ValueError):
                Grid({'grid': {key: value}})
        sp, _, _, solver = fixture()
        solver.psimat(sp)
        self.assertEqual(solver.active_backend, 'reference')
        solver.jacobian_backend = 'warp'
        with self.assertRaisesRegex(ValueError, 'fixed densities'):
            solver.psimat(sp)
