import unittest

import numpy as np

from t3d.flux_models.ReLU import ReLU_FluxModel
from tests.unit.test_discrete_jacobian import fixture, finite_column


class TestForwardReLU(unittest.TestCase):
    def test_reject_invalid_inputs(self):
        sp, geo, _, _ = fixture(evolve_density=False)
        for value in (np.nan, np.inf, -1.):
            with self.assertRaises(ValueError):
                ReLU_FluxModel({'D_neo': value}, sp.grid, None)
            sp.electron.p_relu_critical_gradient0 = value
            with self.assertRaises(ValueError):
                ReLU_FluxModel({}, sp.grid, None).compute_fluxes(sp, geo, sp.norms)

    def test_explicit_background_pressure_and_reset(self):
        sp, geo, physics, solver = fixture(evolve_density=False)
        for s in sp.get_species_list():
            s.p_relu_flux_slope = 0.
        models = [ReLU_FluxModel({'D_neo': d, 'label': str(d)}, sp.grid, None)
                  for d in (.25, .75)]

        def full_residual():
            sp.clear_fluxes()
            for model in models:
                model.compute_fluxes(sp, geo, sp.norms)
            physics.compute_sources(sp, geo, sp.norms)
            return solver.spatial_residual(sp)

        full_residual()
        jac = solver.psimat(sp)
        for k in (0, 4, 7, 10, 16):
            np.testing.assert_allclose(jac[:, k], finite_column(sp, full_residual, k),
                                       rtol=2e-6, atol=2e-6)
        self.assertEqual(sp.relu_diffusivity, 1.)
