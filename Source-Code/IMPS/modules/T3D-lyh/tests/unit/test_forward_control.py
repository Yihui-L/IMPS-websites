"""Check that the output of a forward run belongs to the recorded profiles."""
import unittest
from unittest.mock import patch

import numpy as np
from netCDF4 import Dataset

from t3d.trinity_lib import TrinityEngine
from tests.unit import test_imported_flux


@patch("t3d.trinity_lib.check_for_stop_file", return_value=False)
class TestForwardControl(unittest.TestCase):
    def make_engine(self):
        # Two implicit steps, a nonuniform prescribed heat and particle flux
        # and a fixed edge. No external calculation is needed.
        case = test_imported_flux.TestImportedFlux()
        case.setUp()
        self.addCleanup(case.doCleanups)
        case.save_table()
        return TrinityEngine(str(case.ascii_case()))

    def test_interrupted_run_checkpoints_accepted_state(self, stop):
        engine = self.make_engine()
        original = engine._evaluate_transport_terms
        initial = engine.species['hydrogen'].p().profile.copy()

        def fail_on_next_step(mode):
            if engine.time.step_idx == 1:
                raise RuntimeError("interrupted after first acceptance")
            original(mode)

        engine._evaluate_transport_terms = fail_on_next_step
        with self.assertRaisesRegex(RuntimeError, "interrupted after first acceptance"):
            engine.evolve_profiles()
        current = engine.species['hydrogen'].p().profile
        self.assertFalse(np.array_equal(initial, current))
        with Dataset(engine.logger.nc_save) as data:
            group = data['time']
            self.assertEqual(group['t_step_idx'][-1], 1)
            self.assertEqual(group['t_iter_idx'][-1], 0)
            self.assertEqual(group['t'][-1], engine.time.time)
            np.testing.assert_array_equal(data['species']['p_H'][-1], current)
            self.assertEqual(group['t_diagnostics_valid'][-1], 0)
            self.assertTrue(np.isnan(group['t_steady_rms'][-1]))
            self.assertTrue(np.all(np.isnan(data['species']['Q_MW_H'][-1])))
        record = np.load(engine.logger.f_save, allow_pickle=True).item()
        self.assertEqual(record['t_step_idx'][-1], 1)
        np.testing.assert_array_equal(record['p_H'][-1], current)

    def test_final_residual_uses_terminal_profiles_without_duplicate_checkpoint(self, stop):
        engine = self.make_engine()
        engine.evolve_profiles()
        state = engine.species.get_vec_from_profs()
        residual = engine.solver.spatial_residual(engine.species)
        expected = engine.solver.profile_rms(residual, state)
        self.assertGreater(expected, 0.)
        self.assertAlmostEqual(engine.time.steady_rms, expected, places=13)
        with Dataset(engine.logger.nc_save) as data:
            group = data['time']
            self.assertEqual(group['t_diagnostics_valid'][-1], 1)
            self.assertEqual(group['t_steady_certified'][-1], 0)
            self.assertAlmostEqual(group['t_steady_rms'][-1], expected, places=13)
            self.assertTrue(np.isnan(group['t_implicit_rms'][-1]))
            # Checkpoint-only rows must not leak into the final history.
            accepted = group['t_step_idx'][:][group['t_iter_idx'][:] == 0]
            np.testing.assert_array_equal(accepted, [0, 1, 2])
