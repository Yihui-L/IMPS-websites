"""Acceptance, feedback and derivative dispatch in the transport driver."""
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import Mock, patch

import numpy as np

from t3d.TrinityIO import Input
from t3d.trinity_lib import TrinityEngine
from tests.unit.test_transport_certification import run_setup

TESTS = Path(__file__).resolve().parents[1]


@patch("t3d.trinity_lib.check_for_stop_file", return_value=False)
class TestDriverAudit(unittest.TestCase):
    def setUp(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.doc = Input(TESTS/"regression/modular-file-balance.in")
        self.data = self.doc.input_dict
        self.frame = self.data["framework"]
        self.frame["time"].update(N_steps=6, t_max=.15)
        self.frame["solver"]["rms_converged"] = 1.e-10
        for name in ("source", "flux"):
            reader = self.data[name]["file"]
            reader["file"] = str(TESTS.parent/reader["file"])

    def engine(self, name="case"):
        p = self.root/(name + ".in")
        self.doc.write(p)
        return TrinityEngine(p)

    def test_explicit_and_snapshot_need_no_builtin_gradient_probes(self, stop):
        self.data["flux"] = {"builtin": {"ReLU": {}, "RR": {}}}
        self.frame["species"][0].update(abs_step=0., rel_step=0.)
        self.frame["solver"]["rms_converged"] = 0.
        for alpha, steps in ((0., 1), (1., 0)):
            self.frame["time"].update(alpha=alpha, N_steps=steps, dtau=1.e-6)
            e = self.engine("explicit" if steps else "snapshot")
            with patch.object(e.solver, "psimat", side_effect=AssertionError("unexpected Jacobian")):
                e.evolve_profiles()
            self.assertEqual(e.time.step_idx, steps)
            self.assertTrue(e.time.diagnostics_current)
            for item in e.species.get_species_list():
                self.assertIn("RR", item.qflux_labeled)
                self.assertIn("ReLU", item.qflux_labeled)
        for alpha in (.5, 1.):
            self.frame["time"].update(alpha=alpha, N_steps=1)
            with self.assertRaisesRegex(ValueError, "gradient probe"):
                self.engine("implicit"+str(alpha)).evolve_profiles()

    def test_zero_newton_tolerance_accepts_exact_zero_without_enabling_steady_exit(self, stop):
        self.frame["time"].update(N_steps=1, max_timestep_retries=0)
        self.frame["solver"].update(rms_converged=0., newton_threshold=0., newton_tolerance=0.)
        e = self.engine()
        initial = e.solver.y_curr.copy()
        e.evolve_profiles()
        self.assertEqual(e.time.step_idx, 1)
        self.assertEqual(e.time.rms, 0.)
        np.testing.assert_array_equal(e.solver.y_curr, initial)

    def test_zero_reused_defect_accepts_at_zero_tolerance(self, stop):
        e, probe = run_setup([0., 0.], certify=False, lag=True, N_steps=1,
                             max_timestep_retries=0, max_newton_iter=1, rms_converged=0.,
                             newton_threshold=0., newton_tolerance=0.)
        e.evolve_profiles()
        self.assertEqual(e.time.step_idx, 1)
        self.assertEqual(probe.modes, ["normal", "diagnostic"])

    def test_first_steady_profile_still_applies_feedback_after_acceptance(self, stop):
        self.frame["feedback"] = dict(update_edge=True, p_threshold_ratio=1.01,
                                      p_edge_multiplier=1.1, T_edge_max=2.2)
        self.frame["time"]["N_steps"] = 1
        e = self.engine()
        before = e.species["hydrogen"].T()[-1]
        e.evolve_profiles()
        self.assertEqual(e.time.step_idx, 1)
        self.assertAlmostEqual(e.species["hydrogen"].T()[-1], 1.1*before)
        self.assertIsNone(e.time.dtau_previous_accepted)
        self.assertEqual(e.time.arrival_order, 0)
        np.testing.assert_array_equal(e.solver.y_curr, e.species.get_vec_from_profs())

    def test_no_advance_does_not_apply_feedback(self, stop):
        self.frame["time"]["N_steps"] = 0
        self.frame["feedback"] = dict(update_edge=True, p_threshold_ratio=1.01)
        self.data["source"]["builtin"]["feedback"] = dict(update_source=True)
        e = self.engine()
        profiles, auxiliary = e.solver.y_curr.copy(), e.species.Paux.profile.copy()
        e.evolve_profiles()
        np.testing.assert_array_equal(e.solver.y_curr, profiles)
        np.testing.assert_array_equal(e.species.Paux.profile, auxiliary)

    def test_balanced_flux_does_not_hide_pending_source_control(self, stop):
        # PowerBalance remains steady for every auxiliary amplitude.
        self.data["flux"] = {"builtin": {"PowerBalance": {}}}
        self.data["source"]["builtin"]["feedback"] = dict(
            update_source=True, p_up_multiplier=1.1, p_aux_max_MW=2.)
        for alpha in (0., 1.):
            self.frame["time"]["alpha"] = alpha
            e = self.engine("feedback"+str(alpha))
            calls = []
            original = type(e.species).update_source

            def feedback(species, physics, geo):
                calls.append(e.time.step_idx)
                return original(species, physics, geo)

            with patch.object(type(e.species), "update_source", feedback):
                e.evolve_profiles()
            # 1.73326 -> 1.90659 -> 2.0 -> 2.0 MW, then early termination.
            self.assertEqual(calls, [1, 2, 3])
            self.assertEqual(e.time.step_idx, 3)
            power = e.geometry.volume_integrate(e.species.Paux, active=True)*e.norms.P_ref_MWm3
            self.assertAlmostEqual(power, 2.)

    def test_certification_requires_an_unchanged_controller_on_verification_step(self, stop):
        e, _ = run_setup([0.]*12, N_steps=5)
        e.physics.update_edge = True
        e.species.update_edge = Mock(side_effect=[False, True, False, False])
        e.evolve_profiles()
        self.assertTrue(e.time.steady_certified)
        self.assertEqual(e.time.step_idx, 4)
        self.assertEqual(e.species.update_edge.call_count, 4)
