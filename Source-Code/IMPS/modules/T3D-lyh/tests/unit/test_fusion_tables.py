"""Regression tests for the bundled fusion cross sections and their units."""

from io import StringIO
import unittest
from unittest.mock import patch

import numpy as np

from t3d.Physics import Physics, Xsec, xs_names


class TestFusionTables(unittest.TestCase):
    def test_all_tables_keep_last_sample(self):
        # The 100 MeV grid endpoint lies above every table. np.interp holds
        # the last value there, so a discarded final row changes this check.
        final_barns = {
            'D-T': 0.027062, 'D-D_a': 0.074896, 'D-D_b': 0.082559,
            'D-3He': 0.16148, 'p-B': 0.197400, 'T-T': 0.017183,
            'T-3He_a': 0.041028, 'T-3He_b': 0.032280, '3He-3He': 0.112871,
        }
        self.assertEqual(set(final_barns), set(xs_names))
        for reaction, barns in final_barns.items():
            with self.subTest(reaction=reaction):
                table = Xsec.read_xsec(xs_names[reaction])
                self.assertTrue(np.all(np.isfinite(table.xs)))
                self.assertTrue(np.all(table.xs >= 0))
                self.assertAlmostEqual(table.xs[-1] / 1e-28, barns, places=12)

    def test_lab_energy_preserves_masses(self):
        table = Xsec.read_xsec(xs_names['D-T'], CM=False)
        self.assertEqual((table.m1, table.m2), (3.016, 2.014))
        self.assertAlmostEqual(table.mr, 3.016 * 2.014 / (3.016 + 2.014))
        # 1 keV in the laboratory is the raw table's 0.001 MeV sample.
        np.testing.assert_allclose(table.xs[0] / 1e-28, 1.0268e-15, rtol=1e-12, atol=0)

    def test_endf_exponent_and_centre_of_mass(self):
        table = Xsec.read_xsec(xs_names['T-3He_b'])
        # Equal masses give 1 keV in the CM at 0.002 MeV in the laboratory.
        np.testing.assert_allclose(table.xs[0] / 1e-28, 2.8141e-31, rtol=1e-12, atol=0)
        total = table + Xsec.read_xsec(xs_names['T-3He_a'])
        self.assertTrue(np.all(np.isfinite(total.xs)))

    def test_dt_reactivity(self):
        # Bosch & Hale (1992) D-T fit at 10 keV, in m^3/s. The bundled
        # ENDF data are an independent evaluation, so allow a small difference.
        table = Xsec.read_xsec(xs_names['D-T'])
        rate = Physics.get_reactivity(None, table, np.array([10.0]))
        np.testing.assert_allclose(rate * 1e-6, 1.136165e-22, rtol=2e-3, atol=0)

    @patch('t3d.Physics.importlib.resources.files')
    def test_invalid_samples_are_rejected(self, files):
        for row in ['0.002 bad', '0.002 nan', '0.002 -1', '0.001 3', '0.0005 2']:
            with self.subTest(row=row):
                files.return_value.joinpath.return_value.open.return_value = StringIO(
                    f'0.001 1\n{row}\n0.003 4\n//\n')
                with self.assertRaisesRegex(ValueError, 'D_T_-_a_n.txt:2:'):
                    Xsec.read_xsec(xs_names['D-T'])
