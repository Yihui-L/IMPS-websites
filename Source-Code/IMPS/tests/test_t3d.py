"""Template-level tests. Run t3d_parity.py separately for solver-level parity."""
from pathlib import Path
import tomllib
import unittest

import numpy as np

from imps.t3d import DEFAULT_TREE, _load_template, _prepare, _render


class TransportTemplate(unittest.TestCase):
    def load(self, name):
        return _load_template(DEFAULT_TREE / "tests/regression" / name, DEFAULT_TREE)

    def test_native_formats_preserve_physics(self):
        flat = self.load("test-w7x-relu.in")
        modular = self.load("modular-w7x-relu.in")
        for data in (flat, modular):
            _prepare(data, Path("wout.updated.nc"), None)
            self.assertEqual(data["geometry"]["geo_file"], "wout.updated.nc")
            self.assertFalse(data["geometry"]["evolve_equilibrium"])
            self.assertEqual(data, tomllib.loads(_render(data)))
        for field in ("model", "species", "time"):
            self.assertEqual(flat[field], modular[field])
        for key in ("collisions", "alpha_heating", "radiation", "turbulent_exchange"):
            self.assertEqual(flat["physics"][key], modular["physics"][key])

    def test_inverse_is_not_steady_transport(self):
        data = self.load("modular-w7x-relu.in")
        data["inverse"] = {"enabled": True}
        with self.assertRaisesRegex(ValueError, "Inverse"):
            _prepare(data, Path("wout.nc"), None)

    def test_manual_warm_start_uses_fraction_of_edge(self):
        data = self.load("modular-w7x-relu.in")
        rho = np.linspace(0.7 / 17, 0.7, 9)
        Ti = np.linspace(2.5, 0.8, 9)
        warm = dict(species=["electron", "hydrogen"], rho=rho, T=np.stack([Ti+1, Ti]))
        _prepare(data, Path("wout.nc"), warm)
        ion, electron = data["species"]
        self.assertNotIn("profstr", electron["temperature"])
        x, t = ion["temperature"]["profstr"].split(";")
        np.testing.assert_allclose(np.fromstring(x, sep=" "), rho/0.7)
        np.testing.assert_array_equal(np.fromstring(t, sep=" "), Ti)
