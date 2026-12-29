"""Thermal transport species, independent tags and Mavrin cooling in inverse mode."""
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

import numpy as np

from t3d.Grid import Grid
from t3d.Species import Species
from t3d.TrinityIO import Input
from t3d.trinity_lib import TrinityEngine


class TestIonDefaults(unittest.TestCase):
    def test_default_masses_charges_and_tags(self):
        grid = Grid({})
        expected = {
            'electron': (.000544617021, -1, 'e'), 'hydrogen': (1, 1, 'H'),
            'deuterium': (2, 1, 'D'), 'tritium': (3, 1, 'T'),
            'helium': (4, 2, 'He'), 'helium3': (3, 2, 'He3'), 'helium4': (4, 2, 'He4'),
            'boron': (10.811, 5, 'B'), 'boron11': (11, 5, 'B11'),
            'lithium': (6.94, 3, 'Li'), 'beryllium': (9.0122, 4, 'Be'),
            'nitrogen': (14.007, 7, 'N'), 'argon': (39.95, 18, 'Ar'),
            'xenon': (131.29, 54, 'Xe'), 'tungsten': (183.84, 72, 'W'),
        }
        tags = set()
        for name, defaults in expected.items():
            with self.subTest(name=name):
                sp = Species(dict(type=name), grid)
                self.assertEqual((sp.mass, sp.Z, sp.type_tag), defaults)
                self.assertNotIn(sp.type_tag, tags)
                tags.add(sp.type_tag)

    def test_override_and_custom_species(self):
        grid = Grid({})
        w = Species(dict(type='tungsten', Z=40, mass=184., tag='W40'), grid)
        self.assertEqual((w.mass, w.Z, w.type_tag), (184., 40, 'W40'))
        custom = Species(dict(type='custom_ion', mass=6., Z=3.), grid)
        self.assertEqual((custom.mass, custom.Z, custom.type_tag), (6., 3., 'custom_ion'))
        for props, missing in [(dict(Z=3.), 'mass'), (dict(mass=6.), 'Z')]:
            with self.subTest(props=props), self.assertRaisesRegex(ValueError, 'custom_ion.*'+missing):
                Species(dict(type='custom_ion', **props), grid)

    def test_inverse_thermal_helium_not_fast_alpha(self):
        doc = Input("""
[framework.grid]
N_radial = 5
flux_label = "rminor"
[framework.geometry]
geo_option = "basic"
AspectRatio = 4.0
[framework.rescale]
enabled = true
a_minor = 0.7
Ba = 2.4
[framework.inverse]
enabled = true
particle_species = ["tritium", "helium3", "helium4", "boron11"]
power_species = ["electron", "helium3", "helium4", "boron11"]
[source.builtin]
collisions = false
radiation = true
alpha_heating = false
[flux.builtin.ReLU]
D_neo = 0.0
""")
        # alpha is deliberately a custom species here. Its density must not
        # contribute to the tabulated thermal helium cooling coefficient.
        species = []
        densities = dict(hydrogen=1., tritium=.1, helium3=.01, helium4=.02,
                         boron11=.001, alpha=.005, electron=1.)
        for name, n in densities.items():
            item = dict(type=name, qneut_species=name == 'hydrogen',
                        density=dict(core=n, edge=n, evolve=False),
                        temperature=dict(core=1., edge=1., evolve=False))
            if name == 'alpha':
                item.update(mass=4., Z=2.)
            species.append(item)
        doc.input_dict['framework']['species'] = species
        with TemporaryDirectory() as directory:
            path = Path(directory)/'ions.in'
            doc.write(path)
            engine = TrinityEngine(str(path))
            result = engine.evolve_profiles()
        self.assertEqual(engine.time.step_idx, 0)
        channels = result['channels']
        self.assertEqual(len(channels), 8)
        for name in ('helium3', 'helium4', 'boron11'):
            for kind in ('particle', 'power'):
                self.assertIn((kind, name), channels)
        self.assertIn(('particle', 'tritium'), channels)
        # Mavrin at Te = 1 keV gives log10(L_He / (W m^3)) = -35.551.
        expected = -1.e-6 * 1.e20 * (.01+.02)*1.e20 * 10.**(-35.551)
        np.testing.assert_allclose(channels['power', 'electron']['radiation'], expected, rtol=1.e-12)
        np.testing.assert_array_equal(channels['power', 'electron']['alpha'], 0.)
