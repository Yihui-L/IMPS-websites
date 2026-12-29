"""Regression tests for grouped TOML documented in the T3D-lyh manual."""
import io
import unittest
from contextlib import redirect_stdout
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from netCDF4 import Dataset

from t3d.TrinityIO import Input, tomllib
from t3d.trinity_lib import TrinityEngine


CASES = Path(__file__).resolve().parents[1]/'regression'


class TestInputModules(unittest.TestCase):
    def test_framework_is_split_by_function(self):
        cfg = Input("""
[framework.grid]
N_radial = 9
[framework.time]
dtau = 0.02
[framework.solver]
max_newton_iter = 5
rms_converged = 1e-7
[framework.acceleration]
warp_device = 'cuda:2'
jacobian_backend = 'warp'
vmec_area_backend = 'numpy'
desc_device = 'cpu'
[framework.output]
n_write = 4
[framework.feedback]
scale_density_to = 'sudo_vol'
update_edge = true
[source.builtin]
collisions = false
alpha_heating = false
Zeff = 1.25
[source.builtin.feedback]
update_source = true
Q_threshold_low = 0.4
""")
        d = cfg.resolve().parameters
        self.assertEqual(d['time'], dict(dtau=.02, max_newton_iter=5, rms_converged=1e-7))
        self.assertEqual(d['grid'], dict(N_radial=9, warp_device='cuda:2', jacobian_backend='warp'))
        self.assertEqual(d['geometry'], dict(desc_device='cpu', vmec_area_backend='numpy'))
        self.assertEqual(d['physics'], dict(alpha_heating=False, collisions=False,
                                            scale_density_to='sudo_vol', Zeff=1.25))
        self.assertEqual(d['time_dependence'], dict(update_edge=True, update_source=True, Q_threshold_low=.4))
        self.assertEqual(d['log']['n_write'], 4)
        self.assertNotIn('source', d)

    def test_named_programs_and_toml_roundtrip(self):
        cfg = Input("""
[[flux.program.GX]]
label = "ITG"
gx_template = "ion.in"
gpus_per_gx = 2
[[flux.program.GX]]
label = "ETG"
gx_template = "electron.in"
[flux.program.GS2-QL]
nproc = 6
nn = [3, 4]
[flux.program.NEO]
neo_template = "input.neo"
[flux.program.KNOSOS]
DIRDB = "database"
[flux.program.SFINCS]
sfincs_check_interval = 8
[flux.builtin.RR]
alpha_rr = 0.8
[source.program.BEAMS3D]
particle_source = false
beams3d_template = "input.beam"
""")
        d = cfg.resolve().parameters
        self.assertEqual([m['model'] for m in d['model']],
                         ['GX', 'GX', 'GS2-QL', 'NEO', 'KNOSOS', 'SFINCS', 'RR'])
        self.assertEqual(d['model'][1], dict(model='GX', label='ETG', gx_template='electron.in'))
        self.assertEqual(d['source'], [dict(source='BEAMS3D', particle_source=False,
                                            beams3d_template='input.beam')])
        self.assertEqual(d['model'][5]['sfincs_check_interval'], 8)
        with TemporaryDirectory() as tmp:
            path = Path(tmp)/'case.toml'
            cfg.write(path)
            self.assertEqual(path.read_text().count('[[flux.program.GX]]'), 2)
            self.assertEqual(Input(path).input_dict, cfg.input_dict)
            self.assertEqual(Input(path).resolve(), cfg.resolve())
        out = io.StringIO()
        with redirect_stdout(out):
            cfg.pretty_print('flux')
        self.assertEqual(tomllib.loads(out.getvalue()), {'flux': cfg.input_dict['flux']})

    def test_legacy_and_modular_w7x(self):
        original = Input(CASES/'test-w7x-relu.in').input_dict
        doc = Input(CASES/'modular-w7x-relu.in')
        # Spell out implicit defaults in the original. Its physics table
        # historically included an unused equilibrium setting.
        original['physics'].pop('update_equilibrium', None)
        original['geometry'].update(evolve_equilibrium=False, vmec_area_backend='numpy')
        original['grid'].update(jacobian_backend='auto', warp_device='cuda:0')
        self.assertEqual(doc.resolve().parameters, original)
        self.assertEqual(set(doc.input_dict), {'framework', 'source', 'flux'})
        with TemporaryDirectory() as tmp:
            path = Path(tmp)/'roundtrip.in'
            doc.write(path)
            self.assertIn('[flux.builtin.ReLU.species.hydrogen]', path.read_text())
            self.assertEqual(Input(path).input_dict, doc.input_dict)

    def test_shared_file_and_distinct_species_channels(self):
        cfg = Input("""
[framework.import]
type = 'ascii'
file = 'profiles.dat'
columns = ['rho', 'heat', 'particles']
[[framework.species]]
type = 'electron'
[[framework.species]]
type = 'hydrogen'
[source.file.species.electron]
particle = {keys = ['particles']}
[source.builtin.aux.electron]
power = {integrated = 0.2}
[flux.file]
label = 'external'
[flux.file.species.hydrogen]
heat = {keys = ['heat']}
[flux.builtin.ReLU.species.electron]
pressure = {slope = 1.25}
""")
        res = cfg.resolve()
        self.assertIsNone(res.source_file)
        self.assertIsNone(res.flux_file)
        e, h = res.parameters['species']
        self.assertEqual(e['aux_particle_source'], {'keys': ['particles'], 'import': True})
        self.assertEqual(e['aux_power_source'], {'integrated': .2})
        self.assertEqual(e['pressure_relu_flux'], {'slope': 1.25})
        self.assertEqual(h['heat_flux'], {'keys': ['heat'], 'import': True})
        self.assertEqual(res.parameters['model'], [dict(model='Import', label='external'), dict(model='ReLU')])
        self.assertEqual(cfg.resolve(), res)

    def test_file_balance_with_separate_readers(self):
        cfg = Input(CASES/'modular-file-balance.in')
        for kind in ('source', 'flux'):
            reader = cfg.input_dict[kind]['file']
            reader['file'] = str(CASES/Path(reader['file']).name)
        with TemporaryDirectory() as tmp:
            path = Path(tmp)/'balance.toml'
            cfg.write(path)
            engine = TrinityEngine(str(path))
            self.assertIsNone(engine.imported.imported)
            self.assertNotEqual(engine.source_import.file, engine.flux_import.file)
            engine.evolve_profiles()
            with Dataset(path.with_suffix('.nc')) as ds:
                self.assertEqual(tomllib.loads(ds.inputs), cfg.input_dict)
                # The initial state is already balanced. A steady stop before
                # either permitted step is correct, up to quadrature roundoff.
                self.assertLess(ds['time/t_steady_rms'][-1], 1.e-12)
                self.assertEqual(ds['time/t_diagnostics_valid'][-1], 1)
                temp = ds['species/T_H']
                np.testing.assert_allclose(temp[0], temp[-1], atol=2e-12, rtol=0)
                heat = ds['species/Q_MW_H'][-1]
                self.assertAlmostEqual(heat[-1], 1.7332604465017087, places=12)
                self.assertAlmostEqual(float(heat[-1]), float(ds['species/Sp_tot_int_MW_H'][-1]), places=12)
                # The final fixed-boundary node repeats the last active integral.
                cumulative = ds['species/Sp_tot_cumint_MW_H'][-1, :-1]
                np.testing.assert_allclose(heat, cumulative, atol=2e-12, rtol=0)

    def test_legacy_document_preserved(self):
        cfg = Input("""
[grid]
jacobian_backend = 'auto'
[[model]]
model = 'GX'
[[source]]
source = 'BEAMS3D'
""")
        self.assertEqual(cfg.resolve().parameters, cfg.input_dict)

    def test_reject_conflicts_before_constructing_backends(self):
        sp = "[[framework.species]]\ntype = 'hydrogen'\n"
        for raw, pattern in [
                ('[framework.time]\nnewton_threshold=0.01', 'framework.time'),
                ('[framework.solver]\ndtau=1', 'framework.solver'),
                ('[grid]\nwarp_device="cuda"\n[framework.acceleration]\nwarp_device="cuda"', 'conflicts'),
                ('[framework.acceleration]\ndesc_device="cuda:0"', 'desc_device'),
                ('[framework.species]\ntype="hydrogen"', 'framework.species'),
                ('[flux.builtin.GX]', 'flux.builtin.GX'),
                ('[source.program.GX]', 'source.program.GX'),
                ('[flux.program.GX]\ngs2_template="x"', 'gs2_template'),
                ('[[flux.program.GX]]\n[[flux.program.GX]]', 'duplicate'),
                ('[[model]]\nmodel="GX"\n[flux.program.GX]', 'mix'),
                ('[flux]', 'at least one'),
                ('[source.builtin]\ncollisions="false"', 'boolean'),
                ('[source.builtin]\nalpha_heating=true\n[physics]\nalpha_heating=false', 'conflicts'),
                (sp+'[flux.builtin.ReLU.species.ion]\npressure={}', 'Unknown species'),
                (sp+'[source.file.species.hydrogen]\npower={}', 'type and file'),
                (sp+'[source.builtin.aux.hydrogen]\npower={}\n[source.file.species.hydrogen]\npower={}', 'conflicts'),
                (sp+'[flux.file]\ntype="jetto"\nfile="x"\n[flux.file.species.hydrogen]\nheat={}', 'ASCII')]:
            with self.subTest(raw=raw), self.assertRaisesRegex(ValueError, pattern):
                Input(raw+'\n').resolve()
