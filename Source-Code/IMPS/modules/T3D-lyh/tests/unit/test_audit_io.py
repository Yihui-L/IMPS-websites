"""File, diagnostic and plotting tests with physical or independently checked oracles."""
from contextlib import redirect_stderr, redirect_stdout
import io
from pathlib import Path
import runpy
import sys
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

import matplotlib.pyplot as plt
from netCDF4 import Dataset
import numpy as np

from t3d import __main__ as cli
from t3d.Grid import Grid
from t3d.Import import Import, JettoReader, TranspReader, TrinityReader
from t3d.Logbook import logbook
from t3d.TrinityIO import Input
from t3d.trinity_lib import TrinityEngine
from t3d.tools import extract_input_file_from_output as extract
from t3d.tools.profile_plot import plotter
from t3d.tools.source_sink_plot import profile_time_derivative, source_sink_bar_plot
from t3d.tools.time_plot import time_trace


ROOT = Path(__file__).resolve().parents[2]


class AuditInputs(unittest.TestCase):
    def setUp(self):
        folder = TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        self.root = Path(folder.name)

    def test_boolean_strings_never_activate_controls(self):
        for table, key in [('time', 'use_SI'), ('output', 'output_netcdf'),
                           ('output', 'output_adios2'), ('feedback', 'update_edge'),
                           ('geometry', 'compute_surface_areas'), ('rescale', 'enabled')]:
            with self.subTest(key=key), self.assertRaisesRegex(ValueError, 'boolean'):
                Input(f'[framework.{table}]\n{key}="false"\n').resolve()
        with self.assertRaisesRegex(ValueError, 'boolean'):
            Input('[framework.time]\nalpha=true\n').resolve()

    def test_unroutable_import_and_reserved_total(self):
        for text in ("[framework.import]\nfile='a.nc'", "[flux.builtin.ReLU]\nlabel='tot'",
                     "[framework.output]\nf_save=false"):
            with self.subTest(text=text), self.assertRaises(ValueError):
                Input(text+'\n').resolve()

    def test_log_cannot_truncate_an_input_or_a_hard_link(self):
        path = self.root/'case.in'
        data = self.root/'case.out'
        data.write_text('0 1\n1 1\n')
        path.write_text(f'[framework.import]\ntype="ascii"\nfile="{data}"\ncolumns=["rho","n_e"]\n')
        alias = self.root/'log'
        alias.hardlink_to(data)
        for extra in ([], ['-l', str(alias)]):
            with patch.object(sys, 'argv', ['t3d', str(path), *extra]), self.assertRaisesRegex(ValueError, 'overwrite'):
                cli.main()
            self.assertEqual(data.read_text(), '0 1\n1 1\n')
        with patch.object(sys, 'argv', ['t3d', str(path), '-l', str(path)]), \
                self.assertRaises(SystemExit), redirect_stderr(io.StringIO()):
            cli.main()
        self.assertTrue(path.read_text().startswith('[framework.import]'))

    def test_snapshot_and_wout_preserved_before_initialization(self):
        for section, value in [('import', 'type="trinity"\nfile'), ('geometry', 'geo_file')]:
            path = self.root/'run.in'
            path.write_text(f'[framework.output]\noutput_netcdf=true\n[framework.{section}]\n'
                            f'{value}="{path.with_suffix(".nc")}"\n')
            with self.assertRaisesRegex(ValueError, 'overwrite'):
                TrinityEngine(path)

    def test_log_reopen_and_finalization(self):
        writer = logbook()
        a, b = self.root/'a', self.root/'b'
        writer.set_handlers(False, True, a)
        writer.info('first')
        handle = writer.file_handler
        writer.set_handlers(False, True, b)
        self.assertTrue(handle.closed)
        writer.warn('second')
        writer.finalize()
        writer.info('no write after finalize')
        self.assertEqual(a.read_text(), 'first\n')
        self.assertIn('second', b.read_text())

    def test_zero_rr_cannot_supply_electron_heat(self):
        doc = Input(ROOT/'tests/regression/inverse-w7x-relu.in')
        doc.input_dict['framework']['inverse']['power_species'] = ['electron']
        doc.input_dict['flux'] = dict(builtin=dict(RR=dict(alpha_rr=0.)))
        path = self.root/'test.in'
        doc.write(path)
        with self.assertRaisesRegex(ValueError, 'No applicable power flux'):
            TrinityEngine(path)

    def test_ascii_wrong_column_and_divisor(self):
        f = self.root/'data.txt'
        f.write_text('0 1\n1 2\n')
        grid = Grid({})
        spec = dict(type='ascii', file=str(f), columns=['rho', 'n'])
        for key in ('rho', 'missing'):
            with self.assertRaises(ValueError):
                Import({'import': spec}, grid).get_density(key=key)
        for extra in (dict(columns='ab'), dict(divide_by=[True, 1]), dict(columns=[' ', 'n'])):
            with self.assertRaises(ValueError):
                Import({'import': spec | extra}, grid)

    def jetto(self, masked=False):
        name = self.root/'jetto.nc'
        x = np.linspace(0., 1., 5)
        with Dataset(name, 'w') as ds:
            ds.createDimension('t', 2)
            ds.createDimension('r', len(x))
            ds.createVariable('time', 'f8', ('t',))[:] = [0., 1.]
            for k, v in {'X': x, 'R': 3+x, 'RI': 3-x, 'F': 6., 'WALD': x**2,
                         'Q': 1.+x, 'ELO': 1+x, 'TRI': .15*x, 'SURF': x*10,
                         'SH': x, 'GROQ': 1., 'NE': 2e20, 'TE': 4e3, 'SN': 3e20, 'SP': 5e6}.items():
                ds.createVariable(k, 'f8', ('t', 'r'), fill_value=7654321.)[:] = np.array([0*x, 0*x+v])
            if masked:
                ds['X'][1, -1] = ds['X']._FillValue
        return name

    def test_jetto_axis_limit_time_slice_and_source_units(self):
        from types import SimpleNamespace
        g = Grid({'grid': dict(flux_label='rminor', N_radial=9)})
        reader = JettoReader(self.jetto(), time=.95)
        geo = SimpleNamespace()
        with np.errstate(divide='raise', invalid='raise'):
            reader.get_geometry(geo, g)
        np.testing.assert_allclose(geo.shat.profile, g.midpoints)
        np.testing.assert_allclose(reader.get_density(key='NE')[1], 2.)
        np.testing.assert_allclose(reader.get_temperature(key='TE')[1], 4.)
        np.testing.assert_allclose(reader.get_density_source(keys='SN')[1], 3.)
        np.testing.assert_allclose(reader.get_pressure_source(keys='SP')[1], 5.)

    def test_jetto_masked_radial_data_rejected(self):
        with self.assertRaisesRegex(ValueError, 'JETTO X'):
            JettoReader(self.jetto(True), flux_label='torflux')

    def test_repeated_file_sources_cannot_double_count(self):
        j = JettoReader(self.jetto())
        t = TranspReader.__new__(TranspReader)
        for reader in (j, t):
            for keys in ([], ['SP', 'SP']):
                with self.assertRaisesRegex(ValueError, 'unique'):
                    reader.get_pressure_source(keys=keys)
                with self.assertRaisesRegex(ValueError, 'unique'):
                    reader.get_density_source(keys=keys)

    def test_missing_bdf_history_stays_unavailable(self):
        result = profile_time_derivative(np.ones((2, 3)), [1., 2.], [0, 1], 1, 2)
        self.assertTrue(np.isnan(result).all())


class AuditDiagnostics(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        folder = TemporaryDirectory()
        cls.addClassCleanup(folder.cleanup)
        cls.root = Path(folder.name)
        cls.path = cls.root/'sample.case.toml'
        doc = Input(ROOT/'tests/regression/modular-w7x-relu.in')
        d = doc.input_dict
        f = d['framework']
        f['geometry'] = dict(geo_option='basic', AspectRatio=5.)
        f['time'].update(N_steps=1, dtau=1.e-5, dtau_max=1.e-5)
        f['solver'].update(rms_converged=0.)
        f['species'] = []
        src = d['source']['builtin']
        src.update(alpha_heating=True, alpha_efficiency=.4, collisions=True, aux={})
        d['flux'] = dict(builtin=dict(ReLU=dict(D_neo=.01)))
        for name, tag, n, heat, rate in [('deuterium', 'D', .45, .35, .12),
                                         ('tritium', 'T', .55, .40, .15),
                                         ('electron', 'el_main', 1., 1.25, .27)]:
            electron = name == 'electron'
            f['species'].append(dict(type=name, tag=tag, qneut_species=electron,
                                     density=dict(core=n, edge=n*.6, evolve=not electron),
                                     temperature=dict(core=8., edge=3., evolve=True)))
            src['aux'][name] = dict(power=dict(integrated=heat), particle=dict(integrated=rate))
        with redirect_stdout(io.StringIO()):
            doc.write(cls.path)
            engine = TrinityEngine(cls.path)
            engine.evolve_profiles()
        cls.grid = engine.grid
        cls.paths = [cls.path.with_suffix(ext) for ext in ('.log.npy', '.nc', '.bp')]

    def tearDown(self):
        plt.close('all')

    def test_three_formats_tags_integrals_and_restart(self):
        for path in self.paths:
            with self.subTest(path=path):
                data = plotter()
                data.read_output(path)
                self.assertEqual(data.fileout, str(self.path.with_suffix('')))
                self.assertEqual(data.electron_tag, 'el_main')
                np.testing.assert_allclose(data.Sp_aux_int_MW_tot, 2.)
                # Electron density is constrained. Only D and T have independent rates.
                np.testing.assert_allclose(data.particle_rate, .27e20)
                np.testing.assert_allclose(data.particle_inventory, data.N_tot_SI20/2)
                np.testing.assert_allclose(data.Pfus_MW, 5.03*data.Palpha_int_MW/.4)
                np.testing.assert_allclose(data.Qfus, data.Pfus_MW/2.)
                self.assertTrue(np.all(data.tauE > 0))
                r = TrinityReader(self.grid, path)
                np.testing.assert_allclose(r.get_density(tag='el_main')[1], data.n[-1])
                np.testing.assert_allclose(r.get_face_flux('heat', None, 'el_main')[1], data.Q_MW_e['tot'][-1])
                with self.assertRaisesRegex(ValueError, 'inactive particle'):
                    r.get_face_flux('particle', None, 'el_main')

    def test_time_trace_rates_and_accepted_frames(self):
        fig = time_trace(self.paths[1])
        data = plotter()
        data.read_output(self.paths[1])
        rows = data.t_step_idx_converged
        for axis in fig.axes:
            for curve in axis.lines:
                np.testing.assert_allclose(curve.get_xdata(), data.time[rows])
        np.testing.assert_allclose(fig.axes[5].lines[1].get_ydata(), data.N_tot_SI20[rows]/2/.27e20)
        np.testing.assert_allclose(fig.axes[8].lines[0].get_ydata(), data.beta_vol[rows])

    def test_balance_plots_use_signed_rates_once_at_faces(self):
        data = plotter()
        data.read_output(self.paths[1])
        for profile, sources, flux in [('Ti', data.Sp_cumint_MW_i, data.Q_MW_i),
                                       ('Te', data.Sp_cumint_MW_e, data.Q_MW_e),
                                       ('ne', data.Sn_cumint_SI20_e, data.Gam_SI20_e)]:
            _, ax = plt.subplots()
            data.plot_source_total(ax, profile, t=0)
            np.testing.assert_array_equal(ax.lines[0].get_xdata(), data.midpoints)
            np.testing.assert_allclose(ax.lines[0].get_ydata(), sources['tot'][0, :-1])
            np.testing.assert_allclose(ax.lines[1].get_ydata(), flux['tot'][0])
            data.plot_sink_terms(ax, profile)
            np.testing.assert_allclose(ax.lines[2].get_ydata(), sources['aux'][-1, :-1])
        data.t_diagnostics_valid[0] = False
        with self.assertRaisesRegex(ValueError, 'synchronized'):
            data.plot_source_total(ax, t=0)

    def test_plot_entry_points_and_panels(self):
        data = plotter()
        data.read_output(self.paths[0])
        with patch.object(plt, 'show'):
            data.make_plots(['temperature'], (1, 1))
            with self.assertRaises(ValueError):
                data.make_plots(['temperature', 'pressure'], (1, 1))
            data.plot_panel()
            source_sink_bar_plot(self.paths[0], SI=False)
            with patch.object(sys, 'argv', ['3column-plot.py', str(self.paths[1])]):
                runpy.run_path(str(ROOT/'t3d/tools/3column-plot.py'))

    def test_extract_does_not_overwrite_the_input(self):
        for source in self.paths[1:]:
            target = self.path.with_suffix('.in')
            target.write_text('keep')
            argv = ['extract', str(source)+('/' if source.suffix == '.bp' else '')]
            with patch.object(sys, 'argv', argv), self.assertRaises(FileExistsError):
                extract.main()
            self.assertEqual(target.read_text(), 'keep')
            with patch.object(sys, 'argv', argv+['--overwrite']):
                extract.main()
            self.assertEqual(target.read_text(), self.path.read_text())

    def test_plot_command_lines(self):
        from t3d.tools import time_plot, profile_plot, source_sink_plot
        s = str(self.paths[1])
        with patch.object(plt, 'show'), redirect_stdout(io.StringIO()), \
                patch.object(sys, 'argv', ['t3d-source-sink-plot', s]):
            source_sink_plot.main()
        with patch.object(sys, 'argv', ['t3d-plot', s, '--list-times']), self.assertRaises(SystemExit):
            profile_plot.main()
        with patch.object(sys, 'argv', ['t3d-plot', s, '-s', '-p', 'density', 'temperature']):
            profile_plot.main()
        self.assertTrue(self.path.with_suffix('').with_name('sample.case-density.pdf').is_file())
        with patch.object(sys, 'argv', ['t3d-time-plot', s, '-s', '-o', str(self.root)]):
            time_plot.main()
        self.assertTrue((self.root/'plot-t_sample.case.png').is_file())

    def test_raw_access_and_inactive_channels(self):
        for path, key in zip(self.paths, ('n_el_main', 'species', 'species/n_el_main')):
            reader = Import({'import': dict(type='t3d', file=str(path))}, self.grid)
            self.assertIn(key, reader.keys())
            self.assertIsNotNone(reader.get(key))
            with self.assertRaises(KeyError):
                reader.get('not_available')
            self.assertNotIn('not_available', reader.keys())


class AuditLowLevel(unittest.TestCase):
    def test_legacy_profile_assign_shift_and_interpolate(self):
        from t3d.Profiles import Profile, GridProfile
        grid = Grid({})
        p = Profile(grid.rho, grid)
        np.testing.assert_allclose((2*p).eval_at(grid.midpoints), 2*grid.midpoints)
        q = GridProfile(0., grid)
        r = GridProfile(grid.rho, grid)
        q.__set__(r)
        r[0] = -7.
        np.testing.assert_array_equal(q.profile, grid.rho)
        np.testing.assert_array_equal(q.plus1().profile, np.r_[grid.rho[1:], 0.])
        np.testing.assert_array_equal(q.minus1().profile, np.r_[0., grid.rho[:-1]])
        with self.assertRaises(ValueError):
            q.__set__(GridProfile(1., Grid({'grid': dict(flux_label='rminor')})))
        with patch.object(plt, 'show') as show:
            q.plot(show=True, new_fig=True)
            show.assert_called_once()
            plt.close()

    def test_checkpointed_log_needs_new_file_handle(self):
        import pickle
        with TemporaryDirectory() as temp:
            writer = logbook()
            log = Path(temp)/'output'
            writer.set_handlers(False, True, log)
            writer.emph('first')
            restored = pickle.loads(pickle.dumps(writer))
            writer.finalize()
            restored.info('not bound')
            self.assertFalse(restored.file_stream)
            self.assertEqual(log.read_text(), 'first\n')

    def test_vmec_fieldline_and_mesh_cli(self):
        from t3d.geometry_models import VMEC
        wout = str(ROOT/'tests/data/wout_w7x.nc')
        vmec = VMEC.VmecReader(wout)
        zeta = np.array([0., 1., 2*np.pi, 5*np.pi])
        x, y, z = vmec.getFieldline(zeta, alpha=.3)
        np.testing.assert_allclose(x*np.sin(zeta)-y*np.cos(zeta), 0., atol=1e-13)
        self.assertTrue(np.isfinite(z).all())
        with patch.object(sys, 'argv', ['t3d-vmec-plot', wout, '-z', '11', '-t', '12', '--notorus']), \
                patch.object(plt, 'show') as show:
            VMEC.main()
            show.assert_called_once()
            plt.close()

    def test_cross_section_scaling_and_fixed_width_import(self):
        from t3d.Physics import Xsec
        from t3d.Import import TData
        tab = Xsec(2., 3., np.linspace(0., 1., 1000))
        self.assertEqual(len(tab), 1000)
        np.testing.assert_allclose((3*tab)[:], 3*tab[:])
        self.assertEqual(TData.parse_line(' 012 345', j=4), [' 012', ' 345'])
