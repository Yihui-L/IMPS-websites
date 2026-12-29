"""Run from the T3D-lyh root: python tests/regression/check_equilibrium_providers.py both /new/output/path.

Two fixed equilibria, common transport inputs and independent, dimensional
finite-volume checks. Each equilibrium uses a fresh process. Supply --file for
a single backend to run a different native equilibrium with the same test.
"""
import argparse
import json
from pathlib import Path
import subprocess
import sys

import numpy as np
from netCDF4 import Dataset

sys.path.insert(0, str(Path.cwd()))
from t3d.TrinityIO import Input
from t3d.trinity_lib import TrinityEngine

FILES = {'vmec': 'tests/data/wout_w7x.nc', 'desc': 'tests/data/desc_QH.h5'}
# Independent variables, their physical face rates, normalized volume sources
# and the integrated auxiliary injection, in 10^20 s^-1 (particle) or MW.
CHANNELS = [('particle', 'hydrogen', 'H', 'Gam_SI20_H', 'Sn_tot_H', 0.01),
            ('power', 'hydrogen', 'H', 'Q_MW_H', 'Sp_tot_H', 0.02),
            ('power', 'electron', 'e', 'Q_MW_e', 'Sp_tot_e', 0.03)]
DT = 1.e-7  # seconds
ENERGY = 1.5 * 1.602176634e-2  # MJ/m³ per 10^20 m^-3 keV


def check(ok, what):
    if not ok:
        raise AssertionError(what)


def read(nc, name):
    a = nc[name][:]
    check(not np.ma.is_masked(a) and np.all(np.isfinite(a)), name)
    return np.asarray(a, dtype=float)


def close(actual, expected, *, atol=2.e-12, rtol=2.e-11):
    np.testing.assert_allclose(actual, expected, atol=atol, rtol=rtol, equal_nan=False)


def run(mode, out, equilibrium):
    out.mkdir(parents=True, exist_ok=True)
    fwd = out / (mode + '-forward')
    inv = out / (mode + '-inverse')
    for stem in (fwd, inv):
        check(not list(out.glob(stem.name + '.*')), f'Existing outputs for {stem}')
    doc = Input('tests/regression/modular-w7x-relu.in')
    d = doc.input_dict
    f = d['framework']
    f['geometry'] = dict(geo_option=mode, geo_file=str(equilibrium), evolve_equilibrium=False)
    f['acceleration'] = dict(desc_device='cpu', jacobian_backend='reference',
                             vmec_area_backend='numpy')
    f['time'] = dict(N_steps=2, use_SI=True, dtau=DT, dtau_max=DT, t_max=2*DT, alpha=1.)
    f['solver'] = dict(max_newton_iter=10, newton_threshold=1.e-11,
                       newton_tolerance=1.e-10, rms_converged=0.)
    f['output'] = dict(output_netcdf=True, output_adios2=False, n_write=2)
    # Keep n_e = n_H, and evolve n_H, T_H and T_e independently.
    f['species'][0]['density']['evolve'] = True
    f['species'][1]['qneut_species'] = True
    f['species'][1]['temperature'].update(evolve=True, core=1.2)
    d['source']['builtin']['aux'] = {
        'hydrogen': dict(particle=dict(integrated=.01), power=dict(integrated=.02)),
        'electron': dict(power=dict(integrated=.03))}
    d['flux'] = dict(builtin=dict(ReLU=dict(D_neo=.05)))

    def engine(stem):
        path = stem.with_suffix('.in')
        doc.write(path)
        return TrinityEngine(path)

    forward = engine(fwd)
    g = forward.geometry
    check(g.geo_option == mode and not g.evolve_equilibrium, 'fixed equilibrium')
    metrics = {name: getattr(g, name).profile.copy()
               for name in ('area', 'grho', 'area_grid', 'grho_grid', 'G_fac')}
    metrics.update({name: float(getattr(g, name)) for name in ('a_minor', 'R_major', 'Btor', 'B0')})
    forward.evolve_profiles()
    check(forward.time.step_idx == 2, 'two accepted steps')
    errors = {}
    summary = dict(provider=mode, file=equilibrium.name, accepted_steps=2, inverse_steps=0,
                   a_m=metrics['a_minor'], R_m=metrics['R_major'], Ba_T=metrics['Btor'],
                   B0_T=metrics['B0'], iota_23=float(g.iota23), channels=errors)
    with Dataset(fwd.with_suffix('.nc')) as nc:
        for key, value in g.equilibrium_metadata().items():
            check(nc.getncattr(key) == value, 'forward equilibrium metadata '+key)
        for name, values in metrics.items():
            stored = read(nc, 'geo/' + name)
            close(stored, values)
            check(np.all(stored > 0), name)
        times = read(nc, 'time/t') * float(read(nc, 'norms/t_ref'))
        rows = np.flatnonzero(read(nc, 'time/t_iter_idx') == 0)
        close(times[rows], np.arange(3)*DT, atol=1.e-18)
        close(read(nc, 'time/t_step_idx')[rows], [0, 1, 2])
        close(read(nc, 'time/t_arrival_order')[rows], [0, 1, 2])
        close(read(nc, 'time/t_diagnostics_valid')[rows], np.ones(3))
        check(all(Path(p).resolve() == equilibrium.resolve()
                  for p in nc['time/t_geometry_file'][:]), 'equilibrium file changed')
        rho, faces = read(nc, 'grid/rho'), read(nc, 'grid/midpoints')
        drho = float(read(nc, 'grid/drho'))
        close(rho, (np.arange(len(rho))+.5)*drho)
        close(faces, rho[:-1]+.5*drho)
        a3 = metrics['a_minor']**3
        dv = a3*metrics['area_grid']/metrics['grho_grid']
        close(read(nc, 'time/t_G_fac'), np.tile(a3/dv, (len(times), 1)))
        close(dv, g.dVdrho_grid.profile)
        close(a3*metrics['area']/metrics['grho'], g.dVdrho.profile)
        volume = dv[:-1]*drho
        summary['active_volume_m3'] = float(volume.sum())
        close(read(nc, 'species/n_e')[rows], read(nc, 'species/n_H')[rows])
        for tag in ('H', 'e'):
            close(read(nc, 'species/p_'+tag)[rows],
                  read(nc, 'species/n_'+tag)[rows]*read(nc, 'species/T_'+tag)[rows])
        for kind, name, tag, flux, source, target in CHANNELS:
            power = kind == 'power'
            unit = float(read(nc, 'norms/' + ('P_ref_MWm3' if power else 'Sn_ref_SI20')))
            y = read(nc, 'species/'+('p_' if power else 'n_')+tag)[rows]
            close(y[:, -1], y[0, -1])
            check(np.max(np.abs(y[-1]-y[0])) > 0., 'unchanged '+kind+' '+name)
            y = y[:, :-1]
            # Backward Euler and BDF2 mass/energy rates in physical units.
            rate = np.stack([y[1]-y[0], 1.5*(y[2]-y[1])-.5*(y[1]-y[0])])
            rate *= volume * (ENERGY if power else 1.)/DT
            net = read(nc, 'species/'+source)[rows[1:], :-1]*unit*volume
            face = read(nc, 'species/'+flux)[rows[1:]]
            expected = net - np.diff(face, axis=1, prepend=0.)
            close(rate, expected, atol=1.e-8, rtol=1.e-7)
            errors[kind+'_'+name] = dict(max_forward_shell_error=float(np.max(abs(rate-expected))))

    f['inverse'] = dict(enabled=True, particle_species=['hydrogen'],
                        power_species=['hydrogen', 'electron'], write_netcdf=True, write_csv=True)
    f['import'] = dict(type='trinity', file=str(fwd.with_suffix('.nc')), frame=-1)
    for s in f['species']:
        for key in ('density', 'temperature'):
            s[key] = {'import': True, 'evolve': False}
    inverse = engine(inv)
    result = inverse.evolve_profiles()
    check(inverse.time.step_idx == 0 and inverse.time.time == 0., 'inverse advanced time')
    check(len(result['channels']) == len(CHANNELS), 'wrong inverse targets')
    with Dataset(fwd.with_suffix('.nc')) as old, Dataset(inv.with_suffix('.inverse.nc')) as nc:
        check(nc.flux_label == 'torflux', 'missing toroidal flux label')
        for key, value in g.equilibrium_metadata().items():
            check(nc.getncattr(key) == old.getncattr(key) == value, 'inverse equilibrium metadata '+key)
        close(read(nc, 'volume_m3'), volume)
        close(read(nc, 'rho_node'), rho)
        close(read(nc, 'rho_in'), np.r_[0., faces[:-1]])
        close(read(nc, 'rho_out'), faces)
        for kind, name, tag, flux, source, target in CHANNELS:
            for var, orig in [('n_SI20', 'n_'), ('T_keV', 'T_')]:
                close(read(nc, 'profiles/'+name+'/'+var), read(old, 'species/'+orig+tag)[-1])
            group = nc[kind+'/'+name]
            flow = read(group, 'throughput_out')
            close(flow, read(old, 'species/'+flux)[-1])
            close(read(group, 'throughput_in'), np.r_[0., flow[:-1]])
            unit = float(read(old, 'norms/'+('P_ref_MWm3' if kind == 'power' else 'Sn_ref_SI20')))
            known = read(old, 'species/'+source)[-1, :-1] * unit
            close(read(group, 'known_external')@volume, target)
            close(known, read(group, 'known_internal')+read(group, 'known_external'))
            outward = np.diff(flow, prepend=0.)
            defect = outward - volume*(known+read(group, 'additional'))
            close(defect, 0.)
            close(read(group, 'required_total')*volume, outward)
            required = np.cumsum(outward-volume*read(group, 'known_internal'))
            close(read(group, 'cumulative_required_external'), required)
            errors[kind+'_'+name].update(max_inverse_shell_error=float(np.max(abs(defect))),
                                        unit='MW' if kind == 'power' else '1e20/s',
                                        required_external=float(required[-1]))
        close(read(nc, 'power/electron/coll')+read(nc, 'power/hydrogen/coll'), 0.)
    encoded = json.dumps(summary, indent=2, allow_nan=False)
    (out / (mode + '.json')).write_text(encoded+'\n')
    print(encoded)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('provider', choices=['vmec', 'desc', 'both'])
    parser.add_argument('output', type=Path)
    parser.add_argument('--file', type=Path)
    opts = parser.parse_args()
    if opts.provider == 'both':
        if opts.file:
            parser.error('--file requires a single provider')
        for provider in FILES:
            subprocess.run([sys.executable, __file__, provider, str(opts.output)], check=True)
    else:
        run(opts.provider, opts.output.resolve(), opts.file or Path(FILES[opts.provider]))
