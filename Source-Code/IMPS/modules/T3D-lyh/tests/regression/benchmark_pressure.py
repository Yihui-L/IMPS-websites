"""Time real W7-X pressure Jacobians and whole forward integrations.

Run as a module from the checkout, e.g. with one BLAS thread:
OPENBLAS_NUM_THREADS=1 python -m tests.regression.benchmark_pressure --warp
The optional --steady input must be a native fixed-VMEC ReLU TOML template.
"""
import argparse
from contextlib import contextmanager
import json
import os
from pathlib import Path
import tempfile
from time import perf_counter

import numpy as np

from t3d.Logbook import log
from t3d.TrinityIO import Input, _toml_text
from t3d.trinity_lib import TrinityEngine


@contextmanager
def work():
    cwd = os.getcwd()
    with tempfile.TemporaryDirectory() as d:
        try:
            os.chdir(d)
            yield
        finally:
            os.chdir(cwd)


def measure(model, backends, repeats, n=None, refined=None):
    engines = {}
    samples = {name: [] for name in backends}
    resolved = Input(model).resolve()
    data = resolved.parameters
    if (data.get('source') or data.get('import') or resolved.source_file or resolved.flux_file
            or data['geometry'].get('geo_option') != 'vmec'
            or any(m['model'] != 'ReLU' or m.get('noise', 0) for m in data['model'])):
        raise ValueError('Use deterministic ReLU inputs')
    data['geometry']['geo_file'] = str(Path(__file__).resolve().parents[1]/'data/wout_w7x.nc')
    if n or refined:
        data['grid']['N_radial'] = n or refined
    if refined:
        data['log'].update(n_write=1000, output_adios2=False)

    def run(name):
        t0 = perf_counter()
        if not n or name not in engines:
            data['grid']['jacobian_backend'] = name
            data['geometry']['vmec_area_backend'] = 'warp' if name == 'warp' else 'numpy'
            path = Path(name+'.in')
            path.write_text(_toml_text(data))
            t0 = perf_counter()
            e = engines[name] = TrinityEngine(str(path))
            if n:
                e._evaluate_transport_terms()
        e = engines[name]
        if n:
            t0 = perf_counter()
            value = e.solver.psimat(e.species)
        else:
            e.evolve_profiles()
        duration = perf_counter()-t0
        if e.solver.active_backend != name:
            raise AssertionError(f'Requested {name}, got {e.solver.active_backend}')
        if n:
            return duration, value
        if not e.time.diagnostics_current:
            raise AssertionError('Stale terminal state')
        record = e.logger.log
        temp = [record['T_'+s.type_tag][-1] for s in e.species.get_species_list()]
        flux = [np.asarray(record['Q_MW_'+e.species[k].type_tag][-1].profile)
                for k in e.species.T_evolve_keys]
        return duration, np.concatenate([*temp, *flux])

    with work():
        warm = {k: run(k) for k in backends}
        reference = warm[backends[0]][1]
        reference_step = engines[backends[0]].time.step_idx
        deltas = {k: 0. for k in backends}
        for i in range(repeats):
            for name in backends[i % len(backends):]+backends[:i % len(backends)]:
                elapsed, value = run(name)
                if engines[name].time.step_idx != reference_step or not np.all(np.isfinite(value)):
                    raise AssertionError('Nonfinite result or accepted step mismatch')
                np.testing.assert_allclose(value, reference, rtol=5.e-6 if n else 1.e-7,
                                           atol=1.e-7 if n else 1.e-9)
                deltas[name] = max(deltas[name], float(np.max(abs(value-reference))))
                samples[name].append(elapsed)
        for k, e in engines.items():
            result = dict(kind='jacobian' if n else 'forward', model=model.name,
                          n=e.grid.N_radial, backend=k, first=warm[k][0],
                          seconds=samples[k], median=float(np.median(samples[k])),
                          comparison=backends[0], max_abs_vs_ref=deltas[k],
                          relative_max=deltas[k]/max(float(np.max(abs(reference))), 1.e-300))
            if not n:
                state = e.logger.log
                result.update(steps=e.time.step_idx, steady_rms=float(e.time.steady_rms),
                              Ti0=float(state['T_H'][-1][0]),
                              Q_MW=float(state['Q_MW_H'][-1][-1]),
                              source_MW=float(state['Sp_tot_int_MW_H'][-1]))
            print(json.dumps(result), flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--warp', action='store_true')
    parser.add_argument('--sizes', nargs='*', type=int, default=[9, 65, 257])
    parser.add_argument('--repeats', type=int, default=6)
    parser.add_argument('--steady', type=Path)
    parser.add_argument('--refined', type=int, help='Extra full run on N nodes with terminal output only')
    parser.add_argument('--jacobian-only', action='store_true')
    args = parser.parse_args()
    if args.refined is not None and args.refined < 3 or any(n < 3 for n in args.sizes):
        parser.error('Need at least three radial nodes')
    if args.repeats < 1:
        parser.error('Need at least one repeat')
    log.set_handlers(term_stream=False)
    backends = ['reference', 'numpy']+(['warp'] if args.warp else [])
    case = Path(__file__).resolve().with_name('test-w7x-relu.in')
    for n in args.sizes:
        measure(case, backends, args.repeats, n)
    if not args.jacobian_only:
        measure(case, backends, args.repeats)
        if args.refined:
            measure(case, backends[1:], args.repeats, refined=args.refined)
        if args.steady:
            measure(args.steady.resolve(), backends, args.repeats)


if __name__ == '__main__':
    main()
