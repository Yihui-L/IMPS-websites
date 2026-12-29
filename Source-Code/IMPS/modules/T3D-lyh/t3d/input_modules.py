"""Map the public TOML modules to the existing physics and solver interfaces.

Resolve a copy before creating a backend. Never rewrite the user's input, or
use a source/flux data file to initialize the density or equilibrium.
"""
from copy import deepcopy
from dataclasses import dataclass
from typing import Optional


@dataclass
class ResolvedInput:
    parameters: dict
    source_file: Optional[dict] = None
    flux_file: Optional[dict] = None


_ACCELERATION = {'jacobian_backend': 'grid', 'warp_device': 'grid', 'vmec_area_backend': 'geometry',
                 'desc_device': 'geometry'}
_SOURCE_FLAGS = {'collisions', 'alpha_heating', 'radiation', 'bremsstrahlung', 'turbulent_exchange'}
_SOURCE_PHYSICS = _SOURCE_FLAGS | {'Zeff', 'f_tritium', 'f_helium', 'alpha_efficiency'}
_FEEDBACK = {'update_source', 'Q_threshold_low', 'Q_threshold_high', 'p_up_multiplier',
             'p_down_multiplier', 'p_aux_max_MW', 'p_aux_min_MW'}
_FILES = {'type', 'file', 'columns', 'divide_by', 'frame', 'transp_time', 'jetto_time', 'jett0_time'}
_FRAMEWORK = {
    'grid': {'N_radial', 'rho_edge', 'flux_label', 'rho_inner'},
    'geometry': {'geo_option', 'geo_file', 'AspectRatio', 'iota23', 'import', 'evolve_equilibrium',
                 'update_equilibrium', 'desc_pressure_delta_threshold', 'desc_pressure_delta',
                 'desc_use_vmec_format', 'desc_index', 'geo_outputs', 'use_beta_prime_alpha', 'beta_prime_const',
                 'force_beta_prime_species', 'compute_surface_areas', 'overwrite'},
    'rescale': {'enabled', 'L_mult', 'L_def', 'a_minor', 'R_major', 'B_mult', 'B_def',
                'Ba', 'volavgB', 'vmecB0'},
    'species': {'type', 'tag', 'mass', 'Z', 'adiabatic', 'bulk', 'use_as_reference',
                'impurity', 'Zeff', 'qneut_species', 'density', 'temperature', 'rel_step', 'abs_step'},
    'time': {'dtau', 'dtau_max', 'dtau_adjust', 'dtau_increase_threshold', 'N_steps', 't_max',
             'alpha', 'max_timestep_retries', 'use_SI'},
    'solver': {'max_newton_iter', 'newton_threshold', 'newton_tolerance', 'rms_converged'},
    'feedback': {'update_edge', 'p_threshold_ratio', 'p_edge_multiplier', 'T_edge_max',
                 'n_threshold_ratio', 'n_edge_multiplier', 'n_edge_max', 'scale_density_to'},
    'acceleration': _ACCELERATION,
    'inverse': {'enabled', 'power_species', 'particle_species', 'write_csv', 'write_netcdf'},
    'import': _FILES,
    'output': {'f_save', 'output_netcdf', 'output_adios2', 'n_write'},
}
_BUILTIN = {'ReLU': {'D_neo', 'random_seed', 'noise', 'power', 'species'},
            'ChangHinton': set(), 'RR': {'alpha_rr'}, 'PowerBalance': set()}
# Scope each program's options to its own table. Backend constructors remain
# responsible for the defaults, value checks, templates and resource limits.
_PROGRAMS = {
    'flux': {
        'GX': """gx_path gx_logfile gx_outputs gx_template overwrite gpus_per_gx
            gx_max_concurrent run_command zeta_center theta_zeta_fluxes dry_run
            electromagnetic qflux_scaling_factor collisionality_scaling_factor tprim_shift
            no_perturb_temperature dkap_T dkap_n adiabatic_species chie_over_chii
            build_ReLU nsteps_ReLU check_stalls monitor_time stall_abort_count
            abort_on_nans no_restarts""",
        'GS2-QL': """gs2_path gs2_logfile gs2_outputs gs2_template overwrite mpiexec
            cpus_per_gs2 nproc electromagnetic gammaE bakdif_on_template kymin kymax
            nky use_toroidal_n nn ntheta0 th0min th0max theta0""",
        'KNOSOS': """knosos_path knosos_logfile knosos_outputs overwrite cpus_total run_command
            SDKES DIRDB DIRS adiabatic_electrons""",
        'NEO': 'neo_outputs neo_template qmax mpiexec cpus_per_task mem_per_cpu nproc',
        'SFINCS': """sfincs_path sfincs_logfile sfincs_outputs sfincs_template overwrite run_command
            cpus_total cpus_per_sfincs mpis_per_sfincs sfincs_current_atol sfincs_current_rtol
            sfincs_warm_start sfincs_cache sfincs_reuse_jacobian sfincs_convergence
            sfincs_check_interval sfincs_max_refinements sfincs_refinement_factor
            sfincs_flux_rtol sfincs_heat_atol sfincs_particle_atol sfincs_er_rtol sfincs_er_atol""",
    },
    'source': {
        'BEAMS3D': """beams3d_path beams3d_logfile beams3d_outputs beams3d_template
            run_command run_options particle_source power_source implicit relative_step""",
    },
}


def _table(value, path, allowed=None):
    if not isinstance(value, dict):
        raise ValueError(f'{path} must be a TOML table')
    if allowed is not None:
        for key in value:
            if key not in allowed:
                raise ValueError(f'Unknown setting {path}.{key}. Expected one of: {", ".join(sorted(allowed))}')
    return value


def _put(target, key, value, path, aliases=()):
    for name in (key, *aliases):
        if name in target:
            raise ValueError(f'{path} conflicts with an existing {name} setting')
    target[key] = value


def _physics(data):
    name = 'debug' if 'physics' not in data and isinstance(data.get('debug'), dict) else 'physics'
    return data.setdefault(name, {})


def _validate_framework(data):
    # TOML strings such as "false" are truthy in Python. Catch them before
    # they can activate SI conversion, a controller, or a file writer.
    for section, flags in {
        'time': ('use_SI',), 'time_dependence': ('update_edge', 'update_source'),
        'log': ('output_netcdf', 'output_adios2'), 'rescale': ('enabled',),
        'geometry': ('import', 'evolve_equilibrium', 'update_equilibrium', 'desc_use_vmec_format',
                     'compute_surface_areas', 'overwrite', 'force_beta_prime_species', 'use_beta_prime_alpha'),
        'physics': (*_SOURCE_FLAGS, 'bremstrahlung'), 'debug': (*_SOURCE_FLAGS, 'bremstrahlung'),
    }.items():
        table = data.get(section, {})
        if not isinstance(table, dict) and section == 'debug':
            continue
        for name in flags:
            if name in _table(table, section) and type(table[name]) is not bool:
                raise ValueError(f'{section}.{name} must be a boolean')
    for section in ('time', 'time_dependence', 'grid', 'rescale'):
        for name, value in data.get(section, {}).items():
            if type(value) is bool and name not in ('use_SI', 'update_edge', 'update_source', 'enabled'):
                raise ValueError(f'{section}.{name} cannot be a boolean')
    if 'f_save' in data.get('log', {}):
        value = data['log']['f_save']
        if not isinstance(value, str) or not value.strip():
            raise ValueError('log.f_save must be a nonempty string')
    if 'import' in data:
        reader = _table(data['import'], 'import')
        if ('type' in reader) != ('file' in reader):
            raise ValueError('import requires type and file together')
        if 'jetto_time' in reader and 'jett0_time' in reader:
            raise ValueError('Use only one of jetto_time or jett0_time')


def _framework(data):
    tables = _table(data.pop('framework', {}), 'framework', _FRAMEWORK)
    for section, settings in tables.items():
        path = 'framework.'+section
        if section == 'species':
            if not isinstance(settings, list) or not settings:
                raise ValueError('Use one [[framework.species]] table per species')
            for sp in settings:
                _table(sp, path, _FRAMEWORK[section])
                if not isinstance(sp.get('type'), str) or not sp['type']:
                    raise ValueError('Each [[framework.species]] requires a type')
            _put(data, 'species', settings, path)
            continue
        _table(settings, path, _FRAMEWORK[section])
        for key, val in settings.items():
            if section == 'feedback' and key == 'scale_density_to':
                target = _physics(data)
            else:
                dest = {'output': 'log', 'solver': 'time', 'feedback': 'time_dependence'}.get(section, section)
                target = data.setdefault(dest, {})
            _put(target, key, val, f'{path}.{key}')
    # The same mapping also handles a standalone acceleration table.
    for key, val in _table(data.pop('acceleration', {}), 'acceleration', _ACCELERATION).items():
        if key == 'desc_device' and val not in ('auto', 'cpu', 'gpu'):
            raise ValueError('framework.acceleration.desc_device must be auto, cpu or gpu')
        _put(data.setdefault(_ACCELERATION[key], {}), key, val, 'framework.acceleration.'+key)


def _channels(data, tables, path, fields, *, imported=False):
    """Attach channels by species type, independently of species declaration order."""
    species = {s.get('type', 'deuterium'): s for s in data.get('species', [])}
    for name, channels in _table(tables, path).items():
        if name not in species:
            raise ValueError(f'Unknown species {path}.{name}. Use the exact [[framework.species]] type')
        for key, values in _table(channels, f'{path}.{name}', fields).items():
            item = f'{path}.{name}.{key}'
            field = fields[key]
            if imported:
                _table(values, item, {'keys', 'import'})
                if values.get('import', True) is not True:
                    raise ValueError(f'{item} is a file channel and requires import=true')
                values['import'] = True
            elif field.endswith('_relu_flux'):
                allowed = {'critical_gradient', 'critical_gradient0', 'critical_gradient1', 'slope', 'noise_frac'}
                if key == 'pressure':
                    allowed.update(('slope0', 'slope1'))
                _table(values, item, allowed)
            else:
                _table(values, item, {'shape', 'height', 'integrated', 'width', 'center'})
                if values.get('shape', 'gaussian') != 'gaussian':
                    raise ValueError(f'{item} requires a gaussian auxiliary source')
            aliases = {'aux_power_source': ('pressure_source',), 'aux_particle_source': ('density_source',)}
            _put(species[name], field, values, item, aliases.get(field, ()))


def _sources(data, value):
    path = 'source.builtin'
    _table(value, path, _SOURCE_PHYSICS | {'feedback', 'aux'})
    for key, val in value.items():
        if key == 'aux':
            _channels(data, val, path+'.aux', {'particle': 'aux_particle_source', 'power': 'aux_power_source'})
        elif key == 'feedback':
            for setting, option in _table(val, path+'.feedback', _FEEDBACK).items():
                if setting == 'update_source' and not isinstance(option, bool):
                    raise ValueError('source.builtin.feedback.update_source must be a boolean')
                _put(data.setdefault('time_dependence', {}), setting, option, f'{path}.feedback.{setting}')
        else:
            if key in _SOURCE_FLAGS and not isinstance(val, bool):
                raise ValueError(f'{path}.{key} must be a boolean')
            aliases = ('bremstrahlung',) if key == 'bremsstrahlung' else ()
            _put(_physics(data), key, val, f'{path}.{key}', aliases)


def _file(data, kind, table):
    path = kind+'.file'
    extra = {'label'} if kind == 'flux' else set()
    _table(table, path, _FILES | extra | {'species'})
    channels = _table(table.pop('species', {}), path+'.species')
    if not any(channels.values()):
        raise ValueError(f'{path} requires at least one {path}.species.<type> channel')
    fields = ({'particle': 'particle_flux', 'heat': 'heat_flux'} if kind == 'flux'
              else {'particle': 'aux_particle_source', 'power': 'aux_power_source'})
    # An independent file must not silently redirect legacy imports for other species.
    for sp in data.get('species', []):
        keys = set(fields.values())
        if kind == 'source':
            keys.update(('pressure_source', 'density_source'))
        if any(sp.get(k, {}).get('import') for k in keys):
            raise ValueError(f'Move all imported {kind} channels into {path}.species')
    _channels(data, channels, path+'.species', fields, imported=True)
    model = {'model': 'Import'}
    if kind == 'flux' and 'label' in table:
        model['label'] = table.pop('label')
    # A missing local file descriptor means reuse [import] as a whole.
    reader = table or data.get('import', {})
    if not reader.get('type') or not reader.get('file'):
        raise ValueError(f'{path} requires type and file together, locally or in [framework.import]')
    if kind == 'flux' and str(reader['type']).strip().lower() not in (
            'ascii', 'text', 'txt', 'columns', 'trinity', 't3d'):
        raise ValueError('flux.file requires ASCII or a T3D snapshot')
    return table or None, model


def _backends(data, kind, category, group):
    path = kind+'.'+category
    programs = category == 'program'
    registry = _PROGRAMS[kind] if programs else _BUILTIN
    for name, entries in _table(group, path, registry).items():
        options = set(registry[name].split()) if programs else registry[name]
        item = path+'.'+name
        if programs and isinstance(entries, list):
            if not entries:
                raise ValueError(f'{item} cannot be empty')
        else:
            entries = [entries]
        for entry in entries:
            _table(entry, item, options | {'label'})
            if name == 'ReLU' and 'species' in entry:
                _channels(data, entry.pop('species'), item+'.species',
                          {'density': 'density_relu_flux', 'pressure': 'pressure_relu_flux'})
            yield {('model' if kind == 'flux' else 'source'): name, **entry}


def resolve_input(raw):
    """Resolve one input document before instantiating any external program."""
    data = deepcopy(raw)
    resolved = ResolvedInput(data)
    _framework(data)
    for kind in ('source', 'flux'):
        if kind not in data:
            continue
        group = data[kind]
        if kind == 'source' and (isinstance(group, list) or
                                 isinstance(group, dict) and 'source' in group):
            # Original [[source]] / [source] source="BEAMS3D".
            for entry in group if isinstance(group, list) else [group]:
                if not isinstance(entry, dict) or 'source' not in entry or set(entry) & {'program', 'builtin', 'file'}:
                    raise ValueError('Do not mix legacy [[source]] and source modules')
            continue
        if kind == 'flux' and 'model' in data:
            raise ValueError('Do not mix legacy [[model]] and [flux] modules')
        del data[kind]
        entries = []
        for category, table in _table(group, kind, {'program', 'builtin', 'file'}).items():
            if category == 'file':
                reader, model = _file(data, kind, table)
                if kind == 'flux':
                    resolved.flux_file = reader
                    entries.append(model)
                else:
                    resolved.source_file = reader
            elif kind == 'source' and category == 'builtin':
                _sources(data, table)
            else:
                entries.extend(_backends(data, kind, category, table))
        if kind == 'flux' and not entries:
            raise ValueError('An explicit [flux] needs at least one program, builtin model or file')
        if entries:
            selector = 'model' if kind == 'flux' else 'source'
            defaults = {'GS2-QL': 'GS2', 'ChangHinton': 'Chang-Hinton'}
            seen = set()
            for entry in entries:
                name = entry[selector]
                label = entry.get('label', defaults.get(name, name))
                if not isinstance(label, str) or not label.strip() or '/' in label or label == 'tot' or label in seen:
                    raise ValueError(f'Invalid or duplicate {kind} label {label!r}. Use unique labels')
                seen.add(label)
            data[selector] = entries
    _validate_framework(data)
    return resolved
