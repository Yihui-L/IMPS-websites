"""Steady source reconstruction on the initialized T3D state, without a time step."""
import csv
from dataclasses import dataclass
from pathlib import Path
from typing import Optional

import numpy as np
from netCDF4 import Dataset

from t3d.Logbook import info, warn
from t3d.TrinityIO import _atomic_output


@dataclass(frozen=True)
class InverseSettings:
    enabled: bool = False
    particle_species: Optional[list] = None
    power_species: Optional[list] = None
    write_csv: bool = True
    write_netcdf: bool = True

    @classmethod
    def from_inputs(cls, inputs):
        """Check the requested balance equations before launching external models."""
        options = cls(**inputs.get('inverse', {}))
        for key in ('enabled', 'write_csv', 'write_netcdf'):
            if type(getattr(options, key)) is not bool:
                raise ValueError(f'framework.inverse.{key} must be a boolean')
        if not options.enabled:
            return options
        if not (options.write_csv or options.write_netcdf):
            raise ValueError('Enable at least one inverse output format')
        if inputs.get('physics', inputs.get('debug', {})).get('scale_density_to') is not None:
            raise ValueError('Remove scale_density_to for inverse mode: it changes the target density')
        models = inputs.get('model', [])
        if not models:
            raise ValueError('Inverse mode requires an explicit flux closure')
        for model in ([models] if isinstance(models, dict) else models):
            if model.get('model') == 'PowerBalance':
                raise ValueError('PowerBalance derives fluxes from the sources being inferred')
            if model.get('dry_run'):
                raise ValueError('Inverse sources require computed fluxes, not a dry_run')
        for key in ('particle_species', 'power_species'):
            names = getattr(options, key)
            if names is None:
                continue
            if (not isinstance(names, list) or any(not isinstance(n, str) or not n for n in names)
                    or len(set(names)) != len(names)):
                raise ValueError(f'framework.inverse.{key} must list unique species types')
            available = {sp.get('type', 'deuterium'): sp for sp in inputs.get('species', [])}
            unknown = set(names) - set(available)
            if unknown:
                raise ValueError(f'Unknown framework.inverse.{key}: {sorted(unknown)}')
        return options

    @staticmethod
    def check_backends(inputs, species):
        geo = inputs.get('geometry', {})
        option = geo.get('geo_option', 'basic')
        models = inputs['model']
        for config in ([models] if isinstance(models, dict) else models):
            model = config.get('model', 'GX').lower()
            if model == 'knosos':
                if species.N_species != 2:
                    raise ValueError('KNOSOS predictive input fixes extra ions to trace fractions. '
                                     'It cannot represent the specified multi-ion profiles.')
                if option not in ('vmec', 'desc') or not str(geo.get('geo_file', '')).lower().endswith('.nc'):
                    raise ValueError('Inverse KNOSOS needs a VMEC-format wout .nc file')
            if model in ('neo', 'changhinton') and option != 'miller':
                raise ValueError(f'{model} requires Miller geometry in T3D')
            if model == 'gs2-ql' and option not in ('geqdsk', 'miller'):
                raise ValueError('GS2-QL requires GEQDSK or Miller geometry')

    def select_channels(self, species, flux_models):
        # Select *after* determining the original quasineutrality constraint.
        # Changing density.evolve before that could change the target profiles.
        for sp in species.get_species_list():
            if '/' in sp.type or sp.type in ('.', '..'):
                raise ValueError(f'Invalid inverse output group for species {sp.type!r}')
            # Keep original active equations in the evaluation. Omitting a
            # channel from output must not change its pressure-gradient stencil.
            if self.particle_species is not None and sp.type in self.particle_species:
                if sp is species.qneut_species or sp.density_equal_to is not None or sp.is_adiabatic:
                    raise ValueError(f'No independent particle equation for {sp.type}')
                sp.evolve_density = True
            if self.power_species is not None and sp.type in self.power_species:
                if sp.temperature_equal_to is not None or sp.is_adiabatic:
                    raise ValueError(f'No independent power equation for {sp.type}')
                sp.evolve_temperature = True
        species.n_evolve_keys = [s.type for s in species.get_species_list() if s.evolve_density]
        species.T_evolve_keys = [s.type for s in species.get_species_list() if s.evolve_temperature]
        species.N_dens_profiles = len(species.n_evolve_keys)
        species.N_temp_profiles = len(species.T_evolve_keys)
        species.N_profiles = species.evolve_count = species.N_dens_profiles + species.N_temp_profiles
        targets = {}
        equations = [('particle', k) for k in species.n_evolve_keys] + [('power', k) for k in species.T_evolve_keys]
        for row, (quantity, key) in enumerate(equations):
            requested = self.particle_species if quantity == 'particle' else self.power_species
            if requested is not None and key not in requested:
                continue
            if not any(_covers(m, species, quantity, key) for m in flux_models.get_models_list()):
                raise ValueError(f'No applicable {quantity} flux closure for inverse target {key}')
            targets[quantity, key] = row
        if not targets:
            raise ValueError('Inverse mode requires an independent equation. Set power_species '
                             'or particle_species, or enable a corresponding profile')
        return targets


def _covers(model, species, quantity, key):
    """A supplement's structurally absent channels are not measured zeros."""
    from t3d.flux_models.Import import Import_FluxModel
    from t3d.flux_models.RR import RechesterRosenbluth
    from t3d.flux_models.ChangHintonNeoclassical import ChangHintonNeo_FluxModel
    from t3d.flux_models.GX import GX_FluxModel
    from t3d.flux_models.KNOSOS import KNOSOS_FluxModel
    power = quantity == 'power'
    if isinstance(model, Import_FluxModel):
        field = 'heat_flux' if power else 'particle_flux'
        return species[key].flux_import[field].get('import', False)
    if isinstance(model, RechesterRosenbluth):
        return power and key == 'electron' and model.alpha_rr > 0
    if isinstance(model, ChangHintonNeo_FluxModel):
        return power and key == species.first_ion_type
    if isinstance(model, KNOSOS_FluxModel) and model.adiabatic_electrons and key == 'electron':
        return False
    if isinstance(model, GX_FluxModel) and model.adiabatic_species == key:
        return power and key == 'electron' and bool(model.target_chie_over_chii)
    return True


# Intensive fields use the channel source unit. Fluxes are whole-face rates.
_DENSITIES = ('required_total', 'coll', 'alpha', 'radiation', 'turbulent_exchange',
              'known_internal', 'required_external', 'aux', 'program', 'known_external', 'additional')
_RATES = ('throughput_in', 'throughput_out', 'shell_required_external', 'shell_additional',
          'cumulative_required_external', 'cumulative_additional')
_UNITS = {'power': ('MW', 'MW m-3'), 'particle': ('1e20 s-1', '1e20 m-3 s-1')}


def _balance(engine, quantity, key, volume, residual):
    """Convert the existing spatial defect and independently check the face balance."""
    sp, norms = engine.species, engine.norms
    item = sp[key]
    power = quantity == 'power'
    unit = norms.P_ref_MWm3 if power else norms.Sn_ref_SI20
    factor = 1.5 if power else 1.
    face = item.Fp_plus if power else item.Fn_plus
    flow = face(sp.ref_species, engine.geometry).profile * (factor * unit * norms.a_meters**3)
    labels = item.Sp_labeled if power else item.Sn_labeled

    def component(label):
        return labels[label].profile[:-1] * unit if label in labels else np.zeros_like(volume)

    fields = dict(throughput_in=np.r_[0., flow[:-1]], throughput_out=flow,
                  coll=component('coll'), alpha=component('alpha'), radiation=component('rad'),
                  turbulent_exchange=component('heating'), aux=component('aux'))
    fields['program'] = sum((component(src.label) for src in engine.source_models.get_sources_list()),
                            np.zeros_like(volume))
    internal = sum(fields[k] for k in ('coll', 'alpha', 'radiation', 'turbulent_exchange'))
    external = fields['aux'] + fields['program']
    required = (flow - fields['throughput_in']) / volume
    additional = factor * unit * residual[:-1]
    # Roundoff allowance includes cancellation of large in/out fluxes and source terms.
    scale = ((np.abs(flow) + np.abs(fields['throughput_in'])) / volume
             + sum(np.abs(fields[k]) for k in ('coll', 'alpha', 'radiation', 'turbulent_exchange',
                                               'aux', 'program')))
    if np.any(np.abs(required - internal - external - additional) > 2.e-12 * np.maximum(1., scale)):
        raise RuntimeError(f'Inconsistent source decomposition for {key} {quantity}')
    fields.update(required_total=required, known_internal=internal, required_external=required-internal,
                  known_external=external, additional=additional)
    for name in ('required_external', 'additional'):
        fields['shell_'+name] = fields[name] * volume
        fields['cumulative_'+name] = np.cumsum(fields['shell_'+name])
    if not all(np.isfinite(v).all() for v in fields.values()):
        raise FloatingPointError(f'Nonfinite inverse balance for {key} {quantity}')
    return fields


def _write_csv(path, result):
    coordinates = result['shell']
    with _atomic_output(path) as tmp, tmp.open('w', encoding='utf-8', newline='') as f:
        writer = csv.writer(f)
        writer.writerow(('quantity', 'species', 'rate_unit', 'source_unit', 'shell_index',
                         *coordinates, 'n_SI20', 'T_keV', *_DENSITIES, *_RATES))
        for (quantity, key), fields in result['channels'].items():
            n, temp = result['profiles'][key]
            for j in range(len(n)-1):
                writer.writerow((quantity, key, *_UNITS[quantity], j, *(v[j] for v in coordinates.values()),
                                 n[j], temp[j], *(fields[k][j] for k in (*_DENSITIES, *_RATES))))


def _write_netcdf(path, result, engine):
    def variable(group, name, values, units, dim='shell'):
        var = group.createVariable(name, 'f8', (dim,))
        var.units = units
        var[:] = values

    with _atomic_output(path) as tmp, Dataset(tmp, 'w') as nc:
        nc.mode_description = 'Steady inverse balance on frozen profiles. No time advance.'
        nc.inputs = Path(engine.trinity_infile).read_text(encoding='utf-8')
        nc.flux_label = engine.grid.flux_label
        nc.setncatts(result['equilibrium'])
        nc.source_convention = 'Positive adds particles or energy. Throughputs are positive outward.'
        nc.flux_models = ', '.join(engine.flux_models.models_dict)
        nc.source_programs = ', '.join(s.label for s in engine.source_models.get_sources_list())
        nc.createDimension('node', engine.grid.N_radial)
        nc.createDimension('shell', engine.grid.N_radial-1)
        variable(nc, 'rho_node', engine.grid.rho, '1', 'node')
        for name, data in result['shell'].items():
            variable(nc, name, data, 'm3' if name == 'volume_m3' else '1')
        profiles = nc.createGroup('profiles')
        for key, (n, temp) in result['profiles'].items():
            group = profiles.createGroup(key)
            variable(group, 'n_SI20', n, '1e20 m-3', 'node')
            variable(group, 'T_keV', temp, 'keV', 'node')
        for (quantity, key), fields in result['channels'].items():
            group = nc.createGroup(quantity+'/'+key)
            rate_unit, density_unit = _UNITS[quantity]
            for name in _DENSITIES:
                variable(group, name, fields[name], density_unit)
            for name in _RATES:
                variable(group, name, fields[name], rate_unit)


def infer_sources(engine):
    """One flux and known-source evaluation. Do not step or certify the equilibrium."""
    species, geo, grid = engine.species, engine.geometry, engine.grid
    info('Inverse source calculation: frozen equilibrium and profiles, no time advancement.')
    if not species.profiles_are_physical():
        raise ValueError('Inverse calculation requires positive finite density and pressure')
    profiles = {s.type: (s.n().profile.copy(), s.T().profile.copy()) for s in species.get_species_list()}
    if engine.physics.update_edge or engine.physics.update_source or geo.evolve_equilibrium:
        warn('Time-dependent feedback and equilibrium updates are inactive during source inference.')
    volume = geo.a_minor**3 * grid.drho / geo.G_fac.profile[:-1]
    if not np.all(np.isfinite(volume) & (volume > 0)):
        raise ValueError('Invalid active shell volumes for source inference')
    engine._evaluate_transport_terms(mode='diagnostic')
    for name, (n, temp) in profiles.items():
        if not (np.array_equal(species[name].n().profile, n) and np.array_equal(species[name].T().profile, temp)):
            raise RuntimeError('Flux/source evaluation modified the target profiles')
    physics = engine.physics
    temperatures = [key for quantity, key in engine.inverse_targets if quantity == 'power']
    if physics.radiation and 'electron' in temperatures:
        included = [s.type for s in species.get_species_list() if s.Z > 1 and s.type in physics.radiation_ions]
        warn(f'Mavrin cooling includes {included} only. No separate hydrogenic bremsstrahlung is added.')
        Te = profiles['electron'][1][:-1]
        if np.any((Te < .1) | (Te >= 100.)):
            warn('Mavrin cooling is zero outside 0.1 <= Te < 100 keV on affected shells.')
    if physics.turbulent_exchange and temperatures and not any(
            np.any(species[k].heat.profile) for k in temperatures):
        warn('No nonzero turbulent heating was returned for the selected energy equations.')
    if physics.alpha_heating and 'deuterium' in profiles and 'tritium' not in profiles and physics.f_tritium:
        warn(f'Alpha heating assumes a D/T mixture with f_tritium={physics.f_tritium}. Use 0 for pure D.')
    residual = engine.solver.spatial_residual(species).reshape(-1, grid.N_radial)
    channels = {pair: _balance(engine, *pair, volume, residual[row])
                for pair, row in engine.inverse_targets.items()}
    result = dict(profiles=profiles, channels=channels, equilibrium=geo.equilibrium_metadata(),
                  shell=dict(rho=grid.rho[:-1], rho_in=np.r_[0., grid.midpoints[:-1]],
                             rho_out=grid.midpoints, volume_m3=volume))
    for (quantity, key), fields in channels.items():
        unit = _UNITS[quantity][0]
        info(f'{key} {quantity}: required external = {fields["cumulative_required_external"][-1]:.12g} '
             f'{unit}, additional = {fields["cumulative_additional"][-1]:.12g} {unit}')
    stem = engine.logger.f_save[:-len('.log.npy')]
    if engine.inverse.write_netcdf:
        _write_netcdf(stem+'.inverse.nc', result, engine)
        info(f'Wrote {stem}.inverse.nc')
    if engine.inverse.write_csv:
        _write_csv(stem+'.inverse.csv', result)
        info(f'Wrote {stem}.inverse.csv')
    return result
