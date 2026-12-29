from collections import OrderedDict
import copy
import re
from numbers import Real

import numpy as np
from scipy.special import erf, erfc

from t3d.Profiles import FluxProfile, GridProfile
from t3d.Logbook import info, warn
import t3d.constants

m_proton_cgs = t3d.constants.M_PROTON_CGS  # mass of proton in grams
e_cgs = t3d.constants.ELEMENTARY_CHARGE  # in Coulombs


# (mass in T3D proton-mass units, fixed charge in e, diagnostic tag).
# Isotopes use the mass-number approximation of H/D/T. Unspecified isotopic
# mixes use approximate atomic weights, following the original B/C/O entries
# (new elemental values from https://ciaaw.org/abridged-atomic-weights.htm).
# These are transport defaults, not a calculation of charge-state populations.
# The legacy tungsten charge is 72, not the fully stripped nuclear charge 74.
_SPECIES_DEFAULTS = {
    'electron':  (0.000544617021, -1., 'e'),
    'hydrogen':  (1., 1., 'H'),
    'deuterium': (2., 1., 'D'),
    'tritium':   (3., 1., 'T'),
    'helium':    (4., 2., 'He'),
    'helium3':   (3., 2., 'He3'),
    'helium4':   (4., 2., 'He4'),
    'lithium':   (6.94, 3., 'Li'),
    'beryllium': (9.0122, 4., 'Be'),
    'boron':     (10.811, 5., 'B'),
    'boron11':   (11., 5., 'B11'),
    'carbon':    (12.011, 6., 'C'),
    'nitrogen':  (14.007, 7., 'N'),
    'oxygen':    (15.999, 8., 'O'),
    'neon':      (20.18, 10., 'Ne'),
    'argon':     (39.95, 18., 'Ar'),
    'krypton':   (83.798, 36., 'Kr'),
    'xenon':     (131.29, 54., 'Xe'),
    'tungsten':  (183.84, 72., 'W'),
}


def _finite_number(value):
    return isinstance(value, Real) and not isinstance(value, bool) and np.isfinite(value)


def _check_table(table, name, *, switches=(), numbers=(), other=()):
    """Validate TOML types before truth tests or NumPy broadcasting."""
    if not isinstance(table, dict):
        raise ValueError(f'{name} must be a table')
    for key, value in table.items():
        if key in switches:
            if not isinstance(value, bool):
                raise ValueError(f'{name}.{key} must be a boolean')
        elif key in numbers:
            if not _finite_number(value):
                raise ValueError(f'{name}.{key} must be a finite real number')
        elif key not in other:
            raise ValueError(f'Unknown setting {name}.{key}')


def _require_import(reader, field):
    if getattr(reader, 'imported', None) is None:
        raise ValueError(f'Configure an import reader before selecting import=true for {field}')


_GAUSSIAN = ('center', 'width', 'height', 'integrated')


def _check_profile(table, name, *, zeff=False):
    switches = ('import', 'from_species' if zeff else 'evolve')
    strings = ('shape', 'key', 'profstr') + (() if zeff else ('func', 'init_to', 'equal_to'))
    _check_table(table, name, switches=switches,
                 numbers=('core', 'edge', 'sep', 'alpha', 'alpha1', 'lineavg', 'volavg', *_GAUSSIAN),
                 other=('coefs', *strings))
    for key in strings:
        if key in table and (not isinstance(table[key], str) or not table[key].strip()):
            raise ValueError(f'{name}.{key} must be a nonempty string')
    for key in ('lineavg', 'volavg', 'width', 'integrated'):
        if key in table and table[key] <= 0.:
            raise ValueError(f'{name}.{key} must be positive')
    if 'coefs' in table:
        coefs = table['coefs']
        if not isinstance(coefs, (tuple, list, np.ndarray)) or not all(_finite_number(x) for x in coefs):
            raise ValueError(f'{name}.coefs must be an array of finite numbers')
    if table.get('from_species') and table.get('import'):
        raise ValueError(f'{name}.from_species and import cannot both be true')


def _aux_table(sp, name, alias):
    if name in sp and alias in sp:
        raise ValueError(f'{name} and {alias} specify the same source')
    table = sp.get(name, sp.get(alias, {}))
    _check_table(table, name, switches=('import',), numbers=_GAUSSIAN, other=('shape', 'keys'))
    if table.get('import'):
        if set(table).intersection((*_GAUSSIAN, 'shape')):
            raise ValueError(f'{name} cannot combine file and Gaussian sources')
    elif ('keys' in table and 'import' not in table) or table.get('shape', 'gaussian') != 'gaussian':
        raise ValueError(f'{name} expects a Gaussian or import=true with optional keys')
    return table


def _relu_table(sp, name):
    table = sp.get(name, {})
    slopes = ('slope0', 'slope1') if name == 'pressure_relu_flux' else ()
    _check_table(table, name, numbers=('critical_gradient', 'critical_gradient0',
                                      'critical_gradient1', 'slope', 'noise_frac', *slopes))
    ignored = sorted(set(table).intersection(('noise_frac', *slopes)))
    if ignored:
        warn(f'{name} for {sp.get("type", "deuterium")}: compatibility options {ignored} '
             'are ignored. Use slope and the model-level noise.')
    return table


class SpeciesDict():

    def __init__(self, inputs, grid):
        species_list_params = inputs.get('species', {})
        self.N_species = len(species_list_params)
        self.N_radial = grid.N_radial
        self.grid = grid

        # create dictionary of species objects, keyed by species type (e.g. 'deuterium', 'electron', etc)
        self.species_dict = OrderedDict()
        self.has_adiabatic_species = False
        reference_species_count = 0
        adiabatic_species_count = 0
        bulk_ion_count = 0
        impurity_count = 0
        impurity_type = None
        first_ion_type = None
        last_ion_type = None
        explicit_qn = []
        last_evolving_ion_type = None

        self.N_dens_profiles = 0
        self.N_temp_profiles = 0
        self.N_profiles = 0
        self.n_evolve_keys = []
        self.T_evolve_keys = []
        self.n_equalto_keys = []
        self.T_equalto_keys = []

        for idx, sp in enumerate(species_list_params):
            # initialize a species object
            s = Species(sp, grid)
            # store species object in dictionary keyed by species type (e.g. 'deuterium', 'electron', etc)
            if s.type in self.species_dict:
                raise ValueError(f"Duplicate species type {s.type!r}")
            self.species_dict[s.type] = s
            if s.qneut:
                explicit_qn.append(s.type)

            # check for adiabatic species
            if s.is_adiabatic:
                adiabatic_species_count = adiabatic_species_count + 1
                adiabatic_type = s.type
                s.evolve_density = False
                s.evolve_temperature = False

            # check for reference species
            if s.use_as_reference:
                reference_species_count = reference_species_count + 1
                reference_type = s.type

            # check for bulk ion species
            if s.bulk_ion:
                bulk_ion_count = bulk_ion_count + 1
                bulk_ion_type = s.type
                if s.type == 'electron':
                    raise ValueError("Electrons cannot be used as bulk ion species")

            # check for impurity species
            if s.Zeff_target is not None and not s.impurity:
                raise ValueError(f"Species {s.type!r} cannot specify a Zeff target with impurity=false")
            if s.impurity:
                if s.type == "electron":
                    raise ValueError("Electrons cannot be an initialization impurity")
                impurity_count = impurity_count + 1
                impurity_type = s.type

            # save the type of the first listed ion species
            if first_ion_type is None and s.type != 'electron':
                first_ion_type = s.type

            if s.density_equal_to is not None:
                s.evolve_density = False
                self.n_equalto_keys.append(s.type)
            if s.evolve_density:
                self.N_dens_profiles = self.N_dens_profiles + 1
                # make a list of species types that will evolve density
                self.n_evolve_keys.append(s.type)
            if s.temperature_equal_to is not None:
                s.evolve_temperature = False
                self.T_equalto_keys.append(s.type)
            if s.evolve_temperature:
                self.N_temp_profiles = self.N_temp_profiles + 1
                # make a list of species types that will evolve temperature
                self.T_evolve_keys.append(s.type)

            # save the type of the last ion species
            if s.type != 'electron':
                last_ion_type = s.type
                if s.evolve_density:
                    last_evolving_ion_type = s.type
            else:
                self.sidx_electron = idx

        if "electron" not in self.species_dict or last_ion_type is None:
            raise ValueError("Transport requires an electron species and at least one ion species")
        if impurity_count > 1:
            raise ValueError("Only one species may be marked as the initialization impurity")
        if len(explicit_qn) > 1:
            raise ValueError("Only one species may set qneut_species=true")
        # Eliminate a root with nonzero effective charge. Linked species can
        # already impose neutrality identically (e.g. n_H=n_e), in which
        # case the independent density must not be removed.
        roots = self._profile_link_roots("density")
        charge, scale = self._root_charges(roots)
        independent = {key for key in charge if self._nonzero_charge(charge[key], scale[key])}
        if explicit_qn:
            qneut_type = explicit_qn[0]
            if self[qneut_type].density_equal_to is not None:
                raise ValueError(f"The quasineutral species {qneut_type!r} cannot also set density.equal_to")
            if qneut_type not in independent:
                raise ValueError(f"The selected quasineutral species {qneut_type!r} has zero independent charge")
        else:
            free_ions = [s.type for s in self.get_species_list()
                         if s.type != "electron" and s.density_equal_to is None]
            priority = [impurity_type, last_evolving_ion_type, *reversed(free_ions), "electron"]
            qneut_type = next((k for k in priority if k in independent), None)
        if qneut_type is not None and len(independent) == 1 and len(charge) == 1:
            raise ValueError("Inconsistent charge in density links: linked ion charge does not sum to the electron density")
        self.qneut_species = None if qneut_type is None else self[qneut_type]

        if self.qneut_species is not None and self.qneut_species.evolve_density:
            self.N_dens_profiles -= 1
            self.qneut_species.evolve_density = False
            self.n_evolve_keys.remove(qneut_type)

        # number of evolved profiles
        self.N_profiles = self.N_dens_profiles + self.N_temp_profiles

        # sanity checks
        for role, count in (('adiabatic', adiabatic_species_count),
                            ('reference', reference_species_count), ('bulk ion', bulk_ion_count)):
            if count > 1:
                raise ValueError(f"Cannot specify more than one {role} species")
        # Validate all initial dependencies before any profile import, even
        # if quasineutrality will later override one initial density.
        self._profile_link_roots("density", initial=True)
        self._profile_link_roots("temperature", initial=True)

        # create member labeling adiabatic species
        if adiabatic_species_count == 1:
            self.adiabatic_species = self.species_dict[adiabatic_type]
            self.has_adiabatic_species = True

        # create member labeling reference species
        if reference_species_count == 0:
            self.ref_species = self.species_dict[first_ion_type]
        else:
            self.ref_species = self.species_dict[reference_type]

        # create member labeling electron species
        self.electron = self.species_dict['electron']

        # create member labeling bulk ion species
        if bulk_ion_count == 0:
            # default bulk to first ion species in input file
            self.bulk_ion = self.species_dict[first_ion_type]
            bulk_ion_type = first_ion_type
        else:
            self.bulk_ion = self.species_dict[bulk_ion_type]
        self.other_ions_dict = OrderedDict(self.species_dict)
        del self.other_ions_dict['electron']
        del self.other_ions_dict[bulk_ion_type]

        # create member labeling impurity species
        if impurity_count == 1:
            self.impurity = self.species_dict[impurity_type]
        else:
            self.impurity = None

        self.first_ion_type = first_ion_type

        self.evolve_count = len(self.n_evolve_keys) + len(self.T_evolve_keys)

        self.clear_fluxes()
        self.clear_sources()

    def __getitem__(self, s_type):
        '''
        accessor that allows a particular element (Species) of the species_dict dictionary to be accessed via species[s_type] == species.species_dict[s_type]
        s_type is a String
        '''
        return self.species_dict[s_type]

    def remove(self, s_type, in_place=False):
        """Remove a nonessential ion before initializing physical profiles.

        A live transport state cannot lose a species without redefining its
        charge balance, sources, solver dimensions and diagnostics. Use the
        drop argument of get_masses/get_charges for a filtered output view.
        """
        if not isinstance(in_place, bool):
            raise ValueError("in_place must be a boolean")
        item = self[s_type]
        if any(hasattr(s, 'n_prof') or hasattr(s, 'p_prof') for s in self.get_species_list()):
            raise ValueError("Cannot remove a species after profile initialization")
        if item in (self.electron, self.bulk_ion, self.ref_species, self.qneut_species):
            raise ValueError("Cannot remove the electron, bulk, reference or quasineutral species")

        # Check a proposed dictionary before touching either the original
        # members or their derivative maps. Even removing a dependent ion
        # can leave a zero-charge root or invalidate implicit neutrality.
        trial = copy.copy(self)
        trial.species_dict = self.species_dict.copy()
        del trial.species_dict[s_type]
        trial._profile_link_roots("density", initial=True)
        trial._profile_link_roots("temperature", initial=True)
        charge, scale = trial._root_charges(trial._profile_link_roots("density"))
        active = {k: z for k, z in charge.items() if trial._nonzero_charge(z, scale[k])}
        root = trial.qneut_species
        if ((root is None and active) or (root is not None and
                (root.type not in active or min(active.values()) >= 0 or max(active.values()) <= 0))):
            raise ValueError("Removing this species would break quasineutrality")

        if not in_place:
            trial = copy.deepcopy(trial)
        trial.N_species = len(trial.species_dict)
        trial.sidx_electron = list(trial.species_dict).index("electron")
        trial.first_ion_type = next(k for k in trial.species_dict if k != "electron")
        trial.other_ions_dict = OrderedDict((k, s) for k, s in trial.species_dict.items()
                                            if s is not trial.electron and s is not trial.bulk_ion)
        if item.impurity:
            trial.impurity = None
        if item.is_adiabatic:
            trial.has_adiabatic_species = False
            del trial.adiabatic_species
        for name in ("n_evolve_keys", "T_evolve_keys", "n_equalto_keys", "T_equalto_keys"):
            setattr(trial, name, [k for k in getattr(trial, name) if k != s_type])
        trial.N_dens_profiles = len(trial.n_evolve_keys)
        trial.N_temp_profiles = len(trial.T_evolve_keys)
        trial.N_profiles = trial.evolve_count = trial.N_dens_profiles + trial.N_temp_profiles
        for s in trial.get_species_list():
            for name in ("dpflux_dkn", "dqflux_dkn", "dheat_dkn", "dpflux_dkT", "dqflux_dkT",
                         "dheat_dkT", "dSn_dn", "dSn_dT", "dSp_dn", "dSp_dT"):
                getattr(s, name).pop(s_type, None)
        trial.clear_fluxes()
        trial.clear_sources()
        if in_place:
            self.__dict__ = trial.__dict__
            return self
        return trial

    def get_species_list(self):
        '''
        return list of all elements of species_dict. each element is a Species class member
        '''

        return self.species_dict.values()

    def print_info(self):
        info("  Species Information")
        info(f"    This calculation contains {[s for s in self.species_dict]} species.")
        info(f"    The '{self.bulk_ion.type}' species is treated as the bulk ions.")
        if self.impurity:
            info(f"    The '{self.impurity.type}' species is treated as the impurity.")
        info(f"    Evolving densities: {self.n_evolve_keys}")
        for t in self.n_equalto_keys:
            info(f"    The '{t}' density will be kept equal to {self.species_dict[t].density_equal_to_frac} * {self.species_dict[t].density_equal_to} density.")
        if self.qneut_species:
            info(f"    The '{self.qneut_species.type}' density will be set by quasineutrality.")
        info(f"    Zeff = {self.Zeff().profile}")
        info(f"    Evolving temperatures: {self.T_evolve_keys}")
        for t in self.T_equalto_keys:
            info(f"    The '{t}' temperature will be kept equal to {self.species_dict[t].temperature_equal_to_frac} * {self.species_dict[t].temperature_equal_to} temperature.")

        if self.has_adiabatic_species:
            info(f"    The '{self.adiabatic_species.type}' species will be treated adiabatically.")

        info(f"    Using '{self.ref_species.type}' as the reference species for turbulence calculations.")

        info(f"    Total number of (parallelizable) flux tube calculations per step = {(self.N_radial-1)*(1 + self.evolve_count)}.")

    def init_profiles_and_sources(self, geo, norms, imported=None, source_import=None):
        for s in self.get_species_list():
            s.init_profiles(self.grid, geo, norms, imported)

        # Density and temperature choices are independent. Snapshot the
        # prescribed T before changing n and rebuild p only afterwards.
        temperatures = {s.type: s.T() for s in self.get_species_list()}
        if self.impurity is not None and self.impurity.Zeff_target is not None:
            # Initialize the undiluted background; imposing quasineutrality
            # with the pre-dilution impurity already present is incorrect.
            # Restore the supplied ratios before each initialization. The
            # constrained evolution uses the diluted ratios afterwards.
            for s in self.get_species_list():
                if s.density_equal_to == 'electron':
                    s.density_equal_to_frac = s._undiluted_density_ratio
            self.enforce_equal_to_density(fixed_T=True, init=True)
            self.enforce_Zeff_target(fixed_T=True)
            self._enforce_evolution_constraints()
        else:
            self._enforce_evolution_constraints(initial=True)
        for s in self.get_species_list():
            s.p_prof = s.n()*temperatures[s.type]
        self.enforce_equal_to_temperature(init=True)
        for s in self.get_species_list():
            s.n_init = GridProfile(s.n().profile.copy(), self.grid)
            s.T_init = GridProfile(s.T().profile, self.grid)
            s.p_init = GridProfile(s.p().profile, self.grid)
        if not self.profiles_are_physical():
            raise ValueError("Initial density and pressure must be positive and finite for every species")

        if self.evolve_count > 0:
            self.nt_vec = self.get_vec_from_profs()

        self.norms = norms

        # Compute beta_prime (to be used only if beta_prime is set
        # to be a constant rather than evolving with species)
        if geo.beta_prime_const:
            if geo.force_beta_prime_species:
                self.beta_prime = geo.beta_prime
            else:
                beta_ref = self.ref_species.beta(geo.Btor).toFluxProfile().profile
                ns, Ts, _ = self.get_profiles_on_flux_grid(normalize=True, a_minor=geo.a_minor)
                kns, kTs, _, _ = self.get_grads_on_flux_grid(pert_n=None, pert_T=None)
                self.beta_prime = -beta_ref * np.sum(ns*Ts*(kns+kTs), axis=0)
        self.Paux = GridProfile(0, self.grid)
        for s in self.get_species_list():
            s.init_aux_sources(self.grid, geo, norms, imported if source_import is None else source_import)
            self.Paux += s.Sp_labeled['aux']

    def get_vec_from_profs(self):
        '''
        copy and concatenate values from evolving species profiles into a numpy vector
        '''
        nt_vec = []

        for t in self.n_evolve_keys:
            nt_vec.append(self.species_dict[t].n().profile)

        for t in self.T_evolve_keys:
            nt_vec.append(self.species_dict[t].p().profile)

        nt_vec = np.concatenate(nt_vec) if nt_vec else np.empty(0)

        return nt_vec

    def enforce_quasineutrality(self, fixed_T=False):
        temperatures = {s.type: s.T() for s in self.get_species_list()} if fixed_T else {}
        self._enforce_evolution_constraints()
        for key, T in temperatures.items():
            self[key].p_prof = self[key].n()*T

    def enforce_Zeff_target(self, fixed_T=False):
        """Initialize one impurity and dilute the original ions proportionally."""
        impurity, electron = self.impurity, self.electron
        Z = impurity.Z
        target = impurity.Zeff_target
        others = [s for s in self.get_species_list() if s not in (electron, impurity)]
        ne = electron.n()
        charge = sum((s.Z*s.n() for s in others), GridProfile(0., self.grid))
        if (not np.all(np.isfinite(ne.profile) & (ne.profile > 0))
                or not np.allclose(charge.profile, ne.profile, rtol=1e-9, atol=0)):
            raise ValueError('Zeff initialization requires the non-impurity ions and electrons to balance charge first')
        if impurity.density_equal_to is not None or electron.density_equal_to is not None:
            raise ValueError('Zeff initialization cannot combine equal_to density for its impurity or electrons')
        if any(s.density_equal_to == impurity.type for s in others):
            raise ValueError('Zeff initialization cannot combine background ion density linked to its impurity')

        zbg = sum((s.Z**2*s.n() for s in others), GridProfile(0., self.grid))/ne
        # z_target = lambda*z_background + (1-lambda)*Z_impurity.
        if not np.isfinite(target) or not np.all((zbg.profile < target) & (target < Z)):
            raise ValueError('Zeff target must lie strictly between the background Zeff and impurity charge')
        dilution = (Z-target)/(Z-zbg)
        electron_links = [s for s in others if s.density_equal_to == electron.type]
        if electron_links and not np.allclose(dilution.profile, dilution[0], rtol=1e-12, atol=0):
            raise ValueError('Zeff target needs radial dilution incompatible with a constant equal_to electron density ratio')
        for s in electron_links:
            s.density_equal_to_frac *= dilution[0]
        impurity.set_n(ne*(1-dilution)/Z, fixed_T=fixed_T)
        for s in others:
            s.set_n(s.n()*dilution, fixed_T=fixed_T)

    def _profile_link_roots(self, field, initial=False, free=None):
        """Express linked values as a constant factor times their root value."""
        active, roots = set(), {}

        def walk(name):
            if name not in self.species_dict:
                raise ValueError(f"Unknown species {name!r} in {field} profile link")
            if name in active:
                raise ValueError(f"Cycle in species {field} profile links")
            if name not in roots:
                active.add(name)
                item = self[name]
                link_type = "equal_to"
                target = getattr(item, f"{field}_{link_type}")
                if target is None and initial:
                    link_type = "init_to"
                    target = getattr(item, f"{field}_{link_type}")
                if name == free or target is None:
                    root, factor = name, 1.
                else:
                    root, factor = walk(target)
                    factor *= getattr(item, f"{field}_{link_type}_frac")
                    if not np.isfinite(factor) or factor <= 0:
                        raise ValueError(f"Invalid combined {field} profile-link multiplier")
                roots[name] = (root, factor)
                active.remove(name)
            return roots[name]

        for name in self.species_dict:
            walk(name)
        return roots

    def _root_charges(self, roots):
        charge, scale = {}, {}
        for name, (root, ratio) in roots.items():
            current = self[name].Z*ratio
            charge[root] = charge.get(root, 0.) + current
            scale[root] = scale.get(root, 0.) + abs(current)
        return charge, scale

    @staticmethod
    def _nonzero_charge(charge, charge_scale):
        return abs(charge) > 8*np.finfo(float).eps*charge_scale

    def enforce_equal_to_density(self, fixed_T=False, init=False):
        roots = self._profile_link_roots("density", initial=init)
        values = {key: self[key].n() for key in self.species_dict}
        for key, (root, factor) in roots.items():
            if key != root:
                self[key].set_n(factor*values[root], fixed_T=fixed_T)

    def enforce_equal_to_temperature(self, init=False):
        roots = self._profile_link_roots("temperature", initial=init)
        values = {key: self[key].T() for key in self.species_dict}
        for key, (root, factor) in roots.items():
            if key != root:
                self[key].set_T(factor*values[root])

    def _enforce_evolution_constraints(self, initial=False):
        qkey = self.qneut_species.type if self.qneut_species is not None else None
        roots = self._profile_link_roots("density", initial=initial, free=qkey)
        charge, scale = self._root_charges(roots)
        values = {root: self[root].n() for root in charge}
        if qkey is not None:
            other = {key: z for key, z in charge.items() if key != qkey
                     and self._nonzero_charge(z, scale[key])}
            if self._nonzero_charge(charge[qkey],scale[qkey]):
                total = sum((z*values[key] for key,z in other.items()), GridProfile(0., self.grid))
                values[qkey] = -total/charge[qkey]
            elif other:
                raise ValueError("Initial density links cancel the selected quasineutral root but leave uncompensated charge")
        for key, (root, factor) in roots.items():
            if key != root or key == qkey:
                self[key].n_prof = factor*values[root]

    def _enforce_evolution_temperatures(self):
        self.enforce_equal_to_temperature()

    def get_profs_from_vec(self, nt_vec):
        """Unpack independent n and p values; keep the boundary node fixed."""
        expected = (self.N_radial*(len(self.n_evolve_keys) + len(self.T_evolve_keys)),)
        nt_vec = np.asarray(nt_vec, dtype=float)
        if nt_vec.shape != expected:
            raise ValueError(f"Expected independent profile vector of shape {expected}, got {nt_vec.shape}")
        for i, key in enumerate(self.n_evolve_keys):
            start = i*self.N_radial
            self[key].n().profile[:-1] = nt_vec[start:start+self.N_radial-1]
        for s in self.get_species_list():
            if not s.evolve_density:
                s.n_prof = GridProfile(s.n_init.profile, self.grid)
        self._enforce_evolution_constraints()

        for i, key in enumerate(self.T_evolve_keys, start=self.N_dens_profiles):
            start = i*self.N_radial
            self[key].p().profile[:-1] = nt_vec[start:start+self.N_radial-1]
        for s in self.get_species_list():
            if not s.evolve_temperature:
                s.p_prof = s.T_init*s.n()
        self._enforce_evolution_temperatures()

    def profile_scratch(self):
        """An isolated set of profile values; never modifies backend state."""
        scratch = copy.copy(self)
        scratch.species_dict = OrderedDict()
        for s in self.get_species_list():
            item = copy.copy(s)
            item.n_prof = GridProfile(s.n().profile.copy(), self.grid)
            item.p_prof = GridProfile(s.p().profile.copy(), self.grid)
            for attr in ('n_init', 'T_init', 'p_init'):
                if hasattr(s, attr):
                    setattr(item, attr, GridProfile(getattr(s, attr).profile, self.grid))
            item.Sn_labeled = s.Sn_labeled.copy()
            item.Sp_labeled = s.Sp_labeled.copy()
            scratch.species_dict[s.type] = item
        for key in ("qneut_species", "ref_species", "electron", "bulk_ion", "impurity", "adiabatic_species"):
            item = getattr(self, key, None)
            if item is not None:
                setattr(scratch, key, scratch[item.type])
        scratch.other_ions_dict = OrderedDict((key, scratch[key]) for key in self.other_ions_dict)
        return scratch

    def profiles_are_physical(self):
        for s in self.get_species_list():
            for arr in (s.n().profile, s.p().profile):
                if not np.all(np.isfinite(arr) & (arr > 0)):
                    return False
            with np.errstate(over='ignore', under='ignore'):
                temperature = s.p().profile / s.n().profile
            if not np.all(np.isfinite(temperature) & (temperature > 0.)):
                return False
        return True

    def get_profiles_on_grid(self, normalize=False, pert_n=None, pert_T=None, pert_idx=None, rel_step=0.1):
        """Default probes affect every interior node and return a zero edge increment."""

        if pert_n is not None and pert_T is not None:
            raise ValueError("Perturb one independent profile at a time")
        idx = np.arange(self.N_radial-1) if pert_idx is None else np.arange(self.N_radial)[pert_idx]
        state = self
        df = np.zeros(self.N_radial)
        if pert_n is not None or pert_T is not None:
            key = pert_n if pert_n is not None else pert_T
            keys = self.n_evolve_keys if pert_n is not None else self.T_evolve_keys
            if key not in keys or np.any(np.asarray(idx) == self.N_radial-1):
                raise ValueError("Profile perturbations require an independent, non-boundary degree of freedom")
            if not _finite_number(rel_step):
                raise ValueError("A profile probe requires a finite relative step")
            offset = 0 if pert_n is not None else self.N_dens_profiles
            start = (offset + keys.index(key))*self.N_radial
            y = self.get_vec_from_profs()
            df[idx] = rel_step*(self[key].n() if pert_n is not None else self[key].T()).profile[idx]
            previous = y[start+idx]
            y[start+idx] += df[idx] if pert_n is not None else df[idx]*self[key].n().profile[idx]
            if np.any(y[start+idx] == previous):
                raise ValueError("A profile probe must produce a nonzero independent increment")
            state = self.profile_scratch()
            state.get_profs_from_vec(y)
            if not state.profiles_are_physical():
                raise ValueError("Profile perturbation produced nonpositive density or pressure")
        ns = np.stack([s.n().profile for s in state.get_species_list()])
        Ts = np.stack([s.T().profile for s in state.get_species_list()])
        if normalize:
            n_ref = self.ref_species.n().profile
            T_ref = self.ref_species.T().profile
            ns, Ts = ns/n_ref, Ts/T_ref
            if pert_n is not None:
                df /= n_ref
            if pert_T is not None:
                df /= T_ref
        return ns, Ts, df if pert_idx is None else df[pert_idx]

    def get_densities_on_flux_grid(self):
        """Interpolate all species with the same stencil on each face.

        Applying the positivity fallback to individual species breaks the
        linear charge and density-link constraints. If any face density is
        nonpositive, use the same neighboring-node mean for every species
        there, retaining those constraints and second-order accuracy.
        """
        densities = [s.n() for s in self.get_species_list()]
        face = np.stack([n.toFluxProfile(positive=False).profile for n in densities])
        fallback = np.any((face <= 0.) | ~np.isfinite(face), axis=0)
        if np.any(fallback):
            for row, n in zip(face, densities):
                row[fallback] = (0.5*n.profile[:-1] + 0.5*n.profile[1:])[fallback]
        return face

    def get_profiles_on_flux_grid(self, normalize=False, a_minor=1.0):

        ns = self.get_densities_on_flux_grid()
        Ts = np.zeros((self.N_species, self.N_radial-1))
        nus = np.zeros((self.N_species, self.N_radial-1))

        if normalize:
            # reference values for flux tube calculation
            ref_ind = next(i for i, item in enumerate(self.get_species_list()) if item is self.ref_species)
            n_ref = ns[ref_ind].copy()  # 10^20 m^-3
            T_ref = self.ref_species.T().toFluxProfile()  # keV
            vt_ref = self.ref_species.norms.vT_ref*T_ref**0.5  # m/s

        for i, s in enumerate(self.get_species_list()):
            n = ns[i]
            T = s.T().toFluxProfile()
            nu_ss = s.collision_frequency(s).toFluxProfile()

            if normalize:
                n = n/n_ref
                T = T/T_ref
                nu_ss = nu_ss*a_minor/vt_ref

            ns[i,:] = n
            Ts[i,:] = T
            nus[i,:] = nu_ss

        return ns, Ts, nus

    def get_grads_on_flux_grid(self, pert_n=None, pert_T=None, abs_step=None):
        """Return face gradients and the probe along one independent direction."""
        all_species = list(self.get_species_list())
        face_n = self.get_densities_on_flux_grid()
        shape = face_n.shape
        kns, kts, kps = (np.zeros(shape) for _ in range(3))
        rows = {s.type: i for i, s in enumerate(all_species)}
        for i, s in enumerate(all_species):
            kn, kt, kp = s.get_fluxgrads()
            kns[i] = kn.profile if hasattr(kn, "profile") else kn
            kts[i] = kt.profile if hasattr(kt, "profile") else kt
            kps[i] = kp.profile if hasattr(kp, "profile") else kp

        if pert_n is not None and pert_T is not None:
            raise ValueError("A flux probe must perturb either density or pressure, not both")
        key = pert_n if pert_n is not None else pert_T
        q = self.qneut_species
        terms = {} if q is None else {q.type: (1.0, 0.0)}

        def coefficients(name):
            if name not in terms:
                item = self[name]
                link = getattr(item, "density_equal_to", None)
                if link is None:
                    terms[name] = (0.0, float(name == pert_n))
                else:
                    a, b = coefficients(link)
                    terms[name] = (item.density_equal_to_frac*a, item.density_equal_to_frac*b)
            return terms[name]

        def density_root(item):
            link = getattr(item, "density_equal_to", None)
            return item if link is None else density_root(self[link])

        # I[-n'/n] is not -I[n']/I[n] for varying species fractions. As in
        # the perturbations, enforce charge balance of physical dn/drho at
        # each face while keeping the independent log-gradients unchanged.
        for item in all_species:
            if getattr(item, "density_equal_to", None) is not None:
                kns[rows[item.type]] = kns[rows[density_root(item).type]]
        if q is not None:
            a = sum(item.Z*coefficients(item.type)[0] for item in all_species)
            if a == 0. or not np.isfinite(a):
                raise ValueError("Density constraints do not determine the quasineutral gradient")
            charged = sum((item.Z*face_n[i]*kns[i] for i, item in enumerate(all_species)
                           if coefficients(item.type)[0] == 0.), np.zeros(shape[1]))
            q_kn = -charged/(a*face_n[rows[q.type]])
            for i, item in enumerate(all_species):
                if coefficients(item.type)[0] != 0.:
                    kns[i] = q_kn

        done = set()
        def set_temperature_gradient(item):
            if item.type not in done:
                i = rows[item.type]
                link = getattr(item, "temperature_equal_to", None)
                if link is not None:
                    set_temperature_gradient(self[link])
                    kts[i] = kts[rows[link]]
                elif item.evolve_temperature:
                    kts[i] = kps[i]-kns[i]
                else:
                    kts[i] = item.T().log_gradient().toFluxProfile(positive=False).profile * -1.
                kps[i] = kns[i]+kts[i]
                done.add(item.type)

        for item in all_species:
            set_temperature_gradient(item)
        if key is None:
            return kns, kts, kps, np.zeros(shape[1])

        probed = self[key]
        if ((pert_n is not None and (probed is q or not getattr(probed, 'evolve_density', True)))
                or (pert_T is not None and not probed.evolve_temperature)):
            raise ValueError(f"Cannot perturb dependent or fixed gradient for {key!r}")
        if abs_step is not None and (not _finite_number(abs_step) or abs_step < 0.):
            raise ValueError("Gradient probe abs_step must be finite and nonnegative")
        base = kns[rows[key]] if pert_n is not None else kts[rows[key]]
        dkap = np.maximum(probed.rel_step*np.abs(base), probed.abs_step if abs_step is None else abs_step)
        signed = -dkap if pert_n is not None else dkap
        if not np.all(np.isfinite(dkap) & (dkap > 0.) & np.isfinite(base+signed) & (base+signed != base)):
            raise ValueError(f"The {key!r} gradient probe must be finite and nonzero; use abs_step > 0")
        dkap = signed

        dkn = np.zeros(shape)
        if pert_n is not None:
            # Convert the independent logarithmic probe into dn/drho,
            # propagate the same linear constraints, then convert back.
            q_response = 0. if q is None else -sum(
                item.Z*coefficients(item.type)[1] for item in all_species)/a
            nk = face_n[rows[key]]
            for i, item in enumerate(all_species):
                a_item, b_item = coefficients(item.type)
                response = a_item*q_response+b_item
                if response != 0.:
                    dkn[i] = response*nk/face_n[i]*dkap

        dkt = {}
        def temperature_response(item):
            if item.type not in dkt:
                link = getattr(item, "temperature_equal_to", None)
                if link is not None:
                    dkt[item.type] = temperature_response(self[link])
                elif item.type == pert_T:
                    dkt[item.type] = dkap
                elif item.evolve_temperature:
                    dkt[item.type] = -dkn[rows[item.type]]
                else:
                    dkt[item.type] = np.zeros_like(dkap)
            return dkt[item.type]

        for i, item in enumerate(all_species):
            dt = temperature_response(item)
            kns[i] += dkn[i]
            kts[i] += dt
            kps[i] += dkn[i]+dt
        return kns, kts, kps, dkap

    def get_pressure_SI(self):
        """Sum all species thermal pressures on the common node grid in Pa."""
        p_ref = getattr(getattr(self, "norms", None), "p_ref", None)
        if not _finite_number(p_ref) or p_ref <= 0:
            raise ValueError("SI pressure requires a finite positive pressure normalization")
        pressure = GridProfile(0., self.grid)
        for s in self.get_species_list():
            if not isinstance(getattr(s, 'p_prof', None), GridProfile):
                raise ValueError(f"Missing pressure profile for {s.type}")
            pressure += s.p()
        result = pressure.profile * p_ref
        if not np.all(np.isfinite(result) & (result > 0.)):
            raise ValueError("Invalid total thermal pressure for equilibrium update")
        return result

    def _species_values(self, field, normalize, drop):
        if drop is not None and (not isinstance(drop, str) or drop not in self.species_dict):
            raise ValueError(f"Unknown species to drop: {drop!r}")
        unit = getattr(self.ref_species, field) if normalize else 1.
        return np.array([getattr(s, field)/unit for s in self.get_species_list() if s.type != drop])

    def get_masses(self, normalize=False, drop=None):
        """Masses in input order, optionally divided by the original reference mass."""
        return self._species_values('mass', normalize, drop)

    def get_charges(self, normalize=False, drop=None):
        """Signed charges in input order, optionally divided by the reference charge."""
        return self._species_values('Z', normalize, drop)

    def Zeff(self):
        Zeff = 0
        for s in self.get_species_list():
            if s.type != 'electron':
                Zeff += s.Z**2*s.n()
        Zeff = Zeff / self['electron'].n()
        return Zeff

    def get_types_ion_electron(self):
        ie_type = []
        for s in self.get_species_list():
            if s.type == "electron":
                ie_type.append("electron")
            else:
                ie_type.append("ion")

        return ie_type

    def clear_fluxes(self):
        self.relu_diffusivity = 0.0
        self.relu_coupling = {}
        for s in self.get_species_list():
            s.pflux = FluxProfile(0., self.grid)
            s.qflux = FluxProfile(0., self.grid)
            s.heat = FluxProfile(0., self.grid)
            # Labels describe the current evaluation, just like the totals.
            s.pflux_labeled = {}
            s.qflux_labeled = {}
            s.heat_labeled = {}
            s.prescribed_fluxes = {}
            for t in self.get_species_list():
                s.dpflux_dkn[t.type] = FluxProfile(0., self.grid)
                s.dpflux_dkT[t.type] = FluxProfile(0., self.grid)
                s.dqflux_dkn[t.type] = FluxProfile(0., self.grid)
                s.dqflux_dkT[t.type] = FluxProfile(0., self.grid)
                s.dheat_dkn[t.type] = FluxProfile(0., self.grid)
                s.dheat_dkT[t.type] = FluxProfile(0., self.grid)

    def _checked_faces(self, particles, heat, exchange):
        expected = (self.N_species, self.N_radial-1)
        arrays = [np.asarray(x, dtype=float) for x in (particles, heat)]
        if exchange is not None:
            arrays.append(np.asarray(exchange, dtype=float))
        if any(a.shape != expected or not np.isfinite(a).all() for a in arrays):
            raise ValueError(f"Face contributions require finite arrays of shape {expected}")
        return (*arrays, None) if exchange is None else arrays

    def add_flux(self, pflux_sj, qflux_sj, heat_sj=None, label=None):
        pflux_sj, qflux_sj, heat_sj = self._checked_faces(pflux_sj, qflux_sj, heat_sj)
        for i, s in enumerate(self.get_species_list()):
            s.pflux += FluxProfile(pflux_sj[i, :], self.grid)
            s.qflux += FluxProfile(qflux_sj[i, :], self.grid)
            if heat_sj is not None:
                s.heat += FluxProfile(heat_sj[i, :], self.grid)

            if label is not None:
                s.pflux_labeled[label] = FluxProfile(pflux_sj[i, :], self.grid)
                s.qflux_labeled[label] = FluxProfile(qflux_sj[i, :], self.grid)
                if heat_sj is not None:
                    s.heat_labeled[label] = FluxProfile(heat_sj[i, :], self.grid)
                else:
                    s.heat_labeled[label] = FluxProfile(0.0, self.grid)

    def add_prescribed_flux(self, fn_sj, fp_sj, label):
        """Add physical throughputs already converted to solver face units."""
        expected = (self.N_species, len(self.grid.midpoints))
        fn, fp = (np.asarray(values, dtype=float) for values in (fn_sj, fp_sj))
        if any(values.shape != expected or not np.all(np.isfinite(values)) for values in (fn, fp)):
            raise ValueError(f"Prescribed fluxes require finite particle and pressure arrays of shape {expected}.")
        for i, s in enumerate(self.get_species_list()):
            if label in s.prescribed_fluxes:
                raise ValueError(f"Duplicate prescribed flux contribution {label!r}.")
            s.prescribed_fluxes[label] = (FluxProfile(fn[i], self.grid), FluxProfile(fp[i], self.grid))

    def add_dflux_dkn(self, stype, dpflux_dkn_sj, dqflux_dkn_sj, dheat_dkn_sj=None):
        dpflux_dkn_sj, dqflux_dkn_sj, dheat_dkn_sj = self._checked_faces(
            dpflux_dkn_sj, dqflux_dkn_sj, dheat_dkn_sj)
        for i, s in enumerate(self.get_species_list()):
            s.dpflux_dkn[stype] += FluxProfile(dpflux_dkn_sj[i, :], self.grid)
            s.dqflux_dkn[stype] += FluxProfile(dqflux_dkn_sj[i, :], self.grid)
            if dheat_dkn_sj is not None:
                s.dheat_dkn[stype] += FluxProfile(dheat_dkn_sj[i, :], self.grid)

    def add_dflux_dkT(self, stype, dpflux_dkT_sj, dqflux_dkT_sj, dheat_dkT_sj=None):
        dpflux_dkT_sj, dqflux_dkT_sj, dheat_dkT_sj = self._checked_faces(
            dpflux_dkT_sj, dqflux_dkT_sj, dheat_dkT_sj)
        for i, s in enumerate(self.get_species_list()):
            s.dpflux_dkT[stype] += FluxProfile(dpflux_dkT_sj[i, :], self.grid)
            s.dqflux_dkT[stype] += FluxProfile(dqflux_dkT_sj[i, :], self.grid)
            if dheat_dkT_sj is not None:
                s.dheat_dkT[stype] += FluxProfile(dheat_dkT_sj[i, :], self.grid)

    def clear_sources(self):
        for s in self.get_species_list():
            s.Sn = GridProfile(0, self.grid)
            s.Sp = GridProfile(0, self.grid)
            # External contributions belong to the last successful trial;
            # invalidate labels too, so failed/disabled sources cannot leak
            # into the total auxiliary/fusion gain after the next evaluation.
            s.Sn_labeled = {'aux': s.Sn_labeled['aux']}
            s.Sp_labeled = {key: value for key, value in s.Sp_labeled.items()
                            if key in {'aux', 'alpha', 'rad', 'heating', 'coll'}}
            for t in self.get_species_list():
                s.dSn_dn[t.type] = GridProfile(0, self.grid)
                s.dSn_dT[t.type] = GridProfile(0, self.grid)
                s.dSp_dn[t.type] = GridProfile(0, self.grid)
                s.dSp_dT[t.type] = GridProfile(0, self.grid)

    def add_source(self, Sn_sj, Sp_sj, label=None):
        expected = (self.N_species, self.N_radial)
        Sn, Sp = (np.asarray(src, dtype=float) for src in (Sn_sj, Sp_sj))
        if any(src.shape != expected or not np.all(np.isfinite(src)) for src in (Sn, Sp)):
            raise ValueError(f"External sources require finite particle and power arrays of shape {expected}")
        for i, s in enumerate(self.get_species_list()):
            sn, sp = GridProfile(Sn[i], self.grid), GridProfile(Sp[i], self.grid)
            s.Sn += sn
            s.Sp += sp
            if label is not None:
                s.Sn_labeled[label] = s.Sn_labeled.get(label, 0.) + sn
                s.Sp_labeled[label] = s.Sp_labeled.get(label, 0.) + sp

    def _add_source_partials(self, stype, variable, particles, power):
        expected = (self.N_species, self.N_radial)
        arrays = [np.asarray(x, dtype=float) for x in (particles, power)]
        if stype not in self.species_dict:
            raise ValueError(f"Unknown source derivative species {stype!r}")
        if any(x.shape != expected or not np.isfinite(x).all() for x in arrays):
            raise ValueError(f"Source derivatives require two finite arrays of shape {expected}")
        # Stage both channels for every species before replacing any column.
        updates = []
        for i, s in enumerate(self.get_species_list()):
            for field, values in zip(('dSn_', 'dSp_'), arrays):
                partials = getattr(s, field+variable)
                updated = partials[stype] + values[i]
                if not np.isfinite(updated.profile).all():
                    raise ValueError("Nonfinite accumulated source derivative")
                updates.append((partials, updated))
        for partials, updated in updates:
            partials[stype] = updated

    def add_dS_dn(self, stype, dSn_dn_sj, dSp_dn_sj):
        self._add_source_partials(stype, 'dn', dSn_dn_sj, dSp_dn_sj)

    def add_dS_dT(self, stype, dSn_dT_sj, dSp_dT_sj):
        self._add_source_partials(stype, 'dT', dSn_dT_sj, dSp_dT_sj)

    def update_edge(self, physics):
        """Update independently controlled edge values, retaining n/T constraints."""
        trial = self.profile_scratch()
        temperatures = {s.type: s.T() for s in trial.get_species_list()}
        for s in trial.get_species_list():
            n, p, T = s.n(), s.p(), temperatures[s.type]
            if (s.temperature_equal_to is None and p[0]/p[-1] > physics.edge_p_ratio
                    and T[-1] < physics.edge_T_max):
                T[-1] = min(T[-1]*physics.edge_p_multiplier, physics.edge_T_max)
            if (s is not trial.qneut_species and s.density_equal_to is None
                    and n[0]/n[-1] > physics.edge_n_ratio and n[-1] < physics.edge_n_max):
                n[-1] = min(n[-1]*physics.edge_n_multiplier, physics.edge_n_max)

        trial._enforce_evolution_constraints()
        for s in trial.get_species_list():
            s.p_prof = s.n()*temperatures[s.type]
        trial._enforce_evolution_temperatures()
        if not trial.profiles_are_physical():
            raise ValueError('Edge control would create a nonphysical profile')
        changed = False
        for s in self.get_species_list():
            target = trial[s.type]
            nedge, pedge = target.n()[-1], target.p()[-1]
            changed |= not np.allclose((s.n()[-1], s.p()[-1]), (nedge, pedge), rtol=1e-12, atol=0)
        if not changed:
            return False
        for s in self.get_species_list():
            target = trial[s.type]
            s.n()[-1], s.p()[-1] = target.n()[-1], target.p()[-1]
            if not s.evolve_density:
                s.n_init[-1] = s.n()[-1]
            if not s.evolve_temperature:
                s.T_init[-1] = target.T()[-1]
        return True

    def update_source(self, physics, geometry):

        # if Q < 1 increase P_aux, if Q > 2 decrease P_aux

        # load options
        Q_threshold_low = physics.source_Q_threshold_low
        Q_threshold_high = physics.source_Q_threshold_high
        p_source_up_multiplier = physics.source_p_up_multiplier
        p_source_down_multiplier = physics.source_p_down_multiplier
        p_aux_max_MW = physics.source_p_aux_max_MW
        p_aux_min_MW = physics.source_p_aux_min_MW

        species = self.get_species_list()
        controlled = sum((s.Sp_labeled['aux'] for s in species), GridProfile(0., self.grid))
        controlled_MW = geometry.volume_integrate(controlled, active=True)*self.norms.P_ref_MWm3
        if not np.isfinite(controlled_MW) or controlled_MW <= 0:
            warn('Skipping auxiliary source control: no finite positive controllable auxiliary heating.')
            return

        fixed_labels = {'aux', 'alpha', 'rad', 'coll', 'heating'}
        external = sum((value for s in species for key, value in s.Sp_labeled.items()
                        if key not in fixed_labels), GridProfile(0., self.grid))
        external_MW = geometry.volume_integrate(external, active=True)*self.norms.P_ref_MWm3
        P_aux_MW = controlled_MW + external_MW
        P_fus_MW = geometry.volume_integrate(physics.compute_fusion_power(self), active=True)
        if not np.isfinite(P_aux_MW) or P_aux_MW <= 0 or not np.isfinite(P_fus_MW):
            warn('Skipping auxiliary source control: invalid fusion or auxiliary power.')
            return
        Q = P_fus_MW / P_aux_MW
        info(f"P_aux = {P_aux_MW:.2f} MW, P_fus = {P_fus_MW:.2f} MW, Q = {Q:.2f}, n0 = {self['electron'].n_prof[0]:.2f}")

        multiplier = 1.
        if Q < Q_threshold_low and P_aux_MW < p_aux_max_MW:
            multiplier = min(p_source_up_multiplier, (p_aux_max_MW-external_MW)/controlled_MW)
        elif Q > Q_threshold_high and P_aux_MW > p_aux_min_MW:
            multiplier = max(p_source_down_multiplier, (p_aux_min_MW-external_MW)/controlled_MW)
        if multiplier != 1.:
            for s in species:
                s.Sp_labeled['aux'] *= multiplier
            self.Paux = controlled*multiplier



class Species():

    def __init__(self, sp, grid):

        self.type = sp.get('type', "deuterium")
        if not isinstance(self.type, str) or not self.type.strip():
            raise ValueError("A species type must be a nonempty string")
        for name in ('adiabatic', 'bulk', 'use_as_reference', 'impurity', 'qneut_species'):
            if name in sp and not isinstance(sp[name], bool):
                raise ValueError(f"Species {self.type} {name} must be a boolean")
        if sp.get('tag') is not None and (not isinstance(sp['tag'], str)
                                         or not sp['tag'].strip() or '/' in sp['tag']):
            raise ValueError(f"Species {self.type} tag must be a nonempty string without slash")
        if sp.get('Zeff') is not None and not _finite_number(sp['Zeff']):
            raise ValueError("The impurity Zeff target must be a finite real number")
        for field in ('density', 'temperature'):
            _check_profile(sp.get(field, {}), f'{self.type}.{field}')
        self.is_adiabatic = sp.get('adiabatic', False)
        self.bulk_ion = sp.get('bulk', False)
        self.use_as_reference = sp.get('use_as_reference', self.bulk_ion)
        self.Zeff_target = sp.get('Zeff', None)
        self.impurity = sp.get('impurity', self.Zeff_target is not None)
        self.qneut = sp.get('qneut_species', False)
        density_parameters = sp.get('density', {})
        temperature_parameters = sp.get('temperature', {})

        # flags controlling density and temperature evolution
        self.evolve_density = density_parameters.get('evolve', True)
        self.evolve_temperature = temperature_parameters.get('evolve', True)
        self.density_equal_to = density_parameters.get('equal_to', None)
        self.temperature_equal_to = temperature_parameters.get('equal_to', None)
        self.rel_step = sp.get('rel_step', 0.5)
        self.abs_step = sp.get('abs_step', 0.5)
        if not _finite_number(self.rel_step) or self.rel_step < 0 or not _finite_number(self.abs_step) or self.abs_step < 0:
            raise ValueError("Flux gradient rel_step and abs_step must be finite and nonnegative")

        self.density_init_to = density_parameters.get('init_to', None)
        self.temperature_init_to = temperature_parameters.get('init_to', None)
        # note: the density_equal_to, temperature_equal_to, density_init_to, temperature_init_to parameters can be
        # either strings corresponding to a species, e.g.
        # equal_to = "electron"
        # or a string containing a multiplicative fraction times the species, e.g.
        # equal_to = "0.5 * electron"
        # the following function parses the string to handle both cases

        for field in ("density", "temperature"):
            equal = getattr(self, f"{field}_equal_to")
            init = getattr(self, f"{field}_init_to")
            if equal is not None and init is not None:
                raise ValueError(f"{field}.init_to and equal_to cannot both be specified for {self.type!r}")
            for mode, value in (("equal_to", equal), ("init_to", init)):
                if value is None:
                    continue
                match = re.fullmatch(
                    r"\s*(?:(\d+(?:\.\d*)?|\.\d+)([eE][+-]?\d+)?\s*\*\s*)?(\w+)\s*",
                    str(value))
                if match is None or not isinstance(value,str):
                    raise ValueError(f"Invalid {field}.{mode} expression for {self.type!r}: {value!r}")
                coefficient, exponent, species = match.groups()
                ratio = float(coefficient + (exponent or "")) if coefficient else 1.
                if not np.isfinite(ratio) or ratio <= 0.:
                    raise ValueError(f"{field}.{mode} requires a finite positive multiplier")
                setattr(self, f"{field}_{mode}", species)
                setattr(self, f"{field}_{mode}_frac", ratio)

        if self.density_equal_to == 'electron':
            self._undiluted_density_ratio = self.density_equal_to_frac

        self.type_tag = sp.get('tag') or self.get_type_tag()  # for diagnostic output

        # physical parameters
        self.mass = self.get_mass() if sp.get('mass') is None else sp['mass']  # m_p
        self.Z = self.get_charge() if sp.get('Z') is None else sp['Z']  # e
        if not _finite_number(self.mass) or self.mass <= 0:
            raise ValueError(f"Species {self.type!r} requires a finite positive mass")
        if not _finite_number(self.Z) or (self.Z != -1 if self.type == "electron" else self.Z <= 0):
            raise ValueError(f"Species {self.type!r} requires electron Z=-1 or finite positive ion charge")

        # initial profiles
        # density parameters in units of 10^20 m^-3
        self.n_shape = density_parameters.get('shape', 'parabolic')
        # PARABOLIC PARAMETERS
        self.n_core = density_parameters.get('core', 4)
        self.n_volavg = density_parameters.get('volavg', None)
        self.n_lineavg = density_parameters.get('lineavg', None)
        self.n_alpha = density_parameters.get('alpha', 1)
        self.n_alpha1 = density_parameters.get('alpha1', 2)
        self.n_edge = density_parameters.get('edge', None)
        self.n_sep = density_parameters.get('sep', None)
        # GAUSSIAN
        self.n_height = density_parameters.get('height', 0)
        self.n_int = density_parameters.get('integrated', None)
        self.n_width = density_parameters.get('width', 0.1)
        self.n_center = density_parameters.get('center', 0)
        # EXPONENTIAL
        self.n_coefs = list(density_parameters.get('coefs', [0,0,0,0]))
        if len(self.n_coefs) < 4:  # pad with zeros
            self.n_coefs.extend([0] * (4 - len(self.n_coefs)))
        # IMPORT
        self.n_import = density_parameters.get('import', False)
        self.n_import_key = density_parameters.get('key', None)
        # MANUAL
        self.n_profstr = density_parameters.get('profstr', None)
        self.n_init_script = density_parameters.get('func')

        # temperature parameters in units of keV
        self.T_shape = temperature_parameters.get('shape', 'parabolic')
        # PARABOLIC
        self.T_core = temperature_parameters.get('core', 8)
        self.T_volavg = temperature_parameters.get('volavg', None)
        self.T_lineavg = temperature_parameters.get('lineavg', None)
        self.T_alpha = temperature_parameters.get('alpha', 1)
        self.T_alpha1 = temperature_parameters.get('alpha1', 2)
        self.T_edge = temperature_parameters.get('edge', None)
        self.T_sep = temperature_parameters.get('sep', None)
        # GAUSSIAN
        self.T_height = temperature_parameters.get('height', 0)
        self.T_int = temperature_parameters.get('integrated', None)
        self.T_width = temperature_parameters.get('width', 0.1)
        self.T_center = temperature_parameters.get('center', 0)
        # EXPONENTIAL
        self.T_coefs = list(temperature_parameters.get('coefs', [0,0,0,0]))
        if len(self.T_coefs) < 4:  # pad with zeros
            self.T_coefs.extend([0] * (4 - len(self.T_coefs)))
        # IMPORT
        self.T_import = temperature_parameters.get('import', False)
        self.T_import_key = temperature_parameters.get('key', None)
        # MANUAL
        self.T_profstr = temperature_parameters.get('profstr', None)
        self.T_init_script = temperature_parameters.get('func')

        # sources
        # density sources in units of 10^20 m^-3 s^-1
        # can be specified in input file as 'aux_particle_source' or 'density_source'
        density_source = _aux_table(sp, 'aux_particle_source', 'density_source')
        self.Sn_aux_import = density_source.get('import', False)
        self.Sn_aux_import_keys = density_source.get('keys', None)
        # set some smart defaults
        self.Sn_aux_shape = density_source.get('shape', 'gaussian')
        # parameters for gaussian shape
        self.Sn_aux_height = density_source.get('height', 0)  # units of 10^20 m^-3 s^-1
        self.Sn_aux_int = density_source.get('integrated', None)  # units of 10^20 s^-1
        self.Sn_aux_width = density_source.get('width', 0.1)
        self.Sn_aux_center = density_source.get('center', 0)
        # pressure sources in units of MW/m^3
        # can be specified in input file as 'aux_power_source' or 'pressure_source'
        pressure_source = _aux_table(sp, 'aux_power_source', 'pressure_source')
        self.Sp_aux_import = pressure_source.get('import', False)
        self.Sp_aux_import_keys = pressure_source.get('keys', None)
        self.Sp_aux_shape = pressure_source.get('shape', 'gaussian')
        self.Sp_aux_height = pressure_source.get('height', 0)  # units of MW/m^3
        self.Sp_aux_int = pressure_source.get('integrated', None)  # units of MW
        self.Sp_aux_width = pressure_source.get('width', 0.1)
        self.Sp_aux_center = pressure_source.get('center', 0)

        # parameters for ReLU flux model only
        n_relu = _relu_table(sp, 'density_relu_flux')
        self.n_relu_critical_gradient0 = n_relu.get('critical_gradient', 1.0)
        self.n_relu_critical_gradient0 = n_relu.get('critical_gradient0', self.n_relu_critical_gradient0)
        self.n_relu_critical_gradient1 = n_relu.get('critical_gradient1', 0.0)
        self.n_relu_flux_slope = n_relu.get('slope', 0.5)
        self.n_relu_noise_frac = n_relu.get('noise_frac', 0.0)
        p_relu = _relu_table(sp, 'pressure_relu_flux')
        self.p_relu_critical_gradient0 = p_relu.get('critical_gradient', 2.0)
        self.p_relu_critical_gradient0 = p_relu.get('critical_gradient0', self.p_relu_critical_gradient0)
        self.p_relu_critical_gradient1 = p_relu.get('critical_gradient1', 0.0)
        self.p_relu_flux_slope = p_relu.get('slope', 0.5)
        self.p_relu_flux_slope0 = p_relu.get('slope0', self.p_relu_flux_slope)
        self.p_relu_flux_slope1 = p_relu.get('slope1', 0.0)
        self.p_relu_noise_frac = p_relu.get('noise_frac', 0.0)

        # Match auxiliary-source input style without confusing fluxes with volumetric sources.
        self.flux_import = {}
        for field in ('particle_flux', 'heat_flux'):
            table = sp.get(field, {})
            if (not isinstance(table, dict) or set(table) - {'import', 'keys'}
                    or not isinstance(table.get('import', False), bool)
                    or ('keys' in table and not table.get('import', False))):
                raise ValueError(f"Species {self.type} {field} requires a table with import=true and optional keys.")
            self.flux_import[field] = table
        self.prescribed_fluxes = {}

        # init flux profiles with zeros. these will be set by SpeciesDict.add_flux
        self.pflux = FluxProfile(0, grid)
        self.qflux = FluxProfile(0, grid)
        self.heat = FluxProfile(0, grid)

        # init flux jacobians as empty dictionaries. these will be set by SpeciesDict.add_dflux_dk*
        self.dpflux_dkn = {}
        self.dqflux_dkn = {}
        self.dheat_dkn = {}
        self.dpflux_dkT = {}
        self.dqflux_dkT = {}
        self.dheat_dkT = {}

        # labeled flux profiles for diagnostics. initialize as empty dictionaries. these will be set by SpeciesDict.add_fluxes
        self.pflux_labeled = {}
        self.qflux_labeled = {}
        self.heat_labeled = {}

        # init source profiles with zeros. these will be set by SpeciesDict.add_sources
        self.Sn = GridProfile(0, grid)
        self.Sp = GridProfile(0, grid)

        self.Sn_labeled = {}
        self.Sn_labeled['aux'] = GridProfile(0, grid)

        self.Sp_labeled = {}
        self.Sp_labeled['aux'] = GridProfile(0, grid)
        self.Sp_labeled['alpha'] = GridProfile(0, grid)
        self.Sp_labeled['rad'] = GridProfile(0, grid)
        self.Sp_labeled['heating'] = GridProfile(0, grid)
        self.Sp_labeled['coll'] = GridProfile(0, grid)

        # init source jacobians as empty dictionaries
        self.dSn_dn = {}
        self.dSn_dT = {}
        self.dSp_dn = {}
        self.dSp_dT = {}

    @staticmethod
    def _manual_profile(profstr, grid, label):
        """Read a two-row radius/value table without numpy.matrix."""
        from scipy.interpolate import PchipInterpolator
        try:
            rows = [list(map(float, row.replace(',', ' ').split())) for row in profstr.split(';')]
            x, val = np.asarray(rows, dtype=float)
        except (AttributeError, TypeError, ValueError) as error:
            raise ValueError(f'{label} manual profile requires two semicolon-separated numeric rows') from error
        rho = grid.rho/grid.rho_edge
        if (x.size < 2 or not np.all(np.isfinite(x))
                or not np.all(np.diff(x) > 0) or not np.all(np.isfinite(val) & (val > 0))
                or x[0] > rho[0] or x[-1] < rho[-1]):
            raise ValueError(f'{label} manual profile requires positive values on a sorted finite radius covering the grid')
        return GridProfile(PchipInterpolator(x, val, extrapolate=False)(rho), grid)

    @staticmethod
    def _custom_profile(script, grid, label):
        # Store the script, not the unpicklable callable. Reinitialization
        # runs a fresh namespace and a user callback cannot alter grid.rho.
        namespace = {}
        if script:
            exec(script, namespace)
        if not callable(namespace.get('init')):
            raise ValueError(f'Custom {label} requires a callable init(rho)')
        return GridProfile(namespace['init'](grid.rho.copy()), grid)

    @staticmethod
    def _scale_custom_profile(profile, edge, lineavg, volavg, geo, label):
        average = np.mean if lineavg is not None else geo.volume_average if volavg is not None else None
        target = lineavg if lineavg is not None else volavg
        if target is None:
            return profile if edge is None else profile - profile[-1] + edge
        if edge is None:
            origin, shape = 0., profile
        else:
            origin, shape = edge, profile - profile[-1]
        if target == origin:
            return GridProfile(origin, profile.grid)
        norm = average(shape)
        if not np.isfinite(norm) or norm == 0:
            raise ValueError(f"Cannot scale a custom {label} profile to the requested average and edge")
        return ((target-origin)/norm)*shape+origin

    def init_profiles(self, grid, geo, norms, imported=None):
        # import initial density from file
        if self.n_import:
            _require_import(imported, 'density')
            n = imported.get_density(key=self.n_import_key, species_mass=self.mass, species_charge=self.Z, tag=self.type_tag, n_edge=self.n_edge, norms=norms)
            self.n_prof = GridProfile(n, grid)
        # use analytic profile for initial density
        elif self.n_shape == 'parabolic':
            if self.n_edge is None:
                self.n_edge = 0.5  # default value

            if self.n_lineavg:
                n_prof = GridProfile((1 - (grid.rho/grid.rho_edge)**self.n_alpha1)**self.n_alpha, grid)
                self.n_prof = (self.n_lineavg - self.n_edge) / np.average(n_prof) * n_prof + self.n_edge
            elif self.n_volavg:
                n_prof = GridProfile((1 - (grid.rho/grid.rho_edge)**self.n_alpha1)**self.n_alpha, grid)
                self.n_prof = (self.n_volavg - self.n_edge) / geo.volume_average(n_prof) * n_prof + self.n_edge
            elif self.n_sep is not None:
                self.n_prof = GridProfile((self.n_core - self.n_sep)*(1 - (grid.rho)**self.n_alpha1)**self.n_alpha + self.n_sep, grid)
            else:
                self.n_prof = GridProfile((self.n_core - self.n_edge)*(1 - (grid.rho/grid.rho_edge)**self.n_alpha1)**self.n_alpha + self.n_edge, grid)
        elif self.n_shape == 'gaussian':
            Gaussian = np.vectorize(self.Gaussian)
            info(f'Density is Gaussian with width {self.n_width}, center {self.n_center}, height {self.n_height}, int {self.n_int}')
            # particle source
            n_prof = GridProfile(Gaussian(grid.rho, A=1, sigma=self.n_width, x0=self.n_center), grid)  # Trinity units
            if self.n_int:
                info(f'Density using target int {self.n_int}')
                target = self.n_int
                volume_integral = geo.volume_integrate(n_prof, normalized=False, interpolate=False)
                if not np.isfinite(volume_integral) or volume_integral <= 0.:
                    raise ValueError("Gaussian density cannot be normalized with zero or invalid radial weight")
                self.n_prof = (target / volume_integral) * n_prof
            else:
                info(f'Density using height {self.n_height}')
                self.n_prof = self.n_height * n_prof
        elif self.n_shape == 'exponential':
            coefs = self.n_coefs
            x = grid.rho
            self.n_prof = GridProfile(coefs[0]*np.exp(-coefs[1]*x**2 - coefs[2]*x**4 - coefs[3]*x**6), grid)
            if self.n_edge is not None:
                self.n_prof = self.n_prof - self.n_prof[-1] + self.n_edge
        elif self.n_shape == 'manual':
            self.n_prof = self._manual_profile(self.n_profstr, grid, 'density')
        elif self.n_shape == 'custom':
            self.n_prof = self._custom_profile(self.n_init_script, grid, 'density')
            self.n_prof = self._scale_custom_profile(
                self.n_prof, self.n_edge, self.n_lineavg, self.n_volavg, geo, "density")
        else:
            raise ValueError('Invalid n profile shape in Trinity input')

        # import initial temperature from file
        if self.T_import:
            _require_import(imported, 'temperature')
            T = imported.get_temperature(key=self.T_import_key, species_mass=self.mass, species_charge=self.Z, tag=self.type_tag, T_edge=self.T_edge, norms=norms)
            T_prof = GridProfile(T, grid)
        # use analytic profile for initial temperature
        elif self.T_shape == 'parabolic':
            if self.T_edge is None:
                self.T_edge = 2  # default value

            if self.T_lineavg:
                T_prof = GridProfile((1 - (grid.rho/grid.rho_edge)**self.T_alpha1)**self.T_alpha, grid)
                T_prof = (self.T_lineavg - self.T_edge) / np.average(T_prof) * T_prof + self.T_edge
            elif self.T_volavg:
                T_prof = GridProfile((1 - (grid.rho/grid.rho_edge)**self.T_alpha1)**self.T_alpha, grid)
                T_prof = (self.T_volavg - self.T_edge) / geo.volume_average(T_prof) * T_prof + self.T_edge
            elif self.T_sep is not None:
                T_prof = GridProfile((self.T_core - self.T_sep)*(1 - (grid.rho)**self.T_alpha1)**self.T_alpha + self.T_sep, grid)
            else:
                T_prof = GridProfile((self.T_core - self.T_edge)*(1 - (grid.rho/grid.rho_edge)**self.T_alpha1)**self.T_alpha + self.T_edge, grid)
        elif self.T_shape == 'gaussian':
            Gaussian = np.vectorize(self.Gaussian)
            info(f'Temperature is Gaussian with width {self.T_width}, center {self.T_center}, height {self.T_height}, int {self.T_int}')
            # particle source
            T_prof = GridProfile(Gaussian(grid.rho, A=1, sigma=self.T_width, x0=self.T_center), grid)  # Trinity units
            if self.T_int:
                info(f'Temperature using target int {self.T_int}')
                target = self.T_int
                volume_integral = geo.volume_integrate(T_prof, normalized=False, interpolate=False)
                if not np.isfinite(volume_integral) or volume_integral <= 0.:
                    raise ValueError("Gaussian temperature cannot be normalized with zero or invalid radial weight")
                T_prof = (target / volume_integral) * T_prof
            else:
                info(f'Temperature using height {self.T_height}')
                T_prof = self.T_height * T_prof
        elif self.T_shape == 'exponential':
            coefs = self.T_coefs
            x = grid.rho
            T_prof = GridProfile(coefs[0]*np.exp(-coefs[1]*x**2 - coefs[2]*x**4 - coefs[3]*x**6), grid)
            if self.T_edge is not None:
                T_prof = T_prof - T_prof[-1] + self.T_edge
        elif self.T_shape == 'manual':
            T_prof = self._manual_profile(self.T_profstr, grid, 'temperature')
        elif self.T_shape == 'custom':
            T_prof = self._custom_profile(self.T_init_script, grid, 'temperature')
            T_prof = self._scale_custom_profile(
                T_prof, self.T_edge, self.T_lineavg, self.T_volavg, geo, "temperature")
        else:
            raise ValueError('Invalid T profile shape in Trinity input')

        # pressure is quantity that is actually stored (not temperature)
        self.p_prof = self.n_prof * T_prof

        # save a copy of initial profiles separately
        self.n_init = GridProfile(self.n_prof.profile, grid)
        self.T_init = T_prof
        self.p_init = GridProfile(self.p_prof.profile, grid)

        self.norms = norms

    def n(self):
        return self.n_prof

    def p(self):
        return self.p_prof

    def T(self):
        return self.p_prof / self.n_prof

    def beta(self, Btor):
        # compute beta
        # p_prof is in units of 10^20 m^-3*keV
        # Btor is in units of T

        # convert p and B to cgs
        p_cgs = self.p_prof*1e17
        B_cgs = Btor*1e4
        return 4.03e-11*p_cgs/(B_cgs*B_cgs)

    def nu_equil(self, other):
        s = self
        u = other
        nu_su = self.collision_frequency(u)
        return self.norms.t_ref*8./(3*np.sqrt(np.pi))*nu_su*(u.mass/s.mass)**0.5*(u.mass/s.mass + u.T()/s.T())**-1.5

    def collision_frequency(self, other):
        # recall:
        # n_prof is in units of 10^20 m^-3
        # T_prof is in units of keV

        Z_s = self.Z
        m_s = self.mass
        n_s = self.n()  # 10^20 m^-3
        T_s = self.T()  # keV

        Z_u = other.Z
        m_u = other.mass
        n_u = other.n()  # 10^20 m^-3
        T_u = other.T()  # keV

        logLambda = self.logLambda(other)
        if not np.all(np.isfinite(logLambda) & (logLambda > 0.)):
            raise ValueError(f"Invalid Coulomb logarithm for {self.type}/{other.type}. "
                             "Check charge states, temperatures and weak coupling.")

        # nu_su = 4*pi*(q_s*q_u)**2*n_u*logLambda / (m_s**0.5*(2*T_s)**1.5)
        nu = 2.85e2*(Z_s*Z_u)**2/m_s**0.5*logLambda*n_u/T_s**1.5  # 1/s

        return nu

    def logLambda(self, other):
        # recall:
        # n_prof is in units of 10^20 m^-3
        # T_prof is in units of keV
        # the below formula is from the NRL formulary, which is in cgs units (except for temperatures in eV)

        Z_s = self.Z
        m_s = self.mass*m_proton_cgs
        n_s = self.n().profile*1e14  # 10^20 m^-3 -> cm^-3
        T_s = self.T().profile*1e3  # keV -> eV

        Z_u = other.Z
        m_u = other.mass*m_proton_cgs
        n_u = other.n().profile*1e14  # 10^20 m^-3 -> cm^-3
        T_u = other.T().profile*1e3  # keV -> eV

        if self.type == "electron" and other.type == "electron":  # ee
            lamb = 23.5 - np.log(n_s**0.5 / T_s**1.25) \
                - np.sqrt(1e-5 + (np.log(T_s) - 2)**2 / 16)
        elif self.type == "electron" or other.type == "electron":
            # NRL Plasma Formulary (2019), p. 34, (b). The same branch
            # must be used for both orderings of a thermal electron-ion pair.
            if self.type == "electron":
                ne, Te, ni, Ti, Z, mu, me = n_s, T_s, n_u, T_u, Z_u, other.mass, self.mass
            else:
                ne, Te, ni, Ti, Z, mu, me = n_u, T_u, n_s, T_s, Z_s, self.mass, other.mass
            lamb = 24.0 - np.log(ne**0.5 / Te)
            cold = Te < Ti*(me/mu)
            classical = (Te < 10.*Z**2) & ~cold
            if np.any(classical):
                lamb[classical] = 23. - np.log(np.sqrt(ne[classical])*Z / Te[classical]**1.5)
            if np.any(cold):
                lamb[cold] = 16. - np.log(np.sqrt(ni[cold])*Z**2*mu / Ti[cold]**1.5)
        else:  # ii
            lamb = 23.0 - np.log(
                (Z_s * Z_u) * (m_s + m_u) /
                (m_s * T_u + m_u * T_s) *
                (n_s * Z_s**2 / T_s + n_u * Z_u**2 / T_u)**0.5)
        return lamb

    def set_n(self, n, fixed_T=False):
        T = self.T()
        self.n_prof = n
        if fixed_T:
            self.p_prof = self.n_prof * T

    def set_T(self, T):
        self.p_prof = self.n_prof*T

    def set_p(self, p):
        """Assign an independent pressure profile on this species' node grid."""
        if isinstance(p, GridProfile):
            if not self.Sp._same_grid(p):
                raise ValueError("Pressure profile uses a different radial grid")
            p = p.profile
        if isinstance(p, FluxProfile) or np.asarray(p).dtype.kind not in 'iuf':
            raise ValueError("Pressure requires real values on the node grid")
        profile = GridProfile(p, self.Sp.grid)
        if not np.all(np.isfinite(profile.profile) & (profile.profile > 0.)):
            raise ValueError("Pressure must be finite and positive")
        self.p_prof = profile

    def get_fluxgrads(self):
        kap_n_grid = -1*self.n_prof.log_gradient()
        kap_p_grid = -1*self.p_prof.log_gradient()
        kap_T_grid = kap_p_grid - kap_n_grid

        return tuple(k.toFluxProfile(positive=False) for k in (kap_n_grid, kap_T_grid, kap_p_grid))

    def _prescribed_face(self, channel, label):
        prescribed = self.prescribed_fluxes
        if label is not None:
            return prescribed[label][channel] if label in prescribed else 0.
        return sum(faces[channel] for faces in prescribed.values())

    def _particle_face_factor(self, ref_species, geo):
        return (geo.area/geo.Btor**2).plus()*(ref_species.p()**1.5/ref_species.n()**0.5).plus()

    def _heat_face_factor(self, ref_species, geo):
        return 2./3.*(geo.area/geo.Btor**2).plus()*(ref_species.p().plus()**2.5/ref_species.n().plus()**1.5)

    def flux_diagnostics_gb(self, ref_species, geo, label=None):
        """Return gyro-Bohm views without feeding fixed throughputs into Newton."""
        if label is None:
            pflux, qflux, heating = self.pflux, self.qflux, self.heat
        elif label in self.prescribed_fluxes:
            pflux = qflux = heating = FluxProfile(0., self.pflux.grid)
        else:
            pflux, qflux, heating = (profiles[label] for profiles in
                                     (self.pflux_labeled, self.qflux_labeled, self.heat_labeled))
        fn, fp = (self._prescribed_face(i, label) for i in range(2))
        if isinstance(fn, FluxProfile) and np.any(fn.profile):
            pflux = pflux + fn/self._particle_face_factor(ref_species, geo)
        if isinstance(fp, FluxProfile) and np.any(fp.profile):
            qflux = qflux + fp/self._heat_face_factor(ref_species, geo)
        return pflux, qflux, heating

    # flux vector F_n (normalized particle flux)
    def Fn_plus(self, ref_species, geo, label=None):
        # returns FluxProfile with fluxes evaluated at j+1/2
        fixed = self._prescribed_face(0, label)
        if label in self.prescribed_fluxes:
            return fixed
        pflux = self.pflux if label is None else self.pflux_labeled[label]
        if self.evolve_density:
            return self._particle_face_factor(ref_species, geo)*pflux.plus() + fixed
        return 0*pflux

    def Fn_minus(self, ref_species, geo, label=None):
        # Shift the complete throughput to share identical faces and have an
        # exactly zero inner boundary (no particle flow through the axis).
        return self.Fn_plus(ref_species, geo, label=label).minus()

    def Fn_grid(self, ref_species, geo, label=None):
        # Prescribed throughputs live on faces, so interpolate that contribution separately.
        fixed = self._prescribed_face(0, label)
        if label in self.prescribed_fluxes:
            return fixed.toGridProfile(positive=False)
        # returns GridProfile with fluxes evaluated at j
        if label is not None:
            pflux = self.pflux_labeled[label]
        else:
            pflux = self.pflux
        if self.evolve_density:
            modeled = (geo.area/geo.Btor**2*pflux).toGridProfile(positive=False)*(ref_species.p()**1.5/ref_species.n()**0.5)
            return modeled + fixed.toGridProfile(positive=False) if isinstance(fixed, FluxProfile) else modeled
        else:
            return 0*pflux.toGridProfile(positive=False)

    # flux vector F_p (normalized heat flux)
    def Fp_plus(self, ref_species, geo, label=None):
        # returns FluxProfile with fluxes evaluated at j+1/2
        fixed = self._prescribed_face(1, label)
        if label in self.prescribed_fluxes:
            return fixed
        qflux = self.qflux if label is None else self.qflux_labeled[label]
        if self.evolve_temperature:
            return self._heat_face_factor(ref_species, geo)*qflux.plus() + fixed
        return 0*qflux

    def Fp_minus(self, ref_species, geo, label=None):
        # Shift the complete interface throughput: adjacent control volumes
        # must use the same value. Interpolation and nonlinear normalization
        # of p**2.5/n**1.5 do not commute.
        return self.Fp_plus(ref_species, geo, label=label).minus()

    def Fp_grid(self, ref_species, geo, label=None):
        fixed = self._prescribed_face(1, label)
        if label in self.prescribed_fluxes:
            return fixed.toGridProfile(positive=False)
        # returns GridProfile with fluxes evaluated at j
        if label is not None:
            qflux = self.qflux_labeled[label]
        else:
            qflux = self.qflux
        if self.evolve_temperature:
            modeled = 2./3.*(geo.area/geo.Btor**2*qflux).toGridProfile(positive=False)*(ref_species.p()**2.5/ref_species.n()**1.5)
            return modeled + fixed.toGridProfile(positive=False) if isinstance(fixed, FluxProfile) else modeled
        else:
            return 0*qflux.toGridProfile(positive=False)

    def coll_eq_pair(self, other):
        """Collisional pressure transfer to this species in code units."""
        # Subtract the temperatures directly. Forming T_other/T_self - 1
        # loses significant digits near equilibration.
        return self.n()*self.nu_equil(other)*(other.T()-self.T())

    def coll_eq(self, species):
        return sum((self.coll_eq_pair(u) for u in species.get_species_list() if u is not self),
                   0*self.n())

    def init_aux_sources(self, grid, geo, norms, imported=None):
        # sources
        # particle source
        if not self.evolve_density:
            self.Sn_labeled['aux'] = GridProfile(0, grid)
        elif self.Sn_aux_import:
            _require_import(imported, 'density_source')
            aux_source_n = imported.get_density_source(keys=self.Sn_aux_import_keys, species_mass=self.mass, species_charge=self.Z, tag=self.type_tag, norms=norms)
            self.Sn_labeled['aux'] = GridProfile(aux_source_n, grid)
        elif self.Sn_aux_shape == 'gaussian':
            self.Sn_labeled['aux'] = self._gaussian_aux_source(
                grid, geo, center=self.Sn_aux_center, width=self.Sn_aux_width,
                height=self.Sn_aux_height, integrated=self.Sn_aux_int,
                unit_factor=norms.Sn_ref_SI20, label='aux_particle_source')
        else:
            raise ValueError('Invalid density_source profile shape in Trinity input')

        # power source
        if not self.evolve_temperature:
            self.Sp_labeled['aux'] = GridProfile(0, grid)
        elif self.Sp_aux_import:
            _require_import(imported, 'pressure_source')
            aux_source_p = imported.get_pressure_source(keys=self.Sp_aux_import_keys, species_mass=self.mass, species_charge=self.Z, tag=self.type_tag, norms=norms)
            self.Sp_labeled['aux'] = GridProfile(aux_source_p, grid)
        elif self.Sp_aux_shape == 'gaussian':
            self.Sp_labeled['aux'] = self._gaussian_aux_source(
                grid, geo, center=self.Sp_aux_center, width=self.Sp_aux_width,
                height=self.Sp_aux_height, integrated=self.Sp_aux_int,
                unit_factor=norms.P_ref_MWm3, label='aux_power_source')
        else:
            raise ValueError('Invalid pressure_source profile shape in Trinity input')

    @staticmethod
    def _gaussian_aux_source(grid, geo, *, center, width, height, integrated, unit_factor, label):
        """Average the Gaussian over each evolved shell using its discrete Jacobian."""
        amplitude = integrated if integrated is not None else height
        if amplitude == 0:
            return GridProfile(0., grid)
        if not (np.isfinite(amplitude) and np.isfinite(center) and np.isfinite(width) and width > 0):
            raise ValueError(f'{label}: a nonzero Gaussian requires finite amplitude and center and positive finite width.')

        # The far face of the last evolved cell is a midpoint; rho_edge is a
        # Dirichlet node, not a cell.
        faces = np.r_[0., grid.midpoints]
        if width < grid.drho:
            warn(f'{label}: Gaussian width {width:g} is smaller than drho={grid.drho:g}; '
                 'shell averages preserve deposited strength but the radial shape is not resolved.')

        # Differences of erf in the core, and erfc in the tails to avoid
        # subtracting two values rounded to ±1. The omitted scale cancels
        # for integrated targets, but matters for a prescribed peak height.
        with np.errstate(over='ignore'):
            z = (faces - center) / width / np.sqrt(2)
        lower, upper = z[:-1], z[1:]
        mass = erf(upper) - erf(lower)
        right = lower > 0.5
        left = upper < -0.5
        mass[right] = erfc(lower[right]) - erfc(upper[right])
        mass[left] = erfc(-upper[left]) - erfc(-lower[left])
        if integrated is None:
            average = (mass * width) * np.sqrt(np.pi/2) / grid.drho
            return GridProfile(np.r_[average * (height / unit_factor), 0.], grid)

        if not 0. <= center <= faces[-1]:
            # An explicit integrated target means power/particles deposited
            # in the simulated domain, not the full Gaussian in all space.
            retained = 0.5 * mass.sum()
            exterior = (f'{label}: integrated Gaussian center {center:g} is outside the evolved '
                        f'interval [0, {faces[-1]:g}]; rho_edge={grid.rho[-1]:g} is a fixed boundary node.')
            # A many-sigma exterior tail is not a usable deposition shape.
            min_fraction = np.sqrt(np.finfo(float).eps)
            if retained <= min_fraction:
                raise ValueError(f'{exterior} The radial Gaussian fraction inside ({retained:.3g}) '
                                 f'is <= {min_fraction:.3g}; move the center inward or increase width.')
            warn(f'{exterior} Only {retained:.3%} of the radial Gaussian lies inside; '
                 'renormalizing that part to the requested active-domain integral.')

        source = GridProfile(np.r_[mass, 0.], grid)
        volume = geo.volume_integrate(source, active=True)
        if not np.isfinite(volume) or volume <= 0.:
            raise ValueError(f'{label}: cannot normalize a Gaussian with zero or invalid evolved-shell weight.')
        return source * (integrated / unit_factor / volume)

    # for a particle and heat sources
    def Gaussian(self, x, A=2, sigma=.3, x0=0):
        exp = - ((x - x0) / sigma)**2 / 2
        return A * np.e ** exp

    def get_mass(self):
        """Default species mass in units of proton mass."""
        if self.type not in _SPECIES_DEFAULTS:
            raise ValueError(f"Unknown species {self.type!r}: specify mass in proton masses and Z in e")
        return _SPECIES_DEFAULTS[self.type][0]

    def get_charge(self):
        """Default signed charge number."""
        if self.type not in _SPECIES_DEFAULTS:
            raise ValueError(f"Unknown species {self.type!r}: specify Z in e and mass in proton masses")
        return _SPECIES_DEFAULTS[self.type][1]

    def get_type_tag(self):
        """Default diagnostic tag. Custom types retain their full name."""
        return _SPECIES_DEFAULTS[self.type][2] if self.type in _SPECIES_DEFAULTS else self.type
