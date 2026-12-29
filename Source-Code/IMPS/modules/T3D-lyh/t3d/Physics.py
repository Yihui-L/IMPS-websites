import importlib.resources
import re
from itertools import combinations

import numpy as np
from scipy.integrate import trapezoid
from scipy.constants import epsilon_0, proton_mass

from t3d.constants import ELEMENTARY_CHARGE as e
from t3d.constants import ATOMIC_MASS_CONSTANT
from t3d.Logbook import info, warn
from t3d.Profiles import GridProfile
from t3d.Species import Species, _check_profile, _finite_number, _require_import


class Physics():

    def __init__(self, inputs, grid, geo, norms, imported=None):

        physics_parameters = inputs.get('physics', inputs.get('debug', {}))
        for field in ('collisions', 'alpha_heating', 'radiation', 'bremsstrahlung',
                      'bremstrahlung', 'turbulent_exchange'):
            if field in physics_parameters and not isinstance(physics_parameters[field], bool):
                raise ValueError(f'{field} must be a boolean')
        if 'bremsstrahlung' in physics_parameters and 'bremstrahlung' in physics_parameters:
            raise ValueError('Use only one spelling of bremsstrahlung')
        self.collisions = physics_parameters.get('collisions', True)
        self.alpha_heating = physics_parameters.get('alpha_heating', True)
        self.radiation = physics_parameters.get('radiation', False)
        self.bremsstrahlung = physics_parameters.get('bremsstrahlung', False)
        self.bremsstrahlung = physics_parameters.get('bremstrahlung', self.bremsstrahlung)  # allow common typo in input
        if self.radiation and self.bremsstrahlung:
            warn('radiation=true selects impurity cooling; standalone Zeff bremsstrahlung is not added to avoid double counting.')
        self.turbulent_exchange = physics_parameters.get('turbulent_exchange', False)
        self.f_tritium = physics_parameters.get('f_tritium', 0.5)  # assumed fraction of deuterium density to be used as tritium for alpha heating calculation
        self.f_helium = physics_parameters.get('f_helium', 0)  # phenomenological fuel dilution
        for name in ('f_tritium', 'f_helium'):
            if not _finite_number(getattr(self, name)) or not 0 <= getattr(self, name) <= 1:
                raise ValueError(f'{name} must be between 0 and 1.')
        self.alpha_efficiency = physics_parameters.get('alpha_efficiency', 1.0)  # efficiency of alpha heating, which can be degraded by fast ion losses
        if not _finite_number(self.alpha_efficiency) or not 0 <= self.alpha_efficiency <= 1:
            raise ValueError('alpha_efficiency must be between 0 and 1.')
        self.scale_density_to = physics_parameters.get('scale_density_to', None)

        if self.scale_density_to is not None:
            match = re.fullmatch(
                r'\s*(?:(\d+(?:\.\d*)?|\.\d+)([eE][+-]?\d+)?\s*\*\s*)?(sudo_(?:line|vol))\s*',
                str(self.scale_density_to))
            if match is None:
                raise ValueError("scale_density_to must be sudo_line, sudo_vol, or '<factor> * sudo_line/vol'")
            coefficient, exponent, self.scale_density_to = match.groups()
            self.scale_density_frac = float(coefficient + (exponent or '')) if coefficient else 1.
            if not np.isfinite(self.scale_density_frac) or self.scale_density_frac <= 0:
                raise ValueError('Sudo density scale factor must be finite and positive')

        self.grid = grid
        self.geo = geo
        self.norms = norms

        # time dependent trinity parameters
        dynamics_parameters = inputs.get('time_dependence', {})
        for field in ('update_source', 'update_edge'):
            if field in dynamics_parameters and not isinstance(dynamics_parameters[field], bool):
                raise ValueError(f'{field} must be a boolean')
        self.update_source = dynamics_parameters.get('update_source', False)
        self.source_Q_threshold_low = dynamics_parameters.get('Q_threshold_low', 2)
        self.source_Q_threshold_high = dynamics_parameters.get('Q_threshold_high', 10)
        self.source_p_up_multiplier = dynamics_parameters.get('p_up_multiplier', 1.01)
        self.source_p_down_multiplier = dynamics_parameters.get('p_down_multiplier', 0.9)
        self.source_p_aux_max_MW = dynamics_parameters.get('p_aux_max_MW', 100)
        self.source_p_aux_min_MW = dynamics_parameters.get('p_aux_min_MW', 0.01)
        if self.update_source:
            limits = (self.source_Q_threshold_low, self.source_Q_threshold_high,
                      self.source_p_aux_min_MW, self.source_p_aux_max_MW,
                      self.source_p_down_multiplier, self.source_p_up_multiplier)
            if (not all(_finite_number(x) for x in limits)
                    or not 0 <= self.source_Q_threshold_low <= self.source_Q_threshold_high
                    or not 0 <= self.source_p_aux_min_MW <= self.source_p_aux_max_MW
                    or not 0 < self.source_p_down_multiplier <= 1 <= self.source_p_up_multiplier):
                raise ValueError("Auxiliary source control requires ordered nonnegative limits, "
                                 "0 < p_down_multiplier <= 1 and p_up_multiplier >= 1")
        self.update_edge = dynamics_parameters.get('update_edge', False)
        self.edge_p_ratio = dynamics_parameters.get('p_threshold_ratio', 4)
        self.edge_p_multiplier = dynamics_parameters.get('p_edge_multiplier', 1.05)
        self.edge_T_max = dynamics_parameters.get('T_edge_max', 40)
        self.edge_n_ratio = dynamics_parameters.get('n_threshold_ratio', 4)
        self.edge_n_multiplier = dynamics_parameters.get('n_edge_multiplier', 1.05)
        self.edge_n_max = dynamics_parameters.get('n_edge_max', 40)

        if self.update_edge and (not all(_finite_number(x) and x > 0 for x in (
                self.edge_p_ratio, self.edge_n_ratio, self.edge_T_max, self.edge_n_max))
                or not all(_finite_number(x) and x >= 1 for x in (
                    self.edge_p_multiplier, self.edge_n_multiplier))):
            raise ValueError('Edge control requires finite positive ratios/limits and multipliers of at least 1')

        # parameters for artificial Zeff profile. only used for bremsstrahlung model.
        Zeff_parameters = physics_parameters.get('Zeff', {})
        if isinstance(Zeff_parameters, dict):
            _check_profile(Zeff_parameters, 'Zeff', zeff=True)
        elif not _finite_number(Zeff_parameters):
            raise ValueError('Specify a finite positive Zeff constant or a profile table')
        if not isinstance(Zeff_parameters, dict):  # const Zeff
            self.Zeff_prof = GridProfile(Zeff_parameters, grid)
            self.Zeff_from_species = False
        elif not Zeff_parameters:
            self.Zeff_prof = None  # this will get set later
            self.Zeff_from_species = True  # if Zeff not specified, default to from_species = True
        else:
            self.Zeff_shape = Zeff_parameters.get('shape', 'parabolic')
            # PARABOLIC PARAMETERS
            self.Zeff_core = Zeff_parameters.get('core', 0)
            self.Zeff_volavg = Zeff_parameters.get('volavg', None)
            self.Zeff_lineavg = Zeff_parameters.get('lineavg', None)
            self.Zeff_alpha = Zeff_parameters.get('alpha', 1)
            self.Zeff_alpha1 = Zeff_parameters.get('alpha1', 2)
            self.Zeff_edge = Zeff_parameters.get('edge', 0)
            self.Zeff_sep = Zeff_parameters.get('sep')
            # GAUSSIAN
            self.Zeff_height = Zeff_parameters.get('height', 0)
            self.Zeff_int = Zeff_parameters.get('integrated', None)
            self.Zeff_width = Zeff_parameters.get('width', 0.1)
            self.Zeff_center = Zeff_parameters.get('center', 0)
            # EXPONENTIAL
            self.Zeff_coefs = list(Zeff_parameters.get('coefs', [0,0,0,0]))
            if len(self.Zeff_coefs) < 4:  # pad with zeros
                self.Zeff_coefs.extend([0] * (4 - len(self.Zeff_coefs)))
            # IMPORT
            self.Zeff_import = Zeff_parameters.get('import', False)
            self.Zeff_import_key = Zeff_parameters.get('key', None)
            # MANUAL
            self.Zeff_profstr = Zeff_parameters.get('profstr', None)
            # FROM SPECIES
            self.Zeff_from_species = Zeff_parameters.get('from_species', False)

            if self.Zeff_from_species:
                self.Zeff_prof = None  # this will get set later
            elif self.Zeff_import:
                _require_import(imported, 'Zeff')
                Zeff = imported.get_Zeff(key=self.Zeff_import_key)
                self.Zeff_prof = GridProfile(Zeff, grid)
            # use analytic profile for Zeff
            elif self.Zeff_shape == 'parabolic':
                if self.Zeff_edge is None:
                    self.Zeff_edge = 0.5  # default value

                if self.Zeff_lineavg:
                    Zeff_prof = GridProfile((1 - (grid.rho/grid.rho_edge)**self.Zeff_alpha1)**self.Zeff_alpha, grid)
                    self.Zeff_prof = (self.Zeff_lineavg - self.Zeff_edge) / np.average(Zeff_prof) * Zeff_prof + self.Zeff_edge
                elif self.Zeff_volavg:
                    Zeff_prof = GridProfile((1 - (grid.rho/grid.rho_edge)**self.Zeff_alpha1)**self.Zeff_alpha, grid)
                    self.Zeff_prof = (self.Zeff_volavg - self.Zeff_edge) / self.geo.volume_average(Zeff_prof) * Zeff_prof + self.Zeff_edge
                elif self.Zeff_sep is not None:
                    self.Zeff_prof = GridProfile((self.Zeff_core - self.Zeff_sep)*(1 - (grid.rho)**self.Zeff_alpha1)**self.Zeff_alpha + self.Zeff_sep, grid)
                elif self.Zeff_core is not None:
                    self.Zeff_prof = GridProfile((self.Zeff_core - self.Zeff_edge)*(1 - (grid.rho/grid.rho_edge)**self.Zeff_alpha1)**self.Zeff_alpha + self.Zeff_edge, grid)
            elif self.Zeff_shape == 'gaussian':
                if not np.isfinite(self.Zeff_width) or self.Zeff_width <= 0:
                    raise ValueError('Gaussian Zeff width must be positive and finite.')
                info(f'Zeff is Gaussian with width {self.Zeff_width}, center {self.Zeff_center}, height {self.Zeff_height}, int {self.Zeff_int}')
                Zeff_prof = GridProfile(np.exp(-0.5*((grid.rho-self.Zeff_center)/self.Zeff_width)**2), grid)
                if self.Zeff_int:
                    info(f'Zeff using target int {self.Zeff_int}')
                    target = self.Zeff_int
                    volume_integral = self.geo.volume_integrate(Zeff_prof, normalized=False, interpolate=True)
                    if not np.isfinite(volume_integral) or volume_integral <= 0:
                        raise ValueError('Gaussian Zeff cannot be normalized with zero or invalid radial weight')
                    self.Zeff_prof = (target / volume_integral) * Zeff_prof
                else:
                    info(f'Zeff using height {self.Zeff_height}')
                    self.Zeff_prof = self.Zeff_height * Zeff_prof
            elif self.Zeff_shape == 'exponential':
                coefs = self.Zeff_coefs
                x = grid.rho
                self.Zeff_prof = GridProfile(coefs[0]*np.exp(-coefs[1]*x**2 - coefs[2]*x**4 - coefs[3]*x**6), grid)
            elif self.Zeff_shape == 'manual':
                self.Zeff_prof = Species._manual_profile(self.Zeff_profstr, grid, 'Zeff')
            else:
                raise ValueError('Invalid Zeff profile shape in Trinity input')

        self.xs = {}
        if self.alpha_heating:
            for xs_id, xs_name in xs_names.items():
                self.xs[xs_id] = Xsec.read_xsec(xs_name)
            # Total D + D fusion cross section is due to equal contributions from the above two processes.
            self.xs['D-D'] = self.xs['D-D_a'] + self.xs['D-D_b']
            self.xs['T-3He'] = self.xs['T-3He_a'] + self.xs['T-3He_b']

    def compute_bremsstrahlung(self, s, species):
        if self.Zeff_from_species:
            Zeff = self.Zeff_prof = species.Zeff()
        else:
            Zeff = self.Zeff_prof

        if s.type == 'electron':
            if Zeff is None or not np.all(np.isfinite(Zeff.profile) & (Zeff.profile > 0)):
                raise ValueError("Bremsstrahlung requires a finite positive Zeff profile")
            P_MWm3 = 5.35e3*s.n()**2*Zeff*s.T()**0.5/1e6
            # convert to code units
            return P_MWm3 / self.norms.P_ref_MWm3
        else:
            return 0.0*s.n()

    def compute_radiation(self, s, species):
        '''
        compute radiation due to impurities
        includes line, bremsstrahlung, and recombination radiation
        polynomial fits  taken from
        "Improved fits of coronal radiative cooling rates forhigh-temperature plasmas,"
        A. A. Mavrin, Radiation Effects and Defects in Solids, 173:5-6, 388-398
        '''
        from numpy.polynomial.polynomial import polyval

        def Lrad_helium(Te):
            if Te < 0.1:
                return 0.
            elif Te < 100:
                A = [-3.5551e1, 3.1469e-1, 1.0156e-1, -9.373e-2, 2.502e-2]
                x = np.log10(Te)
                return 10**polyval(x, A)
            else:
                return 0.

        def Lrad_lithium(Te):
            if Te < 0.1:
                return 0.
            elif Te < 100:
                A = [-3.5115e1, 1.9475e-1, 2.5082e-1, -1.607e-1, 3.519e-2]
                x = np.log10(Te)
                return 10**polyval(x, A)
            else:
                return 0.

        def Lrad_beryllium(Te):
            if Te < 0.1:
                return 0.
            elif Te < 100:
                A = [-3.4765e1, 3.727e-2, 3.8363e-1, -2.1384e-1, 4.169e-2]
                x = np.log10(Te)
                return 10**polyval(x, A)
            else:
                return 0.

        def Lrad_carbon(Te):
            if Te < 0.1:
                return 0.
            elif Te < 0.5:
                A = [-3.4738e1, -5.0085, -1.2788e1, -1.6637e1, -7.2904]
                x = np.log10(Te)
                return 10**polyval(x, A)
            elif Te < 100:
                A = [-3.4174e1, -3.6687e-1, 6.8856e-1, -2.9191e-1, 4.447e-2]
                x = np.log10(Te)
                return 10**polyval(x, A)
            else:
                return 0.

        def Lrad_nitrogen(Te):
            if Te < 0.1:
                return 0.
            elif Te < 0.5:
                A = [-3.4065e1, -2.3614, -6.0605, -1.157e1, -6.9621]
                x = np.log10(Te)
                return 10**polyval(x, A)
            elif Te < 2:
                A = [-3.3899e1, -5.9668e-1, 7.6272e-1, -1.716e-1, 5.877e-2]
                x = np.log10(Te)
                return 10**polyval(x, A)
            elif Te < 100:
                A = [-3.3913e1, -5.2628e-1, 7.0047e-1, -2.279e-1, 2.835e-2]
                x = np.log10(Te)
                return 10**polyval(x, A)
            else:
                return 0.

        def Lrad_oxygen(Te):
            if Te < 0.1:
                return 0.
            elif Te < 0.3:
                A = [-3.7257e1, -1.5635e1, -1.7141e1, -5.3765, 0.]
                x = np.log10(Te)
                return 10**polyval(x, A)
            elif Te < 100:
                A = [-3.364e1, -7.6211e-1, 7.9655e-1, -2.085e-1, 1.436e-2]
                x = np.log10(Te)
                return 10**polyval(x, A)
            else:
                return 0.

        def Lrad_neon(Te):
            if Te < 0.1:
                return 0.
            elif Te < 0.7:
                A = [-3.3132e1, 1.7309, 1.523e1, 2.8939e1, 1.5648e1]
                x = np.log10(Te)
                return 10**polyval(x, A)
            elif Te < 5:
                A = [-3.329e1, -8.775e-1, 8.6842e-1, -3.9544e-1, 1.7244e-1]
                x = np.log10(Te)
                return 10**polyval(x, A)
            elif Te < 100:
                A = [-3.341e1, -4.5345e-1, 2.9731e-1, 4.396e-2, -2.693e-2]
                x = np.log10(Te)
                return 10**polyval(x, A)
            else:
                return 0.

        def Lrad_argon(Te):
            if Te < 0.1:
                return 0.
            elif Te < 0.6:
                A = [-3.2155e1, 6.5221, 3.0769e1, 3.9161e1, 1.5353e1]
                x = np.log10(Te)
                return 10**polyval(x, A)
            elif Te < 3:
                A = [-3.253e1, 5.449e-1, 1.5389, -7.6887, 4.9806]
                x = np.log10(Te)
                return 10**polyval(x, A)
            elif Te < 100:
                A = [-3.1853e1, -1.6674, 6.1339e-1, 1.748e-1, -8.226e-2]
                x = np.log10(Te)
                return 10**polyval(x, A)
            else:
                return 0.

        def Lrad_krypton(Te):
            if Te < 0.1:
                return 0.
            elif Te < 0.447:
                A = [-3.4512e1, -2.1484e1, -4.4723e1, -4.0133e1, -1.3564e1]
                x = np.log10(Te)
                return 10**polyval(x, A)
            elif Te < 2.364:
                A = [-3.1399e1, -5.0091e-1, 1.9148, -2.5865, -5.2704]
                x = np.log10(Te)
                return 10**polyval(x, A)
            elif Te < 100:
                A = [-2.9954e1, -6.3683, 6.6831, -2.9674, 4.8356e-1]
                x = np.log10(Te)
                return 10**polyval(x, A)
            else:
                return 0.

        def Lrad_xenon(Te):
            if Te < 0.1:
                return 0.
            elif Te < 0.5:
                A = [-2.9303e1, 1.4351e1, 4.7081e1, 5.958e1, 2.5615e1]
                x = np.log10(Te)
                return 10**polyval(x, A)
            elif Te < 2.5:
                A = [-3.1113e1, 5.9339e-1, 1.2808, -1.1628e1, 1.0748e1]
                x = np.log10(Te)
                return 10**polyval(x, A)
            elif Te < 10:
                A = [-2.5813e1, -2.7526e1, 4.8614e1, -3.6885e1, 1.0069e1]
                x = np.log10(Te)
                return 10**polyval(x, A)
            elif Te < 100:
                A = [-2.2138e1, -2.2592e1, 1.9619e1, -7.5181, 1.0858]
                x = np.log10(Te)
                return 10**polyval(x, A)
            else:
                return 0.

        def Lrad_tungsten(Te):
            if Te < 0.1:
                return 0.
            elif Te < 1.5:
                A = [-3.0374e1, 3.8304e-1, -9.5126e-1, -1.0311, -1.0103e-1]
                x = np.log10(Te)
                return 10**polyval(x, A)
            elif Te < 4:
                A = [-3.0238e1, -2.9208, 2.2824e1, -6.3303e1, 5.1849e1]
                x = np.log10(Te)
                return 10**polyval(x, A)
            elif Te < 100:
                A = [-3.2153e1, 5.2499, -6.274, 2.6627, -3.6759e-1]
                x = np.log10(Te)
                return 10**polyval(x, A)
            else:
                return 0.

        Lrad = {
            # Mavrin cooling is elemental. Only thermal helium populations
            # enter here. The fast-alpha pressure diagnostic is separate.
            'helium': Lrad_helium,
            'helium3': Lrad_helium,
            'helium4': Lrad_helium,
            'lithium': Lrad_lithium,
            'beryllium': Lrad_beryllium,
            'carbon': Lrad_carbon,
            'nitrogen': Lrad_nitrogen,
            'oxygen': Lrad_oxygen,
            'neon': Lrad_neon,
            'argon': Lrad_argon,
            'krypton': Lrad_krypton,
            'xenon': Lrad_xenon,
            'tungsten': Lrad_tungsten
        }

        self.radiation_ions = tuple(Lrad)
        Prad_Wm3 = 0.0*s.n()
        if s.type == 'electron':
            Te = s.T().profile
            ne = s.n().profile
            for imp in species.get_species_list():
                # loop over impurity species, summing radiation contribution
                if imp.Z > 1 and imp.type in Lrad.keys():
                    nZ = imp.n().profile
                    for i in range(len(Te)):
                        L = Lrad[imp.type](Te[i])
                        Prad_Wm3[i] = Prad_Wm3[i] + (1e20*nZ[i])*(1e20*ne[i])*L
        else:
            pass

        return Prad_Wm3 * 1e-6 / self.norms.P_ref_MWm3

    def compute_alpha_birth_power(self, species):
        """Unattenuated D–T alpha birth power density in MW/m³."""
        ions = {s.type: s for s in species.get_species_list()}
        if 'deuterium' not in ions:
            return GridProfile(0., self.grid)
        D = ions['deuterium']
        n_D = D.n()
        T_rel = D.T()
        if 'tritium' in ions:
            T = ions['tritium']
            n_T = T.n()
            # Independent Maxwellian velocities have relative variance
            # T_D/m_D + T_T/m_T. The reactivity integral uses the reduced mass.
            T_rel = (T.mass*D.T() + D.mass*T.T())/(D.mass+T.mass)
        else:
            # Unresolved D/T mix: use the shared thermal profile.
            n_T = self.f_tritium*n_D
            n_D = (1-self.f_tritium)*n_D

        # account for helium ash for f_helium>0 (default f_helium=0)
        n_D = (1-self.f_helium) * n_D
        n_T = (1-self.f_helium) * n_T

        if 'D-T' not in self.xs:
            self.xs['D-T'] = Xsec.read_xsec(xs_names['D-T'])
        sigv = self.get_reactivity(self.xs['D-T'], T_rel)

        # Rate in cm^-3 s^-1 times 3.5 MeV in joules gives W/cm^3 = MW/m^3.
        return 5.6e-13*sigv*(1e14*n_D)*(1e14*n_T)

    def compute_total_alpha_heating(self, species):
        """Deposited alpha heating density in MW/m³ after fast-ion losses."""
        if not self.alpha_heating or self.alpha_efficiency == 0.:
            return GridProfile(0., self.grid)
        return self.compute_alpha_birth_power(species)*self.alpha_efficiency

    def compute_fusion_power(self, species):
        """D–T fusion power density, including neutron birth, in MW/m³."""
        return 5.03*self.compute_alpha_birth_power(species)

    def compute_alpha_heating(self, s, species):
        '''
        Partition deposited D–T power between electrons and all thermal ions.
        '''
        P_tot_MWm3 = self.compute_total_alpha_heating(species)

        if not np.any(P_tot_MWm3.profile):
            return P_tot_MWm3
        ion_frac = self.calc_alpha_ion_heating_fraction(species)

        if s.type == 'electron':
            return (1-ion_frac)*P_tot_MWm3/self.norms.P_ref_MWm3
        else:  # share ion heating in proportion to n_i Z_i**2 / m_i
            # compute sum_i n_i Z_i**2/m_i
            z2_ov_m = 0
            for sp in species.get_species_list():
                if sp.type != 'electron':
                    z2_ov_m += sp.n()*sp.Z**2/sp.mass/species['electron'].n()
            return ion_frac*(s.n()/species['electron'].n()*s.Z**2/s.mass)/z2_ov_m*P_tot_MWm3/self.norms.P_ref_MWm3

    def calc_alpha_ion_heating_fraction(self, species):

        # compute sum_i n_i Z_i**2/m_i
        z2_ov_m = 0
        for s in species.get_species_list():
            if s.type != 'electron':
                z2_ov_m += s.n()*s.Z**2/s.mass/species['electron'].n()

        E_crit = 4*14.8*species['electron'].T()*z2_ov_m**(2./3.)
        x = 3.5e3/E_crit.profile
        y = x**0.5
        frac = np.log((1.+y**3)/(1.+y)**3)/(3.*x) + 2.*np.arctan2(2.*y-1., np.sqrt(3.))/(np.sqrt(3.)*x) \
            - 2.*np.arctan2(-1., np.sqrt(3.))/(np.sqrt(3.)*x)
        return frac

    def get_reactivity(self, xs, T):
        """Return reactivity, <sigma.v> in cm3.s-1 for temperature T in keV."""

        T = np.asarray(T, dtype=float)
        if T.ndim > 1 or not np.all(np.isfinite(T) & (T > 0.)):
            raise ValueError("Reactivity requires positive finite temperatures in keV")
        scalar = T.ndim == 0
        T = T.reshape(-1, 1)

        fac = 4 / np.sqrt(2 * np.pi * xs.mr * u)
        fac /= (1000 * T * e)**1.5
        fac *= (1000 * e)**2
        func = fac * xs.xs * xs.Egrid * np.exp(-xs.Egrid / T)
        Ireact = trapezoid(func, xs.Egrid, axis=1)
        # Convert from m3.s-1 to cm3.s-1
        return (Ireact[0] if scalar else Ireact) * 1.e6

    def compute_alpha_pressure(self, species):
        """Isotropic, local, steady slowing-down pressure in T3D units.

        For dv/dt = -(v + vc**3 / v**2)/tau_s, electron drag removes
        2E/tau_s. Thus P_e = 2U_alpha/tau_s = 3p_alpha/tau_s. Using the
        existing deposition partition avoids an extra fast-ion moment
        integral. The thermal *energy* equilibration rate is not 1/tau_s.
        """
        electron = species.electron
        heat_e = self.compute_alpha_heating(electron, species)
        if not np.any(heat_e.profile):
            return heat_e
        # Classical fast-ion drag, v_ti << v_alpha << v_te. In SI,
        # replace e^4 in the CGS expression by (e^2 / (4 pi eps0))^2.
        # https://doi.org/10.1017/S0022377824001442, Eq. (3.3).
        # Keep the original hot-electron Coulomb logarithm for fast alphas.
        ne = electron.n().profile * 1.e20
        Te_eV = electron.T().profile * 1.e3
        ln_lambda = 24. - np.log(np.sqrt(ne * 1.e-6) / Te_eV)
        if not np.all(np.isfinite(ln_lambda) & (ln_lambda > 0.)):
            raise ValueError('Fast alpha pressure requires a positive electron Coulomb logarithm')
        m_alpha, Z_alpha = 4.*proton_mass, 2.
        tau_s = (3.*m_alpha*(Te_eV*e)**1.5
                 / (4.*np.sqrt(2.*np.pi*electron.mass*proton_mass)*Z_alpha**2
                    * (e**2/(4.*np.pi*epsilon_0))**2*ne*ln_lambda))
        return heat_e * (tau_s / (3.*self.norms.t_ref))

    def sudo_averages(self, species):
        """Arithmetic and volume-weighted n_e on the evolved shells only."""
        density = species.electron.n()
        volume = self.geo.volume_integrate(GridProfile(1., self.grid), active=True)
        return (np.mean(density.profile[:-1]),
                self.geo.volume_integrate(density, active=True)/volume)

    def sudo_powers(self, species):
        """Fixed and n-squared terms of the feedback budget, including reservoirs."""
        electron = species['electron']
        Paux = self.geo.volume_integrate(species.Paux, active=True)*self.norms.P_ref_MWm3
        if not np.isfinite(Paux) or Paux <= 0:
            raise ValueError('Sudo density control requires finite positive prescribed auxiliary heating')
        Palpha = self.geo.volume_integrate(self.compute_total_alpha_heating(species), active=True)
        Prad = 0.
        if self.radiation:
            Prad = -self.geo.volume_integrate(self.compute_radiation(electron, species), active=True)*self.norms.P_ref_MWm3
        elif self.bremsstrahlung:
            Prad = -self.geo.volume_integrate(self.compute_bremsstrahlung(electron, species), active=True)*self.norms.P_ref_MWm3
        return Paux, Palpha+Prad

    def scale_to_sudo_density(self, species):
        """Apply empirical density feedback at fixed T and report a state change.

        Solve n_target = f sqrt(C*(Paux + x**2*(Palpha+Prad))) with
        x = n_target / n_current, C = B0/(16*R*a**2). Both self-heating
        and radiative loss scale quadratically at fixed T and composition.
        This feedback is not a particle source in the transport equation.
        """
        if self.scale_density_to is None:
            return False
        if self.geo.geo_option not in ('vmec', 'desc', 'basic'):
            raise ValueError('Sudo density control requires vmec, desc, or basic geometry')
        Paux, net_internal = self.sudo_powers(species)
        a = self.geo.a_minor
        R = self.geo.AspectRatio*a
        B = abs(self.geo.B0) if self.geo.B0 is not None else np.nan
        if not all(np.isfinite(x) and x > 0 for x in (a, R, B)):
            raise ValueError('Sudo density control requires finite positive a, R, and |B0|')
        line, volume = self.sudo_averages(species)
        ne = volume if self.scale_density_to == 'sudo_vol' else line
        if not np.isfinite(ne) or ne <= 0:
            raise ValueError('Sudo density control requires a finite positive electron-density average')

        C = B/(16*R*a**2)
        f = self.scale_density_frac
        denom = 1 - C*net_internal*(f/ne)**2
        if not np.isfinite(denom) or denom <= 0:
            raise ValueError('Sudo density control has no finite positive solution at this temperature')
        scale = f/ne*np.sqrt(C*Paux/denom)
        if not np.isfinite(scale) or scale <= 0:
            raise ValueError('Sudo density control produced an invalid scale')
        if np.isclose(scale, 1., rtol=1e-12, atol=0):
            return False
        updates = [(s, scale*s.n(), scale*s.p()) for s in species.get_species_list()]
        if any(not np.all(np.isfinite(v.profile) & (v.profile > 0))
               for _, n, p in updates for v in (n, p)):
            raise ValueError('Sudo density control would create a nonphysical profile')
        for s, n, p in updates:
            s.n_prof, s.p_prof = n, p
            if not s.evolve_density:
                s.n_init = GridProfile(n.profile.copy(), self.grid)
        return True

    def compute_Pheat(self, species):
        """Net auxiliary, deposited fusion, and radiative power (MW), excluding exchange."""
        return sum(self.geo.volume_integrate(source, active=True)*self.norms.P_ref_MWm3
                   for s in species.get_species_list() for label, source in s.Sp_labeled.items()
                   if label not in {'coll', 'heating'})

    def compute_tauE(self, species):
        W = sum(self.geo.volume_integrate(1.5*s.p(), active=True)*self.norms.p_ref/1e6
                for s in species.get_species_list())  # MJ
        P = self.compute_Pheat(species)
        return W/P if np.isfinite(P) and P > 0. else np.nan

    def compute_ISS04(self, species):
        R = self.geo.AspectRatio*self.geo.a_minor
        a = self.geo.a_minor
        P = self.compute_Pheat(species)
        if not np.isfinite(P) or P <= 0.:
            return np.nan
        # Retain the all-node density convention used by n_lineavg.
        # ISS04 with f_ren = 1, e.g. doi:10.1088/1741-4326/ad142e, Eq. (10).
        n19 = 10.*np.average(species['electron'].n().profile)
        B = np.abs(self.geo.B0) if self.geo.B0 is not None else np.nan
        iota = np.abs(self.geo.iota23) if self.geo.iota23 is not None else np.nan
        if not all(np.isfinite(x) and x > 0. for x in (a, R, n19, B, iota)):
            return np.nan

        tauE_ISS04 = 0.134*(a**2.28)*(R**0.64)*(P**-0.61)*(n19**0.54)*(B**0.84)*(iota**0.41)
        return tauE_ISS04

    def compute_sources(self, species, geometry, norms):
        # Rebuild totals from a single label snapshot each evaluation. A
        # species without its own equation still exposes external deposition
        # in the separately collected diagnostics, never stale internal RHS.
        n_keys, T_keys = set(species.n_evolve_keys), set(species.T_evolve_keys)
        for s in species.get_species_list():
            s.Sn = s.Sn_labeled['aux'] if s.type in n_keys else GridProfile(0., self.grid)
            s.Sp = s.Sp_labeled['aux'] if s.type in T_keys else GridProfile(0., self.grid)
            for label in ('alpha', 'rad', 'heating', 'coll'):
                s.Sp_labeled[label] = GridProfile(0., self.grid)

        if self.collisions and T_keys:
            # n_a nu_ab = n_b nu_ba for the equilibration operator. Evaluate
            # each pair once and transfer equal and opposite power. A fixed-T
            # partner is a reservoir, with no RHS of its own.
            for a, b in combinations(species.get_species_list(), 2):
                if a.type not in T_keys:
                    if b.type not in T_keys:
                        continue
                    a, b = b, a
                transfer = 1.5*a.coll_eq_pair(b)
                a.Sp_labeled['coll'] += transfer
                if b.type in T_keys:
                    b.Sp_labeled['coll'] -= transfer

        for k in species.T_evolve_keys:
            s = species[k]

            if self.alpha_heating:
                s.Sp_labeled['alpha'] = self.compute_alpha_heating(s, species)
                s.Sp += s.Sp_labeled['alpha']

            if self.radiation:  # this radiation model includes bremsstrahlung, along with line and recombination radiation
                s.Sp_labeled['rad'] = -self.compute_radiation(s, species)
                s.Sp += s.Sp_labeled['rad']
            elif self.bremsstrahlung:  # just bremsstrahlung
                s.Sp_labeled['rad'] = -self.compute_bremsstrahlung(s, species)
                s.Sp += s.Sp_labeled['rad']

            if self.turbulent_exchange:
                # Heating is signed. The same linear stencil must act on
                # opposite contributions, including near a local extremum.
                scale = species.ref_species.p()**2.5/species.ref_species.n()**1.5/self.geo.Btor**2
                s.Sp_labeled['heating'] = scale*s.heat.toGridProfile(positive=False)
                s.Sp += s.Sp_labeled['heating']

            if self.collisions:
                s.Sp += s.Sp_labeled['coll']


'''
This file hosts the Xsec class, which calculates fusion cross-sections based on (n,T) profiles.
See https://scipython.com/blog/nuclear-fusion-cross-sections/.
'''

# Reactant masses in atomic mass units (u).
u = ATOMIC_MASS_CONSTANT
masses = {'D': 2.014, 'T': 3.016, '3He': 3.016, '11B': 11.009305167,
          'p': 1.007276466620409}

# Define a dictionary of available Fusion Cross Sections
xs_names = {'D-T': 'D_T_-_a_n.txt',              # D + T -> a + n
            'D-D_a': 'D_D_-_T_p.txt',            # D + D -> T + p
            'D-D_b': 'D_D_-_3He_n.txt',          # D + D -> 3He + n
            'D-3He': 'D_3He_-_4He_p.txt',        # D + 3He -> a + p
            'p-B': 'p_11B_-_3a.txt',             # p + 11B -> 3a
            'T-T': 'T_T_-_4He_n_n.txt',          # T + T -> 4He + 2n
            'T-3He_a': 'T_3He_-_n_p_4He.txt',    # T + 3He -> 4He + n + p
            'T-3He_b': 'T_3He_-_D_4He.txt',      # T + 3He -> 4He + D
            '3He-3He': '3He_3He_-_p_p_4He.txt'}  # 3He + 3He -> 4He + 2p

xs_labels = {'D-T': r'$\mathrm{D-T}$',
             'D-D': r'$\mathrm{D-D}$',
             'D-3He': r'$\mathrm{D-^3He}$',
             'p-B': r'$\mathrm{p-^{11}B}$',
             'T-T': r'$\mathrm{T-T}$',
             'T-3He': r'$\mathrm{T-^3He}$',
             '3He-3He': r'$\mathrm{^3He-^3He}$'}


class Xsec:
    def __init__(self, m1, m2, xs):
        self.m1, self.m2, self.xs = m1, m2, xs
        self.mr = self.m1 * self.m2 / (self.m1 + self.m2)
        # Energy grid, 1 - 100000 keV, evenly spaced in log-space.
        self.Egrid = np.logspace(0, 5, 1000)

    @classmethod
    def read_xsec(cls, filename, CM=True):
        """Read incident MeV and barns, optionally shifting to centre-of-mass energy."""
        collider, target = filename.split('_')[:2]
        m1, m2 = masses[target], masses[collider]
        resource = importlib.resources.files('t3d.Fusion_cross_sections').joinpath(filename)
        rows = []
        with resource.open('r', encoding='utf-8') as data_file:
            for line_no, line in enumerate(data_file, 1):
                line = line.partition('#')[0].strip()
                if line.startswith('//'):
                    break
                if not line:
                    continue
                # Some ENDF values omit the exponent marker, e.g. 2.814100-31.
                try:
                    energy, sigma = (float(re.sub(r'(?<=\d)([+-]\d+)$', r'e\1', field))
                                     for field in line.split())
                except ValueError as error:
                    raise ValueError(f'{filename}:{line_no}: expected energy and cross section') from error
                if not (np.isfinite(energy) and np.isfinite(sigma) and energy >= 0 and sigma >= 0):
                    raise ValueError(f'{filename}:{line_no}: invalid energy or cross section')
                # The D-T and D-D tables repeat the first pair of values.
                if rows and rows[-1] == (energy, sigma):
                    continue
                if rows and energy <= rows[-1][0]:
                    raise ValueError(f'{filename}:{line_no}: expected increasing energy')
                rows.append((energy, sigma))
        if len(rows) < 2:
            raise ValueError(f'{filename}: expected at least two distinct energies')

        E, xs = np.asarray(rows).T
        if CM:
            E *= m1 / (m1 + m2)

        Egrid = np.logspace(0, 5, 1000)

        xs = np.interp(Egrid, E*1.e3, xs*1.e-28)
        return cls(m1, m2, xs)

    def __add__(self, other):
        return Xsec(self.m1, self.m2, self.xs + other.xs)

    def __mul__(self, n):
        return Xsec(self.m1, self.m2, n * self.xs)
    __rmul__ = __mul__

    def __getitem__(self, i):
        return self.xs[i]

    def __len__(self):
        return len(self.xs)
