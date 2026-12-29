# This lives as an instance of the Trinity Engine
# to handle flux tubes and GX's geometry module

from t3d import Profiles as pf
from numbers import Real
import numpy as np
from scipy.interpolate import interp1d
from t3d.geometry_models.VMEC import VmecReader
from t3d.geometry_models.DESC import DescHandler
from t3d.Logbook import info, errr, warn


class Geometry():

    def __init__(self, inputs, grid, flux_models=None, imported=None):

        # read geo parameters from input file
        geo_parameters = inputs.get('geometry', {})
        rescale_parameters = inputs.get('rescale', {})

        # Resolve the whole table once, before any geometry or update branch
        # can use an override. Keep the original input intact for provenance.
        self.rescale_enabled = rescale_parameters.get("enabled", False)
        if not isinstance(self.rescale_enabled, bool):
            raise ValueError("[rescale] enabled must be a TOML boolean (true or false)")
        if not self.rescale_enabled:
            if set(rescale_parameters) - {"enabled"}:
                warn("Ignoring [rescale] overrides. Set enabled = true in [rescale] to apply them.")
            rescale_parameters = {}

        self.L_mult = rescale_parameters.get('L_mult', 1)
        self.L_def = rescale_parameters.get('L_def', ' ')
        self.a = rescale_parameters.get('a_minor', 0)
        self.R = rescale_parameters.get('R_major', 0)

        self.B_mult = rescale_parameters.get('B_mult', 1)
        self.B_def = rescale_parameters.get('B_def', ' ')
        self.Ba = rescale_parameters.get('Ba', 0)
        self._volavgB_target = rescale_parameters.get('volavgB', 0)
        self.volavgB = self._volavgB_target
        self.vmecB0 = rescale_parameters.get('vmecB0', 0)
        for key in ('L_mult', 'B_mult', 'a_minor', 'R_major', 'Ba', 'volavgB', 'vmecB0'):
            if key not in rescale_parameters:
                continue
            value = rescale_parameters[key]
            if (isinstance(value, bool) or not isinstance(value, Real) or not np.isfinite(value)
                    or value < 0 or (key.endswith('_mult') and value == 0)):
                raise ValueError(f"Invalid rescale.{key}: use finite nonnegative scales and positive multipliers")
        if self.L_def not in (' ', '', 'major', 'minor') or self.B_def not in (' ', '', 'LCFS', 'volavgB', 'vmecB0'):
            raise ValueError("Unsupported rescale L_def or B_def")

        self.AspectRatio = geo_parameters.get('AspectRatio', 0)
        if (isinstance(self.AspectRatio, bool) or not isinstance(self.AspectRatio, Real)
                or not np.isfinite(self.AspectRatio) or self.AspectRatio < 0):
            raise ValueError("AspectRatio must be a finite nonnegative number")
        self.iota23 = geo_parameters.get('iota23', 0.75)

        self.compute_surface_areas = geo_parameters.get('compute_surface_areas', True)
        self.geo_option = geo_parameters.get('geo_option', 'basic')
        self.geo_file = geo_parameters.get('geo_file', '')
        self.vmec_area_backend = geo_parameters.get('vmec_area_backend', 'numpy')
        if self.vmec_area_backend not in ('numpy', 'warp'):
            raise ValueError("geometry.vmec_area_backend must be numpy or warp")
        if self.vmec_area_backend == 'warp' and self.geo_option != 'vmec':
            raise ValueError("Warp surface areas require geometry.geo_option='vmec'")
        self.geo_import = geo_parameters.get('import', False)
        self.geo_outputs = geo_parameters.get('geo_outputs', 'geo/')
        self.overwrite = geo_parameters.get('overwrite', False)

        canonical = geo_parameters.get("evolve_equilibrium")
        legacy = geo_parameters.get("update_equilibrium")
        for key in ('evolve_equilibrium', 'update_equilibrium', 'import', 'desc_use_vmec_format'):
            if key in geo_parameters and not isinstance(geo_parameters[key], bool):
                raise ValueError(f"geometry.{key} must be a boolean")
        if canonical is not None and legacy is not None and canonical != legacy:
            raise ValueError("Conflicting evolve_equilibrium and update_equilibrium flags")
        self.evolve_equilibrium = canonical if canonical is not None else bool(legacy)
        if self.evolve_equilibrium and self.geo_option != "desc":
            raise ValueError("Equilibrium updates require DESC")
        if self.geo_option == 'desc' and grid.flux_label != 'torflux':
            raise ValueError("DESC requires rho = sqrt(normalized toroidal flux)")
        self.desc_pressure_threshold = geo_parameters.get('desc_pressure_delta_threshold', 1.25)  # determines whether to update desc
        self.desc_pressure_perturb = geo_parameters.get('desc_pressure_delta', 2)  # determines whether to perturb or full solve
        if self.evolve_equilibrium and not all(np.isfinite(x) and x >= 1 for x in
                                               (self.desc_pressure_threshold, self.desc_pressure_perturb)):
            raise ValueError("DESC symmetric pressure-ratio thresholds must be finite and at least one")
        self.desc_use_vmec_format = geo_parameters.get('desc_use_vmec_format', None)
        self.desc_device = geo_parameters.get('desc_device', 'auto')
        self.desc_index = geo_parameters.get('desc_index', -1)
        if 'desc_index' in geo_parameters and (self.geo_option != 'desc' or type(self.desc_index) is not int):
            raise ValueError("geometry.desc_index requires geo_option='desc' and an integer index")

        self.use_beta_prime_alpha = geo_parameters.get('use_beta_prime_alpha', False)
        self.beta_prime_const = geo_parameters.get('beta_prime_const', False)
        self.force_beta_prime_species = geo_parameters.get('force_beta_prime_species', False)

        self.grid = grid
        self.imported = imported
        self.flux_models = flux_models
        self.N_fluxtubes = len(grid.midpoints)

        self.B0 = None  # only defined for some geo options

        self.init_geometry()

        info('')
        info('  Global Geometry Information', 'magenta')
        info(f'    R_major: {self.AspectRatio * self.a_minor:.2f} m', 'magenta')
        info(f'    a_minor: {self.a_minor:.2f} m', 'magenta')
        if self.B0:
            info(f"    B0: {self.B0:.2f} T", 'magenta')
        info(f'    Ba: {self.Btor:.2f} T', 'magenta')
        info('')

    def init_geometry(self):

        if self.geo_option == 'basic':
            info("\n  Using basic geometry")

            if (self.L_mult != 1):
                info(f"  Scaling all linear sizes by a factor of L_mult = {self.L_mult:.2f}")

            if (self.AspectRatio == 0):
                self.AspectRatio = 4
                errr("A non-zero value of AspectRatio is required. Forcing AspectRatio = 4.")

            else:
                info(f"Aspect Ratio = {self.AspectRatio:.2f}")

            if self.L_def == 'minor' or (self.L_def != 'major' and self.a != 0):
                if (self.a == 0):
                    self.a = 1
                    errr(f"A non-zero value of a_minor is required. Forcing a_minor = {self.a:.2f} m.")
                self.a_minor = self.a * self.L_mult
                self.R_major = self.a_minor * self.AspectRatio

            else:
                if (self.R == 0):
                    self.R = 4
                    errr(f"A non-zero value of R_major is required. Forcing R_major = {self.R:.2f} m.")
                self.R_major = self.R * self.L_mult
                self.a_minor = self.R_major / self.AspectRatio

            self.volume = 2*np.pi**2*self.R_major*self.a_minor**2
            area = self.grid.midpoints * 2 * self.volume / self.a_minor**3
            grho = np.ones(self.N_fluxtubes)
            area_grid = self.grid.rho * 2 * self.volume / self.a_minor**3
            grho_grid = np.ones(self.N_fluxtubes+1)

            # store results in self object
            self.grho = pf.FluxProfile(grho, self.grid)
            self.area = pf.FluxProfile(area, self.grid)
            self.grho_grid = pf.GridProfile(grho_grid, self.grid)
            self.area_grid = pf.GridProfile(area_grid, self.grid)

            if (self.B_mult != 1):
                info(f"  Scaling all magnetic fields by a factor of B_mult = {self.B_mult:.2f}")

            if (self.B_def == 'LCFS'):
                if (self.Ba == 0):
                    self.Ba = 1.
                    errr(f"A non-zero value of Ba is required. Forcing Ba = {self.Ba:.2f} T.")

            elif (self.B_def == 'volavgB'):
                if (self.volavgB == 0):
                    self.Ba = 1.
                    errr(f"A non-zero value of volavgB is required. Forcing volavgB = {self.Ba:.2f} T.")
                    info("  Note: volavgB is assumed to be equal to Ba in the absence of a numerical equilibrium")
                else:
                    self.Ba = self.volavgB

            elif (self.B_def == 'vmecB0'):
                if (self.vmecB0 == 0):
                    self.Ba = 1.
                    errr(f"A non-zero value of vmecB0 is required. Forcing vmecB0 = {self.Ba:.2f} T.")
                    info("  Note: vmecB0 is assumed to be equal to Ba in the absence of a numerical equilibrium")
                else:
                    self.Ba = self.vmecB0

            if self.Ba == 0:
                self.Ba = 1.
            self.Btor = self.Ba * self.B_mult
            self.B0 = self.Btor
            self.volavgB = self.Btor

        elif self.geo_option == 'vmec':
            info("\n  Using geometric information from VMEC")
            if self.grid.flux_label != 'torflux':
                raise ValueError("geo_option = 'vmec' requires flux_label = 'torflux'")

            self.read_VMEC()

            self._scale_equilibrium(self.a_minor_vmec, self.R_major_vmec, self.volume_vmec,
                                    self.Ba_vmec, self.B0_vmec, self.volavgB_vmec)

        elif self.geo_option == 'geqdsk':
            if self.grid.flux_label != "rminor":
                raise ValueError("GEQDSK geometry needs a consistent rminor grid; set grid.flux_label = 'rminor'")
            models = () if self.flux_models is None else self.flux_models.get_models_list()
            getters = [getattr(m, name) for m in models
                       for name in ("get_gx_eqdsk_geometry", "get_gs2_eqdsk_geometry")
                       if callable(getattr(m, name, None))]
            if len(getters) != 1:
                raise ValueError("GEQDSK geometry requires one GX or GS2-QL geometry provider")
            getters[0](self)

            if (self.AspectRatio != 0):
                info("  The aspect ratio cannot be modified in the geqdsk context. It is determined by the geqdsk data. ")

            self.AspectRatio = self.R_major_eq  # supplied by backend as R/a

            self.a_minor = (self.a or self.a_minor_eq) * self.L_mult
            self.Btor = (self.Ba or self.Btor_eq) * self.B_mult
            self.B0 = abs(self.Btor)

        elif self.geo_option == 'miller':
            if self.grid.flux_label != 'rminor':
                raise ValueError("geo_option = 'miller' requires flux_label = 'rminor'")
            if not self.geo_import or self.imported is None or self.imported.imported is None:
                raise ValueError("Miller geometry requires geometry.import = true and a compatible [import] file")
            self.imported.get_geometry(self)

        elif self.geo_option == 'desc':

            self.read_DESC()

            self._scale_equilibrium(self.a_minor_desc, self.R_major_desc, self.volume_desc,
                                    self.Ba_desc, self.B0_desc, self.volavgB_desc)

        else:
            raise ValueError(f"Error: geo_option = '{self.geo_option}' not recognized.")

        if not all(np.isfinite(x) and x > 0 for x in (self.a_minor, self.AspectRatio, self.Btor)):
            raise ValueError("Geometry requires finite positive minor radius, aspect ratio and field magnitude")
        if not hasattr(self, 'grho_grid'):
            self.grho_grid = self.grho.toGridProfile(axis_val=self.grho[0])
        if not hasattr(self, 'area_grid'):
            self.area_grid = self.area.toGridProfile(axis_val=0)
        for name in ("area", "area_grid", "grho", "grho_grid"):
            metric = getattr(self, name).profile
            if not np.all(np.isfinite(metric) & (metric > 0.)):
                raise ValueError(f"Geometry metric {name} must be finite and positive on the transport grid")
        self.G_fac = self.grho_grid/self.area_grid
        if self.geo_option == 'geqdsk':
            self.R_major = self.a_minor*self.AspectRatio
        if self.geo_option in ('vmec', 'desc', 'geqdsk'):
            self.a_ref = pf.FluxProfile(self.a_minor, self.grid)
            self.B_ref = pf.FluxProfile(self.Btor, self.grid)
        # Only pass a validated equilibrium to external preprocessing jobs.
        if self.geo_option == 'vmec':
            self._prepare_boozer_backends(self.geo_file)
        elif self.geo_option == 'desc':
            self._prepare_boozer_backends(self.DescHandler.out_vmec)

    def _scale_equilibrium(self, a, R, volume, Ba, B0, Brms):
        """Scale dimensional quantities only. A/a² and a<|grad rho|> are invariant."""
        if not all(np.isfinite(x) and x > 0 for x in (a, R, volume, Ba)):
            raise ValueError("Invalid equilibrium dimensions, volume or reference field")
        self.AspectRatio = R/a
        self.L_scale = self.L_mult
        # Keep legacy DESC inputs with implicit a_minor/Ba overrides working.
        legacy = self.geo_option == 'desc'
        if self.L_def == 'minor' or (legacy and not self.L_def.strip() and self.a):
            if not self.a:
                raise ValueError("Must specify a_minor value to use L_def = 'minor'")
            self.L_scale = self.L_mult*self.a/a
        elif self.L_def == 'major':
            if not self.R:
                raise ValueError("Must specify R_major value to use L_def = 'major'")
            self.L_scale = self.L_mult*self.R/R
        self.B_scale = self.B_mult
        if self.B_def in ('volavgB', 'vmecB0'):
            target, base = (self._volavgB_target, Brms) if self.B_def == 'volavgB' else (self.vmecB0, B0)
            if not (np.isfinite(base) and base > 0 and target > 0):
                raise ValueError(f"B_def = '{self.B_def}' requires a nonzero reference and target {self.B_def}")
            self.B_scale = self.B_mult*target/base
        elif self.Ba and (self.B_def == 'LCFS' or legacy):
            self.B_scale = self.B_mult*self.Ba/Ba
        self.a_minor = a*self.L_scale
        self.R_major = R*self.L_scale
        self.volume = volume*self.L_scale**3
        self.Btor = Ba*self.B_scale
        self.B0 = B0*self.B_scale
        self.volavgB = Brms*self.B_scale
        # dV/drho is dimensional (m³ per unit rho) on both grids.
        if self.L_scale != 1:
            self.dVdrho = self.dVdrho*self.L_scale**3
            self.dVdrho_grid = self.dVdrho_grid*self.L_scale**3
        info(f"  {self.geo_option.upper()} scales: length {self.L_scale:.8g}, field {self.B_scale:.8g}")

    def equilibrium_metadata(self):
        """Provenance of the selected 3D equilibrium in SI units."""
        if self.geo_option not in ('vmec', 'desc'):
            return {}
        record = dict(geometry_provider=self.geo_option, geometry_file=str(self.geo_file),
                      equilibrium_format=self.equilibrium_format, nfp=int(self.nfp),
                      a_minor_m=float(self.a_minor), R_major_m=float(self.R_major),
                      B_ref_T=float(self.Btor), B_axis_T=float(self.B0),
                      B_rms_T=float(self.volavgB), equilibrium_volume_m3=float(self.volume),
                      iota_23=float(self.iota23), toroidal_flux_input_Wb=float(self.phi_edge),
                      length_scale=float(self.L_scale), field_scale=float(self.B_scale))
        if self.geo_option == 'desc':
            record.update(desc_index=self.equilibrium_index, desc_count=self.equilibrium_count)
        return record

    def _prepare_boozer_backends(self, wout):
        if self.flux_models is None:
            return
        for model in self.flux_models.get_models_list():
            make_booz = getattr(model, "make_booz", None)
            if not callable(make_booz):
                continue
            if wout is None:
                raise ValueError("Boozer preprocessing requires an existing VMEC wout. Native DESC HDF5 is not a wout.")
            make_booz(wout)

    def update_equilibrium(self, species, time):
        if time.iter_idx != 0:
            return False
        candidate = self.DescHandler.update_desc_eq(self, species, time)
        if candidate is None:
            return False

        # A 1D solver on fixed flux labels has no moving-surface transport or
        # pressure-work term. Refuse volume-changing updates, rather than
        # silently creating particles or energy or changing the time unit.
        from copy import copy
        trial = copy(self)
        trial.DescHandler = candidate
        trial.geo_file = candidate.output_file
        trial.flux_models = None  # don't run geometry-dependent backend preprocessing yet
        trial.init_geometry()
        w0 = self.area_grid.profile[:-1]/self.grho_grid.profile[:-1]*self.a_minor**3
        w1 = trial.area_grid.profile[:-1]/trial.grho_grid.profile[:-1]*trial.a_minor**3
        if not (np.isclose(trial.a_minor, self.a_minor, rtol=1e-8, atol=0)
                and np.all(np.isfinite(w1) & (w1 > 0))
                and np.allclose(w1, w0, rtol=1e-6, atol=0)):
            raise NotImplementedError("DESC update changes transport shell volumes or the reference minor radius; "
                                      "moving-volume particle and energy transport is not implemented")
        trial.flux_models = self.flux_models
        trial.init_geometry()
        self.__dict__.update(trial.__dict__)
        species.norms.Btor = self.Btor  # reference time/source factors do not depend on Btor
        return True

    def line_integrate(self, f, profile=False, normalized=False):
        """
        Computes line integral of f
        """

        if not isinstance(f, pf.GridProfile) or not f._same_grid(self.area_grid):
            raise ValueError("Line integration requires a GridProfile on this equilibrium grid")
        # Midpoint cells run from the axis through the last flux surface.
        # The prescribed outer node represents only the remaining half cell.
        shells = f.profile*self.grid.drho
        shells[-1] *= .5
        integral = pf.GridProfile(np.cumsum(shells), self.grid) if profile else np.sum(shells)

        if normalized:
            fac = 1  # returns line integral normalized to a
        else:
            fac = self.a_minor

        return integral*fac

    def volume_integrate(self, f, profile=False, normalized=False, interpolate=False, active=False):
        """
        Computes the volume integral of f. With active=True, use only the
        discrete evolved transport shells, excluding the fixed boundary node.
        """

        if isinstance(f, pf.GridProfile):
            grho = self.grho_grid.profile
            area = self.area_grid.profile
        elif isinstance(f, pf.FluxProfile):
            grho = self.grho.profile
            area = self.area.profile
        else:
            raise ValueError('Geometry.volume_integrate requires GridProfile or FluxProfile')

        if not f._same_grid(self.area_grid if isinstance(f,pf.GridProfile) else self.area):
            raise ValueError("Volume integral profile and equilibrium use different radial grids")

        if active:
            if interpolate or not isinstance(f, pf.GridProfile):
                raise ValueError('Active volume integration requires a GridProfile with interpolate=False.')
            integrand = f.profile[:-1]*area[:-1]/grho[:-1]
            if profile:
                cumulative = np.cumsum(integrand)*self.grid.drho
                integral = f.__class__(np.r_[cumulative, cumulative[-1]], self.grid)
            else:
                integral = np.sum(integrand)*self.grid.drho
        else:
            values = f.profile*area/grho
            if interpolate:
                # Integrate the piecewise-linear volume integrand exactly,
                # from the axis to each sampled rho (or the final sample).
                rho = f.rho
                if rho[0] > 0:
                    # dV/drho vanishes on the magnetic axis for regular
                    # nested surfaces. Extrapolating f*dV/drho from the first
                    # pair can give negative volume for positive, hollow f.
                    first = 0.5*rho[0]*values[0]
                else:
                    first = 0.
                cumulative = np.r_[first, first+np.cumsum(.5*np.diff(rho)*(values[:-1]+values[1:]))]
            elif isinstance(f, pf.GridProfile):
                # Preserve every evolved shell. A full cell at rho_edge would
                # integrate outside the input equilibrium. Close the final
                # half cell with constant f and linearly varying dV/drho.
                shell = values*self.grid.drho
                shell[-1] = (.25*self.grid.drho*f.profile[-1]
                             * (area[-1]/grho[-1] + self.area[-1]/self.grho[-1]))
                cumulative = np.cumsum(shell)
            else:
                # A flux profile starts at drho. The axis has zero area.
                cumulative = np.cumsum(.5*self.grid.drho*(np.r_[0., values[:-1]]+values))
            integral = f.__class__(cumulative,self.grid) if profile else cumulative[-1]

        if normalized:
            fac = 1  # returns volume integral normalized to a^3
        else:
            fac = self.a_minor**3

        return integral*fac

    def volume_average(self, f):
        """
        Computes volume average of f
        """

        return self.volume_integrate(f) / self.volume_integrate(f.__class__(1, self.grid))

    def line_average(self, f, profile=False, normalized=False):
        """
        Computes line integral of f
        """

        if not isinstance(f, pf.GridProfile) or not f._same_grid(self.area_grid):
            raise ValueError("Line averaging requires a GridProfile on this equilibrium grid")

        if profile:
            avg = np.cumsum(f.profile) / np.arange(1, len(f.profile)+1)
            return f.__class__(avg, self.grid)
        return np.mean(f.profile)

    def read_VMEC(self):
        """
        Loads VMEC wout file into Trinity
        """

        self.vmec_wout = self.geo_file
        wout = self.vmec_wout

        if wout == '':
            raise ValueError('Must specify a VMEC file using geo_file')
        else:
            info(f"\n  Loading VMEC geometry from {wout}")

        # load global geometry from VMEC
        if self.vmec_area_backend == 'warp':
            vmec = VmecReader(wout, warp_device=self.grid.warp_device)
        else:
            vmec = VmecReader(wout)
        self.equilibrium_format = 'vmec_wout'
        self.nfp = vmec.nfp
        self.phi_edge = float(vmec.phi[-1])
        self.R_major_vmec = float(vmec.Rmajor)
        self.a_minor_vmec = float(vmec.aminor)
        self.Ba_vmec = vmec.Ba_vmec
        self.iota_vmec = vmec.iotaf
        self.volavgB_vmec = vmec.volavgB
        self.B0_vmec = abs(float(vmec.B0))
        self.volume_vmec = vmec.volume

        # Map area and dV/drho separately onto the radial cell/face grids;
        # derive <|grad rho|> there so A/<|grad rho|> is exactly dV/drho.
        interp = interp1d(vmec.rho, vmec.area, fill_value='extrapolate')
        self.area = pf.FluxProfile(interp(self.grid.midpoints), self.grid)
        self.area_grid = pf.GridProfile(interp(self.grid.rho), self.grid)
        self.dVdrho = pf.FluxProfile(vmec.volume_derivative(self.grid.midpoints), self.grid)
        self.dVdrho_grid = pf.GridProfile(vmec.volume_derivative(self.grid.rho), self.grid)
        self.grho = self.area / self.dVdrho
        self.grho_grid = self.area_grid / self.dVdrho_grid

        # iota23 = iota(rho=0.67), used in ISS04
        interp = interp1d(vmec.rho, vmec.iotaf)
        self.iota23 = interp(0.66667)

        # normalize area and grho
        # Sanity check: For circular tokamak, normalized area = 4 pi**2 a R / a**2 = 4 pi**2 R/a
        self.area = self.area / self.a_minor_vmec**2
        self.area_grid = self.area_grid / self.a_minor_vmec**2
        self.grho = self.grho * self.a_minor_vmec
        self.grho_grid = self.grho_grid * self.a_minor_vmec

        # save for later
        self.VmecReader = vmec

    def read_DESC(self):
        """
        Loads DESC h5 file into Trinity
        """

        self.desc_file = self.geo_file

        if self.desc_file == '':
            raise ValueError('Must specify a DESC file using geo_file')
        else:
            info(f"\nLoading DESC geometry from {self.desc_file}...")

        # load global geometry from DESC
        if not hasattr(self, "DescHandler"):
            rho = np.union1d(self.grid.rho, self.grid.midpoints)
            self.DescHandler = DescHandler(self.desc_file, use_vmec_format=self.desc_use_vmec_format,
                                           device=self.desc_device, index=self.desc_index, rho=rho)
        desc = self.DescHandler
        self.R_major_desc = float(desc.Rmajor)
        self.a_minor_desc = float(desc.aminor)

        self.equilibrium_format = desc.source
        self.equilibrium_index, self.equilibrium_count = desc.index, desc.count
        self.nfp, self.phi_edge = desc.nfp, desc.phi
        self.volume_desc, self.volavgB_desc = float(desc.volume), float(desc.volavgB)
        self.Ba_desc = float(desc.B_ref)
        self.B0_desc = float(desc.B0)
        self.iota23 = float(desc.iota23)

        # Native DESC evaluates the interleaved nodes and faces directly.
        # For pre-tabulated profiles, map A and V' separately without extrapolation.
        def on_grid(values):
            if np.array_equal(desc.rho, np.union1d(self.grid.rho, self.grid.midpoints)):
                faces, nodes = values[1::2], values[::2]
            else:
                table = interp1d(desc.rho, values, bounds_error=True)
                faces, nodes = table(self.grid.midpoints), table(self.grid.rho)
            return pf.FluxProfile(faces, self.grid), pf.GridProfile(nodes, self.grid)

        self.area, self.area_grid = on_grid(desc.area)
        self.dVdrho, self.dVdrho_grid = on_grid(desc.dVdrho)
        self.grho = self.area / self.dVdrho
        self.grho_grid = self.area_grid / self.dVdrho_grid

        # normalize area and grho
        self.area = self.area / self.a_minor_desc**2
        self.grho = self.grho * self.a_minor_desc
        self.area_grid = self.area_grid / self.a_minor_desc**2
        self.grho_grid = self.grho_grid * self.a_minor_desc

        # save for later
        self.DescHandler = desc
