from t3d.FluxModels import FluxModel, gradient_probes
from t3d.constants import REFERENCE_THERMAL_SPEED
import numpy as np


class ChangHintonNeo_FluxModel(FluxModel):

    def __init__(self, inputs, grid, time):

        # call base class constructor
        super().__init__(inputs, grid, time)

        self.label = inputs.get('label', 'Chang-Hinton')  # label for diagnostics
        self.vt_sqrt_2 = None

    def compute_fluxes(self, species, geo, norms):
        """Compute the first-ion heat flux on the local Miller surfaces."""
        if geo.geo_option != 'miller' or self.grid.flux_label != 'rminor':
            raise ValueError("Chang-Hinton requires Miller geometry with flux_label = 'rminor'")

        # Miller's R_0(r)/a varies with the Shafranov shift. The LCFS
        # aspect ratio is not the local major radius. The connection length
        # and the magnitude of B_pol depend on |q|, not field direction.
        rmajor = np.asarray(geo.rmaj, dtype=float)
        shift = np.asarray(geo.rmajor_prime, dtype=float)
        q = np.abs(np.asarray(geo.qsf, dtype=float))
        if (not np.all(np.isfinite(rmajor) & (rmajor > self.rho))
                or not np.all(np.isfinite(shift))
                or not np.all(np.isfinite(q) & (q > 0.))):
            raise ValueError("Chang-Hinton requires finite R/a > r/a, shift and nonzero q on every face")
        eps = self.rho / rmajor
        B_pol = eps / np.hypot(q, eps)
        b0_over_b = _compute_avg_B_0_sqr_over_B_sqr(
            shafranov_shift_R_0_prime=shift, inverse_aspect_ratio=eps)
        inv_b_over_b0 = _compute_avg_B_sqr_over_B_0_sqr_inv(
            shafranov_shift_R_0_prime=shift, inverse_aspect_ratio=eps)
        pfirsch = _compute_pfirsch_schluter_F(
            inverse_aspect_ratio=eps, avg_B_0_sqr_over_B_sqr=b0_over_b,
            avg_B_sqr_over_B_0_sqr_inverse=inv_b_over_b0)
        K_2_star = _compute_K_2_star(inverse_aspect_ratio=eps, averaged_B_0_sqr_over_B_sqr=b0_over_b)

        # Preserve the standalone model convention v_i = sqrt(T_i/m_i).
        # Using nu_ii*a/v_ref here made the physical ion collisionality
        # depend on the choice of reference species and thermal speed.
        ion = species[species.first_ion_type]
        i = list(species.get_species_list()).index(ion)
        v_i = REFERENCE_THERMAL_SPEED * np.sqrt(ion.T().plus().profile / ion.mass)
        nu_i = ion.collision_frequency(ion).plus().profile * geo.a_minor / v_i
        if not np.all(np.isfinite(nu_i) & (nu_i > 0.)):
            raise ValueError("Chang-Hinton requires finite positive first-ion collisionality")
        nu_star = self._compute_nustar(nu_ss=nu_i, q_safety_factor=q,
                                      rmajor=rmajor, inverse_aspect_ratio=eps)
        K_2 = _compute_K_2(K_2_star=K_2_star, nu_star_i=nu_star,
                           inverse_aspect_ratio=eps, pfirsch_schluter_F=pfirsch)

        # The poloidal gyroradius squared scales as 1/Z_i**2. The
        # gyro-Bohm reference radius in TrinNormalizations uses unit charge.
        # Keep this distinct from the charge dependence of nu_ii.
        # Convert the first-ion heat flux to the run's gyro-Bohm units.
        # Whole-face power per unit q_hat is proportional to
        # sqrt(m_ref) * vtfac**1.5 * I(p_ref)**2.5 / I(n_ref)**1.5,
        # with the same interpolation I as Species._heat_face_factor.
        ref = species.ref_species
        units = (np.sqrt(ion.mass / ref.mass) / (norms.vtfac**1.5 * ion.Z**2)
                 * (ion.p().plus().profile / ref.p().plus().profile)**2.5
                 * (ref.n().plus().profile / ion.n().plus().profile)**1.5)
        coeff = units * self._compute_qflux_sj(
            K_2=K_2, inverse_aspect_ratio=eps, kT_sj=1., nu_ss=nu_i, vtfac=1., B_pol=B_pol)
        if not np.all(np.isfinite(coeff) & (coeff > 0.)):
            raise ValueError("Invalid Chang-Hinton heat coefficient. Check Miller geometry and profiles.")

        zeros = np.zeros((species.N_species, self.N_fluxtubes))
        _, kt, _, _ = species.get_grads_on_flux_grid()
        heat = zeros.copy()
        heat[i] = coeff * kt[i]
        if not np.all(np.isfinite(heat[i])):
            raise FloatingPointError("Nonfinite Chang-Hinton ion heat flux")
        species.add_flux(zeros, heat, label=self.label)

        # Linear in kT at fixed local coefficients. Differentiate the
        # independent probes, including the coupled density constraints.
        for keys, option, add in ((species.n_evolve_keys, 'pert_n', species.add_dflux_dkn),
                                  (species.T_evolve_keys, 'pert_T', species.add_dflux_dkT)):
            for key in gradient_probes(self, keys, jacobian_only=True):
                _, perturbed, _, step = species.get_grads_on_flux_grid(**{option: key})
                derivative = zeros.copy()
                derivative[i] = coeff * ((perturbed[i] - kt[i]) / step)
                add(key, zeros, derivative)

    def _compute_qflux_sj(self, *, K_2, inverse_aspect_ratio, kT_sj, nu_ss, vtfac, B_pol):
        pi = np.pi
        eps = inverse_aspect_ratio
        return K_2 * (8 / pi)**0.5 / 3 * eps**0.5 * kT_sj * nu_ss / (0.5 * vtfac * B_pol**2)

    def _compute_nustar(self, *, nu_ss, q_safety_factor, rmajor, inverse_aspect_ratio):
        """Quantity ν_*

        Parameters
        ----------
        nu_ss : array_like
            Ion self-collision rate in units of the first-ion transit rate.
        q_safety_factor
            Local safety factor. Unitless.
        rmajor
            Major radius
        eps
            ε, inverse aspect ratio. unitless.
        """
        pi = np.pi
        eps = inverse_aspect_ratio
        q = q_safety_factor
        nu_star = 4 / (3 * np.sqrt(pi)) * nu_ss * q * rmajor / eps**1.5
        return nu_star


########################################################################
# Formulas from the paper
#   Chang, C. S., and F. L. Hinton. "Effect of Finite Aspect Ratio
#   on the Neoclassical Ion Thermal Conductivity in the Banana Regime."
#   The Physics of Fluids 25, no. 9 (September 1, 1982): 1493–94.
#   https://doi.org/10.1063/1.863934.
# Implemented in order as in the paper.
########################################################################

def _compute_K_2_star(*,
                      inverse_aspect_ratio,
                      averaged_B_0_sqr_over_B_sqr):
    """Quantity K₂^*

    Parameters
    -----------
    inverse_aspect_ratio
        ε, unitless.
    averaged_B_0_sqr_over_B_sqr: float.
        <B₀² / B²>, unitless quantity defined after Equation (3).

    Notes
    -----
    As Equation (3), but using epsilon instead of δ.
    """
    eps = inverse_aspect_ratio
    return (0.66 + 1.88 * eps**(1/2) - 1.54 * eps) * averaged_B_0_sqr_over_B_sqr


def _compute_avg_B_0_sqr_over_B_sqr(*, shafranov_shift_R_0_prime, inverse_aspect_ratio):
    """Quantity <B₀² / B²>

    Parameters
    ----------
    shafranov_shift_R_0_prime
        R₀', unitless. Defined as dR₀/dr.
    inverse_aspect_ratio
        ε, unitless.

    Notes
    -----
    Formula given after Equation (3) of the Chang-Hinton (1982) paper,
    but using epsilon instead of δ.
    """
    eps = inverse_aspect_ratio
    R_0_prime = shafranov_shift_R_0_prime
    numerator = 1 + (3/2) * (eps**2 + eps * R_0_prime) + (3/8) * R_0_prime * eps**3
    denominator = 1 + (1/2) * eps * R_0_prime
    return numerator / denominator


def _compute_K_2(*,
                 K_2_star,
                 nu_star_i,
                 inverse_aspect_ratio,
                 pfirsch_schluter_F):
    """Quantity K₂

    Parameters
    ----------
    K_2_star
        K₂*, unitless.
    nu_star_i
        ν_{*,i}. Normalized neoclassical ion collisionality?
    inverse_aspect_ratio
        ε, unitless.
    pfirsch_schluter_F: float. unitless.
        F. Unitless quantity defined after Equation (4).

    Notes
    -----
    Equation (4) of the Chang-Hinton (1982) paper,
    but using ε `eps` instead of δ.
    """
    eps = inverse_aspect_ratio
    # constants listed in the paper just below the formula
    K_2_0 = 0.66
    a_2 = 1.03
    b_2 = 0.31
    c_2 = 0.74
    term_1 = (K_2_star/0.66) / (1 + a_2 * nu_star_i**(1/2) + b_2 * nu_star_i)
    term_2 = (c_2**2 / b_2) * nu_star_i * eps**(3/2) / (1 + c_2 * nu_star_i * eps**(3/2))
    K_2 = K_2_0 * (term_1 + term_2 * pfirsch_schluter_F)
    return K_2


def _compute_pfirsch_schluter_F(*,
                                inverse_aspect_ratio,
                                avg_B_0_sqr_over_B_sqr,
                                avg_B_sqr_over_B_0_sqr_inverse):
    """Quantity F, the Pfirsch-Schluter factor

    Parameters
    ----------
    inverse_aspect_ratio
        ε, unitless.
    avg_B_0_sqr_over_B_sqr:
        <B₀²/B²>, unitless quantity defined after Equation (3).
    avg_B_sqr_over_B_0_sqr_inverse
        <B²/B₀²>⁻¹, unitless quantity defined after Equation (4).

    Notes
    -----
    Appears after Equation (4), but using epsilon instead of δ.
    """
    eps = inverse_aspect_ratio
    return (1/2) * eps**(-1/2) * (avg_B_0_sqr_over_B_sqr - avg_B_sqr_over_B_0_sqr_inverse)


def _compute_avg_B_sqr_over_B_0_sqr_inv(*,
                                        shafranov_shift_R_0_prime,
                                        inverse_aspect_ratio):
    """Quantity <B² / B₀²>⁻¹

    Args
    ----
    shafranov_shift_R_0_prime
        R₀', unitless. Defined as dR₀/dr.
    inverse_aspect_ratio
        ε, unitless.

    Notes
    -----
    Formula given after Equation (4) of the Chang-Hinton (1982) paper,
    but using epsilon instead of δ.
    """
    eps = inverse_aspect_ratio
    R_0_prime = shafranov_shift_R_0_prime
    numerator = (1 - eps**2)**(1/2) * (1 + (1/2) * eps * R_0_prime)
    # Rationalized to avoid subtracting nearly equal values close to the axis.
    denominator = 1 - R_0_prime*eps/(1 + np.sqrt(1 - eps**2))
    return numerator / denominator
