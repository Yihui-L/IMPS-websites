"""Batched derivative of the fixed-density finite-volume pressure equations.

D is exactly the compact grid derivative and I the interpolation to faces.
For independent pressure p and fixed n the gradient response is
    d(k_T) = I[-diag(1/p) D + diag((Dp)/p**2)] dp.
The second face term accounts for the reference normalization and any
explicit ReLU pressure dependence. Prescribed throughputs are constant.
Only the gradient response supplied by a flux backend is used here.
"""
import numpy as np

from t3d.Profiles import _gradient_5pt


def supported(species, physics):
    return (not species.n_evolve_keys and bool(species.T_evolve_keys)
            and all(s.temperature_equal_to is None for s in species.get_species_list())
            and not any((physics.alpha_heating, physics.radiation, physics.bremsstrahlung,
                         physics.turbulent_exchange, physics.scale_density_to is not None)))


def _local_sources(species, geo, physics, keys, n):
    """All radii can be probed together for the strictly local exchange operator."""
    result = np.zeros((len(keys), len(keys), n))
    if not physics.collisions:
        return result
    scratch = species.profile_scratch()
    for j, key in enumerate(keys):
        p = species[key].p().profile
        h = 1.e-5*p
        if np.any(h <= 0) or not np.all(np.isfinite(h)):
            raise FloatingPointError("Invalid pressure perturbation")
        for sign in (1, -1):
            scratch[key].p().profile[:] = p + sign*h
            physics.compute_sources(scratch, geo, species.norms)
            for i, row in enumerate(keys):
                # Never subtract large, pressure-independent auxiliary terms.
                result[i, j] += sign*scratch[row].Sp_labeled['coll'].profile
        result[:, j] /= 3.*h  # factor (2/3)/(2h)
        scratch[key].p().profile[:] = p
    return result


def _stencil(n):
    # Four entries per row. At either boundary repeat an in-range index
    # with weight zero so that the N=3 case needs no out-of-bounds read.
    indices = np.clip(np.arange(n-1)[:, None]+np.arange(-1, 3), 0, n-1).astype(np.int32)
    weights = np.tile(np.array([-1., 9., 9., -1.])/16., (n-1, 1))
    weights[0] = [0., 3./8, 6./8, -1./8]
    weights[-1] = [-1./8, 6./8, 3./8, 0.]
    return indices, weights


class PressureJacobian:
    def __init__(self, grid, backend):
        self.backend = backend
        self.description = backend
        self.n = grid.N_radial
        self.D = _gradient_5pt(np.eye(self.n), grid.drho)
        self.indices, self.weights = _stencil(self.n)
        if backend == "warp":
            try:
                from t3d._warp_pressure import WarpAssembly
            except ImportError as error:
                raise RuntimeError("Install the t3d[warp] extra to use the CUDA Jacobian") from error
            self.device = WarpAssembly(grid.warp_device, self.D, self.indices, self.weights)
            self.description = self.device.description

    def assemble(self, species, geo, physics):
        keys = species.T_evolve_keys
        m, n = len(keys), self.n
        ref = species.ref_species
        factor = ref._heat_face_factor(ref, geo).profile
        ref_face = ref.p().plus().profile
        scale = geo.G_fac.profile/species.grid.drho
        sources = _local_sources(species, geo, physics, keys, n)
        # node: inverse pressure, logarithmic-gradient diagonal, limiter flag.
        # face: coefficient of delta(k_T), coefficient of delta(Ip).
        node = np.zeros((m, 3, n))
        face = np.zeros((m*m, 2, n-1))
        diffusion = getattr(species, "relu_diffusivity", 0.)
        for j, key in enumerate(keys):
            p = species[key].p()
            grad = p.gradient_5pt().profile
            node[j, 0] = 1./p.profile
            node[j, 1] = grad/p.profile**2
            node[j, 2, :-1] = p.toFluxProfile(positive=False).profile <= 0.
            for i, row in enumerate(keys):
                item = species[row]
                coeff = face[i*m+j]
                coeff[0] = factor*item.dqflux_dkT[key].profile
                if key == ref.type:
                    coeff[1] = 2.5*factor*item.qflux.profile/ref_face
                if diffusion and i == j:
                    coeff[1] += diffusion*factor*item.get_fluxgrads()[2].profile
        if self.backend == 'warp':
            return self.device.assemble(node, face, sources, scale)
        return self._numpy(node, face, sources, scale)

    def _numpy(self, node, face, sources, scale):
        m, n = len(node), self.n
        jac = np.zeros((m, n, m, n))
        ix = np.arange(n-1)
        for j, (inv, diag, limited) in enumerate(node):
            derivative = -inv[:, None]*self.D
            derivative.flat[::n+1] += diag
            dk = np.zeros((n-1, n))
            for indices, weight in zip(self.indices.T, self.weights.T):
                dk += weight[:, None]*derivative[indices]
            for i in range(m):
                slope, direct = face[i*m+j]
                flux = slope[:, None]*dk
                if np.any(direct):
                    for k, (indices, weight) in enumerate(zip(self.indices.T, self.weights.T)):
                        w = np.where(limited[:-1], .5 if k in (1, 2) else 0., weight)
                        flux[ix, indices] += direct*w
                # Adjacent volumes share the very same interface value.
                block = jac[i, :-1, j, :]
                block[:] = flux
                block[1:] -= flux[:-1]
                block *= scale[:-1, None]
                block[ix, ix] -= sources[i, j, :-1]
        jac[:, :, :, -1] = 0.
        return jac.reshape(m*n, m*n)
