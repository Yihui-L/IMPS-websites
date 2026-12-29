import numpy as np
from contextlib import closing
import matplotlib.pyplot as plt
from scipy.optimize import root_scalar
from scipy.interpolate import interp1d
import os
from pathlib import Path
from shutil import move
import f90nml
import argparse

from t3d.Logbook import info


def check_wout_status(nc):
    """Require a usable toroidal-flux WOUT before direct read or DESC fit."""
    for key in ('ier_flag', 'lrfp__logical__', 'lrfp'):
        if key not in nc.variables:
            continue
        value = nc.variables[key][:]
        if np.any(np.ma.getmaskarray(value)) or np.asarray(value).size != 1:
            raise ValueError(f"Invalid VMEC wout status {key}")
        if np.asarray(value).item() != 0:
            if key == 'ier_flag':
                raise ValueError("VMEC wout reports a nonzero ier_flag. Check equilibrium convergence.")
            raise ValueError("VMEC lrfp poloidal-flux files cannot supply a toroidal-flux grid")


class VmecReader():
    """
    This Class reads a vmec wout file.

    It computes geometric quantities such as surface area
    """

    def __init__(self, fin, *, warp_device=None):
        self.warp_device = warp_device

        from netCDF4 import Dataset
        with closing(Dataset(fin, mode='r')) as f:
            def get(f, key):
                value = f.variables[key][:]
                if np.any(np.ma.getmaskarray(value)):
                    raise ValueError(f"VMEC wout variable {key!r} has missing values.")
                return np.asarray(value)

            # The Fourier reconstruction uses only R cosine and Z sine modes.
            # Do not silently drop asymmetric terms from the surface area.
            for key in ('lasym__logical__', 'lasym'):
                if key in f.variables and bool(get(f, key)):
                    raise ValueError('T3D VMEC geometry requires a stellarator-symmetric wout file (lasym=false).')
            check_wout_status(f)

            # 0D array
            self.nfp = int(get(f, 'nfp').item())
            self.ns = int(get(f, 'ns').item())
            self.mnmax = get(f, 'mnmax')
            self.aminor = get(f, 'Aminor_p')
            self.Rmajor = get(f, 'Rmajor_p')
            self.volume = get(f, 'volume_p')
            self.volavgB = get(f, 'volavgB')
            self.B0 = get(f, 'b0')

            # 1D array
            self.xm = get(f, 'xm')
            self.xn = get(f, 'xn')

            self.iotaf = get(f, 'iotaf')
            self.presf = get(f, 'presf')

            if self.ns < 2 or self.nfp < 1 or not np.isfinite(self.aminor) or self.aminor <= 0:
                raise ValueError("VMEC wout requires a positive minor radius, periods and at least two radial surfaces.")
            self.s = np.linspace(0., 1., self.ns)
            self.rho = np.sqrt(self.s)

            # 2D array (order of indices is rmnc[i_s,i_mn] etc)
            self.rmnc = np.array(get(f, 'rmnc'))
            self.zmns = np.array(get(f, 'zmns'))
            self.lmns = np.array(get(f, 'lmns'))
            self.bmnc = np.array(get(f, 'bmnc'))
            self.bsupumnc = np.array(get(f, 'bsupumnc'))
            self.bsupvmnc = np.array(get(f, 'bsupvmnc'))
            self.gmnc = np.array(get(f, 'gmnc'))  # this is sqrt(g), the jacobian
            zero_mode = np.flatnonzero((get(f, 'xm_nyq') == 0) & (get(f, 'xn_nyq') == 0))

            # Get B field
            self.phi = get(f, 'phi')  # toroidal flux in SI webers (signed)
        if zero_mode.size != 1:
            raise ValueError('VMEC wout must contain one (m,n)=(0,0) Nyquist mode.')
        if (self.phi.shape != self.s.shape or not np.all(np.isfinite(self.phi))
                or self.phi[-1] == 0 or not np.allclose(self.phi/self.phi[-1], self.s, rtol=1.e-6, atol=1.e-10)):
            raise ValueError("VMEC wout requires nonzero edge flux and a uniform normalized toroidal flux grid")
        if (self.xm.shape != self.xn.shape or self.xm.ndim != 1 or self.mnmax.item() != self.xm.size
                or any(a.shape != (self.ns, self.xm.size) for a in (self.rmnc, self.zmns, self.lmns))
                or self.iotaf.shape != self.s.shape or self.gmnc.ndim != 2
                or self.gmnc.shape[0] != self.ns or self.gmnc.shape[1] <= zero_mode[0]):
            raise ValueError("Inconsistent VMEC surface or Fourier mode dimensions")
        if not all(np.all(np.isfinite(a)) for a in (self.xm, self.xn, self.iotaf, self.lmns)):
            raise ValueError("Nonfinite VMEC harmonic, transform or lambda data")

        phiedge = self.phi[-1]
        Ba = phiedge / (np.pi * self.aminor**2)  # GX normalizes Btor = phi/ pi a2
        self.Ba_vmec = np.abs(Ba)

        # save
        # self.data = # f storing netcdf dataset in VmecReader class causes issues with storing the geo object in the log file.
        self.N_modes = len(self.xm)
        self.filename = fin
        self.r_cloud, self.A_cloud = [], []

        # VMEC stores the Jacobian on the half mesh, with a dummy entry at
        # index zero. Its angular integral is dV/ds = 4 pi^2 |sqrt(g)_00|.
        self.s_half = (self.s[:-1] + self.s[1:]) / 2
        jac = self.gmnc[1:, zero_mode[0]]
        if np.any(np.signbit(jac) != np.signbit(jac[0])):
            raise ValueError("VMEC average volume Jacobian changes sign between flux surfaces")
        self.dVds_half = (2*np.pi)**2 * np.abs(jac)
        if not self.s_half.size or not np.all(np.isfinite(self.dVds_half) & (self.dVds_half > 0)):
            raise ValueError('VMEC wout must have a finite, nonzero volume derivative on the half mesh.')
        self.dVdrho = self.volume_derivative(self.rho)
        self.compute_area_grad_rho()

    def volume_derivative(self, rho):
        """Return the dimensional dV/dρ (m³) for ρ = sqrt(s)."""
        rho = np.asarray(rho)
        if self.s_half.size == 1:
            dVds = self.dVds_half[0]
        else:
            # Linearly extrapolate the nearest half-mesh pair to the axis
            # and boundary rather than interpreting either as sampled there.
            dVds = interp1d(self.s_half, self.dVds_half, fill_value='extrapolate')(rho**2)
        if not np.all(np.isfinite(dVds) & (dVds > 0)):
            raise ValueError('VMEC volume derivative interpolation yielded nonpositive or nonfinite dV/ds.')
        return 2 * rho * dVds

    def compute_area_grad_rho(self, N_phi=None, N_theta=None):
        """Quadrature of surface area and <|grad rho|> using VMEC harmonics.

        Explicit angular counts are honored for resolution scans. When a
        Fourier mode reaches the default Nyquist limit, oversample the
        geometric spectrum to avoid a whole-period alias. This alone cannot
        guarantee convergence of the nonlinear area element.
        """
        def points(requested, modes):
            if requested is not None:
                if type(requested) is bool or not isinstance(requested, (int, np.integer)) or requested < 1:
                    raise ValueError("VMEC angular point counts must be positive integers")
                return int(requested)
            peak = int(np.ceil(np.max(np.abs(modes))))
            return 32 if peak < 16 else 4*peak+1

        N_theta = points(N_theta, self.xm)
        N_phi = points(N_phi, self.xn/self.nfp)
        theta = np.linspace(0, 2*np.pi, N_theta, endpoint=False)
        phi = np.linspace(0, 2*np.pi/self.nfp, N_phi, endpoint=False)
        dtheta = 2*np.pi / N_theta
        dphi = 2*np.pi / N_phi / self.nfp
        self.area_quadrature = N_theta, N_phi
        # Restrict the angular work arrays for large equilibria. Both
        # implementations receive the same slices and quadrature weights.
        chunk = max(1, (2**21)//((len(self.xm)+2*self.ns)*N_phi))
        self.area = np.zeros(self.ns)
        for start in range(0, N_theta, chunk):
            elements = self._area_elements(theta[start:start+chunk], phi)
            self.area += np.sum(elements * dtheta * dphi, axis=1) * self.nfp
        self.grad_rho = np.zeros(self.ns)
        self.grad_rho[1:] = self.area[1:]/self.dVdrho[1:]

    def _area_elements(self, theta_vmec, phi):
        # The angular basis does not depend on s. Keep one copy of it,
        # never a (mode, radius, theta, phi) tensor. VMEC xn includes nfp.
        if self.warp_device is not None:
            try:
                from t3d.geometry_models._warp_area import area_elements
            except ImportError as exc:
                raise RuntimeError("Install t3d[warp] to use CUDA VMEC areas") from exc
            elements = area_elements(self, theta_vmec, phi)
        else:
            m, n = self.xm[:, None], self.xn[:, None]
            angle = (m[:, :, None]*theta_vmec[None, :, None]
                     - n[:, :, None]*phi[None, None, :]).reshape(len(m), -1)
            cos, sin = np.cos(angle), np.sin(angle)
            R = self.rmnc @ cos
            Rt = self.rmnc @ (-m*sin)
            Rp = self.rmnc @ (n*sin)
            Zt = self.zmns @ (m*cos)
            Zp = self.zmns @ (-n*cos)
            # In the orthonormal cylindrical frame the two tangent
            # vectors are (Rt,0,Zt) and (Rp,R,Zp). Integrate their cross product.
            elements = np.sqrt((R*Zt)**2 + (Zt*Rp - Rt*Zp)**2 + (R*Rt)**2)
        if not np.all(np.isfinite(elements)):
            raise ValueError("Nonfinite VMEC surface element")
        return elements

    def fourier2space(self, Cmn, tax, pax, s_idx=-1, sine=True):
        """
        Taking Fourier modes CMN, selects for flux surface s_idx
        select sine or cosine for array
        input toroidal and poloidal angle axis (tax, pax)
        outputs 2D array Z(p, t)
        """

        arr = []
        for j in np.arange(self.N_modes):

            m = int(self.xm[j])
            n = int(self.xn[j])

            c = Cmn[s_idx, j]

            if (sine):
                A = [[c * np.sin(m*p - n*t) for t in tax] for p in pax]
            else:
                A = [[c * np.cos(m*p - n*t) for t in tax] for p in pax]

            arr.append(A)

        return np.sum(arr, axis=0)

    def get_xsection(self, N, phi=0, s=-1):
        '''
        Gets a poloidal cross section at const toroidal angle phi
        '''

        pax = np.linspace(0, np.pi*2, N)  # poloidal
        tax = np.array([phi])             # toroidal

        # positions
        R2d = self.fourier2space(self.rmnc, tax, pax, sine=False, s_idx=s)
        Z2d = self.fourier2space(self.zmns, tax, pax, sine=True, s_idx=s)

        # cartesian coordinates for flux surface
        R = R2d[:, 0]
        Z = Z2d[:, 0]

        return R, Z

    def _lambda_modes(self, s_idx):
        """Map VMEC half-mesh lmns to the full surface used for R, Z and iota."""
        k = range(self.ns)[s_idx]
        if self.ns == 2:
            return self.lmns[1]
        if k == 0:
            return 1.5*self.lmns[1] - .5*self.lmns[2]
        if k == self.ns-1:
            return 1.5*self.lmns[-1] - .5*self.lmns[-2]
        return .5*(self.lmns[k]+self.lmns[k+1])

    def getLambda(self, theta, zeta=0, s_idx=-1):
        """VMEC lambda on a full-mesh surface at scalar angles in radians."""
        return self._lambda_modes(s_idx) @ np.sin(self.xm*theta - self.xn*zeta)

    def invertTheta(self, thetaStar, zeta=0, N_interp=50, s_idx=-1):
        """Solve theta + lambda(theta, zeta) = thetaStar, preserving all turns.

        N_interp is retained for callers of the old tabulated inverse. Direct
        Fourier evaluation avoids both resampling error and a branch cut.
        """
        modes = self._lambda_modes(s_idx)
        if not np.all(np.isfinite(modes)) or not np.isfinite([thetaStar, zeta]).all():
            raise ValueError("VMEC angle inversion requires finite angles and lambda coefficients")
        # |lambda| <= sum |lmns| brackets the offset, for any input winding.
        bound = np.sum(np.abs(modes)) + 1.
        def residual(delta):
            return delta + modes @ np.sin(self.xm*(thetaStar+delta) - self.xn*zeta)
        root = root_scalar(residual, bracket=(-bound, bound), method='brentq', xtol=1e-14)
        if not root.converged:
            raise RuntimeError("VMEC straight-field-line angle inversion failed")
        return thetaStar + root.root

    def getFieldline(self, zax, alpha=0, s_idx=-1):
        '''
        Follow 3D fieldline alpha along input zeta array zax
        on surface s_idx.

        Uses lambda to compute a 1D theta array
        that corresponds to zeta.

        Returns 1D arrays for X, Y, Z.
        '''

        # for each zeta, find theta*
        tax = []
        iota = self.iotaf[s_idx]
        for zeta in zax:
            thetaStar = alpha + iota*zeta
            theta = self.invertTheta(thetaStar, zeta=zeta, s_idx=s_idx)
            tax.append(theta)

        # get R,Z from (zeta,theta*)
        cos = []
        sin = []
        N = len(zax)
        for j in np.arange(N):
            x = self.xm*tax[j] - self.xn*zax[j]
            cos.append(np.cos(x))
            sin.append(np.sin(x))
        R = np.sum(self.rmnc[s_idx] * cos, axis=-1)
        Z = np.sum(self.zmns[s_idx] * sin, axis=-1)

        # get XYZ
        X = R*np.cos(zax)
        Y = R*np.sin(zax)
        return X, Y, Z

    def getSurfaceMesh(self, Nzeta=10, Ntheta=12, s_idx=-1, full_torus=False,
                       zeta_zero_mid=False, theta_zero_mid=False):
        '''
        Computes XYZ surface shape
        from Ntheta points
        and Nzeta points, per period
        on surface s_idx.

        If zeta_zero_mid is True, zeta axis straddles zeta=0
        else zeta goes from (0,2pi/Nfp).

        If theta_zero_mid is True, theta (-pi,pi)
        Else (0,2pi).

        Returns a 2D array for X Y and Z
        Saves a corresponding 2D array of Lambda as self.L2
        '''

        # establish input coordinates
        if theta_zero_mid:
            tax = np.linspace(-np.pi, np.pi, Ntheta)
        else:
            tax = np.linspace(0, np.pi*2, Ntheta)
        z0 = np.pi/self.nfp
        if zeta_zero_mid:
            zax = np.linspace(-z0, z0, Nzeta)
        else:
            zax = np.linspace(0, 2*z0, Nzeta)

        # compute m and n modes
        cos = []
        sin = []
        for zeta in zax:
            for theta in tax:
                x = self.xm*theta - self.xn*zeta
                cos.append(np.cos(x))
                sin.append(np.sin(x))

        # sum of Fourier amplitudes
        R = np.sum(self.rmnc[s_idx] * cos, axis=-1)
        Z = np.sum(self.zmns[s_idx] * sin, axis=-1)
        L = np.sum(self._lambda_modes(s_idx) * sin, axis=-1)

        # go to R-Phi-Z
        phi = []
        for zeta in zax:
            phi.append(zeta*np.ones_like(tax))
        R2 = np.reshape(R, (Nzeta, Ntheta))
        Z2 = np.reshape(Z, (Nzeta, Ntheta))
        L2 = np.reshape(L, (Nzeta, Ntheta))
        if full_torus:
            # apply NFP symmetry
            phi_n = []
            R_n = []
            Z_n = []
            L_n = []
            zn = np.linspace(0, np.pi*2, self.nfp, endpoint=False)
            for z in zn:
                phi_n.append(np.array(phi)+z)
                R_n.append(R2)
                Z_n.append(Z2)
                L_n.append(L2)

            phi = np.concatenate(phi_n, axis=0)
            R2 = np.concatenate(R_n, axis=0)
            Z2 = np.concatenate(Z_n, axis=0)
            L2 = np.concatenate(L_n, axis=0)

        # convert to xyz
        X2 = R2*np.cos(phi)
        Y2 = R2*np.sin(phi)
        self.Lambda = L2
        return X2, Y2, Z2

    def get_surface(self, surface, N_zeta=20, N_theta=8, save_cloud=False):
        '''
        Compute area on a single flux surface
        using finite difference area elements
        with resolution (N_zeta, N_theta).
        '''

        # get points
        nfp = self.nfp
        r_arr = []
        for p in np.linspace(0, np.pi*2/nfp, N_zeta):
            r, z = self.get_xsection(N_theta, phi=p, s=surface)

            x = r*np.cos(p)
            y = r*np.sin(p)

            r_arr.append(np.transpose([x, y, z]))

        r_arr = np.transpose(r_arr)
        if save_cloud:
            self.r_cloud.append(r_arr)

        # get displacements
        def uv_space(X_arr, Y_arr, Z_arr):
            # modifying the code such that toroidal (and poloidal) directions need not be closed
            # this enables area computation on a field period for stellarators
            # if this is correct, the previous algorithm had an (n-1) edge error
            # yes, I believe that is the case. The previous implementation double counted the edge [0, 1]

            dXdu = X_arr[1:, :-1] - X_arr[:-1, :-1]
            dYdu = Y_arr[1:, :-1] - Y_arr[:-1, :-1]
            dZdu = Z_arr[1:, :-1] - Z_arr[:-1, :-1]

            dXdv = X_arr[:-1, 1:] - X_arr[:-1, :-1]
            dYdv = Y_arr[:-1, 1:] - Y_arr[:-1, :-1]
            dZdv = Z_arr[:-1, 1:] - Z_arr[:-1, :-1]

            return dXdu, dYdu, dZdu, dXdv, dYdv, dZdv

        X_arr, Y_arr, Z_arr = r_arr
        dXdu, dYdu, dZdu, dXdv, dYdv, dZdv = uv_space(X_arr, Y_arr, Z_arr)

        # get area
        dRdu = np.array([dXdu, dYdu, dZdu])
        dRdv = np.array([dXdv, dYdv, dZdv])

        # compute cross product and take norm
        dArea = np.linalg.norm(np.cross(dRdu, dRdv, axis=0), axis=0)
        if save_cloud:
            self.A_cloud.append(dArea)

        return np.sum(dArea) * nfp

    def overwrite_simple_torus(self, R=6, a=2):
        '''
        Replace in-memory surface geometry with concentric circles, retaining flux and iota.

        This is used for testing.
        '''

        sax = np.linspace(0, 1, self.ns)
        rax = a * np.sqrt(sax)

        # overwrite with simple torus
        self.N_modes = 2
        self.xn = np.array([0, 0])
        self.xm = np.array([0, 1])

        self.rmnc = np.array([[R, r] for r in rax])
        self.zmns = np.array([[0, r] for r in rax])

        self.Rmajor = R
        self.aminor = a
        self.lmns = np.zeros_like(self.rmnc)
        self.volume = 2*np.pi**2*R*a**2
        self.dVds_half = np.full(self.ns-1, self.volume)
        self.dVdrho = self.volume_derivative(self.rho)
        self.Ba_vmec = abs(self.phi[-1])/(np.pi*a**2)
        self.compute_area_grad_rho()

    def plot_surface_mesh(self, Nzeta=100, Ntheta=100, s_idx=-1, full_torus=True, color="b"):
        ''' Function to plot a surface mesh '''

        _, ax = plt.subplots(subplot_kw={"projection": "3d"})

        X, Y, Z = self.getSurfaceMesh(Nzeta=Nzeta,
                                      Ntheta=Ntheta,
                                      s_idx=s_idx,
                                      full_torus=full_torus,
                                      zeta_zero_mid=False,
                                      theta_zero_mid=False)

        _ = ax.plot_surface(X, Y, Z, color=color)
        ax.set_aspect('equal')

        plt.show()


class VmecRunner():

    def __init__(self, input_file, engine):

        self.data = f90nml.read(input_file)
        self.input_file = input_file

        self.engine = engine

    def run(self, f_input, ncpu=2):

        import vmec as vmec_py
        from mpi4py import MPI

        f_input = os.fspath(f_input)
        name = Path(f_input).name
        if not name.startswith("input.") or not name[6:]:
            raise ValueError("VMEC input filename must be input.<case>")
        tag = name[6:]
        vmec_wout = f"wout_{tag}.nc"
        path = Path(self.engine.path).resolve()
        comm = MPI.COMM_WORLD
        # File operations run only on the leader. Share failures before
        # entering the collective solver, so the other ranks cannot hang.
        error = None
        if comm.rank == 0:
            try:
                path.mkdir(parents=True, exist_ok=True)
                if (path / vmec_wout).exists() or Path(vmec_wout).exists():
                    raise FileExistsError(f"{vmec_wout} already exists. Use a fresh case name or directory.")
                self.data.write(f_input, force=True)
            except Exception as exc:
                error = str(exc)
        error = comm.bcast(error, root=0)
        if error is not None:
            raise RuntimeError(error)
        self.input_file = f_input

        verbose = True
        fcomm = comm.py2f()
        reset_file = ''
        ictrl = np.zeros(5, dtype=np.int32)
        ictrl[0] = 1 + 2 + 4 + 8 + 16
        # see VMEC2000/Sources/TimeStep/runvmec.f
        vmec_py.runvmec(ictrl, f_input, verbose, fcomm, reset_file)
        if comm.rank == 0:
            try:
                target = path / vmec_wout
                if not target.is_file():
                    move(vmec_wout, target)
                info(f"VMEC output: {target}")
            except Exception as exc:
                error = str(exc)
        error = comm.bcast(error, root=0)
        if error is not None:
            raise RuntimeError(error)


def main():

    # Set-up command line arguments
    description = "Plot VMEC surface mesh"
    parser = argparse.ArgumentParser(description=description)
    parser.add_argument("vmec_file", help="Name of VMEC file")
    parser.add_argument("-z", "--nzeta", help="Number of toroidal points (zeta)", type=int, default=100)
    parser.add_argument("-t", "--ntheta", help="Number of poloidal points (theta)", type=int, default=100)
    parser.add_argument("-s", "--surface", help="Specify surface index from [0, N-1], -1 sets last surface", type=int, default=-1)
    parser.add_argument("--notorus", help="Do not plot as full torus", action="store_false")

    # Parse command line arguments
    args = parser.parse_args()

    if not os.path.exists(args.vmec_file):
        raise FileNotFoundError(f"VMEC file does not exist: {args.vmec_file}")

    if not args.vmec_file.lower().endswith(".nc"):
        raise ValueError("VMEC file should be in NetCDF format with .nc extension")

    if args.nzeta < 10:
        raise ValueError("Minimum 10 points in toroidal direction required")

    if args.ntheta < 10:
        raise ValueError("Minimum 10 points in poloidal direction required")

    # Read the VMEC file
    vmec = VmecReader(fin=args.vmec_file)

    if args.surface < -1 or args.surface > len(vmec.rmnc) - 1:
        raise ValueError(f"Specified surface number, {args.surface}, does not exist within range [0, {len(vmec.rmnc)}] ")

    # Plot the surface mesh
    vmec.plot_surface_mesh(Nzeta=args.nzeta,
                           Ntheta=args.ntheta,
                           s_idx=args.surface,
                           full_torus=args.notorus)


if __name__ == '__main__':
    main()
