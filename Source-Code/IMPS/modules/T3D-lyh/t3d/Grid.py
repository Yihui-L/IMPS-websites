import re
from numbers import Real

import numpy as np
from t3d.Logbook import info, warn


class Grid():

    def __init__(self, inputs):

        # read grid parameters from input file
        grid_parameters = inputs.get('grid', {})
        self.N_radial = grid_parameters.get('N_radial', 10)
        self.rho_edge = grid_parameters.get('rho_edge', 0.8)
        if not isinstance(self.N_radial, int) or self.N_radial < 3:
            raise ValueError("N_radial must be an integer of at least 3")
        if (isinstance(self.rho_edge, bool) or not isinstance(self.rho_edge, Real)
                or not 0 < self.rho_edge <= 1):
            raise ValueError("rho_edge must be finite and in (0, 1]")
        # BD: We should not allow users to set rho_inner until we have non-constant drho coded
        # self.rho_inner = grid_parameters.get('rho_inner', self.rho_edge / (2*self.N_radial - 1))
        if 'rho_inner' in grid_parameters:
            warn('The rho_inner input is currently not available, using default of rho_edge / (2*N - 1)')
        self.rho_inner = self.rho_edge / (2*self.N_radial - 1)
        self.flux_label = grid_parameters.get('flux_label', 'torflux')
        if self.flux_label not in ("rminor", "torflux"):
            raise ValueError(f"Unsupported radial coordinate {self.flux_label!r}")

        self.jacobian_backend = grid_parameters.get('jacobian_backend', 'auto')
        self.warp_device = grid_parameters.get('warp_device', 'cuda:0')
        if self.jacobian_backend not in ("auto", "reference", "numpy", "warp"):
            raise ValueError("grid.jacobian_backend must be auto, reference, numpy or warp")
        if not isinstance(self.warp_device, str) or not re.fullmatch(r"cuda(?::[0-9]+)?", self.warp_device):
            raise ValueError("grid.warp_device must be cuda or cuda:N")

        # compute additional parameters
        self.rho = np.linspace(self.rho_inner, self.rho_edge, self.N_radial)  # radial axis, N points
        self.midpoints = (self.rho[1:] + self.rho[:-1])/2  # midpoints, (N-1) points

        # TODO: consider case where this is non-constant
        self.drho = (self.rho_edge - self.rho_inner) / (self.N_radial - 1)
        if (self.rho_inner <= 0 or not np.all(self.rho[:-1] < self.midpoints)
                or not np.all(self.midpoints < self.rho[1:])):
            raise ValueError("rho_edge is too small for distinct radial nodes and flux surfaces")

        info("\n  Grid Information")
        np.set_printoptions(precision=3)
        if self.flux_label == 'rminor':
            info("    Radial coordinate is rho = r/a (normalized minor radius)")
        elif self.flux_label == 'torflux':
            info("    Radial coordinate is rho = sqrt(toroidal_flux/toroidal_flux_LCFS)")
        info(f"    N_radial: {self.N_radial}")
        info(f"    rho grid:             {self.rho}")
        info(f"    flux (midpoint) grid:   {self.midpoints}")
