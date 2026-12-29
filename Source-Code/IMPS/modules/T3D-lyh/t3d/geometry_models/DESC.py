"""DESC equilibrium input. Keep DESC and JAX optional for every other geometry."""
from copy import copy
from numbers import Integral
from pathlib import Path
from tempfile import mkdtemp

import numpy as np

from t3d.Logbook import info, warn
from t3d.geometry_models.VMEC import check_wout_status


def _select_equilibrium(saved, index):
    from desc.equilibrium import Equilibrium, EquilibriaFamily

    if isinstance(saved, Equilibrium):
        family = (saved,)
    elif isinstance(saved, (EquilibriaFamily, list, tuple)):
        family = saved
    else:
        raise ValueError("Expected a DESC Equilibrium or EquilibriaFamily in the HDF5 file")
    count = len(family)
    if count == 0 or not -count <= index < count:
        raise ValueError(f"geometry.desc_index={index} out of range for {count} DESC equilibria")
    actual = index % count
    eq = family[actual]
    if not isinstance(eq, Equilibrium):
        raise ValueError(f"Entry {actual} is not a DESC Equilibrium")
    return eq, actual, count


def _radial(name, values, rho, *, allow_axis_zero=False):
    values = np.asarray(values, dtype=float)
    if values.shape != rho.shape or not np.isfinite(values).all():
        raise ValueError(f"Invalid DESC {name}: expected one finite value per radial surface")
    valid = values > 0
    if allow_axis_zero:
        valid |= (rho == 0) & (values == 0)
    if not valid.all():
        raise ValueError(f"Nonpositive DESC {name} away from the magnetic axis")
    return values


class DescHandler:
    def __init__(self, desc_file, nr=100, use_vmec_format=None, device="auto", *,
                 index=-1, rho=None):
        path = Path(desc_file)
        if not isinstance(index, Integral) or isinstance(index, bool):
            raise ValueError("geometry.desc_index must be an integer, e.g. -1 for the last equilibrium")
        if device not in {"auto", "cpu", "gpu"}:
            raise ValueError("desc_device must be auto, cpu or gpu")
        if not path.is_file():
            raise FileNotFoundError(f"DESC equilibrium not found: {path}")
        wout = path.suffix.lower() == ".nc"
        if wout:
            if index not in (0, -1):
                raise ValueError("A VMEC wout contains one equilibrium, desc_index must be 0 or -1")
            from netCDF4 import Dataset
            with Dataset(str(path), "r") as nc:
                check_wout_status(nc)
        else:
            # Never infer pickle from an unrecognized extension. A DESC HDF5
            # file may have a custom name without a suffix.
            import h5py
            if not h5py.is_hdf5(str(path)):
                raise ValueError(f"Expected a native DESC HDF5 equilibrium or a VMEC .nc file: {path}")

        try:
            from desc import set_device
        except ModuleNotFoundError as exc:
            if exc.name != 'desc':
                raise
            raise ModuleNotFoundError("DESC input requires desc-opt. Install the T3D desc extra "
                                      "or use geo_option='vmec' with a VMEC wout.") from exc
        if device == "auto":
            import jax
            try:
                device = "gpu" if jax.devices("gpu") else "cpu"
            except RuntimeError:
                device = "cpu"
        set_device(device)
        import desc.io
        from desc.grid import LinearGrid

        self.use_vmec_format = wout if use_vmec_format is None else use_vmec_format
        self.out_vmec = str(path) if wout else None
        if wout:
            from desc.vmec import VMECIO
            warn("DESC will fit this VMEC wout without a new equilibrium solve. "
                 "For direct WOUT geometry use geo_option='vmec'.")
            # Preserve VMEC's angular resolution instead of a fixed 10/10/10 truncation.
            saved = VMECIO.load(str(path))
        else:
            saved = desc.io.load(str(path), file_format="hdf5")
        eq, self.index, self.count = _select_equilibrium(saved, int(index))
        self.source = 'vmec_fit' if wout else 'desc_hdf5'
        info(f"  DESC device: {device}, {self.source}, equilibrium index {self.index} "
             f"({self.count} available), NFP={eq.NFP}")

        # The engine passes its exact transport nodes and flux faces, avoiding
        # a second radial discretization. nr is for standalone callers only.
        self.rho = np.linspace(0, 1, nr) if rho is None else np.asarray(rho, dtype=float)
        if (self.rho.ndim != 1 or self.rho.size < 2 or not np.all(np.isfinite(self.rho))
                or self.rho[0] < 0 or self.rho[-1] > 1 or np.any(np.diff(self.rho) <= 0)):
            raise ValueError("DESC rho must be strictly increasing within [0,1]")
        self.desc_grid = LinearGrid(rho=self.rho)
        self.get_geometry(eq)
        self.desc_eq = eq

    def get_geometry(self, eq):
        from desc.grid import LinearGrid

        # override_grid=True lets DESC do surface integrals on its own
        # angular collocation grid and return one value per requested rho.
        grid = self.desc_grid
        data = eq.compute(["S(r)", "V_r(r)"], grid=grid, override_grid=True)
        self.area = _radial("S(r)", data["S(r)"], self.rho, allow_axis_zero=True)
        self.dVdrho = _radial("V_r(r)", data["V_r(r)"], self.rho, allow_axis_zero=True)
        self.grad_rho = np.divide(self.area, self.dVdrho, out=np.zeros_like(self.area),
                                  where=self.dVdrho != 0)
        self.B0 = float(eq.compute('<|B|>', grid=LinearGrid(rho=0.0))['<|B|>'][0])
        self.iota23 = float(eq.compute('iota', grid=LinearGrid(rho=0.66667))['iota'][0])
        # VMECIO.save writes volavgB as the volume RMS, not the mean |B|.
        scalars = eq.compute(["a", "R0", "V", "<|B|>_rms"])
        self.aminor = float(scalars['a'])
        self.Rmajor = float(scalars['R0'])
        self.volume = float(scalars['V'])
        self.volavgB = float(scalars['<|B|>_rms'])
        self.phi = float(eq.Psi)  # signed total flux in Wb, not psi = Psi/(2*pi)
        self.nfp = int(eq.NFP)
        if (not np.isfinite(self.iota23) or self.nfp < 1 or
                not all(np.isfinite(x) and x > 0 for x in
                        (abs(self.phi), self.aminor, self.Rmajor, self.volume, self.B0, self.volavgB))):
            raise ValueError("Invalid DESC equilibrium: check flux, geometry, field, NFP and iota")
        self.B_ref = abs(self.phi)/(np.pi*self.aminor**2)

    @staticmethod
    def pressure_ratio(old, new):
        old, new = np.asarray(old), np.asarray(new)
        if (old.shape != new.shape or not np.all(np.isfinite(old)) or not np.all(np.isfinite(new))
                or np.any(old < 0) or np.any(new < 0)):
            raise ValueError("DESC requires finite nonnegative pressure on matching grids")
        floor = max(float(np.max(old)), float(np.max(new)), 1.)*1e-12
        old, new = np.maximum(old, floor), np.maximum(new, floor)
        return float(max(np.max(old/new), np.max(new/old)))

    def update_desc_eq(self, geometry, species, time):
        axis = geometry.grid.rho
        p_trin = np.asarray(species.get_pressure_SI())
        if hasattr(self, "transport_pressure_target"):
            p_desc = self.transport_pressure_target
        else:
            p_desc = self.get_pressure_SI(axis)
        delta = self.pressure_ratio(p_desc, p_trin)
        if delta <= geometry.desc_pressure_threshold:
            return None
        root = Path(geometry.geo_outputs).resolve()
        root.mkdir(parents=True, exist_ok=True)
        directory = Path(mkdtemp(prefix=f"desc-t{time.step_idx:03d}-p{time.iter_idx}-", dir=root))
        logfile = directory / "desc.log"

        # Hold the given outer pressure constant between the last transport node
        # and LCFS rather than invent a zero edge pressure.
        if axis[-1] < 1:
            axis = np.r_[axis, 1.]
            p_trin = np.r_[p_trin, p_trin[-1]]
        from contextlib import redirect_stdout
        from desc.profiles import PowerSeriesProfile
        pressure = PowerSeriesProfile.from_values(axis, p_trin, sym=True, order=min(6, 2*(axis.size-1)))
        if np.any(np.asarray(pressure(np.linspace(0, 1, 100))) < 0):
            raise ValueError("Fitted pressure is negative between transport grid points")
        eq = self.desc_eq.copy()
        with logfile.open("w", buffering=1) as f, redirect_stdout(f):
            if delta < geometry.desc_pressure_perturb:
                try:
                    # Use the same pressure coefficient ordering for perturbation.
                    warm_pressure = pressure.copy()
                    warm_pressure.change_resolution(eq.pressure.basis.L)
                    if warm_pressure.params.shape == eq.pressure.params.shape:
                        eq = eq.perturb(deltas={"p_l": warm_pressure.params-eq.pressure.params}, verbose=3)
                except (ValueError, RuntimeError, AttributeError, np.linalg.LinAlgError):
                    warn("DESC pressure perturbation failed; attempting full solve")
                    eq = self.desc_eq.copy()
            eq.pressure = pressure
            eq, result = eq.solve(verbose=3)
            if not result.success:
                raise RuntimeError(f"DESC equilibrium did not converge; see {logfile}")

            candidate = copy(self)
            candidate.get_geometry(eq)
            candidate.desc_eq = eq
            candidate.transport_pressure_target = np.asarray(species.get_pressure_SI()).copy()
            if self.use_vmec_format:
                from desc.vmec import VMECIO
                output = directory / "wout_desc.nc"
                VMECIO.save(eq, str(output), surfs=512)
                candidate.out_vmec = str(output)
            else:
                output = directory / "desc.h5"
                eq.save(str(output))
                candidate.out_vmec = None
            candidate.index, candidate.count = 0, 1
            candidate.source = "desc_update"
            candidate.output_file = str(output)
        return candidate

    def get_pressure_SI(self,axis):
        from desc.grid import LinearGrid
        grid = LinearGrid(rho=axis)
        p_SI = self.desc_eq.compute("p", grid=grid)['p']

        p_SI = np.asarray(p_SI, dtype=float)
        if p_SI.shape != np.atleast_1d(axis).shape or not np.isfinite(p_SI).all():
            raise ValueError("Invalid DESC pressure profile on the requested grid")
        return p_SI


DescReader = DescHandler  # backwards compatibility
