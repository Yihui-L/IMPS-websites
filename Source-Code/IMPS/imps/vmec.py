"""Single-rank fixed-boundary VMEC2000 adapter. Native indata -> wout.
Feedback pressure is isotropic thermal pressure in Pa on normalized toroidal
flux s, not sqrt(s). The caller determines the whole-domain pressure closure.
"""
import os
import re
import signal
import subprocess
from pathlib import Path

import f90nml
import numpy as np
from netCDF4 import Dataset


def _input(cfg, *, free_boundary=False):
    text = Path(cfg["template"]).read_text()
    nml = f90nml.reads(text)["indata"]
    if not hasattr(nml, "get"):
        raise ValueError("exactly one INDATA group is required")
    # Native code treats no MGRID_FILE / 'NONE' as a fixed boundary.
    if free_boundary and nml.get("lfreeb") is not True:
        raise ValueError("free boundary backend requires explicit LFREEB=T")
    if not free_boundary and nml.get("lfreeb", str(nml.get("mgrid_file", "NONE")).upper() != "NONE"):
        raise ValueError("IMPS v1 requires a fixed boundary (LFREEB=F)")
    if nml.get("lasym", False):
        raise ValueError("IMPS v1 T3D geometry requires stellarator symmetry (LASYM=F)")
    if nml.get("lrfp", False) or nml.get("lrecon", False):
        raise ValueError("RFP/reconstruction are outside fixed toroidal-flux equilibrium scope")
    for key, default in (("gamma", 0), ("bloat", 1), ("spres_ped", 1)):
        if float(nml.get(key, default)) != default:
            raise ValueError(f"pressure adapter requires {key}={default}")
    return text, nml


def _profile_override(text, s, p):
    s, p = np.asarray(s, float), np.asarray(p, float)
    if (s.ndim != 1 or s.shape != p.shape or not 4 <= len(s) <= 100 or
            not np.all(np.isfinite(s)) or not np.all(np.isfinite(p)) or np.any(p < 0)
            or s[0] != 0 or s[-1] != 1 or not np.all(np.diff(s) > 0)):
        raise ValueError("expected 4..100 increasing s from 0 to 1 and finite nonnegative pressures in Pa")
    # Add last assignments inside INDATA: preserve all boundary/current Fourier
    # entries, including their original (possibly negative) Fortran indices.
    start = re.search(r"(?im)^\s*&indata\b", text)
    end = re.search(r"(?m)^[ \t]*/[ \t]*(?:!.*)?$", text[start.end():]) if start else None
    if not end:
        raise ValueError("expected &INDATA with terminating slash on its own line")
    pos = start.end() + end.start()
    lines = [" ! IMPS pressure overrides: linearly interpolated in toroidal flux s.",
             " PMASS_TYPE='line_segment'", " PRES_SCALE=1.0"]
    for name, arr in (("AM_AUX_S", s), ("AM_AUX_F", p)):
        for i in range(0, len(s), 4):
            seg = arr[i:i+4]
            lines.append(f" {name}({i+1}:{i+len(seg)})=" + ", ".join(f"{v:.17e}" for v in seg))
    # VMEC's line_segment uses minloc of AM_AUX_S(2:); force first negative sentinel.
    lines.append(f" AM_AUX_S({len(s)+1}:101)={101-len(s)}*-1.0")
    return text[:pos] + "\n".join(lines) + "\n" + text[pos:]


def _array(ds, key):
    arr = np.ma.asarray(ds[key][...])
    if np.any(np.ma.getmaskarray(arr)) or not np.isfinite(np.asarray(arr)).all():
        raise ValueError(f"invalid VMEC variable {key}")
    return np.asarray(arr, dtype=float)


def read_geometry(wout, *, free_boundary=False):
    """Full-grid s, iota, p[Pa], volume[m³]; cumulative V integrates half-grid vp."""
    with Dataset(str(wout)) as ds:
        if int(_array(ds, "ier_flag")) != 0 or int(_array(ds, "lfreeb__logical__")) != int(free_boundary):
            raise ValueError("VMEC wout did not converge or has wrong boundary mode")
        forces = np.array([float(_array(ds, k)) for k in ("fsqr", "fsqz", "fsql")])
        ftol = float(_array(ds, "ftolv"))
        if ftol <= 0 or (forces < 0).any() or forces.max() > ftol*(1 + 1e-7):
            raise ValueError(f"VMEC force residuals {forces} do not satisfy FTOL={ftol}")
        phi = _array(ds, "phi")
        if phi[-1] == 0 or len(phi)<4:
            raise ValueError("invalid toroidal flux grid")
        s = phi / phi[-1]
        if not np.allclose(s, np.linspace(0, 1, len(s)), rtol=0, atol=1e-9):
            raise ValueError("adapter expects uniform normalized toroidal flux s")
        vp = _array(ds, "vp")[1:]  # half grid; slot 0 dummy
        volume = np.r_[0., np.cumsum(vp * (2*np.pi)**2 * np.diff(s))]
        if np.any(np.diff(volume)<=0):
            raise ValueError("nonpositive VMEC shell volume")
        return dict(s=s, p_pa=_array(ds, "presf"), iota=_array(ds, "iotaf"),
                    volume=volume, rmnc=_array(ds,"rmnc"), zmns=_array(ds,"zmns"))


def _solve(cfg, workdir, profile, *, prepare=_input, reader=read_geometry):
    workdir = Path(workdir).resolve()
    workdir.mkdir(parents=True, exist_ok=True)
    if any(workdir.iterdir()):
        raise FileExistsError(f"refusing to reuse nonempty VMEC directory {workdir}")
    text, nml = prepare(cfg)
    if profile is not None:
        text = _profile_override(text, *profile)
    (workdir/"input.imps").write_text(text)
    threads = int(cfg.get("threads", 1))
    timeout = float(cfg.get("timeout_s", 300))
    if threads < 1 or not np.isfinite(timeout) or timeout <= 0:
        raise ValueError("invalid VMEC resources")
    env = dict(os.environ, OMP_NUM_THREADS=str(threads), OPENBLAS_NUM_THREADS="1")
    env.setdefault("HWLOC_COMPONENTS", "linux,stop")
    with (workdir/"vmec.log").open("wb") as log:
        proc = subprocess.Popen([str(Path(cfg["executable"]).resolve()), "input.imps"], cwd=workdir,
                                env=env, stdout=log, stderr=subprocess.STDOUT,
                                stdin=subprocess.DEVNULL, start_new_session=True)
        try:
            rc = proc.wait(timeout=timeout)
        except BaseException:
            try:
                os.killpg(proc.pid, signal.SIGKILL)
            except ProcessLookupError:
                pass
            proc.wait()
            raise
    wout = workdir/"wout_imps.nc"
    if rc != 0 or not wout.is_file():
        raise RuntimeError(f"VMEC failed ({rc}), see {log.name}")
    geom = reader(wout)
    grids = [int(v) for v in np.atleast_1d(nml.get("ns_array", [])) if v and int(v)>0]
    if grids and len(geom["s"]) != grids[-1]:
        raise ValueError("VMEC did not reach requested final radial grid")
    if profile is not None:
        # presf is reconstructed from half mesh and is not the original p(s).
        s = geom["s"]; expected = np.interp(.5*(s[1:]+s[:-1]), *profile)
        with Dataset(str(wout)) as ds:
            actual = _array(ds, "pres")[1:]
        np.testing.assert_allclose(actual, expected, rtol=1e-7, atol=1e-6,
                                   err_msg="VMEC did not apply the requested half-grid pressures (Pa)")
    return wout


def initial_equilibrium(cfg, workdir):
    return _solve(cfg, workdir, None)


def run_equilibrium(cfg, s, p_pa, workdir):
    return _solve(cfg, workdir, (s, p_pa))
