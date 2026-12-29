"""Fixed-VMEC T3D-lyh adapter. Standalone executable, SI exchange state.

Validated scope: prescribed densities, stationary forcing, deterministic ReLU
heat transport, built-in heating/collisions. No transient continuation across
equilibria: each invocation starts a fresh T3D integrator.
"""
import json
import os
from pathlib import Path
import runpy
import subprocess
import sys
import tomllib

import numpy as np

DEFAULT_TREE = Path(__file__).resolve().parents[1] / "modules" / "T3D-lyh"
DEFAULT_PYTHON = sys.executable
J_PER_KEV = 1.602176634e-16


def _environment(code, workdir, dependency_path=None):
    # The subprocess runs in a new directory. Resolve relative search paths
    # here, not after chdir; never let an installed copy precede the source.
    paths = [str(code)]
    if dependency_path:
        paths.append(str(Path(dependency_path).resolve(strict=True)))
    paths.extend(str(Path(p).resolve()) for p in os.environ.get("PYTHONPATH", "").split(os.pathsep) if p)
    return dict(os.environ, PYTHONPATH=os.pathsep.join(paths), PYTHONDONTWRITEBYTECODE="1",
                OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1", MPLCONFIGDIR=str(workdir/"mpl"))


def _load_template(template, code):
    """Normalize native T3D-lyh modular inputs *before* checking IMPS scope."""
    data = tomllib.loads(template.read_text())
    resolver = code / "t3d" / "input_modules.py"
    if not resolver.is_file():
        if {"framework", "flux"} & data.keys() or isinstance(data.get("source"), dict):
            raise ValueError("Modular TOML requires a T3D-lyh source tree with input_modules.py")
        return data  # Older solver with only flat TOML support.
    # This pure-stdlib parser maps both formats without initializing a solver
    # or importing a potentially different version of T3D from site-packages.
    resolved = runpy.run_path(str(resolver))["resolve_input"](data)
    if resolved.flux_file is not None or resolved.source_file is not None:
        raise ValueError("File channels require standalone T3D, not the IMPS steady adapter")
    return resolved.parameters


def _toml(v):
    """Templates are native TOML: inline tables avoid a second TOML dependency."""
    if isinstance(v, str):
        return json.dumps(v, ensure_ascii=False).replace(chr(127), r"\u007f")
    if type(v) is bool:
        return str(v).lower()
    if type(v) in (int, float):
        if not np.isfinite(v):
            raise ValueError("Nonfinite TOML values not allowed")
        return repr(v)
    if isinstance(v, list):
        return "[" + ", ".join(_toml(item) for item in v) + "]"
    if isinstance(v, dict):
        return "{" + ", ".join(f"{_toml(k)}={_toml(item)}" for k, item in v.items()) + "}"
    raise ValueError(f"Unsupported template value {type(v)}")


def _render(data):
    text = "\n".join(f"{_toml(k)} = {_toml(v)}" for k, v in data.items()) + "\n"
    if tomllib.loads(text) != data:
        raise ValueError("Native T3D input serialization mismatch")
    return text


def _num(cfg, name, default, *, positive=False):
    val = float(cfg.get(name, default))
    if not np.isfinite(val) or val < 0 or (positive and val == 0):
        raise ValueError(f"Invalid transport.{name}: {val}")
    return val


def _validate(data):
    if data.get("inverse", {}).get("enabled", False):
        raise ValueError("Inverse source reconstruction cannot replace a forward transport pass")
    if data.get("grid", {}).get("flux_label", "torflux") != "torflux":
        raise ValueError("IMPS requires sqrt(normalized toroidal flux) as radius")
    models = data.get("model", [])
    if isinstance(models, dict):
        models = [models]
    if (len(models) != 1 or models[0].get("model","").lower() != "relu"
            or models[0].get("noise", 0) != 0 or data.get("source") or data.get("import")):
        raise ValueError("Validated IMPS adapter: deterministic ReLU and internal sources only")
    if data.get("rescale") or data.get("geometry",{}).get("import"):
        raise ValueError("Use native unscaled VMEC geometry in this adapter")
    if data.get("geometry",{}).get("geo_option","vmec") != "vmec":
        raise ValueError("Expected native VMEC geometry")
    phys = data.get("physics", data.get("debug", {}))
    dyn = data.get("time_dependence", {})
    if (any(dyn.get(k) for k in ("update_edge", "update_source"))
            or phys.get("scale_density_to") is not None or phys.get("alpha_heating",True)
            or phys.get("turbulent_exchange") or phys.get("update_equilibrium")):
        raise ValueError("Use alpha_heating=false, no profile/source controllers and no fast-ion pressure")
    if any(data.get("geometry", {}).get(k) for k in ("evolve_equilibrium","update_equilibrium")):
        raise ValueError("Only IMPS may advance the equilibrium")
    sp = data["species"]
    if not isinstance(sp,list) or not sp or any(s["density"].get("evolve",True) for s in sp):
        raise ValueError("Current IMPS T3D adapter requires explicitly prescribed densities")
    if not any(s["temperature"].get("evolve",True) for s in sp):
        raise ValueError("No evolved thermal species")


def _prepare(data, geom, warm):
    _validate(data)
    data.setdefault("geometry",{}).update(geo_file=str(geom),geo_option="vmec",evolve_equilibrium=False)
    data.setdefault("log",{}).update(output_netcdf=True,output_adios2=False,f_save="transport")
    if warm is None:
        return
    # Fixed profiles and edge conditions still come from the template; only
    # the converged evolved temperatures are warm starts. T3D's 'manual'
    # radius is rho/rho_edge, NOT the exchanged toroidal-flux radius.
    names = list(warm["species"])
    if set(names) != {s["type"] for s in data["species"]} or len(names)!=len(set(names)):
        raise ValueError("Warm-start species mismatch")
    rho, temp = np.asarray(warm["rho"]), np.asarray(warm["T"])
    grid = data.get("grid", {}); edge = float(grid.get("rho_edge",.8)); nr = grid.get("N_radial",10)
    expected = np.linspace(edge/(2*nr-1),edge,nr)
    if rho.shape != expected.shape or not np.allclose(rho,expected,rtol=2e-14,atol=0):
        raise ValueError("Only same-flux-label/grid steady warm starts are supported")
    if temp.shape != (len(names),nr) or not np.all(np.isfinite(temp) & (temp>0)):
        raise ValueError("Invalid warm start temperature")
    fmt = lambda row: " ".join(format(float(x),".17g") for x in row)
    for sp in data["species"]:
        par = sp["temperature"]
        if par.get("evolve",True) and not par.get("equal_to"):
            row = temp[names.index(sp["type"])]
            if "edge" in par and not np.isclose(row[-1],par["edge"],rtol=1e-12,atol=0):
                raise ValueError("Warm start differs from prescribed edge temperature")
            par.pop("init_to",None)  # only an initial guess, not a persistent constraint
            par.update(shape="manual", profstr=fmt(expected/edge)+";"+fmt(row))


def _arr(x):
    y = np.ma.asarray(x,dtype=float).filled(np.nan)
    if not np.isfinite(y).all():
        raise ValueError("Nonfinite or missing quantity in accepted T3D state")
    return y


def _read(nc, geom, cfg):
    from netCDF4 import Dataset

    rtol = _num(cfg,"balance_rtol",1e-5)
    atol = _num(cfg,"balance_atol_W",.01)
    rate_limit = _num(cfg,"rate_atol_per_s",1e-3)
    details, ratios, rates, worst_shell, tests = {}, [], [], [], []
    with Dataset(nc) as ds:
        ti,gr,g,sp,norm = [ds.groups[k] for k in ("time","grid","geo","species","norms")]
        # Do not backtrack to a prettier earlier state. The final T3D row must
        # be accepted and all fluxes/sources must be synchronized to THAT row.
        if int(ti["t_iter_idx"][-1])!=0 or int(ti["t_diagnostics_valid"][-1])!=1:
            raise ValueError("Final T3D state lacks accepted, synchronized diagnostics")
        if str(gr["flux_label"][...])!="torflux" or any(str(x)!=str(geom) for x in ti["t_geometry_file"][:]):
            raise ValueError("T3D did not use the requested frozen VMEC equilibrium")
        rho = _arr(gr["rho"][:]); nrad = len(rho)
        dv = float(g["a_minor"][...])**3 * float(gr["drho"][...]) / _arr(ti["t_G_fac"][-1,:-1])
        if not np.all(np.diff(rho)>0) or not np.all(np.isfinite(dv)&(dv>0)):
            raise ValueError("Nonphysical T3D radial geometry")
        names = list(map(str,sp["species_types"][:]))
        tags = list(map(str,sp["species_tags"][:]))
        evolved = set(map(str,sp["T_evolve_species"][:]))
        if not evolved or len(sp["n_evolve_species"][:]):
            raise ValueError("Expected fixed densities and at least one evolved temperature")
        n = np.stack([_arr(sp["n_"+tag][-1])*1e20 for tag in tags])
        T = np.stack([_arr(sp["T_"+tag][-1]) for tag in tags])
        if np.any(n<=0) or np.any(T<=0) or n.shape != (len(names),nrad) or T.shape!=n.shape:
            raise ValueError("Nonphysical accepted n/T")
        for j,(name,tag) in enumerate(zip(names,tags)):
            if name not in evolved:
                continue  # fixed electron temperature may act as a heat reservoir
            q = 1e6*_arr(sp["Q_MW_"+tag][-1])  # W TOTAL through each surface
            src = 1e6*float(norm["P_ref_MWm3"][...])*_arr(sp["Sp_tot_"+tag][-1,:-1])*dv
            direct = 1e6*float(sp["Sp_tot_int_MW_"+tag][-1])
            if not np.isclose(src.sum(),direct,atol=1e-5,rtol=1e-10):
                raise ValueError("T3D active-shell volumes do not reproduce total heating")
            flow = np.diff(q,prepend=0.)
            net = src-flow
            energy = 1.5*n[j,:-1]*T[j,:-1]*J_PER_KEV*dv
            shell_scale = np.maximum(np.abs(src),np.abs(flow))
            peak = float(np.max(np.abs(net)))
            total_scale = max(float(np.sum(np.abs(src))), abs(float(q[-1])))
            ratio = abs(float(net.sum()))/max(total_scale,atol,1e-30)
            rate = float(np.max(np.abs(net)/energy))
            if not np.isfinite([peak,total_scale,ratio,rate]).all():
                raise ValueError("Invalid final power diagnostics")
            details[name] = dict(source_W=float(src.sum()), out_W=float(q[-1]),
                net_W=float(net.sum()),max_shell_imbalance_W=peak,max_relative_rate_s=rate)
            tests.append(bool(np.all(np.abs(net)<=atol+rtol*shell_scale)
                              and abs(net.sum())<=atol+rtol*total_scale and rate<=rate_limit))
            ratios.append(ratio); rates.append(rate); worst_shell.append(peak)
        metrics = dict(steady_ok=all(tests),normalized_species_balance=max(ratios),
            profile_rate_s=max(rates),max_shell_imbalance_W=max(worst_shell),species_power=details,
            accepted_steps=int(ti["t_step_idx"][-1]),
            transport_time_s=float(ti["t"][-1])*float(norm["t_ref"][...]))
    return dict(rho=rho,n=n,T=T,species=names,metrics=metrics,artifact=str(nc))


def run_transport(cfg, geom_path, warm, workdir):
    """Run one fixed-geometry transport pass; never carry BDF state across passes."""
    w = Path(workdir).resolve()
    w.mkdir(parents=True,exist_ok=True)
    if any(w.iterdir()):
        raise FileExistsError(f"Refusing nonempty transport job directory: {w}")
    geom = Path(geom_path).resolve(strict=True)
    template = Path(cfg["template"]).resolve(strict=True)
    code = Path(cfg.get("source_tree",DEFAULT_TREE)).resolve(strict=True)
    if not (code/"t3d"/"__main__.py").is_file():
        raise ValueError(f"Expected a T3D-lyh checkout under {code}")
    data = _load_template(template, code)
    _prepare(data,geom,warm)
    (w/"transport.in").write_text(_render(data))
    py = Path(cfg.get("python",DEFAULT_PYTHON))
    env = _environment(code,w,cfg.get("dependency_path"))
    timeout = _num(cfg,"timeout_s",300,positive=True)
    with (w/"run.log").open("w") as out:
        job = subprocess.run([str(py),"-m","t3d","transport.in"],cwd=w,env=env,stdout=out,
                             stderr=subprocess.STDOUT,timeout=timeout,check=False)
    if job.returncode:
        raise RuntimeError(f"T3D exit {job.returncode}; inspect {w/'run.log'}")
    state = _read(w/"transport.nc",geom,cfg)
    (w/"transport_metrics.json").write_text(json.dumps(state["metrics"],indent=2,allow_nan=False)+"\n")
    return state
