"""Fixed- or free-boundary, pressure-coupled steady fixed point (k is NOT physical time)."""
import csv
import json
import shutil
import subprocess
import time
import tomllib
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
from .coupling import coordinate, distance, pressure_target, profile_distance
from .records import digest, json_file, snapshot

def modules(eq_name, tr_name):
    # The coordinator depends only on these operations, not solver internals.
    if eq_name not in {"vmec_fixed", "vmec_free"} or tr_name != "t3d":
        raise ValueError("available backends: vmec_fixed or vmec_free with t3d")
    from . import t3d
    if eq_name == "vmec_free":
        from . import vmec_free as vmec
    else:
        from . import vmec
    return vmec, t3d

def _metric(g,h):
    if not np.allclose(g["s"],h["s"],rtol=0,atol=1e-12):
        raise ValueError("equilibrium radial grid changed; explicit geometry remap required")
    return max(distance(g[k],h[k],1e-10) for k in ("volume","iota","rmnc","zmns") if k in g and k in h)

def _append(path,row):
    new=not path.exists()
    with path.open("a",newline="") as f:
        w=csv.DictWriter(f,fieldnames=list(row))
        if new: w.writeheader()
        w.writerow(row)

def execute(case, dest=None, frozen=False, backends=None):
    case=Path(case).resolve()
    cfg=tomllib.loads(case.read_text())
    spec=cfg["workflow"]; policy=cfg["pressure"]
    eq_cfg=dict(cfg["equilibrium"]); tr_cfg=dict(cfg["transport"])
    for sub in (eq_cfg,tr_cfg):
        for key in ("template", "source_tree", "dependency_path"):
            if sub.get(key):
                sub[key]=str((case.parent/sub[key]).resolve(strict=True))
    for sub, key in ((eq_cfg, "executable"), (tr_cfg, "python")):
        if sub.get(key):
            name = sub[key]
            program = str(case.parent / name) if "/" in name else name
            found = shutil.which(program)
            if not found:
                raise FileNotFoundError(f"cannot find executable {name!r} (PATH or relative to {case})")
            # Preserve symlinks, especially a virtual environment's bin/python.
            sub[key] = str(Path(found).absolute())
    free=eq_cfg["backend"]=="vmec_free"
    eq,tr=backends or modules(eq_cfg["backend"],tr_cfg["backend"])
    limit=spec["max_iterations"]; count=policy["grid_points"]
    relax=float(spec["pressure_relaxation"])
    ptol,xtol,gtol=(float(spec[k]) for k in ("pressure_rtol","profile_rtol","geometry_rtol"))
    if type(limit)!=int or limit<1 or type(count)!=int or not 9<=count<=100:
        raise ValueError("invalid max_iterations or pressure grid resolution")
    if not 0<relax<=1 or not all(0<x<1 for x in (ptol,xtol,gtol)):
        raise ValueError("relaxation and positive relative thresholds must be explicit")
    run=(Path(dest) if dest else Path(__file__).resolve().parents[1]/"runs"/datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S.%fZ")).resolve()
    run.mkdir(parents=True,exist_ok=False)   # never overwrite an existing run
    shutil.copyfile(case,run/"case.toml")
    json_file(run/"inputs.json",{"case_origin":str(case),"case_sha256":digest(case),
        "templates":{k:{"path":v["template"],"sha256":digest(v["template"])} for k,v in (("equilibrium",eq_cfg),("transport",tr_cfg)) if "template" in v},
        "fixed_geometry":frozen})
    provenance={}
    if eq_cfg.get("executable"):
        exe=Path(eq_cfg["executable"]).resolve(strict=True)
        provenance["equilibrium_executable"]={"path":str(exe),"sha256":digest(exe)}
    if tr_cfg.get("source_tree"):
        code=Path(tr_cfg["source_tree"]).resolve(strict=True)
        probe=subprocess.run(["git","-C",str(code),"rev-parse","HEAD:./"],capture_output=True,text=True) if shutil.which("git") else None
        provenance["transport_source"]={"path":str(code),"git_tree":probe.stdout.strip() if probe and probe.returncode==0 else None,
                                        "engine_sha256":digest(code/"t3d"/"trinity_lib.py")}
    json_file(run/"software.json",provenance)
    print(f"IMPS run directory: {run}",flush=True)
    try:
        seed=(run/"equilibrium_initial"); seed.mkdir()
        geom=Path(eq.initial_equilibrium(eq_cfg,seed)).resolve(strict=True)
        g=eq.read_geometry(geom)
        s=np.linspace(0,1,count)
        sg=coordinate(g["s"],"equilibrium s")
        if not np.isclose(sg[0],0) or not np.isclose(sg[-1],1):
            raise ValueError("incomplete input equilibrium")
        p=np.interp(s,sg,g["p_pa"])
        warm=None; dg=None; edge_change=None; edge_m=None
        for k in range(limit+1):
            sd=run/f"iter_{k:03d}"; sd.mkdir()
            td=sd/"transport"; td.mkdir()
            tic=time.monotonic()
            st=tr.run_transport(tr_cfg,geom,warm,td)
            trwall=time.monotonic()-tic
            target=pressure_target(st,s,policy)
            defect=distance(target,p,1.0)
            delta=None if warm is None else profile_distance(st,warm)
            m=st["metrics"]
            if not isinstance(m["steady_ok"],(bool,np.bool_)):
                raise ValueError("transport adapter must certify steadiness with a boolean")
            snapshot(sd/"state.nc",st,s,p,target,k,geom)
            json_file(sd/"transport_metrics.json",m)
            passed=bool(m["steady_ok"])
            good=passed and (frozen or (k>0 and defect<=ptol and delta<=xtol and dg<=gtol and (not free or edge_change<=gtol)))
            row=dict(k=k,transport_steady=passed,pressure_defect=defect,profile_change=delta,
                     incoming_geometry_change=dg,transport_seconds=round(trwall,4),geometry_sha256=digest(geom))
            if free: row.update(lcfs_label_shift_m=edge_m,lcfs_label_shift_over_a=edge_change)
            _append(run/"convergence.csv",row)
            print(f"k={k}: steady={passed} pressure_defect={defect:.5g} profile_change={delta} geometry_change={dg}",flush=True)
            if not passed: raise RuntimeError(f"transport did not reach steady state; see {sd}/transport_metrics.json")
            if good:
                result={"status":"fixed_geometry_only" if frozen else "converged","updates":k,
                    "fixed_boundary":not free,"equilibrium_backend":eq_cfg["backend"],"state":str(sd/"state.nc"),"equilibrium":str(geom),
                    "transport_directory":str(td),"geometry_sha256":row["geometry_sha256"],
                    "state_sha256":digest(sd/"state.nc"), "last":row}
                if backends is None:
                    result["vmec_input_sha256"] = digest(geom.parent/"input.imps")
                    if free:
                        result["external_field_sha256"] = digest(geom.parent/"external_field.json")
                json_file(run/"result.json",result)
                return run
            if k==limit: raise RuntimeError("maximum updates reached without a verified joint fixed point")
            # Refit pressure, never interpolate two equilibrium files. Track the actual
            # control input sent to VMEC, not a reconstructed finite-grid wout full mesh.
            candidate=(1-relax)*p + relax*target
            eqdir=sd/"equilibrium_update"; eqdir.mkdir()
            tic=time.monotonic()
            next_geom=Path(eq.run_equilibrium(eq_cfg,s,candidate,eqdir)).resolve(strict=True)
            next_g=eq.read_geometry(next_geom); dg=_metric(g,next_g)
            if free:
                from .lcfs import boundary_step
                edge_m,edge_change=boundary_step(g,next_g)
            json_file(eqdir/"update.json",{"wall_s":time.monotonic()-tic,"new_geometry":str(next_geom),
                      "new_geometry_sha256":digest(next_geom),"geometry_change":dg,"from_transport":str(sd/"state.nc")})
            warm,p,geom,g=st,candidate,next_geom,next_g
        raise AssertionError("unreachable")
    except Exception as exc:
        json_file(run/"result.json",{"status":"failed","error":f"{type(exc).__name__}: {exc}"})
        raise
