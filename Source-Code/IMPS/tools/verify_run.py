#!/usr/bin/env python3
"""Read-only cross-check of a completed native IMPS VMEC--T3D run."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import numpy as np
from netCDF4 import Dataset

def sha(p):
    with Path(p).open("rb") as f:
        return hashlib.file_digest(f,"sha256").hexdigest()

def verify(root):
    if not __debug__:
        raise RuntimeError("Verification requires Python assertions; remove -O and PYTHONOPTIMIZE")
    root=Path(root).resolve()
    result=json.loads((root/"result.json").read_text())
    if result["status"] not in {"converged","fixed_geometry_only"}:
        raise ValueError("run did not complete successfully")
    with (root/"convergence.csv").open() as f: rows=list(csv.DictReader(f))
    assert len(rows)==result["updates"]+1
    previous=None; seed=None; final=None; heat=None
    for idx,row in enumerate(rows):
        wd=root/f"iter_{idx:03d}"
        with Dataset(wd/"state.nc") as state, Dataset(wd/"transport/transport.nc") as tr:
            g=Path(state.geometry_file).resolve()
            assert sha(g)==row["geometry_sha256"]==state.geometry_sha256
            assert all(Path(str(x)).resolve()==g for x in tr["time/t_geometry_file"][:])
            assert int(tr["time/t_diagnostics_valid"][-1])==1
            assert int(tr["time/t_iter_idx"][-1])==0
            if previous:
                assert previous==g, "output of one equilibrium solve not fed to next transport"
            else:
                seed=g
            names=list(tr["species/species_tags"][:])
            n=np.array([tr[f"species/n_{tag}"][-1,:]*1e20 for tag in names])
            T=np.array([tr[f"species/T_{tag}"][-1,:] for tag in names])
            np.testing.assert_allclose(n,state["density"][:],rtol=1e-14,atol=0)
            np.testing.assert_allclose(T,state["temperature"][:],rtol=1e-14,atol=0)
            s=state["s"][:]; preq=state["equilibrium_input_pressure"][:]
            max_native_pressure_error=None; reconstruction_diff=None
            if idx:
                with Dataset(g) as raw:
                    p_native=raw["pres"][1:]
                    half=(np.arange(len(p_native))+.5)/len(p_native)
                    max_native_pressure_error=float(np.max(np.abs(p_native-np.interp(half,s,preq))))
                    np.testing.assert_allclose(p_native,np.interp(half,s,preq),rtol=1e-8,atol=1e-5)
                    full=np.linspace(0,1,len(raw["presf"][:]))
                    reconstruction_diff=float(np.max(np.abs(raw["presf"][:]-np.interp(full,s,preq))))
            if idx==len(rows)-1:
                final=g
                assert final==Path(result["equilibrium"]).resolve() and sha(final)==result["geometry_sha256"]
                assert Path(result["state"]).resolve()==(wd/"state.nc").resolve()
                heat=json.loads((wd/"transport_metrics.json").read_text())
            else:
                u=json.loads((wd/"equilibrium_update/update.json").read_text())
                previous=Path(u["new_geometry"]).resolve()
                assert sha(previous)==u["new_geometry_sha256"]
    assert seed and final and heat["steady_ok"]
    with Dataset(seed) as a,Dataset(final) as b:
        edge_delta={}
        for name in ("rmnc","zmns","rmns","zmnc"):
            if name in a.variables:
                edge_delta[name]=float(np.max(np.abs(a[name][-1]-b[name][-1])))
                np.testing.assert_allclose(a[name][-1],b[name][-1],rtol=0,atol=1e-8)
    return dict(status=result["status"],feedback_updates=result["updates"],
                final_geometry_sha256=sha(final),fixed_boundary_max_diff_m=edge_delta,
                final_half_mesh_pressure_max_error_Pa=max_native_pressure_error,
                finite_grid_full_mesh_reconstruction_diff_Pa=reconstruction_diff,
                final_species_power=heat["species_power"],last=rows[-1])

if __name__=="__main__":
    ap=argparse.ArgumentParser();ap.add_argument("run"); a=ap.parse_args()
    print(json.dumps(verify(a.run),indent=2))
