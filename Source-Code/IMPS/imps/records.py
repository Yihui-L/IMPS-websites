"""Portable, dimensioned exchange snapshots. Native solver outputs stay untouched."""
import hashlib
import json
from pathlib import Path
import numpy as np
from netCDF4 import Dataset

def digest(path):
    h=hashlib.sha256()
    with open(path,"rb") as f:
        for b in iter(lambda:f.read(1024*1024), b""):
            h.update(b)
    return h.hexdigest()

def json_file(path,obj):
    path=Path(path)
    temp=path.with_suffix(path.suffix+".tmp")
    temp.write_text(json.dumps(obj, indent=2, ensure_ascii=False, allow_nan=False, default=str)+"\n")
    temp.replace(path)

def snapshot(path, state, s, p_input, p_target, k, wout):
    with Dataset(path,"w") as ds:
        ds.title="IMPS equilibrium-transport exchange"; ds.coupling_iteration=k
        ds.geometry_file=str(wout); ds.geometry_sha256=digest(wout)
        ds.pressure_definition="thermal, isotropic; sum over all species n[m-3] T[keV] * 1.602176634e-16"
        ds.createDimension("species",len(state["species"]))
        ds.createDimension("rho",len(state["rho"])); ds.createDimension("s",len(s))
        names=ds.createVariable("species",str,("species",))
        for i,name in enumerate(state["species"]): names[i]=str(name)
        for name,units,dims,data in [
          ("rho","1",("rho",),state["rho"]),("s","1",("s",),s),
          ("density","m-3",("species","rho"),state["n"]),
          ("temperature","keV",("species","rho"),state["T"]),
          ("equilibrium_input_pressure","Pa",("s",),p_input),
          ("transport_target_pressure","Pa",("s",),p_target)]:
            v=ds.createVariable(name,"f8",dims); v.units=units; v[:]=np.asarray(data)
        ds["rho"].long_name="square root of normalized toroidal flux"
        ds["s"].long_name="normalized toroidal flux"
