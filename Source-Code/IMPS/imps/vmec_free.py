"""Free-boundary adapter: prescribed external-coil field, solved plasma boundary.

Accepts a MAKEGRID NetCDF, no implicit sign or turn-count conversion. The
supplied field table and EXTCUR must already use the same current convention.
"""
import hashlib
import json
import re
from pathlib import Path
import numpy as np
from netCDF4 import Dataset
from . import vmec

def _string(v):
    return np.ma.filled(v[:],b" ").tobytes().decode("ascii").strip(" \x00")

def _grid_record(path, nml, pinned=None):
    # This revision supports NetCDF MAKEGRID only, not old Fortran binary.
    with path.open("rb") as f:
        sha=hashlib.file_digest(f,"sha256").hexdigest()
    if pinned is not None and sha != str(pinned).lower():
        raise ValueError("MGRID SHA-256 does not match pinned file")
    with Dataset(str(path)) as d:
        nfp,nz,nr,nz_vert,groups=(int(vmec._array(d,k)) for k in ("nfp","kp","ir","jz","nextcur"))
        if min(nfp,nz,nr,nz_vert,groups)<1:
            raise ValueError("invalid MGRID dimensions")
        if int(nml["nfp"])!=nfp or int(nml["nzeta"])!=nz:
            raise ValueError("MGRID and template disagree on NFP or NZETA")
        current=np.asarray(nml["extcur"],dtype=float).reshape(-1)
        if current.shape != (groups,) or not np.isfinite(current).all() or not current.any():
            raise ValueError("EXTCUR must specify one finite weight per MGRID group, not all zero")
        starts=getattr(nml,"start_index",{}).get("extcur")
        if starts and starts[0]!=1: raise ValueError("EXTCUR block must start at group 1")
        mode=_string(d["mgrid_mode"])
        if mode not in ("R","S"): raise ValueError("unsupported MAKEGRID current convention")
        bounds=[float(vmec._array(d,k)) for k in ("rmin","rmax","zmin","zmax")]
        if not (bounds[0]<bounds[1] and bounds[2]<bounds[3]): raise ValueError("invalid vacuum grid extent")
        labels=[_string(np.ma.asarray(row)) for row in d["coil_group"][:]]
        if len(labels)!=groups: raise ValueError("MGRID coil group labels disagree with nextcur")
        # Check the *combined* vacuum field as actually weighted, not just nonzero metadata.
        maxima=[]
        for component in ("br","bp","bz"):
            field=np.zeros((nz,nz_vert,nr))
            for i,weight in enumerate(current,1):
                b=vmec._array(d,f"{component}_{i:03d}")
                if b.shape!=field.shape: raise ValueError("incompatible MGRID field dimensions")
                field+=weight*b
            if not np.isfinite(field).all(): raise ValueError("non-finite vacuum field")
            maxima.append(float(np.max(np.abs(field))))
        if not any(maxima): raise ValueError("zero combined external field")
    return dict(path=str(path),sha256=sha,nfp=nfp,nzeta=nz,groups=labels,mode=mode,
                extcur=current.tolist(),vacuum_RZ_bounds_m=bounds,max_abs_combined_B_T=maxima)

def read_geometry(wout):
    g=vmec.read_geometry(wout,free_boundary=True)
    with Dataset(str(wout)) as d:
        for k in ("xm","xn"):
            x=vmec._array(d,k)
            if x.ndim!=1 or not np.array_equal(x,np.rint(x)):
                raise ValueError("invalid VMEC Fourier mode table")
            g[k]=x.astype(int)
        g["nfp"]=int(vmec._array(d,"nfp"));g["aminor"]=float(vmec._array(d,"Aminor_p"))
        if g["aminor"]<=0 or g["nfp"]<1: raise ValueError("invalid free equilibrium dimensions")
        if int(vmec._array(d,"lasym__logical__"))!=0:
            raise ValueError("unsupported asymmetric wout")
        if not any(np.any(vmec._array(d,k)) for k in ("bsubumnc_sur","bsubvmnc_sur")):
            raise ValueError("missing vacuum surface field in VMEC output")
    return g

def _solve(cfg,workdir,profile):
    work=Path(workdir).resolve()
    manifest={}
    def prepare(cfg):
        text,nml=vmec._input(cfg,free_boundary=True)
        name=str(nml.get("mgrid_file","")).strip()
        if not name or name.upper() in ("NONE","DIRECT_COILS"):
            raise ValueError("explicit MAKEGRID NetCDF MGRID_FILE required")
        path=(Path(cfg["template"]).resolve().parent/name).resolve(strict=True)
        manifest.update(_grid_record(path,nml,cfg.get("mgrid_sha256")))
        manifest["phiedge_Wb"]=float(nml["phiedge"])
        link=work/"coils.nc";link.symlink_to(path)
        # Use a short filename in the VMEC job dir, preserving every current and BC coefficient.
        start=re.search(r"(?im)^\s*&indata\b",text)
        end=re.search(r"(?m)^[ \t]*/[ \t]*(?:!.*)?$",text[start.end():]) if start else None
        if not end: raise ValueError("invalid INDATA termination")
        pos=start.end()+end.start()
        text=text[:pos]+" MGRID_FILE='coils.nc'\n"+text[pos:]
        (work/"external_field.json").write_text(json.dumps(manifest,indent=2)+"\n")
        return text,nml
    out=vmec._solve(cfg,work,profile,prepare=prepare,reader=read_geometry)
    _check_output(out,manifest)
    return out

def _check_output(out,manifest):
    with Dataset(str(out)) as d:
        if _string(d["mgrid_file"])!="coils.nc" or int(vmec._array(d,"nextcur"))!=len(manifest["extcur"]):
            raise ValueError("VMEC did not use requested MGRID file/groups")
        if int(vmec._array(d,"nfp"))!=manifest["nfp"] or _string(d["mgrid_mode"])!=manifest["mode"]:
            raise ValueError("VMEC did not preserve MGRID field periods/mode")
        if not np.array_equal(vmec._array(d,"extcur"),np.array(manifest["extcur"])):
            raise ValueError("VMEC did not use the supplied coil current weights")
        if [_string(np.ma.asarray(row)) for row in d["curlabel"][:]]!=manifest["groups"]:
            raise ValueError("output coil labels or group order do not match MGRID")
        if not np.isclose(vmec._array(d,"phi")[-1],manifest["phiedge_Wb"],rtol=1e-11,atol=1e-13):
            raise ValueError("VMEC did not preserve specified enclosed toroidal flux")
        # Stellarator symmetry makes the negative-z extremum the image of zmax.
        r0,r1,z0,z1=manifest["vacuum_RZ_bounds_m"]
        if not (r0<float(vmec._array(d,"rmin_surf")) and float(vmec._array(d,"rmax_surf"))<r1
                and abs(float(vmec._array(d,"zmax_surf")))<min(-z0,z1)):
            raise ValueError("plasma boundary reaches or exceeds the vacuum interpolation grid")

def initial_equilibrium(cfg,workdir):
    return _solve(cfg,workdir,None)

def run_equilibrium(cfg,s,p_pa,workdir):
    return _solve(cfg,workdir,(s,p_pa))
