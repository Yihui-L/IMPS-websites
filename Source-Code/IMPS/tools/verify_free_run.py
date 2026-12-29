#!/usr/bin/env python3
"""Independent native-file audit for IMPS' symmetric, free-boundary VMEC/T3D run.
Use a Python with numpy, scipy, netCDF4 and f90nml. Prints JSON; never starts a solver.
"""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import tomllib

import f90nml
import numpy as np
from netCDF4 import Dataset, chartostring
from scipy.interpolate import PchipInterpolator


def require(test, why):
    if not test:
        raise ValueError(why)


def readj(p):
    return json.loads(Path(p).read_text())


def digest(p):
    with Path(p).open("rb") as f:
        return hashlib.file_digest(f,"sha256").hexdigest()


def vals(v):
    a=np.ma.asarray(v)
    require(not np.ma.getmaskarray(a).any() and np.all(np.isfinite(a)), "missing or nonfinite data")
    return np.asarray(a,dtype=float)


def text(v):
    return str(chartostring(v[:])).strip().strip("\x00")


def grid_metadata(path):
    with Dataset(path) as d:
        g={k:int(d[k][...]) for k in ("nfp","kp","nextcur")}
        g.update({k:float(d[k][...]) for k in ("rmin","rmax","zmin","zmax")})
        g["mode"]=text(d["mgrid_mode"])
        g["coil_groups"]=[str(c).strip() for c in chartostring(d["coil_group"][:])]
    return g


def edge_contours(eq,np_=24,nt=192):
    # VMEC xn already includes nfp: do not multiply it again in the phase.
    theta=2*np.pi*np.arange(nt)/nt
    phi=2*np.pi*np.arange(np_)/(np_*eq["nfp"])
    a=theta[:,None]*eq["xm"]
    contours=[]
    for ph in phi:
        phase=a-ph*eq["xn"]
        contours.append(np.column_stack([np.cos(phase)@eq["rmnc"],np.sin(phase)@eq["zmns"]]))
    return np.array(contours)


def point_to_loop(a,b):
    # Distances of sampled vertices of a to the closed polygonal curve b.
    v=np.roll(b,-1,axis=0)-b
    vv=np.sum(v*v,axis=1)
    require(np.min(vv)>0, "degenerate LCFS segment")
    w=a[:,None,:]-b[None,:,:]
    t=np.clip(np.sum(w*v,axis=-1)/vv,0.,1.)
    return np.sqrt(np.min(np.sum((w-t[:,:,None]*v)**2,axis=-1),axis=1))


def shape_change(a,b):
    require(a.shape==b.shape,"different sampling")
    matched=np.linalg.norm(a-b,axis=-1)
    # Per-plane bidirectional vertex-to-segment maximum, then maximum over phi.
    geometric=max(float(np.max(point_to_loop(x,y))) for p,q in zip(a,b) for x,y in ((p,q),(q,p)))
    return dict(sampled_cross_section_distance_m=geometric,
                max_same_vmec_angles_RZ_displacement_m=float(matched.max()),
                rms_same_vmec_angles_RZ_displacement_m=float(np.sqrt(np.mean(matched**2))))


def equilibrium(path, stamps):
    inp=path.parent/"input.imps"
    d=f90nml.read(inp)["indata"]
    require(d.get("lfreeb",False) and not d.get("lasym",False),"native input is not free and stellarator-symmetric")
    grid=(inp.parent/d["mgrid_file"]).resolve(strict=True)
    if grid not in stamps: stamps[grid]=(digest(grid),grid_metadata(grid))
    grid_sha,g=stamps[grid]
    frozen=readj(path.parent/"external_field.json")
    require(frozen["sha256"]==grid_sha and frozen["mode"]==g["mode"] and Path(frozen["path"]).resolve()==grid,"staged external field provenance disagrees with native input")
    ns_requested=[int(x) for x in np.atleast_1d(d["ns_array"]) if x]
    ext_in=np.array(d["extcur"],float)
    with Dataset(path) as w:
        require(int(w["ier_flag"][...])==0 and int(w["lfreeb__logical__"][...])==1 and int(w["lasym__logical__"][...])==0,"native WOUT did not converge in symmetric free-boundary mode")
        require((path.parent/text(w["mgrid_file"])).resolve()==grid,"native input/output MGRID path mismatch")
        require(text(w["mgrid_mode"])==g["mode"],"MGRID normalization mode mismatch")
        require(g["nfp"]==int(w["nfp"][...])==int(d["nfp"]) and int(d["nzeta"])==g["kp"],"incompatible periodicity/plane count")
        ext=vals(w["extcur"][:]); require(len(ext)==g["nextcur"] and len(ext_in)>=len(ext) and np.all(ext_in[len(ext):]==0) and np.any(ext!=0),"invalid external currents")
        np.testing.assert_allclose(ext,ext_in[:len(ext)],atol=1e-10,rtol=1e-13)
        require([str(x).strip() for x in chartostring(w["curlabel"][:])]==g["coil_groups"],"MGRID and WOUT coil order mismatch")
        ft=float(w["ftolv"][...]);forces=vals([w[k][...].item() for k in ("fsqr","fsqz","fsql")])
        require(ft>0 and np.all((forces>=0)&(forces<=ft*(1+1e-7))),"VMEC force balance failed")
        phi=vals(w["phi"][:]); phiedge=float(d["phiedge"])
        require(len(phi)==ns_requested[-1],"coarse-only native output")
        np.testing.assert_allclose(phi[-1],phiedge,rtol=1e-12,atol=1e-12)
        np.testing.assert_allclose(phi/phi[-1],np.linspace(0,1,len(phi)),atol=1e-11)
        eq={key:vals(w[key][-1,:]) for key in ("rmnc","zmns")}
        eq.update({k:vals(w[k][:]) for k in ("xm","xn")}); eq["nfp"]=g["nfp"]; eq["a"]=float(w["Aminor_p"][...])
        report=dict(wout=str(path),mgrid_sha256=grid_sha,mgrid_mode=g["mode"],
                    extcur=ext.tolist(),coil_groups=g["coil_groups"],phiedge_Wb=phiedge,
                    ncurr=int(d.get("ncurr",0)),curtor_A=float(d.get("curtor",0)),
                    nfp=g["nfp"],nzeta=g["kp"],ns=len(phi),ierr=0,ftolv=ft,forces=forces.tolist(),
                    beta=float(w["betatotal"][...]),volume_m3=float(w["volume_p"][...]))
        return eq,g,vals(w["pres"][1:]),report


def verify(run,expected_sha=None):
    root=Path(run).resolve()
    info=readj(root/"result.json"); require(info["status"]=="converged","expected a completed coupled run")
    require(info.get("fixed_boundary") is False and info.get("equilibrium_backend")=="vmec_free","not a declared free-boundary result")
    cfg=tomllib.loads((root/"case.toml").read_text());sc=cfg["workflow"];tc=cfg["transport"]
    require(cfg["equilibrium"]["backend"]=="vmec_free","not vmec_free")
    with (root/"convergence.csv").open() as f: rows=list(csv.DictReader(f))
    require(len(rows)==info["updates"]+1 and len(rows)>=2,"missing iterations")
    stamps={};passes=[]; previous=None; prevp=None; prevtarget=None; firsteq=None;lastedge=None
    for i,row in enumerate(rows):
        wd=root/f"iter_{i:03d}"
        with Dataset(wd/"state.nc") as st,Dataset(wd/"transport/transport.nc") as tr:
            g=Path(st.geometry_file).resolve(strict=True)
            if previous is not None: require(g==previous,"geometry feedback chain broken")
            sha=digest(g)
            require(sha==st.geometry_sha256==row["geometry_sha256"],"incorrect WOUT digest")
            require(str(g.parent)==str((root/"equilibrium_initial" if i==0 else root/f"iter_{i-1:03d}"/"equilibrium_update").resolve()),"unrelated WOUT")
            require(all(Path(str(x)).resolve()==g for x in tr["time/t_geometry_file"][:]),"T3D did not use declared frozen WOUT")
            require(int(tr["time/t_diagnostics_valid"][-1])==1 and int(tr["time/t_iter_idx"][-1])==0,"unsynchronized transport state")
            eq,gm,pnative,rec=equilibrium(g,stamps);rec["k"]=i
            if expected_sha: require(expected_sha==rec["mgrid_sha256"],"MGRID does not match independent reference hash")
            if passes:
                for key in ("mgrid_sha256","mgrid_mode","extcur","phiedge_Wb","ncurr","curtor_A","nfp","nzeta"):
                    require(passes[0][key]==rec[key],f"changed external/equilibrium control {key}")
            ed=edge_contours(eq)
            require(np.all((ed[:,:,0]>gm["rmin"])&(ed[:,:,0]<gm["rmax"])&(ed[:,:,1]>gm["zmin"])&(ed[:,:,1]<gm["zmax"])),"sampled LCFS outside MGRID support")
            if lastedge is not None:
                rec["LCFS_change_from_previous"]=shape_change(lastedge,ed)
                nz=max(64,8*(int(max(abs(eq["xn"]))/eq["nfp"])+1));nt=max(128,8*(int(max(abs(eq["xm"])))+1))
                rawshift=float(np.linalg.norm(edge_contours(eq,nz,nt)-edge_contours(preveq,nz,nt),axis=-1).max())
                rec["lcfs_label_shift_over_a"]=rawshift/preveq["a"]
                np.testing.assert_allclose(rawshift,float(row["lcfs_label_shift_m"]),rtol=1e-6,atol=8e-14)
                np.testing.assert_allclose(rawshift/preveq["a"],float(row["lcfs_label_shift_over_a"]),rtol=1e-6,atol=1.6e-13)
            preveq=eq
            if firsteq is None: firsteq=eq
            lastedge=ed;rec["geometry_sha256"]=sha
            s=vals(st["s"][:]);p=vals(st["equilibrium_input_pressure"][:]);target=vals(st["transport_target_pressure"][:])
            tags=list(tr["species/species_tags"][:]); names=list(tr["species/species_types"][:])
            n=np.stack([vals(tr["species/n_"+tag][-1])*1e20 for tag in tags]);T=np.stack([vals(tr["species/T_"+tag][-1]) for tag in tags])
            np.testing.assert_allclose(st["density"][:],n,rtol=1e-13);np.testing.assert_allclose(st["temperature"][:],T,rtol=1e-13)
            rho=vals(tr["grid/rho"][:]);pcore=np.sum(n*T,axis=0)*1.602176634e-16
            x=rho**2; y=pcore
            policy=cfg["pressure"];require(policy["axis"]=="flat_to_first_node" and policy["outer"]=="pchip_to_edge","unsupported pressure closure")
            if x[0]>0: x=np.r_[0,x];y=np.r_[y[0],y]
            if x[-1]<1: x=np.r_[x,1.];y=np.r_[y,policy["edge_pressure_pa"]]
            np.testing.assert_allclose(target,PchipInterpolator(x,y)(s),rtol=1e-12,atol=1e-8)
            if i:
                alpha=sc["pressure_relaxation"];np.testing.assert_allclose(p,(1-alpha)*prevp+alpha*prevtarget,rtol=1e-12,atol=1e-8)
                pctrl=np.interp((np.arange(len(pnative))+.5)/len(pnative),s,p)
                np.testing.assert_allclose(pnative,pctrl,rtol=1e-7,atol=1e-6)
                rec["max_halfmesh_pressure_error_Pa"]=float(max(abs(pnative-pctrl)))
            prevp=p;prevtarget=target
            defect=float(np.max(abs(target-p))/max(np.max(abs(target)),np.max(abs(p)),1.))
            np.testing.assert_allclose(defect,float(row["pressure_defect"]),atol=1e-13,rtol=1e-10)
            rec["pressure_defect"]=defect
            dv=float(tr["geo/a_minor"][...])**3*float(tr["grid/drho"][...])/vals(tr["time/t_G_fac"][-1,:-1])
            heat={}
            for name in tr["species/T_evolve_species"][:]:
                j=names.index(name);tag=tags[j];q=vals(tr["species/Q_MW_"+tag][-1])*1e6
                src=vals(tr["species/Sp_tot_"+tag][-1,:-1])*float(tr["norms/P_ref_MWm3"][...])*1e6*dv
                np.testing.assert_allclose(src.sum(),1e6*float(tr["species/Sp_tot_int_MW_"+tag][-1]),rtol=1e-10,atol=1e-5)
                flow=np.diff(q,prepend=0.);net=src-flow;rate=float(np.max(abs(net)/(1.5*n[j,:-1]*T[j,:-1]*1.602176634e-16*dv)))
                r=tc.get("balance_rtol",1e-5);at=tc.get("balance_atol_W",.01)
                require(np.all(abs(net)<=at+r*np.maximum(abs(flow),abs(src))) and abs(net.sum())<=at+r*max(abs(src).sum(),abs(q[-1])) and rate<=tc.get("rate_atol_per_s",1e-3),"transport not steady")
                heat[str(name)]=dict(source_W=float(src.sum()),out_W=float(q[-1]),net_W=float(net.sum()),max_shell_imbalance_W=float(max(abs(net))),T_inner_keV=float(T[j,0]))
            rec["species_power"]=heat;passes.append(rec)
        if i<len(rows)-1:
            update=readj(wd/"equilibrium_update/update.json");previous=Path(update["new_geometry"]).resolve()
            require(digest(previous)==update["new_geometry_sha256"],"invalid geometry update")
    require(g==Path(info["equilibrium"]).resolve() and info["geometry_sha256"]==sha and Path(info["state"]).resolve()==(wd/"state.nc").resolve(),"final pair mismatch")
    for col,key in (("pressure_defect","pressure_rtol"),("profile_change","profile_rtol"),("incoming_geometry_change","geometry_rtol"),("lcfs_label_shift_over_a","geometry_rtol")):
        require(float(rows[-1][col])<=sc[key],"joint convergence threshold failed: "+col)
    coarse=shape_change(edge_contours(firsteq),lastedge)
    fine=shape_change(edge_contours(firsteq,48,384),edge_contours(eq,48,384))
    return dict(status="verified",feedback_updates=len(rows)-1,transport_passes=passes,
                seed_to_final_LCFS=coarse,seed_to_final_LCFS_refined=fine,
                boundary_metric="R,Z sections at 24 toroidal planes per field period x 192 VMEC theta; refined=48x384. Cross-section metric is max over planes of symmetric sampled vertex-to-segment distance, not normal fluid displacement. Same-label metric includes tangential relabeling.")


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument("run");ap.add_argument("--expected-mgrid-sha256")
    args=ap.parse_args();print(json.dumps(verify(args.run,args.expected_mgrid_sha256),indent=2,allow_nan=False))
