"""Sampling-based LCFS step for stellarator-symmetric VMEC. SI metres."""
import numpy as np

def boundary_step(g,h):
    """Max same-label displacement in R,Z at fixed toroidal angle / previous a.
    Not a point-set distance or a rigorously extremized continuum maximum.
    """
    m,n=(np.asarray(g[k]) for k in ("xm","xn"))
    nfp=int(g["nfp"])
    if nfp<1 or nfp!=h["nfp"] or not all(np.array_equal(g[k],h[k]) for k in ("xm","xn")):
        raise ValueError("cannot compare different VMEC modal bases/field periods")
    a=float(g["aminor"])
    if not np.isfinite(a) or a<=0: raise ValueError("invalid reference minor radius")
    theta=np.arange(max(128,8*(int(max(abs(m)))+1)))*2*np.pi/max(128,8*(int(max(abs(m)))+1))
    nz=max(64,8*(int(max(abs(n))/nfp)+1))
    dr=np.asarray(h["rmnc"])[-1]-np.asarray(g["rmnc"])[-1]
    dz=np.asarray(h["zmns"])[-1]-np.asarray(g["zmns"])[-1]
    if not all(np.isfinite(y).all() for y in (dr,dz,m,n)): raise ValueError("nonfinite geometry")
    angle=theta[:,None]*m
    maximum=0.
    for z in np.arange(nz)*(2*np.pi/(nz*nfp)):
        u=angle-z*n
        maximum=max(maximum,float(np.hypot(np.cos(u)@dr,np.sin(u)@dz).max()))
    return maximum,maximum/a
