"""Physical exchange contract. No solver launch, file IO or implicit extrapolation."""
import numpy as np
from scipy.interpolate import PchipInterpolator

J_PER_KEV = 1.602176634e-16

def vector(x, name):
    x = np.asarray(x, dtype=float)
    if x.ndim != 1 or x.size < 2 or not np.isfinite(x).all():
        raise ValueError(f"invalid vector: {name}")
    return x

def coordinate(x, name):
    x = vector(x, name)
    if np.any(np.diff(x) <= 0) or x[0] < 0 or x[-1] > 1:
        raise ValueError(f"{name} must increase in [0,1]")
    return x

def pressure_target(profiles, s, policy):
    """PCHIP in normalized toroidal flux; prescribed axis and LCFS closure."""
    if policy["axis"] != "flat_to_first_node" or policy["outer"] != "pchip_to_edge":
        raise ValueError("unknown axis/edge pressure closure")
    rho = coordinate(profiles["rho"], "rho=sqrt(s)")
    n, t = (np.asarray(profiles[k], float) for k in ("n", "T"))
    species = list(profiles["species"])
    if not species or len(set(species)) != len(species) or n.shape != t.shape or n.shape != (len(species), len(rho)):
        raise ValueError("species, n and T shapes inconsistent (species, radius)")
    if not np.isfinite(n).all() or not np.isfinite(t).all() or np.any(n <= 0) or np.any(t <= 0):
        raise ValueError("non-positive/non-finite density or temperature")
    p = np.sum(n*t, axis=0)*J_PER_KEV
    edge = float(policy["edge_pressure_pa"])
    if not np.isfinite(edge) or edge < 0:
        raise ValueError("edge_pressure_pa must be finite and non-negative")
    x, y = rho**2, p
    if x[0] > 0:
        x, y = np.r_[0., x], np.r_[p[0], y]
    if x[-1] < 1:
        x, y = np.r_[x, 1.], np.r_[y, edge]
    elif not np.isclose(p[-1], edge, atol=1e-7, rtol=1e-8):
        raise ValueError("transport boundary pressure differs from requested LCFS value")
    s = coordinate(s, "s")
    if s[0] != 0 or s[-1] != 1:
        raise ValueError("equilibrium pressure grid must span [0,1]")
    out = PchipInterpolator(x, y, extrapolate=False)(s)
    out[0],out[-1]=y[0],y[-1]  # preserve endpoint values exactly
    return np.maximum(out,0.)  # only roundoff: shape-preserving interpolant of nonnegative data

def distance(a, b, floor):
    a, b = np.asarray(a,float), np.asarray(b,float)
    if a.shape != b.shape or not np.isfinite(a).all() or not np.isfinite(b).all():
        raise ValueError("cannot compare incompatible or non-finite states")
    return float(np.max(np.abs(a-b))/max(np.max(np.abs(a)),np.max(np.abs(b)),floor))

def profile_distance(a,b):
    if list(a["species"]) != list(b["species"]) or not np.array_equal(a["rho"], b["rho"]):
        raise ValueError("species order or transport grid changed; explicit remap required")
    return max(distance(x,y,floor) for k,floor in (("n",1.0),("T",1e-9))
               for x,y in zip(a[k], b[k]))
