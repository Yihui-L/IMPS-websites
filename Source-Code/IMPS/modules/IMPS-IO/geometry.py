"""Insert one verified geometry reference, leaving native physics tables intact."""
from pathlib import Path
import runpy
import tomllib

from imps import t3d


def _desc_index(path, index):
    import h5py
    # Structural check only. The solver checks the selected equilibrium and
    # computes the surface metrics on its native grid at run time.
    with h5py.File(path, "r") as data:
        name = data["__class__"][()]
        if isinstance(name, bytes):
            name = name.decode()
        kind = name.split(".")[-1]
        if not name.startswith("desc.") or kind not in ("Equilibrium", "EquilibriaFamily"):
            raise ValueError("expected a native DESC equilibrium or family")
        count = 1 if kind == "Equilibrium" else sum(k.isdecimal() for k in data["_equilibria"])
        if type(index) is not int or not -count <= index < count:
            raise ValueError(f"DESC family index {index} outside available states ({count})")
        return index % count


def prepare_geometry(equilibrium: Path, template: Path, out: Path, desc_index=None):
    eq = equilibrium.resolve(strict=True)
    if out.suffix not in (".in", ".toml"):
        raise ValueError("T3D input suffix must be .in or .toml")
    data = tomllib.loads(template.read_text())
    resolve = runpy.run_path(str(t3d.DEFAULT_TREE / "t3d/input_modules.py"))["resolve_input"]
    params = resolve(data).parameters
    if params.get("grid", {}).get("flux_label") != "torflux":
        raise ValueError("explicit grid.flux_label='torflux' required")
    if params.get("physics", {}).get("update_equilibrium") or params.get("geometry", {}).get("import"):
        raise ValueError("remove equilibrium feedback/import before selecting frozen geometry")
    # Update the original table, not a flattened copy: independent source,
    # flux and solver inputs must retain their native channel semantics.
    if "geometry" in data and "geometry" in data.get("framework", {}):
        raise ValueError("use one geometry table")
    owner = data if "geometry" in data else data.get("framework", data)
    geo = owner.setdefault("geometry", {})
    if eq.suffix == ".nc":
        from netCDF4 import Dataset
        from imps import vmec
        with Dataset(eq) as w:
            free = bool(int(w["lfreeb__logical__"][...]))
        vmec.read_geometry(eq, free_boundary=free)
        if desc_index is not None:
            raise ValueError("--desc-index applies only to native DESC HDF5")
        geo.pop("desc_index", None)
        geo.pop("desc_use_vmec_format", None)
        geo["geo_option"] = "vmec"
    elif eq.suffix in (".h5", ".hdf5"):
        index = geo.get("desc_index", -1) if desc_index is None else desc_index
        if params.get("geometry", {}).get("vmec_area_backend", "numpy") != "numpy":
            raise ValueError("VMEC-specific area backend is not valid with DESC")
        geo.update(geo_option="desc", desc_index=_desc_index(eq, index), desc_use_vmec_format=False)
    else:
        raise ValueError("expected a .nc VMEC wout or a .h5/.hdf5 DESC file")
    geo.pop("update_equilibrium", None)
    geo.update(geo_file=str(eq), evolve_equilibrium=False)
    resolve(data)
    text = t3d._render(data)
    out.parent.mkdir(parents=True, exist_ok=True)
    with out.open("x") as stream:
        stream.write(text)
    return out
