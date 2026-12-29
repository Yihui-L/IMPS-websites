"""Export a verified T3D thermal pressure target without running a solver."""
from pathlib import Path
import runpy
import tomllib

import numpy as np
from netCDF4 import Dataset

from imps import t3d, vmec, vmec_free
from imps.coupling import pressure_target


def _check_transport_input(transport):
    # Check the actual solver input, not a possibly edited template. Parse
    # with the bundled schema; never run a program specified in the NetCDF.
    with Dataset(transport) as ds:
        if "inputs" not in ds.ncattrs():
            raise ValueError("Expected native T3D NetCDF with embedded TOML inputs")
        raw = tomllib.loads(ds.getncattr("inputs"))
    parser = t3d.DEFAULT_TREE / "t3d" / "input_modules.py"
    resolved = runpy.run_path(str(parser))["resolve_input"](raw)
    if resolved.source_file is not None or resolved.flux_file is not None:
        raise ValueError("File channels are outside the validated steady adapter")
    t3d._validate(resolved.parameters)


def prepare_pressure(transport: Path, equilibrium: Path, case: Path, out: Path) -> Path:
    """Write a new VMEC input with unrelaxed total thermal pressure in Pa.

    The original case determines the template, tolerances and edge policy.
    This is one fixed-geometry transport result, not a joint fixed point.
    Preserve the template's current, boundary and MGRID_FILE settings.
    """
    case = Path(case).resolve(strict=True)
    transport = Path(transport).resolve(strict=True)
    equilibrium = Path(equilibrium).resolve(strict=True)
    out = Path(out)
    config = tomllib.loads(case.read_text())
    eq, tr, policy = (config[k] for k in ("equilibrium", "transport", "pressure"))
    if eq["backend"] not in ("vmec_fixed", "vmec_free") or tr["backend"] != "t3d":
        raise ValueError("Expected a VMEC / T3D case")
    count = policy["grid_points"]
    if type(count) is not int or not 9 <= count <= 100:
        raise ValueError("pressure.grid_points must be an integer in [9, 100]")
    free = eq["backend"] == "vmec_free"
    template = (case.parent / eq["template"]).resolve(strict=True)
    text, nml = vmec._input({"template": template}, free_boundary=free)
    (vmec_free if free else vmec).read_geometry(equilibrium)
    with Dataset(equilibrium) as ds:
        if int(vmec._array(ds, "lasym__logical__")):
            raise ValueError("Expected a stellarator-symmetric WOUT")
        if int(vmec._array(ds, "nfp")) != int(nml.get("nfp", 1)):
            raise ValueError("VMEC field periods differ from template")
        if "phiedge" in nml and not np.isclose(vmec._array(ds, "phi")[-1], nml["phiedge"],
                                               rtol=1e-11, atol=1e-13):
            raise ValueError("VMEC toroidal flux differs from template")
    _check_transport_input(transport)
    state = t3d._read(transport, equilibrium, tr)
    if not state["metrics"]["steady_ok"]:
        raise ValueError("Transport did not reach steady state; no pressure exported")
    s = np.linspace(0., 1., count)
    result = vmec._profile_override(text, s, pressure_target(state, s, policy))
    out.parent.mkdir(parents=True, exist_ok=True)
    with out.open("x", encoding="utf-8") as stream:
        stream.write(result)
    return out
