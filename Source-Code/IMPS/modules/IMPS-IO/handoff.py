"""Export the last, verified pair. Acceptance by an optimizer is a separate step."""
import json
from pathlib import Path
import shutil
import tomllib

from netCDF4 import Dataset
import numpy as np

from imps import vmec, vmec_free
from imps.coupling import distance, pressure_target
from imps.records import digest, json_file


def export_candidate(run: Path, out: Path):
    run = run.resolve(strict=True)
    result = json.loads((run / "result.json").read_text())
    if result["status"] != "converged":
        raise ValueError("only a converged equilibrium–transport run can be exported")
    case = run / "case.toml"
    if digest(case) != json.loads((run / "inputs.json").read_text())["case_sha256"]:
        raise ValueError("case changed after launch")
    config = tomllib.loads(case.read_text())
    spec, k, last = config["workflow"], result["updates"], result["last"]
    free = config["equilibrium"]["backend"] == "vmec_free"
    if k < 1 or k != last["k"] or last["transport_steady"] is not True or free == result["fixed_boundary"]:
        raise ValueError("inconsistent convergence record")
    checks = {"pressure_defect": "pressure_rtol", "profile_change": "profile_rtol",
              "incoming_geometry_change": "geometry_rtol"}
    if free:
        checks["lcfs_label_shift_over_a"] = "geometry_rtol"
    for metric, tol in checks.items():
        if not 0 <= last[metric] <= spec[tol]:
            raise ValueError(f"failed final check: {metric}")

    # Use local files, not absolute paths from the machine that ran IMPS.
    folder = run / f"iter_{k-1:03d}" / "equilibrium_update"
    eq = folder / "wout_imps.nc"
    state = run / f"iter_{k:03d}" / "state.nc"
    if (digest(eq) != result["geometry_sha256"] or digest(state) != result["state_sha256"]
            or digest(folder / "input.imps") != result["vmec_input_sha256"]):
        raise ValueError("equilibrium or profiles changed after convergence")
    (vmec_free if free else vmec).read_geometry(eq)
    with Dataset(state) as ds:
        if ds.geometry_sha256 != result["geometry_sha256"] or ds.coupling_iteration != k:
            raise ValueError("state and WOUT do not describe the same iteration")
        s = ds["s"][:]
        p = ds["equilibrium_input_pressure"][:]
        target = ds["transport_target_pressure"][:]
        profiles = dict(n=ds["density"][:], T=ds["temperature"][:],
                        rho=ds["rho"][:], species=ds["species"][:])
        np.testing.assert_allclose(pressure_target(profiles, s, config["pressure"]), target,
                                   atol=1e-8, rtol=1e-12)
        if distance(target, p, 1.0) > spec["pressure_rtol"]:
            raise ValueError("pressure is not self-consistent")

    external = {}
    if free:
        if digest(folder / "external_field.json") != result["external_field_sha256"]:
            raise ValueError("external field record changed after convergence")
        field = json.loads((folder / "external_field.json").read_text())
        external["coils.nc"] = field["sha256"]
    out.mkdir(parents=True, exist_ok=False)
    files = {"state.nc": state, "wout.nc": eq, "input.imps": folder / "input.imps"}
    for name, src in files.items():
        shutil.copyfile(src, out / name)
    np.savetxt(out / "pressure.csv", np.column_stack((s, np.sqrt(s), p, target)),
               delimiter=",", comments="", header="s,rho,p_input_Pa,p_target_Pa")
    hashes = {name: digest(out / name) for name in (*files, "pressure.csv")}
    if (hashes["wout.nc"] != result["geometry_sha256"] or hashes["state.nc"] != result["state_sha256"]
            or hashes["input.imps"] != result["vmec_input_sha256"]):
        raise ValueError("source changed during export")
    # The manifest is the completion marker; consumers must check its hashes.
    json_file(out / "manifest.json", dict(schema="imps.candidate.v1", files_sha256=hashes,
              external_sha256=external, case_sha256=digest(case), iteration=k,
              equilibrium_backend=result["equilibrium_backend"], inner_status="converged",
              optimization_status="not_evaluated", last=last))
    return out / "manifest.json"
