"""Reproduce upstream T3D-lyh W7-X ReLU WITHOUT a steady-state reinterpretation.

Run from IMPS root:
  python tests/t3d_parity.py
All outputs go to a new validation subdirectory; original T3D is untouched.
"""
import json
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

import numpy as np
from netCDF4 import Dataset

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from imps.t3d import DEFAULT_PYTHON, DEFAULT_TREE, _environment, run_transport

def main():
    validation = ROOT/"validation"; validation.mkdir(exist_ok=True)
    work = Path(tempfile.mkdtemp(prefix="official_w7x_parity_",dir=validation))
    native = work/"native"; native.mkdir()
    src = DEFAULT_TREE/"tests/regression/test-w7x-relu.in"
    geom = DEFAULT_TREE/"tests/data/wout_w7x.nc"
    shutil.copyfile(src,native/"official.in")
    (native/"tests/data").mkdir(parents=True)
    (native/"tests/data/wout_w7x.nc").symlink_to(geom)
    env = _environment(DEFAULT_TREE, native)
    with (native/"run.log").open("w") as out:
        subprocess.run([str(DEFAULT_PYTHON),"-m","t3d","official.in"],cwd=native,env=env,
                       check=True,stdout=out,stderr=subprocess.STDOUT,timeout=300)
    got = run_transport({"template":str(src)},geom,None,work/"wrapped")
    errors = {}
    with Dataset(native/"official.nc") as ref, Dataset(got["artifact"]) as calc:
        assert ref["time/t_diagnostics_valid"][-1] == 1
        np.testing.assert_array_equal(ref["time/t_step_idx"][:],calc["time/t_step_idx"][:])
        np.testing.assert_array_equal(ref["time/t_iter_idx"][:],calc["time/t_iter_idx"][:])
        np.testing.assert_array_equal(ref["time/t"][:],calc["time/t"][:])
        for j,tag in enumerate(ref["species/species_tags"][:]):
            for name,unit in (("n","1e20_m-3"),("T","keV"),("Q_MW","MW"),("Sp_tot_int_MW","MW")):
                key=f"species/{name}_{tag}"
                reference=np.asarray(ref[key][-1]); result=np.asarray(calc[key][-1])
                np.testing.assert_allclose(result,reference,rtol=1e-12,atol=1e-13)
                errors[f"{name}_{tag}_{unit}"] = float(np.abs(reference-result).max())
            np.testing.assert_array_equal(got["n"][j],ref[f"species/n_{tag}"][-1]*1e20)
            np.testing.assert_array_equal(got["T"][j],ref[f"species/T_{tag}"][-1])
    assert not got["metrics"]["steady_ok"],"The short regression is NOT a true transport steady state"
    report={"reference_input":str(src),"reference_wout":str(geom),"max_final_abs_diff":errors,
            "short_horizon_metrics":got["metrics"],"passed":True}
    (work/"report.json").write_text(json.dumps(report,indent=2)+"\n")
    print(work);print(json.dumps(report,indent=2))

if __name__ == "__main__":
    main()
