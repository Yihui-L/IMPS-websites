"""Small file contracts; no executable or optimizer needed."""
import json
import runpy
import tempfile
import tomllib
import unittest
from pathlib import Path

import h5py

root = Path(__file__).resolve().parents[1]
io_dir = root / "modules/IMPS-IO"
geometry = runpy.run_path(str(io_dir / "geometry.py"))["prepare_geometry"]
export = runpy.run_path(str(io_dir / "handoff.py"))["export_candidate"]


class Transfers(unittest.TestCase):
    def test_native_desc_and_modular_template(self):
        with tempfile.TemporaryDirectory() as tmp:
            src = root / "modules/T3D-lyh/tests/regression/modular-w7x-relu.in"
            h5, out = Path(tmp) / "eq.h5", Path(tmp) / "next.in"
            with h5py.File(h5, "w") as f:
                f["__class__"] = "desc.equilibrium.equilibrium.EquilibriaFamily"
                f.create_group("_equilibria/0")
                f.create_group("_equilibria/1")
            with self.assertRaises(ValueError):
                geometry(h5, src, out, 2)
            self.assertFalse(out.exists())
            geometry(h5, src, out)
            updated = tomllib.loads(out.read_text())
            geo = updated["framework"]["geometry"]
            self.assertEqual(geo["desc_index"], 1)
            self.assertEqual(geo["geo_option"], "desc")
            self.assertFalse(geo["evolve_equilibrium"])
            self.assertEqual(updated["flux"], tomllib.loads(src.read_text())["flux"])
            with self.assertRaises(FileExistsError):
                geometry(h5, src, out)

    def test_nonconverged_and_fixed_geometry_cannot_be_exported(self):
        with tempfile.TemporaryDirectory() as tmp:
            run, out = Path(tmp), Path(tmp) / "export"
            for status in ("failed", "fixed_geometry_only"):
                (run / "result.json").write_text(json.dumps({"status": status}))
                with self.assertRaisesRegex(ValueError, "converged"):
                    export(run, out)
                self.assertFalse(out.exists())
