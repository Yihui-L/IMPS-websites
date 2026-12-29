"""Small test doubles exercise controller decisions; not a physics benchmark."""
import json
import tempfile
import unittest
from pathlib import Path
import numpy as np
from imps.workflow import execute

CASE="""[workflow]
max_iterations=3
pressure_relaxation=1.0
pressure_rtol=0.00001
profile_rtol=0.00001
geometry_rtol=0.00001
[pressure]
axis="flat_to_first_node"
outer="pchip_to_edge"
edge_pressure_pa=0
grid_points=33
[equilibrium]
backend="vmec_fixed"
[transport]
backend="t3d"
"""
class Simple:
    def __init__(self,steady=True):
        self.paths=[];self.steady=steady;self.states={}
    def _save(self,d,p):
        path=d/"wout.dat"; np.savetxt(path,p); self.states[path]=np.array(p)
        return path
    def initial_equilibrium(self,c,d):
        return self._save(d,np.zeros(33))
    def run_equilibrium(self,c,s,p,d):
        return self._save(d,p)
    def read_geometry(self,path):
        p=self.states[path]
        return dict(s=np.linspace(0,1,len(p)),p_pa=p,volume=1+p/1000,iota=np.ones_like(p))
    def run_transport(self,c,g,warm,d):
        self.paths.append(g)
        return dict(n=np.ones((1,3))*1e19,T=np.array([[2.,1.5,1.]]),rho=np.array([.1,.4,.7]),species=["H"],
                    metrics={"steady_ok":self.steady})

class Driver(unittest.TestCase):
    def run_case(self,base,case,b,**kw):
        ini=base/"model.toml";ini.write_text(case)
        return execute(ini,base/"run",backends=(b,b),**kw)
    def test_feedback_and_consistent_final_pair(self):
        with tempfile.TemporaryDirectory() as tmp:
            b=Simple(); r=self.run_case(Path(tmp),CASE,b)
            m=json.loads((r/"result.json").read_text())
            self.assertEqual(m["updates"],2)
            self.assertEqual(Path(m["equilibrium"]),b.paths[-1])
            self.assertEqual(len(set(b.paths)),3)
            self.assertEqual(m["last"]["pressure_defect"],0.)
    def test_stalled_and_nonsteady_are_not_converged(self):
        for steady,config in [(False,CASE),(True,CASE.replace("pressure_relaxation=1.0","pressure_relaxation=0.000001"))]:
            with self.subTest(steady=steady), tempfile.TemporaryDirectory() as tmp:
                base=Path(tmp);b=Simple(steady)
                with self.assertRaises(RuntimeError):
                    self.run_case(base,config,b)
                self.assertEqual(json.loads((base/"run/result.json").read_text())["status"],"failed")
    def test_fixed_mode_only_one_transport(self):
        with tempfile.TemporaryDirectory() as tmp:
            b=Simple(); r=self.run_case(Path(tmp),CASE,b,frozen=True)
            self.assertEqual(len(b.paths),1)
            self.assertEqual(json.loads((r/"result.json").read_text())["status"],"fixed_geometry_only")
