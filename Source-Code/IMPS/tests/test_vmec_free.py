"""Targeted tests for prescribed field and free/fixed boundary dispatch."""
import tempfile
import unittest
from pathlib import Path
import numpy as np
from netCDF4 import Dataset
from imps import vmec, vmec_free

def make_grid(p, active=True):
    with Dataset(p,"w") as d:
        for dim,n in (("phi",3),("z",2),("r",2),("label",4),("group",1)):
            d.createDimension(dim,n)
        for k,n in (("nfp",5),("ir",2),("jz",2),("kp",3),("nextcur",1)):
            d.createVariable(k,"i4")[...]=n
        for k,val in (("rmin",2.),("rmax",4.),("zmin",-1.),("zmax",1.)):
            d.createVariable(k,"f8")[...]=val
        d.createVariable("coil_group","S1",("group","label"))[:]=np.array(list(b"ABCD"),"u1").view("S1")[None,:]
        d.createVariable("mgrid_mode","S1",("group",))[:]=np.array([b"S"])
        for k in ("br_001","bp_001","bz_001"):
            d.createVariable(k,"f8",("phi","z","r"))[:]=float(active)

class FreeInputs(unittest.TestCase):
    def test_backend_must_match_indata(self):
        with tempfile.TemporaryDirectory() as tmp:
            p=Path(tmp)/"input.t"
            for flag,want in (("F",False),("T",True)):
                p.write_text(f"&INDATA\n LFREEB={flag}\n/\n")
                vmec._input(dict(template=p),free_boundary=want)
                with self.assertRaisesRegex(ValueError,"fixed boundary|free boundary"):
                    vmec._input(dict(template=p),free_boundary=not want)
    def test_mgrid_consistency(self):
        with tempfile.TemporaryDirectory() as tmp:
            p=Path(tmp)/"grid.nc";make_grid(p)
            base=dict(nfp=5,nzeta=3,extcur=[-45.])
            r=vmec_free._grid_record(p,base)
            self.assertEqual(r["groups"],["ABCD"])
            self.assertEqual(r["max_abs_combined_B_T"],[45.]*3)
            self.assertEqual(vmec_free._grid_record(p,base,r["sha256"])["mode"],"S")
            for change in (dict(nfp=4),dict(nzeta=2),dict(extcur=[np.nan]),dict(extcur=[0.]),dict(extcur=[1.,2.])):
                with self.assertRaises(ValueError):
                    vmec_free._grid_record(p,dict(base,**change))
            with self.assertRaisesRegex(ValueError,"SHA-256"):
                vmec_free._grid_record(p,base,"0"*64)
    def test_vacuum_field_must_exist(self):
        with tempfile.TemporaryDirectory() as tmp:
            p=Path(tmp)/"grid.nc";make_grid(p,False)
            with self.assertRaisesRegex(ValueError,"zero combined"):
                vmec_free._grid_record(p,dict(nfp=5,nzeta=3,extcur=[12.]))
    def test_fixed_wout_never_valid_for_free_backend(self):
        with tempfile.TemporaryDirectory() as tmp:
            p=Path(tmp)/"wout.nc"
            with Dataset(p,"w") as d:
                for k in ("ier_flag","lfreeb__logical__"):
                    d.createVariable(k,"i4")[...]=0
            with self.assertRaisesRegex(ValueError,"wrong boundary"):
                vmec_free.read_geometry(p)
