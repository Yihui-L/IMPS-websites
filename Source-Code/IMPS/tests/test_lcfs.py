import unittest
import numpy as np
from imps.lcfs import boundary_step

class SurfaceStep(unittest.TestCase):
    def test_rigid_shift(self):
        old=dict(xm=np.array([0,1]),xn=np.array([0,0]),rmnc=[[5.,.5]],zmns=[[0.,.5]],aminor=.5,nfp=5)
        new=dict(old,rmnc=[[5.01,.5]])
        np.testing.assert_allclose(boundary_step(old,new),[.01,.02],rtol=1e-11)
        with self.assertRaises(ValueError): boundary_step(old,dict(new,nfp=4))
