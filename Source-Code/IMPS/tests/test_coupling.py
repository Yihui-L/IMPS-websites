import unittest
import numpy as np
from imps.coupling import J_PER_KEV, pressure_target, profile_distance

class Contract(unittest.TestCase):
    def setUp(self):
        self.rho=np.array([.1,.4,.7])
        self.st=dict(rho=self.rho,species=["H","e"],n=np.full((2,3),1e19),
                     T=np.array([[2.,1.5,1.],[3.,2.,1.]]))
        self.policy=dict(axis="flat_to_first_node",outer="pchip_to_edge",edge_pressure_pa=0.)
    def test_pressure_in_pa_domains_and_all_species(self):
        s=np.r_[0.,self.rho**2,1.]
        np.testing.assert_allclose(pressure_target(self.st,s,self.policy),
                                   J_PER_KEV*1e19*np.array([5,5,3.5,2,0]),atol=1e-10)
    def test_no_silent_relabel(self):
        with self.assertRaises(ValueError):
            profile_distance(self.st,dict(self.st,rho=np.array([.1,.5,.7])))
    def test_reject_mismatch_and_wrong_units_marker(self):
        with self.assertRaises(ValueError):
            pressure_target(dict(self.st,rho=np.array([.1,.4,1.])),np.linspace(0,1,9),self.policy)
        with self.assertRaises(ValueError):
            pressure_target(dict(self.st,T=-self.st["T"]),np.linspace(0,1,9),self.policy)
