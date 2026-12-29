import importlib.util
from pathlib import Path
import tempfile
import unittest
import numpy as np


spec=importlib.util.spec_from_file_location("imps_free_audit",Path(__file__).resolve().parents[1]/"tools"/"verify_free_run.py")
audit=importlib.util.module_from_spec(spec);spec.loader.exec_module(audit)


class SectionMetric(unittest.TestCase):
    def test_translation_and_label_rotation(self):
        t=2*np.pi*np.arange(128)/128
        circle=np.stack([5+.6*np.cos(t),.6*np.sin(t)],axis=-1)[None,:,:]
        shifted=circle+np.array([.009,0.])
        m=audit.shape_change(circle,shifted)
        self.assertAlmostEqual(m["sampled_cross_section_distance_m"],.009,places=12)
        m=audit.shape_change(circle,np.roll(circle,7,axis=1))
        self.assertLess(m["sampled_cross_section_distance_m"],1e-12)
        self.assertGreater(m["max_same_vmec_angles_RZ_displacement_m"],.1)

    def test_native_xn_multiplicity(self):
        eq=dict(nfp=5,xm=np.array([0.,0.,1.]),xn=np.array([0.,5.,0.]),
                rmnc=np.array([5.,.1,.6]),zmns=np.array([0.,0.,.6]))
        a=audit.edge_contours(eq,4,8)
        np.testing.assert_allclose(a[:,0,0],[5.7,5.6,5.5,5.6],atol=1e-14)

    def test_fail_missing_or_incomplete(self):
        with tempfile.TemporaryDirectory() as tmp:
            p=Path(tmp);(p/"result.json").write_text('{"status":"failed"}')
            with self.assertRaisesRegex(ValueError,"completed coupled"):
                audit.verify(p)
