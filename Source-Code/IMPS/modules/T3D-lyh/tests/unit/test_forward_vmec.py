"""Test area and metric against the original Cartesian surface integral."""
from pathlib import Path
import os
import unittest

import numpy as np

from t3d.geometry_models.VMEC import VmecReader


class TestFourierAreas(unittest.TestCase):
    def check(self, device):
        a = VmecReader(Path(__file__).resolve().parents[1]/'data/wout_w7x.nc', warp_device=device)
        nt, np_ = 31, 42
        a.compute_area_grad_rho(N_theta=nt, N_phi=np_)
        t = 2.*np.pi*np.arange(nt)/nt
        p = 2.*np.pi*np.arange(np_)/(a.nfp*np_)
        m, n = a.xm[:, None, None], a.xn[:, None, None]
        phase = m*t[None, :, None] - n*p[None, None, :]
        cos, sin = np.cos(phase), np.sin(phase)
        for j in (0, 1, a.ns//2, a.ns-1):
            r, z = a.rmnc[j, :, None, None], a.zmns[j, :, None, None]
            R = (r*cos).sum(axis=0)
            Rt, Rp = (-r*m*sin).sum(axis=0), (r*n*sin).sum(axis=0)
            Zt, Zp = (z*m*cos).sum(axis=0), (-z*n*cos).sum(axis=0)
            dt = np.stack([Rt*np.cos(p), Rt*np.sin(p), Zt], axis=-1)
            dp = np.stack([Rp*np.cos(p)-R*np.sin(p), Rp*np.sin(p)+R*np.cos(p), Zp], axis=-1)
            expected = np.mean(np.linalg.norm(np.cross(dt, dp), axis=-1))*(2.*np.pi)**2
            np.testing.assert_allclose(a.area[j], expected, atol=2e-12, rtol=2e-13)
            if j:
                np.testing.assert_allclose(a.grad_rho[j], expected/a.dVdrho[j], rtol=2e-13)

    def test_numpy(self):
        self.check(None)

    @unittest.skipUnless(os.getenv('T3D_TEST_WARP') == '1', 'Set T3D_TEST_WARP=1 on a CUDA host')
    def test_warp(self):
        self.check('cuda:0')
