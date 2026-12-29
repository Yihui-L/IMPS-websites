"""FP64 VMEC quadrature for stellarator-symmetric WOUT files."""
import numpy as np
import warp as wp

from t3d.Logbook import info


@wp.kernel(enable_backward=False)
def _basis(m: wp.array(dtype=wp.float64), n: wp.array(dtype=wp.float64),
           theta: wp.array(dtype=wp.float64), phi: wp.array(dtype=wp.float64),
           cosine: wp.array2d(dtype=wp.float64), sine: wp.array2d(dtype=wp.float64)):
    k, a = wp.tid()
    phase = m[k]*theta[a // phi.shape[0]] - n[k]*phi[a % phi.shape[0]]
    cosine[k, a] = wp.cos(phase)
    sine[k, a] = wp.sin(phase)


@wp.kernel(enable_backward=False)
def _elements(m: wp.array(dtype=wp.float64), n: wp.array(dtype=wp.float64),
              rmnc: wp.array2d(dtype=wp.float64), zmns: wp.array2d(dtype=wp.float64),
              cosine: wp.array2d(dtype=wp.float64), sine: wp.array2d(dtype=wp.float64),
              da: wp.array2d(dtype=wp.float64)):
    s, a = wp.tid()
    radius = wp.float64(0.0)
    rt = wp.float64(0.0)
    rp = wp.float64(0.0)
    zt = wp.float64(0.0)
    zp = wp.float64(0.0)
    for k in range(m.shape[0]):
        rs = rmnc[s, k]*sine[k, a]
        zc = zmns[s, k]*cosine[k, a]
        radius += rmnc[s, k]*cosine[k, a]
        rt -= m[k]*rs
        rp += n[k]*rs
        zt += m[k]*zc
        zp -= n[k]*zc
    u = radius*zt
    v = zt*rp-rt*zp
    w = radius*rt
    da[s, a] = wp.sqrt(u*u + v*v + w*w)


def area_elements(vmec, theta, phi):
    wp.init()
    if not wp.is_cuda_available():
        raise RuntimeError("Warp VMEC area integration requires a CUDA GPU")
    device = wp.get_device(vmec.warp_device)
    if not device.is_cuda:
        raise ValueError("Expected a CUDA device")
    info(f"VMEC surface elements: Warp {wp.__version__} on {device} (float64)")
    modes = len(vmec.xm)
    points = len(theta)*len(phi)
    if (vmec.xn.shape != (modes,) or vmec.rmnc.shape != (vmec.ns, modes)
            or vmec.zmns.shape != vmec.rmnc.shape):
        raise ValueError("Inconsistent VMEC Fourier mode dimensions")
    args = [wp.array(np.ascontiguousarray(x, dtype=np.float64), dtype=wp.float64, device=device)
            for x in (vmec.xm, vmec.xn, theta, phi, vmec.rmnc, vmec.zmns)]
    basis = [wp.empty((modes, points), dtype=wp.float64, device=device) for _ in range(2)]
    da = wp.empty((vmec.ns, points), dtype=wp.float64, device=device)
    wp.launch(_basis, dim=basis[0].shape, inputs=args[:4], outputs=basis, device=device)
    wp.launch(_elements, dim=da.shape, inputs=[*args[:2], *args[4:], *basis], outputs=[da], device=device)
    return da.numpy()
