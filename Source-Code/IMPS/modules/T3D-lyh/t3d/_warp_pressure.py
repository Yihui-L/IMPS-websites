"""NVIDIA Warp CUDA kernels. Imported only for an explicit Warp request."""
import numpy as np
import warp as wp


@wp.kernel(enable_backward=False)
def _faces(D: wp.array2d(dtype=wp.float64),
           indices: wp.array2d(dtype=wp.int32),
           weights: wp.array2d(dtype=wp.float64),
           node: wp.array3d(dtype=wp.float64),
           face: wp.array3d(dtype=wp.float64),
           m: int,
           flux: wp.array3d(dtype=wp.float64)):
    pair, f, col = wp.tid()
    j = pair % m
    dk = wp.float64(0.0)
    interp = wp.float64(0.0)
    for k in range(4):
        r = indices[f, k]
        w = weights[f, k]
        v = -node[j, 0, r]*D[r, col]
        if r == col:
            v += node[j, 1, r]
            if node[j, 2, f] > wp.float64(0.0):
                if k == 1 or k == 2:
                    interp += wp.float64(0.5)
            else:
                interp += w
        dk += w*v
    flux[pair, f, col] = face[pair, 0, f]*dk + face[pair, 1, f]*interp


@wp.kernel(enable_backward=False)
def _divergence(flux: wp.array3d(dtype=wp.float64),
                source: wp.array3d(dtype=wp.float64),
                scale: wp.array(dtype=wp.float64),
                n: int, m: int,
                jac: wp.array2d(dtype=wp.float64)):
    u, v = wp.tid()
    i = u // n
    j = v // n
    row = u % n
    col = v % n
    val = wp.float64(0.0)
    if row < n-1 and col < n-1:
        pair = i*m+j
        val = flux[pair, row, col]
        if row > 0:
            val -= flux[pair, row-1, col]
        val *= scale[row]
        if col == row:
            val -= source[i, j, row]
    jac[u, v] = val


class WarpAssembly:
    """Keep compact operator and work arrays on one GPU across Newton steps."""
    def __init__(self, device, D, indices, weights):
        wp.init()
        if not wp.is_cuda_available():
            raise RuntimeError("grid.jacobian_backend='warp' requires a CUDA GPU")
        self.device = wp.get_device(device)
        if not self.device.is_cuda:
            raise ValueError("Expected a CUDA device")
        self.description = f'Warp {wp.__version__} on {self.device}, {self.device.name} (float64)'
        self.fixed = [wp.array(a, dtype=t, device=self.device) for a, t in
                      ((D, wp.float64), (indices, wp.int32), (weights, wp.float64))]
        self.shape = None

    def assemble(self, node, face, sources, scale):
        m, _, n = node.shape
        data = (node, face, sources, scale)
        if self.shape != (m, n):
            def allocate(shape):
                return wp.empty(shape, dtype=wp.float64, device=self.device)
            self.buffers = [allocate(a.shape) for a in data]
            self.flux = allocate((m*m, n-1, n-1))
            self.jac = allocate((m*n, m*n))
            self.shape = (m, n)
        for dst, src in zip(self.buffers, data):
            dst.assign(np.ascontiguousarray(src))
        wp.launch(_faces, dim=self.flux.shape, inputs=[*self.fixed, *self.buffers[:2], m],
                  outputs=[self.flux], device=self.device)
        wp.launch(_divergence, dim=self.jac.shape, inputs=[self.flux, *self.buffers[2:], n, m],
                  outputs=[self.jac], device=self.device)
        # The host linear solve requires an independent, completed matrix.
        return self.jac.numpy()
