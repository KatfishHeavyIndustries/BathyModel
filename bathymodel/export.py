# BathyModel — © Katfish Heavy Industries
# Licensed under the GNU GPL version 3; see LICENSE.
"""STL output."""

import struct

import numpy as np


def write_stl(tri_array, path):
    """Write binary STL from (N,3,3) float32 array. Header exactly 80 bytes."""
    assert tri_array.ndim == 3 and tri_array.shape[1:] == (3, 3)
    n_tris = len(tri_array)
    p0, p1, p2 = tri_array[:, 0], tri_array[:, 1], tri_array[:, 2]
    norms = np.cross(p1 - p0, p2 - p0).astype(np.float32)
    mag   = np.linalg.norm(norms, axis=1, keepdims=True)
    mag[mag == 0] = 1.0
    norms /= mag
    record = np.zeros(n_tris, dtype=[
        ('normal', np.float32, (3,)),
        ('v0',     np.float32, (3,)),
        ('v1',     np.float32, (3,)),
        ('v2',     np.float32, (3,)),
        ('attr',   np.uint16),
    ])
    record['normal'] = norms
    record['v0']     = p0
    record['v1']     = p1
    record['v2']     = p2
    hdr = b"BathyModel output".ljust(80, b'\x00')[:80]
    with open(path, 'wb') as f:
        f.write(hdr)
        f.write(struct.pack('<I', n_tris))
        f.write(record.tobytes())
