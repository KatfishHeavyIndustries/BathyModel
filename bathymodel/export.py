# BathyModel — © Katfish Heavy Industries
# Licensed under the GNU GPL version 3 or later, with an additional permission
# under section 7 for Microsoft's runtime libraries; see NOTICE.txt and LICENSE.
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


def open_edge_count(tri_array):
    """
    Number of edges where the surface is not closed; 0 means watertight.
    Matches exact coordinates, as a slicer does, and also counts faces that
    are wound against their neighbours.
    """
    _, ids = np.unique(tri_array.reshape(-1, 3), axis=0, return_inverse=True)
    f = ids.reshape(-1, 3)
    a, b = f.ravel(), np.roll(f, -1, axis=1).ravel()
    key  = np.minimum(a, b).astype(np.int64) * (int(f.max()) + 1) + np.maximum(a, b)
    _, edge = np.unique(key, return_inverse=True)
    balance = np.bincount(edge.ravel(), weights=np.sign(b - a))
    return int(np.count_nonzero(balance))


def mesh_check(tri_array):
    """One-line watertightness report for the log."""
    n_open = open_edge_count(tri_array)
    if n_open == 0:
        return "Mesh check: watertight"
    return f"⚠  Mesh check: {n_open:,} open edges — repair in your slicer before printing"
