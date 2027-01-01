# BathyModel — © Katfish Heavy Industries
# Licensed under the GNU GPL version 3 or later, with an additional permission
# under section 7 for Microsoft's runtime libraries; see NOTICE.txt and LICENSE.
"""Close the seafloor surface into a watertight solid and recess the markings."""

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components

_MARK_OVERLAP_MM = 0.01   # joins label pixels that only touch at a corner
_EDGE_MARGIN_MM  = 1.0    # keeps markings from breaking through the side walls


def manifold3d():
    try:
        import manifold3d
    except ImportError:
        raise ImportError(
            "manifold3d is required to build the model.\n"
            "Install it with:  pip install manifold3d"
        )
    return manifold3d


def _edge_topology(faces):
    """
    Work out how triangles connect. faces is (N,3), consistently wound.

    Returns (corner_ids, open_edges):
      corner_ids : (N,3) output vertex per triangle corner. Triangles that share
                   an edge share vertices; parts of the surface that only touch
                   at a single point get a copy each, so walls never tangle there.
      open_edges : (M,2) output vertices of edges with a triangle on one side only,
                   in that triangle's direction.
    """
    n_corners = faces.size
    corner = np.arange(n_corners).reshape(-1, 3)
    start, end = corner.ravel(), np.roll(corner, -1, axis=1).ravel()
    v0, v1 = faces.ravel()[start].astype(np.int64), faces.ravel()[end].astype(np.int64)
    n = int(faces.max()) + 1
    key, opposite = v0 * n + v1, v1 * n + v0

    order = np.argsort(key)
    if (np.diff(key[order]) == 0).any():
        raise ValueError("Triangulation is inconsistent: an edge has two triangles "
                         "on the same side.")
    pos     = np.minimum(np.searchsorted(key, opposite, sorter=order), len(key) - 1)
    partner = order[pos]
    shared  = key[partner] == opposite

    # A shared edge joins the matching corners of its two triangles
    rows = np.concatenate([start[shared], end[shared]])
    cols = np.concatenate([end[partner[shared]], start[partner[shared]]])
    graph = coo_matrix((np.ones(len(rows), dtype=np.int8), (rows, cols)),
                       shape=(n_corners, n_corners))
    _, ids = connected_components(graph, directed=False)
    return ids.reshape(-1, 3), np.column_stack([ids[start[~shared]], ids[end[~shared]]])


def surface_outline(good):
    """(M,2) point indices of the surface's open edges, holes included."""
    e = np.sort(np.vstack([good[:, [0, 1]], good[:, [1, 2]], good[:, [2, 0]]]), axis=1)
    edges, count = np.unique(e, axis=0, return_counts=True)
    return edges[count == 1]


def build_solid(pts, good):
    """
    Extrude the triangulated surface down to z = 0.

    The base is a flat copy of the surface triangles and each open edge gets a
    wall, so every face meets its neighbours exactly and the result is closed.
    good must be wound consistently, as Delaunay triangles are.
    """
    m3 = manifold3d()
    a, b, c = (np.column_stack([pts.xn, pts.yn])[good[:, k]] for k in range(3))
    twice_area = ((b[:, 0] - a[:, 0]) * (c[:, 1] - a[:, 1])
                  - (b[:, 1] - a[:, 1]) * (c[:, 0] - a[:, 0]))
    # Judge the surface as a whole: rounding gives slivers a meaningless sign, and
    # turning one on its own would break it away from its neighbours
    if twice_area.sum() < 0:
        good = good[:, [0, 2, 1]]

    top, open_edges = _edge_topology(good)
    n_verts = top.max() + 1
    source  = np.empty(n_verts, dtype=np.int64)
    source[top.ravel()] = good.ravel()
    x, y, z = pts.xn[source], pts.yn[source], pts.zn[source]

    p, q  = open_edges.T
    verts = np.vstack([np.column_stack([x, y, z]),
                       np.column_stack([x, y, np.zeros(n_verts)])])
    faces = np.vstack([top,
                       top[:, ::-1] + n_verts,
                       np.column_stack([q, p, p + n_verts]),
                       np.column_stack([q, p + n_verts, q + n_verts])])
    solid = m3.Manifold(m3.Mesh64(verts, faces.astype(np.uint64)))
    if solid.status() != m3.Error.NoError:
        raise ValueError(f"Could not build a closed solid ({solid.status().name}).")
    return solid


def recess_cells(solid, cells, cell_mm, recess_mm):
    """Cut a set of (col, row) cells into the underside, clear of the side walls."""
    if not cells or recess_mm <= 0:
        return solid
    m3 = manifold3d()
    # One rectangle per unbroken run of cells in a row
    c, r  = np.array(sorted(cells, key=lambda cell: (cell[1], cell[0]))).T
    new   = np.ones(len(c), dtype=bool)
    new[1:] = (r[1:] != r[:-1]) | (c[1:] != c[:-1] + 1)
    first = np.flatnonzero(new)
    last  = np.append(first[1:], len(c)) - 1
    o     = _MARK_OVERLAP_MM
    rects = [m3.CrossSection.square((float((c1 - c0 + 1) * cell_mm + 2 * o),
                                     float(cell_mm + 2 * o)))
             .translate((float(c0 * cell_mm - o), float(row * cell_mm - o)))
             for c0, c1, row in zip(c[first], c[last], r[first])]
    marks = m3.CrossSection.batch_boolean(rects, m3.OpType.Add)
    marks = marks ^ solid.slice(0.0).offset(-_EDGE_MARGIN_MM, m3.JoinType.Round)
    if marks.is_empty():
        return solid
    # Start below the base so the cut never leaves a zero-thickness skin
    return solid - marks.extrude(recess_mm + 1.0).translate((0.0, 0.0, -1.0))


def solid_triangles(solid):
    """(N,3,3) float32 triangles ready for STL."""
    mesh = solid.to_mesh64()
    tris = mesh.vert_properties[:, :3].astype(np.float32)[mesh.tri_verts.astype(np.int64)]
    # Vertices closer than float32 can tell apart leave empty slivers; drop them
    same = [(tris[:, i] == tris[:, (i + 1) % 3]).all(axis=1) for i in range(3)]
    return tris[~(same[0] | same[1] | same[2])]
