# BathyModel — © Katfish Heavy Industries
# Licensed under the GNU GPL version 3; see LICENSE.
"""Split a model into bed-sized tiles with alignment pins."""

import os
from collections import defaultdict

import numpy as np

from .export import mesh_check, write_stl


def _hemisphere_tris(cx, cy, cz, radius, n=8, direction=None, pointing_up=True):
    """
    Return (N,3,3) float32 triangles for a hemisphere pin.
    direction: unit vector the pin protrudes along. If None, uses Z axis
               (pointing_up controls +Z or -Z).
    """
    if direction is None:
        direction = np.array([0., 0., 1. if pointing_up else -1.])
    else:
        direction = np.array(direction, dtype=float)
        direction = direction / np.linalg.norm(direction)

    centre = np.array([cx, cy, cz], dtype=float)

    # Build orthonormal basis around direction
    ref = np.array([0., 0., 1.]) if abs(direction[2]) < 0.9 else np.array([1., 0., 0.])
    u = np.cross(direction, ref); u /= np.linalg.norm(u)
    v = np.cross(direction, u)

    tris = []
    for i in range(n):
        a0 = 2 * np.pi * i / n
        a1 = 2 * np.pi * (i + 1) / n
        for j in range(n // 2):
            p0 = np.pi / 2 * j       / (n // 2)
            p1 = np.pi / 2 * (j + 1) / (n // 2)
            def pt(a, p, _d=direction, _u=u, _v=v, _c=centre, _r=radius):
                return _c + _r * (np.sin(p) * _d +
                                  np.cos(p) * (np.cos(a) * _u + np.sin(a) * _v))
            tris.append([pt(a0, p0), pt(a1, p0), pt(a1, p1)])
            tris.append([pt(a0, p0), pt(a1, p1), pt(a0, p1)])
    return np.array(tris, dtype=np.float32)


def _clip_tri(tri, axis, value):
    """
    Clip one triangle against an axis-aligned plane (axis coord = value).
    left  = coord <= value,  right = coord > value.
    Returns (left_tris, right_tris, edge_segment_or_None).
    Preserves original winding order in sub-triangles.
    """
    d = tri[:, axis] - value
    # Treat on-plane vertices as left
    d[np.abs(d) < 1e-6] = 0.0
    is_right = d > 0

    n_right = is_right.sum()
    if n_right == 0:
        return [tri.copy()], [], None
    if n_right == 3:
        return [], [tri.copy()], None

    # Walk vertices in order, collect intersection points
    left_seq, right_seq, edge_pts = [], [], []
    for i in range(3):
        j = (i + 1) % 3
        v = tri[i].astype(np.float32)
        (right_seq if is_right[i] else left_seq).append(v)
        # Edge i→j crosses the plane?
        if is_right[i] != is_right[j] and abs(d[i] - d[j]) > 1e-10:
            t = d[i] / (d[i] - d[j])
            p = (tri[i] + t * (tri[j] - tri[i])).astype(np.float32)
            left_seq.append(p)
            right_seq.append(p)
            edge_pts.append(p)

    def fan(pts):
        if len(pts) < 3:
            return []
        tris_out = []
        for k in range(1, len(pts) - 1):
            tris_out.append(np.array([pts[0], pts[k], pts[k + 1]], dtype=np.float32))
        return tris_out

    edge = (edge_pts[0], edge_pts[1]) if len(edge_pts) == 2 else None
    return fan(left_seq), fan(right_seq), edge


def _build_cap_tris(edge_segments, axis, outward_positive):
    """
    Build a flat cap face from the edge segments produced by clipping.
    edge_segments : list of (p0, p1) point pairs lying on the cut plane.
    axis           : 0=X or 1=Y — the normal axis of the cut plane.
    outward_positive : True → normal points in +axis direction (left tile cap).
    """
    if not edge_segments:
        return []

    # Chain segments into loops using proximity matching
    tol = 0.02   # mm
    def key(p):
        return tuple(np.round(np.array(p, dtype=float) / tol).astype(int))

    adj = defaultdict(list)
    pts  = {}
    for p0, p1 in edge_segments:
        k0, k1 = key(p0), key(p1)
        pts[k0] = np.array(p0, dtype=np.float32)
        pts[k1] = np.array(p1, dtype=np.float32)
        adj[k0].append(k1)
        adj[k1].append(k0)

    remaining = set(pts.keys())
    loops = []
    while remaining:
        start = next(iter(remaining))
        loop  = [start]
        remaining.discard(start)
        prev, curr = None, start
        for _ in range(len(pts) + 2):
            nbrs = [n for n in adj[curr] if n != prev]
            unvisited = [n for n in nbrs if n in remaining]
            if unvisited:
                nxt = unvisited[0]
            elif start in nbrs and len(loop) >= 3:
                break
            else:
                break
            loop.append(nxt)
            remaining.discard(nxt)
            prev, curr = curr, nxt
        if len(loop) >= 3:
            loops.append([pts[k] for k in loop])

    cap_tris = []
    for loop_pts in loops:
        arr = np.array(loop_pts, dtype=np.float32)
        cx  = arr[:, 0].mean(); cy = arr[:, 1].mean(); cz = arr[:, 2].mean()
        centre = np.array([cx, cy, cz], dtype=np.float32)
        n = len(arr)
        for i in range(n):
            a, b = arr[i], arr[(i + 1) % n]
            cross = np.cross(b - a, centre - a)
            if (cross[axis] > 0) == outward_positive:
                cap_tris.append(np.array([a, b, centre], dtype=np.float32))
            else:
                cap_tris.append(np.array([a, centre, b], dtype=np.float32))
    return cap_tris


def _clip_mesh_at_plane(tris, axis, value):
    """
    Clip the mesh at an axis-aligned plane.
    Returns (left_tris, right_tris) both as (N,3,3) float32 arrays.
    Each half includes a flat cap face closing the cut.
    """
    left_list, right_list, edge_segs = [], [], []
    for tri in tris:
        lt, rt, edge = _clip_tri(tri, axis, value)
        left_list.extend(lt)
        right_list.extend(rt)
        if edge is not None:
            edge_segs.append(edge)

    left_list.extend (_build_cap_tris(edge_segs, axis, outward_positive=True))
    right_list.extend(_build_cap_tris(edge_segs, axis, outward_positive=False))

    def to_arr(lst):
        return np.array(lst, dtype=np.float32) if lst else np.zeros((0, 3, 3), dtype=np.float32)
    return to_arr(left_list), to_arr(right_list)


def tile_model(all_tris, out_file, xn_max, yn_max,
                tile_mm=190.0, pin_diameter_mm=3.0, add_pins=True,
                log=print):
    """
    Divide the model into tiles with clean flat mating faces.

    Each tile boundary is a true mesh clip — crossing triangles are split at
    the plane and each half receives a flat cap face. Adjacent tiles therefore
    have perfectly matching flat faces and can be assembled after printing.

    Alignment pins protrude perpendicular to the mating face (not upward).
    Pin on the tile with the higher index; socket on the lower-index neighbour.
    """
    n_cols = max(1, int(np.ceil(xn_max / tile_mm)))
    n_rows = max(1, int(np.ceil(yn_max / tile_mm)))

    if n_cols == 1 and n_rows == 1:
        log("  " + mesh_check(all_tris))
        write_stl(all_tris.astype(np.float32), out_file)
        return [out_file]

    stem, ext = os.path.splitext(out_file)
    log(f"  Tiling: {n_rows}×{n_cols} tiles  ({tile_mm:.0f}mm, flat cuts)")

    # ── Cut into column strips along X ────────────────────────────────────────
    col_meshes = []
    remainder  = all_tris.astype(np.float32)
    for col in range(1, n_cols):
        left, remainder = _clip_mesh_at_plane(remainder, axis=0, value=col * tile_mm)
        col_meshes.append(left)
    col_meshes.append(remainder)

    pin_r     = pin_diameter_mm / 2.0
    out_paths = []

    for col_idx, col_mesh in enumerate(col_meshes):
        # ── Cut column strip into row tiles along Y ───────────────────────────
        row_meshes = []
        remainder  = col_mesh
        for row in range(1, n_rows):
            bottom, remainder = _clip_mesh_at_plane(remainder, axis=1, value=row * tile_mm)
            row_meshes.append(bottom)
        row_meshes.append(remainder)

        for row_idx, tile_mesh in enumerate(row_meshes):
            if not tile_mesh.size:
                continue

            # ── Alignment pins on mating faces ────────────────────────────────
            if add_pins and pin_r > 0:
                pin_list = []
                z_mid = (tile_mesh[:, :, 2].min() + tile_mesh[:, :, 2].max()) / 2.0

                # Right face (+X): pin protrudes in +X
                if col_idx < n_cols - 1:
                    pin_list.append(_hemisphere_tris(
                        (col_idx + 1) * tile_mm, (row_idx + 0.5) * tile_mm, z_mid,
                        pin_r, direction=[1, 0, 0]))
                # Left face (-X): socket protrudes in -X
                if col_idx > 0:
                    pin_list.append(_hemisphere_tris(
                        col_idx * tile_mm, (row_idx + 0.5) * tile_mm, z_mid,
                        pin_r, direction=[-1, 0, 0]))
                # Top face (+Y): pin protrudes in +Y
                if row_idx < n_rows - 1:
                    pin_list.append(_hemisphere_tris(
                        (col_idx + 0.5) * tile_mm, (row_idx + 1) * tile_mm, z_mid,
                        pin_r, direction=[0, 1, 0]))
                # Bottom face (-Y): socket protrudes in -Y
                if row_idx > 0:
                    pin_list.append(_hemisphere_tris(
                        (col_idx + 0.5) * tile_mm, row_idx * tile_mm, z_mid,
                        pin_r, direction=[0, -1, 0]))

                if pin_list:
                    tile_mesh = np.vstack([tile_mesh] + pin_list)

            tile_path = f"{stem}_tile_{row_idx+1}_{col_idx+1}{ext}"
            write_stl(tile_mesh.astype(np.float32), tile_path)
            log(f"    Tile [{row_idx+1},{col_idx+1}]: {len(tile_mesh):,} triangles → "
                f"{os.path.basename(tile_path)}")
            log("      " + mesh_check(tile_mesh.astype(np.float32)))
            out_paths.append(tile_path)

    return out_paths
