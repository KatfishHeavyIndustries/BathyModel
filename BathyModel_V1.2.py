#!/usr/bin/env python3
"""
BathyModel v1.2
Facility-scale bathymetric survey to 3D-printable STL converter.

Copyright (C) 2026 Katfish Heavy Industries

This program is free software: you can redistribute it and/or modify
it under the terms of the GNU General Public License as published by
the Free Software Foundation, either version 3 of the License, or
(at your option) any later version.

This program is distributed in the hope that it will be useful,
but WITHOUT ANY WARRANTY; without even the implied warranty of
MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
GNU General Public License for more details.

You should have received a copy of the GNU General Public License
along with this program. If not, see <https://www.gnu.org/licenses/>.

Design: Katfish

Optimised for facility-level surveys (individual piers, berths, slips).
Not intended for portfolio or city-scale datasets.

Usage (CLI):
    python BathyModel.py input.xyz "Label Text" output.stl [nominal_spacing_ft]

Usage (GUI):
    python BathyModel.py

Dependencies:
    pip install numpy scipy pillow pypdf h5py rasterio
"""

__version__ = "1.2"
__author__  = "Katfish Heavy Industries"
__license__ = "GPL-3.0"

# BathyModel — © Katfish Heavy Industries
# This program is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, version 3.
# https://www.gnu.org/licenses/gpl-3.0.en.html

import sys
import os
import re
import json
import struct
import threading
import datetime
import numpy as np
from scipy.spatial import Delaunay, KDTree
from collections import defaultdict
from PIL import Image, ImageDraw, ImageFont

# ── embedded icon (base64) ───────────────────────────────────────────────────
_ICON_B64 = "AAABAAEAEBAAAAAAIAB5AwAAFgAAAIlQTkcNChoKAAAADUlIRFIAAAAQAAAAEAgGAAAAH/P/YQAAA0BJREFUeJxdk1FMW2Ucxc/3fe0tt6XdljFHTBSLsAzHOgtOYE0fZLIsPPC23gfiWEhcyMgeTZxmybKYTHxtXGcXEvukK5psRs3MIspkJbJ0DwIPQtc61pYsA1JvKXCv/b6/DwLBnafzcH4nOQ+HYUvJZFJEIhEJABcvXDj9akNDj67rTUIImKaZyReL96LR6N0XszswAIyMjISTX32depRO0/LzZbIti0zTpJWVFXo4PU3fjn2Tunzpcng3s2M+u3bt7M0v4iqfz9PS0pIqFArVhYUFSUQyl8tV19bW1NzsHI0lk+qTq1fPbrPcMAw5ODjY9e6pUwlJCjMzMzIej7NMJiNisRi3bZsnEgmRyWTYne/uyKbmZrzT3Z0YPn++yzAMyYnI8fbx49FgWxv27N2risWiKJVKCIVCUEpBCAFd1+F0OiGEEC6XS50IhfBme3uUiBx8eGjoZCAQaAegXJom0uk06uvrIYSAZVmQUkJKCSICANi2LQCoo4FA+/DQ0Enu9zf2+v1+AkCapmFychKdnZ0AACEENE1DbW3tTsGW6DW/nxr8jb281udtdHs8DAArl8soFAro6OgAAKyursIwDIyOjsLr9UJKCcYYADCPx8N8Pm8j313rdDrBOYdpmgAAXdfR39+PYDAI27bB+f/iAABumuVspVL5b0KNjjeOHMGvExOQBGi6G319fTgWDGLTsgDOUVUEAFSpVMg0y1n+JJf9cTGXZQAYXzfRHQ7hj0dpCAa4/lkHlA21vgYHZ3BULexzEACwxVyWPf0r9wP//MaNn6dn/0yPl8C/L3vkK2+FYcKJsfllpA/34npe4LFyw5KElQPNiC175C+rxH+fm09HY7FxBsbQ8P6VLtHzXqrEdXpZk2qzsi5K5IAkYH/dfpSKeRw6uA9P/96QVV8drzGfM2s8eaJ48+Mpx5lbt8RYJDIV8PkGeKD7S1V3WLj1TXJXLaWqVeZ2ADUHXyLT6eLuA3sEe/aExMOfBnLxj6bObP9h2xw9dynccn0i1Xp7kYL3N6ntQZWCv9kUnNig1tuL1BK7n2o590F4N8N2XVJg66KHBj48Ta+39jDd18QByA0zwx7P3ptPfHr3xey/lGST0byGBlMAAAAASUVORK5CYII="
# ─────────────────────────────────────────────────────────────────────────────

# ── parameters ────────────────────────────────────────────────────────────────
BASE_MM     = 5.0    # flat base thickness under deepest survey point (mm)
MAX_DIM_MM  = 200.0  # maximum XY footprint dimension (mm)
Z_EXAG      = 3.0    # vertical exaggeration
EDGE_FACTOR = 3.0    # edge-length filter multiplier × nominal spacing
RECESS_MM   = 1.5    # label recess depth into the base (mm)
CELL_MM     = 1.0    # bottom-face grid cell size (mm)
FONT_PT     = 14     # label font size (pt) — DejaVu Sans Bold
# ─────────────────────────────────────────────────────────────────────────────


# ══════════════════════════════════════════════════════════════════════════════
#  CORE PIPELINE
# ══════════════════════════════════════════════════════════════════════════════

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

    from collections import defaultdict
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


def _tile_model(all_tris, out_file, xn_max, yn_max,
                tile_mm=190.0, pin_diameter_mm=3.0, add_pins=True,
                log=print):
    """
    Feature 8: Divide the model into tiles with clean flat mating faces.

    Each tile boundary is a true mesh clip — crossing triangles are split at
    the plane and each half receives a flat cap face. Adjacent tiles therefore
    have perfectly matching flat faces and can be assembled after printing.

    Alignment pins protrude perpendicular to the mating face (not upward).
    Pin on the tile with the higher index; socket on the lower-index neighbour.
    """
    n_cols = max(1, int(np.ceil(xn_max / tile_mm)))
    n_rows = max(1, int(np.ceil(yn_max / tile_mm)))

    if n_cols == 1 and n_rows == 1:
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
            out_paths.append(tile_path)

    return out_paths


def order_boundary(b_edges_arr):
    """
    Chain boundary edges into ordered loops.
    Handles fragmented or branching edges (e.g. from incompatible merged
    surveys) by capping walk length and discarding degenerate fragments.
    """
    adj = defaultdict(list)
    for a, b in b_edges_arr:
        adj[int(a)].append(int(b))
        adj[int(b)].append(int(a))

    max_steps = len(b_edges_arr) + 1   # safety cap — can never need more
    remaining = set(map(int, b_edges_arr.ravel().tolist()))
    loops = []
    while remaining:
        start = next(iter(remaining))
        loop, prev, curr = [start], None, start
        visited = {start}
        steps = 0
        while steps < max_steps:
            # prefer unvisited neighbours; fall back to start to close the loop
            candidates = [nb for nb in adj[curr] if nb != prev and nb not in visited]
            if not candidates:
                # try to close back to start
                if start in adj[curr] and curr != start:
                    loop.append(start)
                break
            nxt = candidates[0]
            if nxt == start:
                break
            loop.append(nxt)
            visited.add(nxt)
            prev, curr = curr, nxt
            steps += 1
        for v in loop:
            remaining.discard(v)
        if len(loop) >= 3:
            loops.append(loop)
    return loops


def find_boundary_edges(simplices):
    e01 = np.sort(simplices[:, [0, 1]], axis=1)
    e12 = np.sort(simplices[:, [1, 2]], axis=1)
    e20 = np.sort(simplices[:, [2, 0]], axis=1)
    all_edges = np.vstack([e01, e12, e20])
    n_verts   = simplices.max() + 1
    encoded   = all_edges[:, 0].astype(np.int64) * n_verts + all_edges[:, 1]
    uniq, cnt = np.unique(encoded, return_counts=True)
    boundary  = uniq[cnt == 1]
    b_v0 = (boundary // n_verts).astype(np.int32)
    b_v1 = (boundary  % n_verts).astype(np.int32)
    return np.column_stack([b_v0, b_v1])


def batch_pip(px, py, poly_segments):
    inside = np.zeros(len(px), dtype=bool)
    for xi, yi, xj, yj in poly_segments:
        cross_y  = (yi > py) != (yj > py)
        x_inters = (xj - xi) * (py - yi) / (yj - yi + 1e-15) + xi
        inside  ^= cross_y & (px < x_inters)
    return inside


def build_poly_segments(b_loops, xn, yn):
    segs = []
    for loop in b_loops:
        n = len(loop)
        for k in range(n):
            i, j = loop[k], loop[(k + 1) % n]
            segs.append((xn[i], yn[i], xn[j], yn[j]))
    return segs


def render_text_bitmap(text, font_pt, cell_mm):
    font = ImageFont.load_default()
    for fp in [
        "/usr/share/fonts/truetype/dejavu/DejaVuSans-Bold.ttf",
        "/usr/share/fonts/truetype/liberation/LiberationSans-Bold.ttf",
        "/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf",
    ]:
        try:
            font = ImageFont.truetype(fp, font_pt)
            break
        except OSError:
            pass
    probe = Image.new("L", (4000, 400))
    bbox  = ImageDraw.Draw(probe).textbbox((0, 0), text, font=font)
    tw, th = bbox[2] - bbox[0], bbox[3] - bbox[1]
    img = Image.new("L", (tw + 4, th + 4), 0)
    ImageDraw.Draw(img).text((2, 2), text, font=font, fill=255)
    pix = (np.array(img) >= 128).astype(bool)
    return pix, pix.shape[1], pix.shape[0]


def widest_run(sorted_cols):
    if not sorted_cols:
        return (0, 0)
    best_start, best_len = sorted_cols[0], 1
    cur_start,  cur_len  = sorted_cols[0], 1
    for i in range(1, len(sorted_cols)):
        if sorted_cols[i] == sorted_cols[i - 1] + 1:
            cur_len += 1
        else:
            if cur_len > best_len:
                best_start, best_len = cur_start, cur_len
            cur_start, cur_len = sorted_cols[i], 1
    if cur_len > best_len:
        best_start, best_len = cur_start, cur_len
    return (best_start, best_len)


def place_label(pix, w_cells, h_cells, interior_cols_by_row, n_rows):
    row_run = {row: widest_run(cols) for row, cols in interior_cols_by_row.items()}
    best_score, best_top_row, best_anchor = -1, 0, (0, 0)
    for top_row in range(n_rows - h_cells + 1):
        band = range(top_row, top_row + h_cells)
        if not all(r in row_run for r in band):
            continue
        min_len = min(row_run[r][1] for r in band)
        if min_len > best_score:
            best_score   = min_len
            best_top_row = top_row
            narrowest    = min(band, key=lambda r: row_run[r][1])
            best_anchor  = row_run[narrowest]
    if best_score < 0:
        if not row_run:
            return set()
        best_top_row = max(row_run, key=lambda r: row_run[r][1])
        best_anchor  = row_run[best_top_row]
    run_start, run_width = best_anchor
    col_offset = run_start + max(0, (run_width - w_cells) // 2)
    row_offset = best_top_row
    cells = set()
    for r, c in zip(*np.where(pix)):
        cells.add((col_offset + int(c), row_offset + int(r)))
    return cells


def _round_scale_distance(real_per_mm, max_mm, unit):
    """
    Return (bar_mm, label_str) for the largest round-number real-world distance
    that fits within max_mm of model width.
    e.g. real_per_mm=47.2 ft/mm, max_mm=50 → bar_mm=21.2, label='1000 ft'
    """
    candidates = [1, 2, 5, 10, 20, 50, 100, 200, 500, 1000, 2000, 5000]
    for c in reversed(candidates):
        bar_mm = c / real_per_mm
        if bar_mm <= max_mm:
            return bar_mm, f"{c} {unit}"
    return None, None


def _build_scale_bar_cells(bar_mm, cell_mm, interior_cols_by_row, n_rows,
                            text_cells, bar_label, font_pt):
    """
    Build the (col, row) cell set for a scale bar placed directly below the
    label text, centred on the same column position.

    Returns a set of (col, row) cells, all guaranteed to be within interior_cols_by_row.
    """
    if not interior_cols_by_row:
        return set()

    interior_set = {(c, r) for r, cols in interior_cols_by_row.items() for c in cols}
    bar_cells_wide = max(1, int(round(bar_mm / cell_mm)))
    tick_h = 3   # cells tall for end ticks
    gap    = 2   # cells gap between label bottom and bar top

    # ── Anchor position ───────────────────────────────────────────────────────
    if text_cells:
        label_rows = sorted({r for c, r in text_cells})
        label_cols = sorted({c for c, r in text_cells})
        label_col_mid = (label_cols[0] + label_cols[-1]) // 2
        best_row  = label_rows[-1] + gap          # below label
        best_start = label_col_mid - bar_cells_wide // 2
    else:
        # No label — centre on the widest row
        best_row   = max(interior_cols_by_row,
                         key=lambda r: len(interior_cols_by_row[r]))
        row_cols   = interior_cols_by_row[best_row]
        mid        = row_cols[len(row_cols) // 2]
        best_start = mid - bar_cells_wide // 2

    # Verify tick_h consecutive rows exist at best_row
    if not all(r in interior_cols_by_row for r in range(best_row, best_row + tick_h)):
        return set()

    row_cols   = interior_cols_by_row.get(best_row, [])
    if not row_cols:
        return set()

    # Clamp to row bounds
    best_start = max(row_cols[0], min(best_start, row_cols[-1] - bar_cells_wide))
    bar_end    = best_start + bar_cells_wide

    cells = set()

    # Middle bar row
    bar_row = best_row + tick_h // 2
    for c in range(best_start, bar_end):
        cells.add((c, bar_row))

    # End ticks
    for r in range(best_row, best_row + tick_h):
        cells.add((best_start, r))
        cells.add((bar_end - 1, r))

    # Distance label centred below the bar
    try:
        pix, w_px, h_px = render_text_bitmap(bar_label, max(8, font_pt - 2), cell_mm)
        lc = best_start + bar_cells_wide // 2 - w_px // 2
        lr = best_row + tick_h + 1
        for rr, cc in zip(*np.where(pix)):
            cells.add((lc + int(cc), lr + int(rr)))
    except Exception:
        pass

    # Clip to footprint
    cells = cells & interior_set
    return cells


def build_bottom_face(interior_arr, text_cells, cell_mm, recess_mm,
                      scale_cells=None, b_loops=None, xn=None, yn=None):
    rd   = recess_mm
    # Combine label text and scale bar cells into a single recess set
    all_recess_cells = set(text_cells)
    if scale_cells:
        all_recess_cells |= scale_cells
    cols = interior_arr[:, 0].astype(float)
    rows = interior_arr[:, 1].astype(float)
    x0   = cols * cell_mm;  x1 = x0 + cell_mm
    y0   = rows * cell_mm;  y1 = y0 + cell_mm
    is_recess = np.array([(int(c), int(r)) in all_recess_cells
                          for c, r in zip(cols, rows)], dtype=bool)
    flat_mask = ~is_recess
    tris = []
    if flat_mask.any():
        fx0 = x0[flat_mask]; fx1 = x1[flat_mask]
        fy0 = y0[flat_mask]; fy1 = y1[flat_mask]
        z   = np.zeros(flat_mask.sum(), dtype=np.float32)
        t1  = np.stack([np.column_stack([fx0, fy0, z]),
                        np.column_stack([fx0, fy1, z]),
                        np.column_stack([fx1, fy0, z])], axis=1)
        t2  = np.stack([np.column_stack([fx1, fy0, z]),
                        np.column_stack([fx0, fy1, z]),
                        np.column_stack([fx1, fy1, z])], axis=1)
        tris.append(np.vstack([t1, t2]))
    recess_tris = []
    for idx in np.where(is_recess)[0]:
        cx, cy = int(cols[idx]), int(rows[idx])
        rx0, rx1 = x0[idx], x1[idx]
        ry0, ry1 = y0[idx], y1[idx]
        recess_tris += [
            [[rx0, ry0, rd], [rx0, ry1, rd], [rx1, ry0, rd]],
            [[rx1, ry0, rd], [rx0, ry1, rd], [rx1, ry1, rd]],
        ]
        if (cx, cy - 1) not in all_recess_cells:
            recess_tris += [
                [[rx0, ry0, 0.], [rx1, ry0, 0.], [rx1, ry0, rd]],
                [[rx0, ry0, 0.], [rx1, ry0, rd], [rx0, ry0, rd]],
            ]
        if (cx, cy + 1) not in all_recess_cells:
            recess_tris += [
                [[rx0, ry1, 0.], [rx1, ry1, rd], [rx1, ry1, 0.]],
                [[rx0, ry1, 0.], [rx0, ry1, rd], [rx1, ry1, rd]],
            ]
        if (cx - 1, cy) not in all_recess_cells:
            recess_tris += [
                [[rx0, ry0, 0.], [rx0, ry0, rd], [rx0, ry1, rd]],
                [[rx0, ry0, 0.], [rx0, ry1, rd], [rx0, ry1, 0.]],
            ]
        if (cx + 1, cy) not in all_recess_cells:
            recess_tris += [
                [[rx1, ry0, 0.], [rx1, ry1, rd], [rx1, ry0, rd]],
                [[rx1, ry0, 0.], [rx1, ry1, 0.], [rx1, ry1, rd]],
            ]
    if recess_tris:
        tris.append(np.array(recess_tris, dtype=np.float32))
    return np.vstack(tris).astype(np.float32) if tris else np.zeros((0, 3, 3), dtype=np.float32)


def _extract_noaa_from_pdf(pdf_path):
    """
    Extract the NOAA sounding data file from a GeoImage PDF attachment.
    Looks for an embedded file whose name contains 'depth' (case-insensitive)
    and ends with '.txt'.  Falls back to the first .txt attachment found.
    Returns the extracted content as a bytes object, or raises ValueError
    if no suitable attachment is found.
    """
    try:
        from pypdf import PdfReader
    except ImportError:
        raise ImportError(
            "pypdf is required to open NOAA GeoImage PDFs.\n"
            "Install it with:  pip install pypdf"
        )
    reader = PdfReader(pdf_path)
    attachments = reader.attachments          # dict: name -> [bytes, ...]
    if not attachments:
        raise ValueError("No embedded file attachments found in PDF.")

    # Prefer a .txt file with 'depth' in the name
    candidate = None
    for name, contents in attachments.items():
        if name.lower().endswith('.txt'):
            if 'depth' in name.lower():
                candidate = (name, contents[0])
                break
            if candidate is None:
                candidate = (name, contents[0])   # fallback: first .txt

    if candidate is None:
        raise ValueError(
            "No .txt attachment found in PDF. "
            "Expected a file like 'H12345_Depths.txt'."
        )
    return candidate   # (filename, bytes)


def _detect_noaa_format(filepath):
    """
    Returns True if the file appears to be a NOAA GeoImage TXT sounding file:
      - comma-delimited
      - 3 columns
      - column 0 in plausible CONUS latitude range  (24–50 °N)
      - column 1 in plausible CONUS longitude range (65–125 °W, stored negative)
    """
    try:
        with open(filepath) as f:
            first = f.readline().strip()
        parts = first.split(',')
        if len(parts) != 3:
            return False
        col0, col1 = float(parts[0]), float(parts[1])
        return 24.0 <= col0 <= 50.0 and -125.0 <= col1 <= -65.0
    except Exception:
        return False


def _project_lonlat_to_meters(lon, lat):
    """
    Equirectangular projection to metres, centred on the survey.
    Accurate enough for facility-scale surveys (<50 km extent).
    Returns (x_m, y_m) as numpy arrays.
    """
    R    = 6_371_000.0                      # Earth radius in metres
    lat0 = np.radians(np.mean(lat))
    x    = np.radians(lon - np.mean(lon)) * R * np.cos(lat0)
    y    = np.radians(lat - np.mean(lat)) * R
    return x, y


def _read_vr_bag_full(filepath, log=print, min_resolution_m=None):
    """
    Full Variable-Resolution BAG reader (Feature 7).
    Reconstructs all refinement sub-grids at native survey resolution.
    Falls back gracefully to supergrid for cells with no refinement data.

    min_resolution_m : if set, skip refinement cells whose native resolution
                       is finer than this value (Feature 6 integration).
    """
    try:
        import h5py
    except ImportError:
        raise ImportError(
            "h5py is required to open BAG files.\n"
            "Install it with:  pip install h5py"
        )

    with h5py.File(filepath, 'r') as f:
        vr_meta    = f['/BAG_root/varres_metadata'][:]
        vr_data    = f['/BAG_root/varres_refinements'][:]
        elev_super = f['/BAG_root/elevation'][:]
        meta_bytes = f['/BAG_root/metadata'][()]
        is_vr      = True   # caller already confirmed this

    # Re-use supergrid reader just for its CRS/bbox parsing logic
    # by reading the metadata XML — duplicate the projection logic inline
    if hasattr(meta_bytes, 'decode'):
        meta_xml = meta_bytes.decode('utf-8', errors='replace')
    else:
        flat = meta_bytes.ravel()
        if flat.dtype.kind in ('S', 'O'):
            meta_xml = b''.join(
                v if isinstance(v, bytes) else v.encode('utf-8')
                for v in flat
            ).decode('utf-8', errors='replace')
        else:
            meta_xml = bytes(flat.tolist()).decode('utf-8', errors='replace')

    import xml.etree.ElementTree as ET
    meta_xml = re.sub(r'<[?]xml[^?]*[?]>', '', meta_xml).strip()
    meta_xml = re.sub(r'\s+xmlns(?::\w+)?="[^"]*"', '', meta_xml)
    meta_xml = re.sub(r'<(\w+):', '<', meta_xml)
    meta_xml = re.sub(r'</(\w+):', '</', meta_xml)
    try:
        root = ET.fromstring(meta_xml)
    except ET.ParseError:
        root = None

    def find_text(tag):
        if root is not None:
            el = root.find('.//' + tag)
            if el is not None:
                dec = el.find('Decimal')
                txt = dec.text if dec is not None else el.text
                if txt:
                    return float(txt.strip())
        m = re.search(
            rf'<{tag}[^>]*>[ \t\n\r]*(?:<Decimal>)?[ \t\n\r]*([-0-9.]+)[ \t\n\r]*(?:</Decimal>)?[ \t\n\r]*</{tag}>',
            meta_xml)
        if m:
            return float(m.group(1))
        return None

    west  = find_text('westBoundLongitude')
    east  = find_text('eastBoundLongitude')
    south = find_text('southBoundLatitude')
    north = find_text('northBoundLatitude')

    rows_sg, cols_sg = elev_super.shape
    nodata = 1_000_000.0

    log(f"⚑  BAG format detected — Variable Resolution (VR)")

    # ── Validate varres_metadata field names before iterating ─────────────────
    # Field names are from the OGC BAG spec but vary across implementations.
    # If they don't match, fall back to supergrid and log what IS present.
    _REQUIRED_VR_FIELDS = {
        'dimensions_x', 'dimensions_y',
        'resolution_x', 'resolution_y',
        'sw_corner_x',  'sw_corner_y',
        'start_index',
    }
    _actual_fields = set(vr_meta.dtype.names) if vr_meta.dtype.names else set()
    _missing = _REQUIRED_VR_FIELDS - _actual_fields
    if _missing:
        log(f"  ⚠  VR field names don't match spec — missing: {sorted(_missing)}")
        log(f"     Present fields: {sorted(_actual_fields)}")
        log(f"     Falling back to supergrid reader")
        return _read_bag_supergrid(filepath, log=log)

    # Also check varres_refinements has a 'depth' field
    if vr_data.dtype.names and 'depth' not in vr_data.dtype.names:
        log(f"  ⚠  varres_refinements has no 'depth' field — found: {vr_data.dtype.names}")
        log(f"     Falling back to supergrid reader")
        return _read_bag_supergrid(filepath, log=log)

    # Estimate native resolution from first non-empty cell
    native_res_m = None
    for cell in vr_meta.ravel():
        nx, ny = int(cell['dimensions_x']), int(cell['dimensions_y'])
        if nx > 0 and ny > 0:
            native_res_m = float(min(cell['resolution_x'], cell['resolution_y']))
            break
    if native_res_m:
        log(f"✓  Supergrid: {rows_sg} × {cols_sg} cells   native resolution: {native_res_m:.1f} m")

    log("   Reading refinement layers ...")
    xs, ys, zs = [], [], []
    empty = 0
    skipped_fine = 0

    for r in range(rows_sg):
        for c in range(cols_sg):
            cell = vr_meta[r, c]
            nx, ny = int(cell['dimensions_x']), int(cell['dimensions_y'])
            if nx == 0 or ny == 0:
                empty += 1
                # Use supergrid value as fallback if valid
                sg_z = float(elev_super[r, c])
                if sg_z != nodata and np.isfinite(sg_z):
                    # Compute supergrid cell centre position from bbox
                    if all(v is not None for v in [west, east, south, north]):
                        sg_lon = west + (c + 0.5) * (east  - west)  / cols_sg
                        sg_lat = south + (r + 0.5) * (north - south) / rows_sg
                        xs.append(np.array([sg_lon]))
                        ys.append(np.array([sg_lat]))
                        zs.append(np.array([sg_z]))
                continue

            rx, ry = float(cell['resolution_x']), float(cell['resolution_y'])

            # Decimation cap (Feature 6): skip cells finer than min_resolution_m
            if min_resolution_m is not None and min(rx, ry) < min_resolution_m:
                skipped_fine += 1
                continue

            swx, swy = float(cell['sw_corner_x']), float(cell['sw_corner_y'])
            start    = int(cell['start_index'])
            n_pts    = nx * ny
            sub      = vr_data[start : start + n_pts]
            depths   = sub['depth'].reshape(ny, nx)
            gx       = np.arange(nx) * rx + swx
            gy       = np.arange(ny) * ry + swy
            gxx, gyy = np.meshgrid(gx, gy)
            mask     = depths != nodata
            xs.append(gxx[mask])
            ys.append(gyy[mask])
            zs.append(depths[mask])

    if not xs:
        raise ValueError("VR BAG: no valid soundings found in refinement layers.")

    total     = sum(len(a) for a in xs)
    non_empty = rows_sg * cols_sg - empty
    log(f"   Reconstructed: {total:,} points from {non_empty:,} non-empty cells"
        + (f" ({skipped_fine:,} fine cells skipped)" if skipped_fine else ""))

    xs_arr = np.concatenate(xs)
    ys_arr = np.concatenate(ys)
    zs_arr = np.concatenate(zs)

    # Project to metres if coordinates are geographic
    if west is not None and abs(west) <= 180:
        xs_arr, ys_arr = _project_lonlat_to_meters(xs_arr, ys_arr)
    return xs_arr, ys_arr, zs_arr, "m"


def _read_bag_supergrid(filepath, log=lambda _: None):
    """
    Read a BAG (Bathymetric Attributed Grid) file and return (x, y, z, coord_unit).
    Reads the supergrid elevation layer only — used for standard (non-VR) BAGs.
    VR BAGs are handled by _read_vr_bag_full().

    Requires h5py:  pip install h5py
    """
    try:
        import h5py
    except ImportError:
        raise ImportError(
            "h5py is required to open BAG files.\n"
            "Install it with:  pip install h5py"
        )
    import xml.etree.ElementTree as ET

    with h5py.File(filepath, 'r') as f:
        elev   = f['/BAG_root/elevation'][:]          # (rows, cols) float32
        meta_bytes = f['/BAG_root/metadata'][()]
        is_vr  = 'varres_refinements' in f['/BAG_root']

    # metadata can come back as bytes, ndarray of bytes, or ndarray of objects
    if hasattr(meta_bytes, 'decode'):
        meta_xml = meta_bytes.decode('utf-8', errors='replace')
    else:
        # numpy array — flatten and join
        flat = meta_bytes.ravel()
        if flat.dtype.kind in ('S', 'O'):
            meta_xml = b''.join(
                v if isinstance(v, bytes) else v.encode('utf-8')
                for v in flat
            ).decode('utf-8', errors='replace')
        else:
            meta_xml = bytes(flat.tolist()).decode('utf-8', errors='replace')

    # ── Parse bounding box from ISO 19115 XML ───────────────────────────────
    import re

    # BAG metadata XML often has an XML declaration with encoding attribute
    # and heavy namespace usage — strip both carefully before parsing
    # Remove XML declaration entirely (ET chokes on encoding= in strings)
    meta_xml = re.sub(r'<[?]xml[^?]*[?]>', '', meta_xml).strip()
    # Remove namespace declarations (xmlns:xx="..." and xmlns="...")
    meta_xml = re.sub(r'\s+xmlns(?::\w+)?="[^"]*"', '', meta_xml)
    # Remove namespace prefixes from tags: <gmd:foo> → <foo>, </gmd:foo> → </foo>
    meta_xml = re.sub(r'<(\w+):', '<', meta_xml)
    meta_xml = re.sub(r'</(\w+):', '</', meta_xml)

    try:
        root = ET.fromstring(meta_xml)
    except ET.ParseError as e:
        # Last resort: extract bounding box with regex directly from raw XML
        log(f"    XML parse warning: {e} — falling back to regex extraction")
        root = None

    def find_text(tag):
        if root is not None:
            el = root.find('.//' + tag)
            if el is not None:
                # value may be direct text or in a child <Decimal> element
                dec = el.find('Decimal')
                txt = dec.text if dec is not None else el.text
                if txt:
                    return float(txt.strip())
        # Regex fallback — handles both direct value and <Decimal> child
        # Direct:  <westBoundLongitude>-122.5</westBoundLongitude>
        # Wrapped: <westBoundLongitude><Decimal>-122.5</Decimal></westBoundLongitude>
        m = re.search(
            rf'<{tag}[^>]*>[ \t\n\r]*(?:<Decimal>)?[ \t\n\r]*([-0-9.]+)[ \t\n\r]*(?:</Decimal>)?[ \t\n\r]*</{tag}>',
            meta_xml)
        if m:
            return float(m.group(1))
        return None

    west  = find_text('westBoundLongitude')
    east  = find_text('eastBoundLongitude')
    south = find_text('southBoundLatitude')
    north = find_text('northBoundLatitude')

    if any(v is None for v in [west, east, south, north]):
        # Log a snippet of the cleaned XML to help diagnose tag names
        snippet = meta_xml[:2000].replace('\n', ' ').replace('\r', '')
        log(f"    XML snippet: {snippet}")
        raise ValueError(
            "Could not parse bounding box from BAG metadata XML. "
            f"Found: W={west} E={east} S={south} N={north}"
        )

    rows, cols = elev.shape
    nodata     = 1_000_000.0

    # Build X/Y grid from bounding box
    lons = np.linspace(west, east, cols)
    lats = np.linspace(south, north, rows)
    lon_grid, lat_grid = np.meshgrid(lons, lats)

    # Mask nodata
    mask = elev != nodata
    if not np.any(mask):
        raise ValueError("BAG elevation grid contains no valid soundings.")

    lon_pts = lon_grid[mask]
    lat_pts = lat_grid[mask]
    z_pts   = elev[mask].astype(float)

    # Determine if geographic (lat/lon) or already projected
    if abs(west) <= 180 and abs(south) <= 90:
        x, y = _project_lonlat_to_meters(lon_pts, lat_pts)
        coord_unit = "m"
    else:
        x, y       = lon_pts, lat_pts
        coord_unit = "m"   # projected BAGs are always metric

    variant = "Variable Resolution (VR) — supergrid only" if is_vr else "Standard"
    log(f"⚑  BAG format detected — {variant}")
    if is_vr:
        log("    (VR refinement layers not used by supergrid reader)")
    res_x = (east - west) / cols
    res_y = (north - south) / rows
    # Approximate resolution in metres at survey centre
    R = 6_371_000.0
    res_m = np.radians(max(res_x, res_y)) * R
    log(f"✓  Supergrid: {rows} × {cols} cells   approx. resolution: {res_m:.0f} m")
    log(f"   Valid soundings: {int(np.sum(mask)):,}")

    return x, y, z_pts, coord_unit


def _read_geotiff_pil(filepath, log, min_resolution_m=None):
    """
    Fallback GeoTIFF reader using Pillow only (no rasterio).
    Reads geotransform from standard TIFF tags (33550 / 33922).
    Works for projected CRS files. For geographic (lat/lon) CRS the
    caller should use _read_geotiff() with rasterio instead.
    """
    from PIL import Image
    img = Image.open(filepath)
    data = np.array(img).astype(float)
    if data.ndim == 3:
        data = data[:, :, 0]   # first band

    tag = getattr(img, 'tag_v2', {}) or {}

    # ModelPixelScaleTag = 33550 → (ScaleX, ScaleY, ScaleZ)
    # ModelTiepointTag   = 33922 → (I, J, K, X, Y, Z) per tiepoint
    pixel_scale = tag.get(33550)
    tiepoints   = tag.get(33922)

    if pixel_scale is None or tiepoints is None:
        raise ValueError(
            "GeoTIFF is missing geotransform tags (33550/33922). "
            "Install rasterio for full GeoTIFF support:  pip install rasterio"
        )

    dx       =  float(pixel_scale[0])   # pixel width  (east positive)
    dy       = -float(pixel_scale[1])   # pixel height (north positive → stored positive, Y decreases)
    origin_x =  float(tiepoints[3])
    origin_y =  float(tiepoints[4])

    rows_g, cols_g = data.shape
    log(f"⚑  GeoTIFF detected (PIL reader) — {rows_g}×{cols_g} grid")

    # Stride for decimation
    stride = 1
    if min_resolution_m is not None and dx > 0:
        stride = max(1, int(min_resolution_m / dx))
    if stride > 1:
        data = data[::stride, ::stride]
        rows_g, cols_g = data.shape
        log(f"   Stride {stride} applied → {rows_g}×{cols_g}")

    # Nodata: try tag 42113, fall back to -999999 (CUDEM convention)
    nodata_tag = tag.get(42113)
    nodata_val = float(nodata_tag[0]) if nodata_tag else None

    nodata_mask = np.ones(data.shape, dtype=bool)
    if nodata_val is not None:
        nodata_mask &= (data != nodata_val)
    nodata_mask &= (data != -999999) & np.isfinite(data)

    if not np.any(nodata_mask):
        raise ValueError("GeoTIFF contains no valid data cells.")

    r_idx, c_idx = np.where(nodata_mask)
    xs_raw = origin_x + (c_idx * stride) * dx
    ys_raw = origin_y - (r_idx * stride) * abs(dy)
    zs     = data[nodata_mask]

    log(f"✓  {int(np.sum(nodata_mask)):,} valid cells loaded (PIL reader)")

    # Heuristic: if coordinates look geographic, project to metres
    if abs(origin_x) <= 180 and abs(origin_y) <= 90:
        log("   Geographic CRS detected — projecting to metres")
        log("   (install rasterio for proper CRS handling: pip install rasterio)")
        xs_raw, ys_raw = _project_lonlat_to_meters(xs_raw, ys_raw)

    return xs_raw, ys_raw, zs, "m"


def _read_geotiff(filepath, log=lambda _: None, min_resolution_m=None):
    """
    Read a GeoTIFF bathymetry file and return (x, y, z, coord_unit).
    Uses rasterio when available for full CRS support; falls back to a
    Pillow-based reader for simple projected GeoTIFFs.
    Supports optional resolution cap via striding (Feature 6).
    """
    try:
        import rasterio
        from rasterio.transform import xy as rio_xy
    except ImportError:
        log("  rasterio not installed — using PIL fallback reader")
        log("  For full CRS support:  pip install rasterio")
        return _read_geotiff_pil(filepath, log=log, min_resolution_m=min_resolution_m)

    with rasterio.open(filepath) as src:
        transform  = src.transform
        crs        = src.crs
        nodata     = src.nodata
        native_res = abs(transform.a)   # pixel width in CRS units

        # ── Decimation stride (Feature 6) ────────────────────────────────────
        stride = 1
        if min_resolution_m is not None and native_res > 0:
            stride = max(1, int(min_resolution_m / native_res))

        data = src.read(1, out_shape=(
            1,
            max(1, src.height // stride),
            max(1, src.width  // stride),
        ), resampling=rasterio.enums.Resampling.nearest).squeeze().astype(float)

        # Rebuild transform for strided read
        from rasterio.transform import from_bounds
        strided_transform = from_bounds(
            *src.bounds, data.shape[1], data.shape[0])

    rows_g, cols_g = data.shape
    log(f"⚑  GeoTIFF detected — {rows_g}×{cols_g} grid"
        + (f" (stride {stride})" if stride > 1 else ""))

    nodata_mask = (data != nodata) if nodata is not None else np.ones(data.shape, dtype=bool)
    mask = np.isfinite(data) & nodata_mask & (data != -999999)   # -999999 = CUDEM nodata
    if not np.any(mask):
        raise ValueError("GeoTIFF contains no valid data cells.")

    r_idx, c_idx = np.where(mask)
    xs_raw, ys_raw = rio_xy(strided_transform, r_idx, c_idx)
    xs_raw = np.array(xs_raw)
    ys_raw = np.array(ys_raw)
    zs     = data[mask]

    if crs and crs.is_geographic:
        x, y = _project_lonlat_to_meters(xs_raw, ys_raw)
    else:
        x, y = xs_raw, ys_raw

    log(f"✓  {int(np.sum(mask)):,} valid cells loaded")
    return x, y, zs, "m"


def _detect_xy_coord_unit(x, y):
    """
    Heuristic coordinate unit detection for plain XYZ files that carry no CRS metadata.

    UTM projected coordinates always have easting in [~100k, ~900k] and northing
    in the millions. US state-plane FEET surveys always have easting well above
    1,000,000 ft. This lets us distinguish the two most common cases reliably.

    Returns 'm' or 'ft'.
    """
    x_med = float(np.median(np.abs(x)))
    y_med = float(np.median(np.abs(y)))
    # UTM signature: easting 80k-1.1M, northing > 1.5M
    if 80_000 <= x_med <= 1_100_000 and y_med > 1_500_000:
        return 'm'
    return 'ft'


def _load_xyz_array(filepath, log=lambda _: None, min_resolution_m=None):
    """
    Load an XYZ survey file into numpy arrays, handling NOAA GeoImage TXT
    format and NOAA GeoImage PDF (with embedded .txt attachment) transparently.
    Returns (x, y, z, coord_unit).
    """
    import io, tempfile, os

    # ── GeoTIFF ──────────────────────────────────────────────────────────────
    if filepath.lower().endswith(('.tif', '.tiff')):
        return _read_geotiff(filepath, log=log, min_resolution_m=min_resolution_m)

    # ── BAG ──────────────────────────────────────────────────────────────────
    if filepath.lower().endswith('.bag'):
        # Check for VR refinement layers; use full VR reader if present
        try:
            import h5py
            with h5py.File(filepath, 'r') as f:
                is_vr = 'varres_refinements' in f['/BAG_root']
        except Exception:
            is_vr = False
        if is_vr:
            return _read_vr_bag_full(filepath, log=log,
                                     min_resolution_m=min_resolution_m)
        return _read_bag_supergrid(filepath, log=log)

    # ── PDF: extract embedded Depths.txt first ────────────────────────────────
    txt_data = None
    if filepath.lower().endswith('.pdf'):
        log("⚑  PDF detected — extracting embedded sounding file ...")
        att_name, att_bytes = _extract_noaa_from_pdf(filepath)
        log(f"✓  Extracted: {att_name}")
        txt_data = att_bytes

    if txt_data is not None:
        # Parse from in-memory bytes
        text = txt_data.decode('utf-8', errors='replace')
        pts  = np.loadtxt(io.StringIO(text), delimiter=',')
        lat, lon, depth = pts[:, 0], pts[:, 1], pts[:, 2]
        x, y = _project_lonlat_to_meters(lon, lat)
        z    = depth
        log("✓  Converted: columns remapped (lon, lat, depth) and projected to metres")
        return x, y, z, "m"

    # ── Plain .txt or .xyz ────────────────────────────────────────────────────
    noaa_fmt = _detect_noaa_format(filepath)
    if noaa_fmt:
        log("⚑  NOAA GeoImage format detected (lat, lon, depth — comma-delimited)")
        pts = np.loadtxt(filepath, delimiter=',')
        lat, lon, depth = pts[:, 0], pts[:, 1], pts[:, 2]
        x, y = _project_lonlat_to_meters(lon, lat)
        z    = depth
        log("✓  Converted: columns remapped (lon, lat, depth) and projected to metres")
        coord_unit = "m"
    else:
        with open(filepath) as f:
            first_line = f.readline().strip()
        delim = '\t' if '\t' in first_line else (',' if ',' in first_line else None)
        # Skip header row if first line contains non-numeric tokens (Feature 1)
        skiprows = 0
        try:
            [float(v) for v in first_line.replace(',', ' ').split()]
        except ValueError:
            skiprows = 1
            log("  Skipped header row")
        # Check column count from first data line; always load only X, Y, Z
        data_line = first_line if skiprows == 0 else None
        if data_line is None:
            with open(filepath) as f:
                f.readline()
                data_line = f.readline().strip()
        n_cols = len(data_line.replace(',', ' ').split()) if data_line else 3
        if n_cols > 3:
            log(f"  {n_cols}-column file — using first 3 (X, Y, Z), ignoring extra columns")
        pts = np.genfromtxt(filepath, delimiter=delim, skip_header=skiprows,
                            usecols=(0, 1, 2), dtype=float,
                            invalid_raise=False)
        # Drop rows where any value is NaN (blank fields, bad rows)
        valid = np.isfinite(pts).all(axis=1)
        n_bad = (~valid).sum()
        if n_bad:
            log(f"  Skipped {n_bad:,} invalid/blank rows")
            pts = pts[valid]
        x, y, z    = pts[:, 0], pts[:, 1], pts[:, 2]
        coord_unit = _detect_xy_coord_unit(x, y)
        if coord_unit == 'm':
            log("  Detected metric coordinates (UTM/projected metres)")
        else:
            log("  Detected survey-feet coordinates")
    return x, y, z, coord_unit


def _check_coordinate_compatibility(file_list, tolerance=5000, log=lambda _: None):
    """
    Load bounding boxes for each file and verify they overlap or abut within
    *tolerance* coordinate units.  Returns (compatible: bool, message: str).
    Operates on post-projection coordinates so NOAA .txt files are safe to mix.
    Also warns when overlap is large enough to suggest same-area surveys.
    """
    bounds = []
    for f in file_list:
        x, y, z, _ = _load_xyz_array(f)
        bounds.append((x.min(), x.max(), y.min(), y.max()))

    ref = bounds[0]
    for i, b in enumerate(bounds[1:], 1):
        x_gap = max(0.0, max(ref[0], b[0]) - min(ref[1], b[1]))
        y_gap = max(0.0, max(ref[2], b[2]) - min(ref[3], b[3]))
        if x_gap > tolerance or y_gap > tolerance:
            return False, (
                f"File {i+1} coordinates appear incompatible — "
                f"X gap: {x_gap:.0f}, Y gap: {y_gap:.0f}. "
                f"Files may be in different coordinate systems or areas."
            )

    # ── Overlap warning (Feature 0) ───────────────────────────────────────────
    x_overlap = max(0, min(b[1] for b in bounds) - max(b[0] for b in bounds))
    y_overlap = max(0, min(b[3] for b in bounds) - max(b[2] for b in bounds))
    overlap_area  = x_overlap * y_overlap
    smaller_area  = min((b[1] - b[0]) * (b[3] - b[2]) for b in bounds)
    overlap_fraction = overlap_area / smaller_area if smaller_area > 0 else 0

    if overlap_fraction > 0.20:
        log(f"  ⚠  Large overlap detected ({overlap_fraction:.0%} of smaller survey)")
        log(f"     Shoal bias applied in overlap zone — if surveys are from")
        log(f"     different time periods, consider processing separately")

    return True, "compatible"


def run_pipeline(xyz_file, label, out_file, nom_ft=None,
                 base_mm=None, z_exag=None, recess_mm=None,
                 cell_mm=None, font_pt=None,
                 scale_bar=True,
                 min_resolution_m=None,
                 tile_mm=None, tile_pins=True, tile_pin_diameter_mm=3.0,
                 xyz_points=None, coord_unit=None,
                 xyz_prethinned=False,
                 log=print):
    """
    Core conversion pipeline. log= accepts any callable (print, GUI logger, etc.)
    All parameter overrides default to module-level constants if not supplied.

    xyz_points : optional (x, y, z) tuple of pre-loaded numpy arrays.
                 When supplied, xyz_file is used only for display in the log
                 and file loading is skipped entirely.
    coord_unit : "ft" or "m" — required when xyz_points is provided.
    """
    _base    = base_mm   if base_mm   is not None else BASE_MM
    _zexag   = z_exag    if z_exag    is not None else Z_EXAG
    _recess  = recess_mm if recess_mm is not None else RECESS_MM
    _cell    = cell_mm   if cell_mm   is not None else CELL_MM
    _font    = font_pt   if font_pt   is not None else FONT_PT

    # ── Load ──────────────────────────────────────────────────────────────────────────────
    log(f"Loading {xyz_file} ...")
    if xyz_points is not None:
        # Pre-loaded data supplied by merge path — skip file I/O
        x, y, z = xyz_points
        # coord_unit already set by caller
    else:
        x, y, z, coord_unit = _load_xyz_array(xyz_file, log=log,
                                               min_resolution_m=min_resolution_m)
    log(f"  {len(x):,} points   Z ∈ [{z.min():.2f}, {z.max():.2f}] {coord_unit}")

    xy_span = max(x.max() - x.min(), y.max() - y.min())
    scale   = MAX_DIM_MM / xy_span
    xn = (x - x.min()) * scale
    yn = (y - y.min()) * scale

    if np.median(z) >= 0:
        z_height = (z.max() - z) * scale * _zexag
    else:
        z_height = (z - z.min()) * scale * _zexag
    zn = z_height + _base

    log(f"  Footprint : {xn.max():.1f} × {yn.max():.1f} mm")
    _real_per_mm = 1.0 / scale
    _ratio       = _real_per_mm * (1000.0 if coord_unit == "m" else 304.8)
    log(f"  Scale     : 1 mm = {_real_per_mm:.1f} {coord_unit}  (1 : {int(_ratio):,})")
    log(f"  Z range   : {_base:.1f} – {zn.max():.1f} mm  (×{_zexag} exaggeration)")

    # ── Thinning ──────────────────────────────────────────────────────────────
    if xyz_prethinned:
        log("  Pre-thinned merge — skipping auto-thinning")
    else:
        xy_tmp   = np.column_stack([xn, yn])
        tree_tmp = KDTree(xy_tmp[:min(5000, len(xy_tmp))])
        d_tmp, _ = tree_tmp.query(xy_tmp[:min(5000, len(xy_tmp))], k=2)
        est_spacing = float(np.median(d_tmp[:, 1]))

        if est_spacing < _cell:
            thin_cell = _cell
            log(f"  Auto-thinning: spacing {est_spacing:.3f}mm < {_cell}mm — "
                f"thinning to {thin_cell:.1f}mm grid (shoal bias)")
        else:
            thin_cell = max(est_spacing / 4.0, 1e-6)

        gx  = np.floor(xn / thin_cell).astype(np.int64)
        gy  = np.floor(yn / thin_cell).astype(np.int64)
        key = gx * 10_000_000 + gy
        order      = np.argsort(key * 1_000_000 - zn)
        key_sorted = key[order]
        _, first   = np.unique(key_sorted, return_index=True)
        keep       = order[first]
        if len(keep) < len(xn):
            log(f"  {len(xn):,} → {len(keep):,} points after thinning")
            xn, yn, zn = xn[keep], yn[keep], zn[keep]

    # ── Delaunay ──────────────────────────────────────────────────────────────
    xy = np.column_stack([xn, yn])
    log(f"Triangulating {len(xn):,} points ...")
    tri_obj = Delaunay(xy)

    s   = tri_obj.simplices
    tp0, tp1, tp2 = xy[s[:, 0]], xy[s[:, 1]], xy[s[:, 2]]
    e01 = np.linalg.norm(tp1 - tp0, axis=1)
    e12 = np.linalg.norm(tp2 - tp1, axis=1)
    e20 = np.linalg.norm(tp0 - tp2, axis=1)

    # Bimodal edge-length detection.
    # Two cases handled:
    #   1. Track-line surveys (>10% long edges) — always detected, single or merged.
    #   2. Mixed-resolution merges (0.3% long edges) — only when xyz_points is set,
    #      i.e. a multi-file merge. Single-file surveys have boundary-spanning
    #      Delaunay triangles that easily exceed 0.3% and would incorrectly raise
    #      nom_mm, causing the edge filter to let through boundary artifacts.
    all_edges = np.concatenate([e01, e12, e20])
    med       = np.median(all_edges)
    short_    = all_edges[all_edges <= 2 * med]
    long_     = all_edges[all_edges >  2 * med]
    long_frac = len(long_) / max(len(all_edges), 1)
    is_merge  = xyz_points is not None
    if long_frac > 0.1:
        nom_mm = float(np.median(long_))
        log(f"  Track-line survey detected — using cross-track spacing: {nom_mm:.2f}mm")
        log(f"  (along-track: {np.median(short_):.2f}mm, cross-track: {nom_mm:.2f}mm)")
    elif is_merge and long_frac > 0.003 and len(long_) > 50:
        # Mixed-resolution merge: a secondary coarser survey is present.
        # Use the median of the longer edges so those triangles aren't filtered.
        nom_mm = float(np.median(long_))
        log(f"  Mixed-resolution data detected — coarser spacing: {nom_mm:.2f}mm "
            f"({long_frac:.1%} of edges)")
    else:
        nom_mm = float(med)
    if nom_ft is not None:
        nom_mm = max(nom_mm, nom_ft * scale)
    elif is_merge and coord_unit == "ft" and nom_mm < 0.5 and len(long_) > 0:
        log(f"  ⚠  Nominal spacing not set — edge filter using {nom_mm:.2f}mm. "
            f"If merged surveys have different grid spacings, set Nominal Grid "
            f"Spacing to the coarser survey's value to prevent data loss.")
    max_edge = EDGE_FACTOR * nom_mm

    good = s[np.maximum(np.maximum(e01, e12), e20) <= max_edge]
    log(f"  {len(s):,} → {len(good):,} triangles after filter")

    # ── Boundary ──────────────────────────────────────────────────────────────
    log("  Finding boundary ...")
    b_edges   = find_boundary_edges(good)
    b_loops   = order_boundary(b_edges)
    log(f"  Boundary loops: {len(b_loops)}")
    poly_segs = build_poly_segments(b_loops, xn, yn)

    # ── Top surface ───────────────────────────────────────────────────────────
    verts = np.column_stack([xn, yn, zn]).astype(np.float32)
    gp0 = verts[good[:, 0]]
    gp1 = verts[good[:, 1]]
    gp2 = verts[good[:, 2]]
    nz  = np.cross(gp1 - gp0, gp2 - gp0)[:, 2]
    gp1c = np.where(nz[:, None] >= 0, gp1, gp2)
    gp2c = np.where(nz[:, None] >= 0, gp2, gp1)
    top_tris = np.stack([gp0, gp1c, gp2c], axis=1)

    # ── Side walls ────────────────────────────────────────────────────────────
    wall_list = []
    for b_loop in b_loops:
        idx      = np.array(b_loop, dtype=np.int32)
        idx_next = np.roll(idx, -1)
        T0 = verts[idx]
        T1 = verts[idx_next]
        B0 = np.column_stack([xn[idx],      yn[idx],      np.zeros(len(idx))]).astype(np.float32)
        B1 = np.column_stack([xn[idx_next], yn[idx_next], np.zeros(len(idx))]).astype(np.float32)
        wall_list.append(np.vstack([np.stack([T0, T1, B1], axis=1),
                                    np.stack([T0, B1, B0], axis=1)]))
    wall_tris = np.vstack(wall_list) if wall_list else np.zeros((0, 3, 3), dtype=np.float32)

    # ── Bottom face ───────────────────────────────────────────────────────────
    log("Building bottom face ...")
    n_cols = int(np.ceil(xn.max() / _cell)) + 1
    n_rows = int(np.ceil(yn.max() / _cell)) + 1
    col_g, row_g = np.meshgrid(np.arange(n_cols), np.arange(n_rows))
    col_r = col_g.ravel()
    row_r = row_g.ravel()
    cx_all = (col_r * _cell + _cell / 2).astype(float)
    cy_all = (row_r * _cell + _cell / 2).astype(float)
    inside = batch_pip(cx_all, cy_all, poly_segs)
    inside_idx   = np.where(inside)[0]
    interior_arr = np.column_stack([col_r[inside_idx],
                                    row_r[inside_idx]]).astype(np.int32)
    interior_cols_by_row = defaultdict(list)
    for col, row in interior_arr:
        interior_cols_by_row[int(row)].append(int(col))
    for row in interior_cols_by_row:
        interior_cols_by_row[row].sort()

    text_cells: set = set()
    if label.strip():
        pix, w_cells, h_cells = render_text_bitmap(label, _font, _cell)
        log(f"  Label '{label}' — {w_cells}×{h_cells} cells at {_font}pt")
        text_cells = place_label(pix, w_cells, h_cells, interior_cols_by_row, n_rows)
        placed = sum(1 for c in text_cells
                     if (c[0], c[1]) in {(int(r[0]), int(r[1])) for r in interior_arr})
        log(f"  Placed {placed}/{int(np.count_nonzero(pix))} pixels inside footprint")
    else:
        log("  No label — flat bottom face")

    # ── Scale bar (Feature 3) ─────────────────────────────────────────────────
    scale_cells: set = set()
    if scale_bar:
        _max_bar_mm = xn.max() * 0.25
        bar_mm, bar_label_str = _round_scale_distance(_real_per_mm, _max_bar_mm, coord_unit)
        if bar_mm is not None:
            scale_cells = _build_scale_bar_cells(
                bar_mm, _cell, interior_cols_by_row, n_rows,
                text_cells, bar_label_str, _font)
            log(f"  Scale bar: {bar_label_str}  ({bar_mm:.1f} mm)")
        else:
            log("  Scale bar: could not fit — skipped")

    bottom_tris = build_bottom_face(interior_arr, text_cells, _cell, _recess,
                                    scale_cells=scale_cells,
                                    b_loops=b_loops, xn=xn, yn=yn)
    log(f"  {len(interior_arr):,} bottom cells")

    # ── Write ─────────────────────────────────────────────────────────────────
    log(f"Writing {out_file} ...")
    all_tris = np.vstack([top_tris, wall_tris, bottom_tris]).astype(np.float32)

    # ── Tiling (Feature 8) ────────────────────────────────────────────────────
    if tile_mm is not None:
        log("Tiling model ...")
        out_paths = _tile_model(
            all_tris, out_file,
            xn_max=float(xn.max()), yn_max=float(yn.max()),
            tile_mm=tile_mm, pin_diameter_mm=tile_pin_diameter_mm,
            add_pins=tile_pins, log=log)
        n_tiles = len(out_paths)
        log(f"\n✓  {n_tiles} tile{'s' if n_tiles != 1 else ''} written  "
            f"({len(all_tris):,} total triangles)")
        return len(all_tris)

    write_stl(all_tris, out_file)
    log(f"\n✓  {os.path.basename(out_file)}  ({len(all_tris):,} triangles)")
    return len(all_tris)


# ══════════════════════════════════════════════════════════════════════════════
#  GUI
# ══════════════════════════════════════════════════════════════════════════════

def label_from_stem(stem):
    m = re.search(r'(Pier\s*\d+)', stem, re.IGNORECASE)
    return m.group(1) if m else ''


def get_base_dir():
    """Return the directory containing the exe or script, handling PyInstaller."""
    if getattr(sys, 'frozen', False):
        return os.path.dirname(sys.executable)
    return os.path.dirname(os.path.abspath(__file__))


def get_data_dir(subfolder):
    """
    Return the path for XYZ Files / STL Files folders.
    When running as exe: same folder as the exe.
    When running as script: one level up from Scripts (alongside Scripts).
    """
    if getattr(sys, 'frozen', False):
        base = os.path.dirname(sys.executable)
        return os.path.normpath(os.path.join(base, subfolder))
    else:
        base = os.path.dirname(os.path.abspath(__file__))
        return os.path.normpath(os.path.join(base, '..', subfolder))


def _append_history(entry: dict):
    """
    Append a run record to BathyModel_history.log next to the exe/script.
    entry keys: input, output, params (dict), triangles (int).
    """
    log_path = os.path.join(get_base_dir(), 'BathyModel_history.log')
    ts   = datetime.datetime.now().strftime('%Y-%m-%d %H:%M:%S')
    pstr = '  '.join(f"{k}={v}" for k, v in entry.get('params', {}).items())
    lines = [
        ts,
        f"  Input  : {entry.get('input', '')}",
        f"  Output : {entry.get('output', '')}",
        f"  Params : {pstr}",
        f"  Result : {entry.get('triangles', 0):,} triangles",
        "---",
        "",
    ]
    with open(log_path, 'a', encoding='utf-8') as f:
        f.write('\n'.join(lines) + '\n')


# ── Parameter Presets (Feature 4) ─────────────────────────────────────────────

def _presets_path():
    return os.path.join(get_base_dir(), 'BathyModel_presets.json')


def _load_presets() -> dict:
    path = _presets_path()
    if os.path.exists(path):
        try:
            with open(path, 'r', encoding='utf-8') as f:
                return json.load(f)
        except Exception:
            pass
    return {}


def _save_presets(presets: dict):
    with open(_presets_path(), 'w', encoding='utf-8') as f:
        json.dump(presets, f, indent=2)


def launch_gui():
    import tkinter as tk
    from tkinter import ttk, filedialog, scrolledtext

    class App(tk.Tk):
        def __init__(self):
            super().__init__()
            self.title("BathyModel v1.2")
            self.resizable(True, True)
            self.columnconfigure(0, weight=1)
            self._queue       = []
            self._merge_var   = tk.IntVar(value=0)  # 0=batch, 1=merge
            self._last_output = None
            self._presets     = _load_presets()

            # ── Icon (embedded) ───────────────────────────────────────────────
            try:
                import base64, tempfile
                ico_data  = base64.b64decode(_ICON_B64)
                tmp       = tempfile.NamedTemporaryFile(delete=False, suffix='.ico')
                tmp.write(ico_data)
                tmp.close()
                self.iconbitmap(tmp.name)
            except Exception:
                pass

            pad      = dict(padx=10, pady=4)
            LABEL_W  = 28
            ENTRY_W  = 8
            BROWSE_W = 10
            self.param_vars = {}

            # Consistent 4-column layout across all sections:
            # col 0: label (LABEL_W)  col 1: primary entry (expands)
            # col 2: secondary label  col 3: secondary entry or Browse button (fixed right)
            COL2_W = 22   # second column label width — keeps col 3 aligned

            def cfg(frame):
                frame.columnconfigure(1, weight=1)
                frame.columnconfigure(2, minsize=COL2_W * 7)  # approx px per char
                frame.columnconfigure(3, minsize=BROWSE_W * 8)

            # ── Input ─────────────────────────────────────────────────────────
            fr = ttk.LabelFrame(self, text="Input")
            fr.grid(row=0, column=0, sticky="ew", **pad)
            cfg(fr)

            ttk.Label(fr, text=".XYZ File(s) Location:", width=LABEL_W, anchor="w").grid(
                row=0, column=0, sticky="w", **pad)
            self.xyz_var = tk.StringVar()
            ttk.Entry(fr, textvariable=self.xyz_var).grid(
                row=0, column=1, columnspan=2, sticky="ew", **pad)
            ttk.Button(fr, text="Browse…", width=BROWSE_W,
                       command=self._browse_xyz).grid(row=0, column=3, sticky="e", **pad)

            ttk.Label(fr, text="Nominal Grid Spacing:", width=LABEL_W, anchor="w").grid(
                row=1, column=0, sticky="w", **pad)
            self.spacing_var = tk.StringVar(value="15")
            ttk.Entry(fr, textvariable=self.spacing_var, width=ENTRY_W, justify="center").grid(
                row=1, column=1, sticky="w", **pad)
            ttk.Label(fr, text="(survey coordinate units — blank = auto-estimate)").grid(
                row=1, column=2, columnspan=2, sticky="w", **pad)

            # Merge / batch toggle — hidden until >1 file selected
            self._merge_frame = ttk.Frame(fr)
            self._merge_frame.grid(row=2, column=0, columnspan=4, sticky="w", **pad)
            self._merge_frame.grid_remove()
            ttk.Label(self._merge_frame, text="Multi-file mode:", width=LABEL_W, anchor="w").grid(
                row=0, column=0, sticky="w")
            ttk.Radiobutton(self._merge_frame, text="Process as separate files",
                            variable=self._merge_var, value=0,
                            command=self._on_mode_change).grid(row=0, column=1, padx=(0, 20))
            ttk.Radiobutton(self._merge_frame, text="Merge into single model",
                            variable=self._merge_var, value=1,
                            command=self._on_mode_change).grid(row=0, column=2)

            # ── Parameters ────────────────────────────────────────────────────
            fr3 = ttk.LabelFrame(self, text="Parameters")
            fr3.grid(row=1, column=0, sticky="ew", **pad)
            cfg(fr3)

            # Preset row (Feature 4)
            ttk.Label(fr3, text="Preset:", width=LABEL_W, anchor="w").grid(
                row=0, column=0, sticky="w", **pad)
            self._preset_var = tk.StringVar(value="")
            self._preset_cb  = ttk.Combobox(fr3, textvariable=self._preset_var,
                                             width=22, state="readonly")
            self._preset_cb.grid(row=0, column=1, sticky="w", **pad)
            self._preset_cb.bind("<<ComboboxSelected>>", self._on_preset_select)
            ttk.Button(fr3, text="Save", width=6,
                       command=self._save_preset).grid(row=0, column=2, sticky="w", **pad)
            ttk.Button(fr3, text="Delete", width=6,
                       command=self._delete_preset).grid(row=0, column=3, sticky="e", **pad)
            self._refresh_preset_list()

            ttk.Label(fr3, text="Z-Height Exaggeration:", width=LABEL_W, anchor="w").grid(
                row=1, column=0, sticky="w", **pad)
            var = tk.StringVar(value="3.0")
            ttk.Entry(fr3, textvariable=var, width=ENTRY_W, justify="center").grid(
                row=1, column=1, sticky="w", **pad)
            self.param_vars["z_exag"] = var

            ttk.Label(fr3, text="Base Padding Thickness (mm):", width=COL2_W, anchor="w").grid(
                row=1, column=2, sticky="w", **pad)
            var = tk.StringVar(value="5.0")
            ttk.Entry(fr3, textvariable=var, width=ENTRY_W, justify="center").grid(
                row=1, column=3, sticky="e", **pad)
            self.param_vars["base_mm"] = var

            # Max Resolution field (Feature 6)
            ttk.Label(fr3, text="Max Resolution (m):", width=LABEL_W, anchor="w").grid(
                row=2, column=0, sticky="w", **pad)
            self._maxres_var = tk.StringVar(value="")
            ttk.Entry(fr3, textvariable=self._maxres_var, width=ENTRY_W,
                      justify="center").grid(row=2, column=1, sticky="w", **pad)
            ttk.Label(fr3, text="(blank = full res; recommend 4–8 for large BAGs)",
                      anchor="w").grid(row=2, column=2, columnspan=2, sticky="w", **pad)

            # ── Label ─────────────────────────────────────────────────────────
            fr2 = ttk.LabelFrame(self, text="Label")
            fr2.grid(row=2, column=0, sticky="ew", **pad)
            cfg(fr2)

            ttk.Label(fr2, text="Label Text:", width=LABEL_W, anchor="w").grid(
                row=0, column=0, sticky="w", **pad)
            self.label_var = tk.StringVar()
            self.label_entry = ttk.Entry(fr2, textvariable=self.label_var)
            self.label_entry.grid(row=0, column=1, columnspan=3, sticky="ew", **pad)

            ttk.Label(fr2, text="Font Size (pt):", width=LABEL_W, anchor="w").grid(
                row=1, column=0, sticky="w", **pad)
            var = tk.StringVar(value="14")
            ttk.Entry(fr2, textvariable=var, width=ENTRY_W, justify="center").grid(
                row=1, column=1, sticky="w", **pad)
            self.param_vars["font_pt"] = var

            ttk.Label(fr2, text="Text Recess Depth (mm):", width=COL2_W, anchor="w").grid(
                row=1, column=2, sticky="w", **pad)
            var = tk.StringVar(value="1.5")
            ttk.Entry(fr2, textvariable=var, width=ENTRY_W, justify="center").grid(
                row=1, column=3, sticky="e", **pad)
            self.param_vars["recess_mm"] = var

            # Scale Bar checkbox (Feature 3)
            self._scale_bar_var = tk.BooleanVar(value=True)
            ttk.Checkbutton(fr2, text="Emboss scale bar on base",
                            variable=self._scale_bar_var).grid(
                row=2, column=0, columnspan=2, sticky="w", **pad)

            # ── Tiling (Feature 8) ────────────────────────────────────────────
            self._tiling_frame = ttk.LabelFrame(self, text="Tiling")
            self._tiling_frame.grid(row=3, column=0, sticky="ew", **pad)
            cfg(self._tiling_frame)
            self._tiling_frame.grid_remove()   # hidden until model exceeds bed

            self._tile_enable_var = tk.BooleanVar(value=False)
            ttk.Checkbutton(self._tiling_frame, text="Split into tiles",
                            variable=self._tile_enable_var,
                            command=self._on_tile_toggle).grid(
                row=0, column=0, columnspan=2, sticky="w", **pad)

            ttk.Label(self._tiling_frame, text="Tile size (mm):",
                      width=LABEL_W, anchor="w").grid(row=1, column=0, sticky="w", **pad)
            self._tile_size_var = tk.StringVar(value="190")
            self._tile_size_entry = ttk.Entry(self._tiling_frame,
                                              textvariable=self._tile_size_var,
                                              width=ENTRY_W, justify="center")
            self._tile_size_entry.grid(row=1, column=1, sticky="w", **pad)

            ttk.Label(self._tiling_frame, text="Pin diameter (mm):",
                      width=COL2_W, anchor="w").grid(row=1, column=2, sticky="w", **pad)
            self._tile_pin_var = tk.StringVar(value="3.0")
            self._tile_pin_entry = ttk.Entry(self._tiling_frame,
                                             textvariable=self._tile_pin_var,
                                             width=ENTRY_W, justify="center")
            self._tile_pin_entry.grid(row=1, column=3, sticky="e", **pad)

            self._tile_pins_var = tk.BooleanVar(value=True)
            ttk.Checkbutton(self._tiling_frame, text="Alignment pins",
                            variable=self._tile_pins_var).grid(
                row=2, column=0, columnspan=2, sticky="w", **pad)
            self._on_tile_toggle()   # set initial entry states

            # ── Output ────────────────────────────────────────────────────────
            fr4 = ttk.LabelFrame(self, text="Output")
            fr4.grid(row=4, column=0, sticky="ew", **pad)
            cfg(fr4)

            ttk.Label(fr4, text=".STL File(s) Output Location:", width=LABEL_W, anchor="w").grid(
                row=0, column=0, sticky="w", **pad)
            self.stl_var = tk.StringVar()
            self.stl_entry = ttk.Entry(fr4, textvariable=self.stl_var)
            self.stl_entry.grid(row=0, column=1, columnspan=2, sticky="ew", **pad)
            self.stl_browse_btn = ttk.Button(fr4, text="Browse…", width=BROWSE_W,
                                             command=self._browse_stl)
            self.stl_browse_btn.grid(row=0, column=3, sticky="e", **pad)

            # ── Run ───────────────────────────────────────────────────────────
            btn_frame = ttk.Frame(self)
            btn_frame.grid(row=5, column=0, pady=8)

            self.run_btn = ttk.Button(btn_frame, text="Generate STL  ▶", command=self._run)
            self.run_btn.grid(row=0, column=0, padx=10)

            self.open_btn = ttk.Button(btn_frame, text="Open Output File",
                                       command=self._open_output, state="disabled")
            self.open_btn.grid(row=0, column=1, padx=10)

            # ── Log ───────────────────────────────────────────────────────────
            fr5 = ttk.LabelFrame(self, text="Log")
            fr5.grid(row=6, column=0, sticky="nsew", **pad)
            fr5.columnconfigure(0, weight=1)
            fr5.rowconfigure(0, weight=1)
            self.rowconfigure(6, weight=1)
            self.log = scrolledtext.ScrolledText(fr5, height=14, state="disabled",
                                                 font=("Courier", 9))
            self.log.grid(row=0, column=0, sticky="nsew", padx=4, pady=4)
            self.minsize(580, 540)

        def _open_output(self):
            path = self._last_output or self.stl_var.get().strip()
            if path and os.path.exists(path):
                os.startfile(path)

        def _browse_xyz(self):
            xyz_dir = get_data_dir('XYZ Files')
            os.makedirs(xyz_dir, exist_ok=True)
            paths = filedialog.askopenfilenames(
                title="Select XYZ survey file(s)",
                initialdir=xyz_dir,
                filetypes=[
                    ("Survey files",      "*.xyz *.txt *.pdf *.bag *.tif *.tiff"),
                    ("XYZ files",         "*.xyz"),
                    ("NOAA TXT files",    "*.txt"),
                    ("NOAA GeoImage PDF", "*.pdf"),
                    ("BAG files",         "*.bag"),
                    ("GeoTIFF files",     "*.tif *.tiff"),
                    ("All files",         "*.*"),
                ]
            )
            if not paths:
                return
            self._queue = list(paths)
            stl_dir = get_data_dir('STL Files')
            os.makedirs(stl_dir, exist_ok=True)
            if len(paths) == 1:
                path = paths[0]
                self.xyz_var.set(path)
                stem = os.path.splitext(os.path.basename(path))[0]
                self.stl_var.set(os.path.normpath(os.path.join(stl_dir, stem + '.stl')))
                self.label_var.set(label_from_stem(stem))
                self._merge_var.set(0)
                self._merge_frame.grid_remove()
                self._set_batch_mode(False)
                # Clear spacing for formats whose coords are already in metres
                if path.lower().endswith(('.txt', '.pdf', '.bag', '.tif', '.tiff')):
                    self.spacing_var.set("")
                # Show tiling section for large-format types
                if path.lower().endswith(('.bag', '.tif', '.tiff')):
                    self._tiling_frame.grid()
                else:
                    self._tiling_frame.grid_remove()
                    self._tile_enable_var.set(False)
                    self._on_tile_toggle()
            else:
                self.xyz_var.set(f"{len(paths)} files selected")
                self._merge_frame.grid()
                self._on_mode_change()

        def _set_batch_mode(self, enabled):
            """Lock label/STL fields when running separate-file batch."""
            state = "disabled" if enabled else "normal"
            self.label_entry.configure(state=state)
            self.stl_entry.configure(state=state)
            self.stl_browse_btn.configure(state=state)

        def _on_mode_change(self):
            """Called when merge/batch radio changes or when multi-file is first selected."""
            stl_dir = get_data_dir('STL Files')
            if self._merge_var.get() == 1:
                # Merge mode — single output, editable label + STL path
                stems = [os.path.splitext(os.path.basename(p))[0] for p in self._queue]
                merged_stem = stems[0] + "_merged"
                self.stl_var.set(os.path.normpath(os.path.join(stl_dir, merged_stem + '.stl')))
                self.label_var.set(label_from_stem(stems[0]))
                self._set_batch_mode(False)
                self._tiling_frame.grid()   # Tiling is relevant for large merged datasets
            else:
                # Batch mode — separate outputs, lock label/STL fields
                self.stl_var.set(f"Auto → STL Files\\  ({len(self._queue)} files)")
                self.label_var.set("(auto-generated from filename)")
                self._set_batch_mode(True)
                self._tiling_frame.grid_remove()
                self._tile_enable_var.set(False)   # reset so it doesn't run silently
                self._on_tile_toggle()             # grey out sub-fields

        def _on_tile_toggle(self):
            """Enable/disable tile sub-fields based on the 'Split into tiles' checkbox."""
            enabled = self._tile_enable_var.get()
            state = "normal" if enabled else "disabled"
            self._tile_size_entry.configure(state=state)
            self._tile_pin_entry.configure(state=state)

        # ── Preset methods (Feature 4) ─────────────────────────────────────────

        def _refresh_preset_list(self):
            names = sorted(self._presets.keys())
            self._preset_cb["values"] = names
            if not names:
                self._preset_var.set("")

        def _on_preset_select(self, _event=None):
            name = self._preset_var.get()
            if name not in self._presets:
                return
            p = self._presets[name]
            for key in ("z_exag", "base_mm", "recess_mm", "font_pt"):
                if key in p and key in self.param_vars:
                    self.param_vars[key].set(str(p[key]))
            if "spacing" in p:
                self.spacing_var.set(str(p["spacing"]))

        def _save_preset(self):
            from tkinter import simpledialog
            name = simpledialog.askstring(
                "Save Preset", "Preset name:", parent=self,
                initialvalue=self._preset_var.get() or "")
            if not name:
                return
            self._presets[name] = {
                "z_exag":   self.param_vars["z_exag"].get(),
                "base_mm":  self.param_vars["base_mm"].get(),
                "recess_mm":self.param_vars["recess_mm"].get(),
                "font_pt":  self.param_vars["font_pt"].get(),
                "spacing":  self.spacing_var.get(),
            }
            _save_presets(self._presets)
            self._refresh_preset_list()
            self._preset_var.set(name)

        def _delete_preset(self):
            from tkinter import messagebox
            name = self._preset_var.get()
            if not name or name not in self._presets:
                return
            if messagebox.askyesno("Delete Preset",
                                   f"Delete preset '{name}'?", parent=self):
                del self._presets[name]
                _save_presets(self._presets)
                self._refresh_preset_list()

        def _browse_stl(self):
            script_dir = get_base_dir()
            stl_dir    = get_data_dir('STL Files')
            os.makedirs(stl_dir, exist_ok=True)
            path = filedialog.asksaveasfilename(
                title="Save STL as",
                initialdir=stl_dir,
                defaultextension=".stl",
                filetypes=[("STL files", "*.stl"), ("All files", "*.*")]
            )
            if path:
                self.stl_var.set(path)

        def _log(self, text):
            self.log.configure(state="normal")
            self.log.insert("end", text + "\n")
            self.log.see("end")
            self.log.configure(state="disabled")

        def _run(self):
            if not self._queue:
                self._log("ERROR: No XYZ file selected.")
                return
            stl_path = self.stl_var.get().strip()
            if len(self._queue) == 1 and not stl_path:
                self._log("ERROR: No output STL path set.")
                return
            if len(self._queue) > 1 and self._merge_var.get() == 1 and not stl_path:
                self._log("ERROR: No output STL path set.")
                return
            self.run_btn.configure(state="disabled")
            self.log.configure(state="normal")
            self.log.delete("1.0", "end")
            self.log.configure(state="disabled")
            spc    = self.spacing_var.get().strip()
            maxres = self._maxres_var.get().strip()
            params = dict(
                nom_ft           = float(spc) if spc else None,
                base_mm          = float(self.param_vars["base_mm"].get()),
                z_exag           = float(self.param_vars["z_exag"].get()),
                recess_mm        = float(self.param_vars["recess_mm"].get()),
                font_pt          = int(self.param_vars["font_pt"].get()),
                scale_bar        = bool(self._scale_bar_var.get()),
                min_resolution_m = float(maxres) if maxres else None,
                tile_mm          = (float(self._tile_size_var.get()) if self._tile_size_var.get().strip() else 190.0)
                                    if self._tile_enable_var.get() else None,
                tile_pins        = bool(self._tile_pins_var.get()),
                tile_pin_diameter_mm = float(self._tile_pin_var.get()) if self._tile_pin_var.get().strip() else 3.0,
            )
            if len(self._queue) > 1 and self._merge_var.get() == 1:
                # Merge mode — single run with concatenated point cloud
                threading.Thread(
                    target=self._run_merge_worker,
                    args=(self._queue[:], self.label_var.get().strip(), stl_path, params),
                    daemon=True).start()
            else:
                # Single file or batch mode
                if len(self._queue) == 1:
                    jobs = [(self._queue[0], self.label_var.get().strip(), stl_path)]
                else:
                    stl_dir = get_data_dir('STL Files')
                    jobs = []
                    for path in self._queue:
                        stem = os.path.splitext(os.path.basename(path))[0]
                        jobs.append((path, label_from_stem(stem),
                                     os.path.normpath(os.path.join(stl_dir, stem + '.stl'))))
                threading.Thread(target=self._run_worker,
                                 args=(jobs, params), daemon=True).start()

        def _run_worker(self, jobs, params):
            def gui_log(text):
                self.after(0, self._log, text)

            try:
                for idx, (xyz, lbl, stl) in enumerate(jobs):
                    if len(jobs) > 1:
                        gui_log(f"\n── File {idx+1}/{len(jobs)}: "
                                f"{os.path.basename(xyz)} ──")
                    try:
                        n_tris = run_pipeline(xyz_file=xyz, label=lbl, out_file=stl,
                                     log=gui_log, **params)
                        self._last_output = stl
                        _append_history({
                            'input':     xyz,
                            'output':    stl,
                            'params':    {**params, 'label': lbl},
                            'triangles': n_tris or 0,
                        })
                        gui_log(f"✓ {os.path.basename(stl)}")
                    except Exception as e:
                        import traceback
                        gui_log(f"ERROR on {os.path.basename(xyz)}: {e}\n"
                                f"{traceback.format_exc()}")
                total = len(jobs)
                gui_log(f"\n✓ Done — {total} file{'s' if total > 1 else ''} processed.")
                self.after(0, lambda: self.open_btn.configure(state="normal"))
            finally:
                self.after(0, lambda: self.run_btn.configure(state="normal"))
                self.after(0, lambda: self._set_batch_mode(False))

        def _run_merge_worker(self, file_list, label, out_stl, params):
            import traceback
            def gui_log(text):
                self.after(0, self._log, text)

            try:
                # ── Load all files ────────────────────────────────────────────
                gui_log(f"Merging {len(file_list)} files:")
                raw_x, raw_y, raw_z = [], [], []
                coord_unit = None
                for i, fpath in enumerate(file_list):
                    x, y, z, cu = _load_xyz_array(fpath, log=gui_log)
                    raw_x.append(x); raw_y.append(y); raw_z.append(z)
                    if coord_unit is None:
                        coord_unit = cu
                    gui_log(f"  [{i+1}] {os.path.basename(fpath)}  ({len(x):,} pts)")

                # ── Per-file thinning using each file's own scale ─────────────
                # Thin each file individually using its OWN footprint scale so
                # a small pier survey retains its detail even when merged with a
                # much larger dense survey. Using the combined scale would map
                # 15ft pier spacing to sub-1mm and discard 80% of pier points.
                arrays_x, arrays_y, arrays_z = [], [], []
                for i, (x, y, z) in enumerate(zip(raw_x, raw_y, raw_z)):
                    own_span  = max(x.max() - x.min(), y.max() - y.min())
                    own_scale = MAX_DIM_MM / own_span if own_span > 0 else 1.0
                    xs_mm = (x - x.min()) * own_scale
                    ys_mm = (y - y.min()) * own_scale
                    zn_t  = (z - z.min()) * own_scale
                    gx_t  = np.floor(xs_mm / CELL_MM).astype(np.int64)
                    gy_t  = np.floor(ys_mm / CELL_MM).astype(np.int64)
                    key_t = gx_t * 10_000_000 + gy_t
                    ord_t = np.argsort(key_t * 1_000_000 - zn_t)
                    _, fi = np.unique(key_t[ord_t], return_index=True)
                    keep  = ord_t[fi]
                    arrays_x.append(x[keep])
                    arrays_y.append(y[keep])
                    arrays_z.append(z[keep])
                    if len(keep) < len(x):
                        gui_log(f"  [{i+1}] thinned: {len(x):,} → {len(keep):,} pts")

                # ── Coordinate sanity check ───────────────────────────────────
                from tkinter import messagebox
                ok, msg = _check_coordinate_compatibility(file_list, log=gui_log)
                if ok:
                    # compute overlap for log
                    bounds = []
                    for fpath in file_list:
                        xi, yi, zi, _ = _load_xyz_array(fpath)
                        bounds.append((xi.min(), xi.max(), yi.min(), yi.max()))
                    x_ov = min(b[1] for b in bounds) - max(b[0] for b in bounds)
                    y_ov = min(b[3] for b in bounds) - max(b[2] for b in bounds)
                    x_ov = max(x_ov, 0); y_ov = max(y_ov, 0)
                    gui_log(f"  Coordinate check: compatible "
                            f"(X overlap: {x_ov:.0f} {coord_unit}, "
                            f"Y overlap: {y_ov:.0f} {coord_unit})")
                else:
                    proceed = messagebox.askyesno(
                        "Coordinate Warning",
                        f"Coordinate compatibility check failed:\n{msg}\n\n"
                        "Files may be from different areas or coordinate systems.\n"
                        "Proceed anyway?",
                        icon="warning"
                    )
                    if not proceed:
                        gui_log("Merge cancelled by user.")
                        return

                xs = np.concatenate(arrays_x)
                ys = np.concatenate(arrays_y)
                zs = np.concatenate(arrays_z)
                gui_log(f"  Combined: {len(xs):,} points\n")

                n_tris = run_pipeline(
                    xyz_file      = f"<{len(file_list)}-file merge>",
                    label         = label,
                    out_file      = out_stl,
                    xyz_points    = (xs, ys, zs),
                    coord_unit    = coord_unit,
                    xyz_prethinned= True,
                    log           = gui_log,
                    **params,
                )
                _append_history({
                    'input':  ', '.join(os.path.basename(f) for f in file_list),
                    'output': out_stl,
                    'params': {**params, 'label': label, 'files': len(file_list)},
                    'triangles': n_tris or 0,
                })
                gui_log(f"\n✓ Done — merge complete.")
                self._last_output = out_stl
                self.after(0, lambda: self.open_btn.configure(state="normal"))
            except Exception as e:
                gui_log(f"ERROR: {e}\n{traceback.format_exc()}")
            finally:
                self.after(0, lambda: self.run_btn.configure(state="normal"))

    app = App()
    app.mainloop()


# ══════════════════════════════════════════════════════════════════════════════
#  ENTRY POINT
# ══════════════════════════════════════════════════════════════════════════════

def cli_main():
    xyz_file = sys.argv[1]
    label    = sys.argv[2]
    nom_ft   = float(sys.argv[4]) if len(sys.argv) > 4 else None

    if len(sys.argv) > 3:
        out_file = sys.argv[3]
    else:
        script_dir = get_base_dir()
        stl_dir    = get_data_dir('STL Files')
        os.makedirs(stl_dir, exist_ok=True)
        stem     = os.path.splitext(os.path.basename(xyz_file))[0]
        out_file = os.path.join(stl_dir, stem + '.stl')
        print(f"  Output: {os.path.normpath(out_file)}")

    run_pipeline(xyz_file=xyz_file, label=label, out_file=out_file, nom_ft=nom_ft)


if __name__ == "__main__":
    if len(sys.argv) > 1:
        cli_main()
    else:
        launch_gui()
