# BathyModel — © Katfish Heavy Industries
# Licensed under the GNU GPL version 3; see LICENSE.
"""Close the seafloor surface into a solid: top, side walls and base."""

from collections import defaultdict

import numpy as np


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


def build_top(verts, good):
    """Surface triangles, all wound to face up."""
    gp0 = verts[good[:, 0]]
    gp1 = verts[good[:, 1]]
    gp2 = verts[good[:, 2]]
    nz  = np.cross(gp1 - gp0, gp2 - gp0)[:, 2]
    gp1c = np.where(nz[:, None] >= 0, gp1, gp2)
    gp2c = np.where(nz[:, None] >= 0, gp2, gp1)
    top_tris = np.stack([gp0, gp1c, gp2c], axis=1)
    return top_tris


def build_walls(verts, b_loops, xn, yn):
    """Vertical walls from the surface outline down to z = 0."""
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
    return wall_tris


def interior_cells(xn, yn, poly_segs, cell_mm):
    """
    Grid cells whose centre lies inside the outline.
    Returns (cells, cols_by_row, n_rows).
    """
    n_cols = int(np.ceil(xn.max() / cell_mm)) + 1
    n_rows = int(np.ceil(yn.max() / cell_mm)) + 1
    col_g, row_g = np.meshgrid(np.arange(n_cols), np.arange(n_rows))
    col_r = col_g.ravel()
    row_r = row_g.ravel()
    cx_all = (col_r * cell_mm + cell_mm / 2).astype(float)
    cy_all = (row_r * cell_mm + cell_mm / 2).astype(float)
    inside = batch_pip(cx_all, cy_all, poly_segs)
    inside_idx   = np.where(inside)[0]
    interior_arr = np.column_stack([col_r[inside_idx],
                                    row_r[inside_idx]]).astype(np.int32)
    interior_cols_by_row = defaultdict(list)
    for col, row in interior_arr:
        interior_cols_by_row[int(row)].append(int(col))
    for row in interior_cols_by_row:
        interior_cols_by_row[row].sort()
    return interior_arr, interior_cols_by_row, n_rows


def build_bottom_face(interior_arr, text_cells, cell_mm, recess_mm,
                      scale_cells=None):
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
