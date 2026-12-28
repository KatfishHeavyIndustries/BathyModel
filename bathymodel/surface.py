# BathyModel — © Katfish Heavy Industries
# Licensed under the GNU GPL version 3; see LICENSE.
"""Scale, thin and triangulate a survey into the seafloor surface."""

from dataclasses import dataclass

import numpy as np
from scipy.spatial import Delaunay, KDTree

from .config import EDGE_FACTOR, MAX_DIM_MM


@dataclass
class ModelPoints:
    """Survey points in model space (mm)."""
    xn: np.ndarray
    yn: np.ndarray
    zn: np.ndarray
    scale: float   # model mm per survey unit


def scale_to_model(survey, base_mm, z_exag, log=print):
    """Fit the survey to MAX_DIM_MM and convert depth to print height."""
    x, y, z = survey.x, survey.y, survey.z
    xy_span = max(x.max() - x.min(), y.max() - y.min())
    scale   = MAX_DIM_MM / xy_span
    xn = (x - x.min()) * scale
    yn = (y - y.min()) * scale

    if np.median(z) >= 0:
        z_height = (z.max() - z) * scale * z_exag
    else:
        z_height = (z - z.min()) * scale * z_exag
    zn = z_height + base_mm

    log(f"  Footprint : {xn.max():.1f} × {yn.max():.1f} mm")
    _real_per_mm = 1.0 / scale
    _ratio       = _real_per_mm * (1000.0 if survey.coord_unit == "m" else 304.8)
    log(f"  Scale     : 1 mm = {_real_per_mm:.1f} {survey.coord_unit}  (1 : {int(_ratio):,})")
    log(f"  Z range   : {base_mm:.1f} – {zn.max():.1f} mm  (×{z_exag} exaggeration)")
    return ModelPoints(xn, yn, zn, scale)


def thin_points(pts, cell_mm, log=print):
    """Keep the shallowest point per grid cell."""
    xn, yn, zn = pts.xn, pts.yn, pts.zn
    xy_tmp   = np.column_stack([xn, yn])
    tree_tmp = KDTree(xy_tmp[:min(5000, len(xy_tmp))])
    d_tmp, _ = tree_tmp.query(xy_tmp[:min(5000, len(xy_tmp))], k=2)
    est_spacing = float(np.median(d_tmp[:, 1]))

    if est_spacing < cell_mm:
        thin_cell = cell_mm
        log(f"  Auto-thinning: spacing {est_spacing:.3f}mm < {cell_mm}mm — "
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
    return ModelPoints(xn, yn, zn, pts.scale)


def triangulate(pts, nom_ft=None, coord_unit="ft", is_merge=False, log=print):
    """Delaunay mesh with over-long triangles removed. Returns (N,3) vertex indices."""
    xn, yn, scale = pts.xn, pts.yn, pts.scale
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
    #   2. Mixed-resolution merges (0.3% long edges) — only for a multi-file
    #      merge. Single-file surveys have boundary-spanning Delaunay triangles
    #      that easily exceed 0.3% and would incorrectly raise nom_mm, causing
    #      the edge filter to let through boundary artifacts.
    all_edges = np.concatenate([e01, e12, e20])
    med       = np.median(all_edges)
    short_    = all_edges[all_edges <= 2 * med]
    long_     = all_edges[all_edges >  2 * med]
    long_frac = len(long_) / max(len(all_edges), 1)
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
    return good
