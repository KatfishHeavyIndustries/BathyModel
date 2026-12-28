# BathyModel — © Katfish Heavy Industries
# Licensed under the GNU GPL version 3; see LICENSE.
"""Scale, thin and triangulate a survey into the seafloor surface."""

from dataclasses import dataclass

import numpy as np
from scipy.spatial import Delaunay, KDTree, QhullError

from .config import EDGE_FACTOR, MAX_DIM_MM, InputError


@dataclass
class ModelPoints:
    """Survey points in model space (mm)."""
    xn: np.ndarray
    yn: np.ndarray
    zn: np.ndarray
    scale: float   # model mm per survey unit


def scale_to_model(survey, base_mm, z_exag, log=print):
    """Fit the survey to MAX_DIM_MM and convert elevation to print height."""
    x, y, z = survey.x, survey.y, survey.z
    xy_span = max(x.max() - x.min(), y.max() - y.min())
    scale   = MAX_DIM_MM / xy_span
    xn = (x - x.min()) * scale
    yn = (y - y.min()) * scale

    zn = (z - z.min()) * scale * z_exag + base_mm

    log(f"  Footprint : {xn.max():.1f} × {yn.max():.1f} mm")
    _real_per_mm = 1.0 / scale
    _ratio       = _real_per_mm * (1000.0 if survey.coord_unit == "m" else 304.8)
    log(f"  Scale     : 1 mm = {_real_per_mm:.1f} {survey.coord_unit}  (1 : {int(_ratio):,})")
    log(f"  Z range   : {base_mm:.1f} – {zn.max():.1f} mm  (×{z_exag} exaggeration)")
    return ModelPoints(xn, yn, zn, scale)


def estimate_spacing(xy, sample=5000):
    """
    Median distance from a point to its nearest neighbour.
    Samples evenly across the whole survey so file order does not matter.
    """
    step = max(1, len(xy) // sample)
    d, _ = KDTree(xy).query(xy[::step], k=2)
    return float(np.median(d[:, 1]))


def highest_per_cell(xn, yn, height, cell):
    """Indices of the point with the greatest height in each occupied grid cell."""
    gx = np.floor(xn / cell).astype(np.int64)
    gy = np.floor(yn / cell).astype(np.int64)
    order = np.lexsort((-height, gy, gx))
    gx, gy = gx[order], gy[order]
    first = np.ones(len(order), dtype=bool)
    first[1:] = (gx[1:] != gx[:-1]) | (gy[1:] != gy[:-1])
    return order[first]


def thin_points(pts, cell_mm, log=print):
    """Keep the shallowest point per grid cell."""
    est_spacing = estimate_spacing(np.column_stack([pts.xn, pts.yn]))
    if est_spacing < cell_mm:
        thin_cell = cell_mm
        log(f"  Auto-thinning: spacing {est_spacing:.3f}mm < {cell_mm}mm — "
            f"thinning to {thin_cell:.1f}mm grid (shoal bias)")
    else:
        thin_cell = est_spacing / 4.0

    keep = highest_per_cell(pts.xn, pts.yn, pts.zn, thin_cell)
    if len(keep) == len(pts.xn):
        return pts
    log(f"  {len(pts.xn):,} → {len(keep):,} points after thinning")
    return ModelPoints(pts.xn[keep], pts.yn[keep], pts.zn[keep], pts.scale)


def _edge_lengths(xy, simplices):
    """(N,3) edge lengths of each triangle."""
    corners = xy[simplices]
    return np.linalg.norm(corners - np.roll(corners, -1, axis=1), axis=2)


def _spacing_from_edges(edges):
    """
    Typical spacing between points, given every triangle edge length.
    Returns (spacing, along_track). along_track is None unless the points lie on
    track lines, when spacing is the distance between lines.
    """
    med   = float(np.median(edges))
    long_ = edges > 2 * med
    if long_.mean() > 0.1:
        return float(np.median(edges[long_])), float(np.median(edges[~long_]))
    return med, None


def survey_spacing(x, y):
    """Typical spacing between a survey's points, or between its track lines."""
    xy = np.column_stack([x - x.min(), y - y.min()])
    if len(xy) < 3:
        return 0.0
    try:
        simplices = Delaunay(xy).simplices
    except QhullError:   # all points on one line
        return estimate_spacing(xy)
    return _spacing_from_edges(_edge_lengths(xy, simplices).ravel())[0]


def triangulate(pts, nom_ft=None, spacing=None, edge_factor=EDGE_FACTOR, log=print):
    """
    Delaunay mesh with over-long triangles removed. Returns (N,3) vertex indices.

    spacing : point spacing in survey units, if known. A merge must give it:
              the combined triangles cannot tell a coarse survey from the gaps
              between surveys. Estimated from the triangles otherwise.
    """
    xy = np.column_stack([pts.xn, pts.yn])
    log(f"Triangulating {len(xy):,} points ...")
    s     = Delaunay(xy).simplices
    edges = _edge_lengths(xy, s)

    if spacing is not None:
        nom_mm = spacing * pts.scale
        log(f"  Coarsest survey spacing: {nom_mm:.2f}mm")
    else:
        nom_mm, along_track = _spacing_from_edges(edges.ravel())
        if along_track is not None:
            log(f"  Track-line survey detected — using cross-track spacing: {nom_mm:.2f}mm")
            log(f"  (along-track: {along_track:.2f}mm, cross-track: {nom_mm:.2f}mm)")
    if nom_ft is not None:
        nom_mm = max(nom_mm, nom_ft * pts.scale)
    max_edge = edge_factor * nom_mm

    good = s[edges.max(axis=1) <= max_edge]
    log(f"  {len(s):,} → {len(good):,} triangles after filter")
    if not len(good):
        raise InputError("The edge filter removed every triangle. "
                         "Increase Edge Filter or Nominal Grid Spacing.")
    return good
