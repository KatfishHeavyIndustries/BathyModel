# BathyModel — © Katfish Heavy Industries
# Licensed under the GNU GPL version 3; see LICENSE.
"""Scale, thin and triangulate a survey into the seafloor surface."""

from dataclasses import dataclass, replace

import numpy as np
from scipy.spatial import Delaunay, KDTree, QhullError

from .config import EDGE_FACTOR, MAX_DIM_MM, InputError

_MAX_EDGE_RATIO = 2.5   # median triangle edge / nearest neighbour; 2.4 for random points
_LOW_RELIEF_MM  = 2.0   # less than this is hard to see in a print


@dataclass
class ModelPoints:
    """Survey points in model space (mm)."""
    xn: np.ndarray
    yn: np.ndarray
    zn: np.ndarray
    scale: float   # model mm per survey unit


def scale_to_model(survey, base_mm, z_exag, model_mm=MAX_DIM_MM, log=print):
    """Fit the survey to model_mm across and convert elevation to print height."""
    x, y, z = survey.x, survey.y, survey.z
    xy_span = max(x.max() - x.min(), y.max() - y.min())
    if not xy_span > 0:
        raise InputError("Every point in this survey is at the same position.")
    scale   = model_mm / xy_span
    relief  = z.max() - z.min()
    if relief > xy_span:
        raise InputError(
            f"The heights span {relief:,.4g} {survey.coord_unit} but the survey is only "
            f"{xy_span:,.4g} {survey.coord_unit} across, so the model would be impossibly tall.\n"
            "The coordinates are probably latitude and longitude, or in the wrong columns. "
            "For a text file, set Units to Latitude, Longitude or Longitude, Latitude.")
    xn = (x - x.min()) * scale
    yn = (y - y.min()) * scale

    zn = (z - z.min()) * scale * z_exag + base_mm

    log(f"  Footprint : {xn.max():.1f} × {yn.max():.1f} mm")
    _real_per_mm = 1.0 / scale
    _ratio       = _real_per_mm * (1000.0 if survey.coord_unit == "m" else 304.8)
    log(f"  Scale     : 1 mm = {_real_per_mm:.1f} {survey.coord_unit}  (1 : {int(_ratio):,})")
    return ModelPoints(xn, yn, zn, scale)


def set_relief(pts, good, base_mm, relief_mm):
    """
    Stretch the heights so the finished surface spans relief_mm above the base.
    Returns the points and how much they were stretched, or None if it is flat.

    Measured on the triangles kept, because thinning drops the deepest points.
    """
    used = pts.zn[good]
    span = used.max() - used.min()
    if not span > 0:
        return pts, None
    factor = relief_mm / span
    return replace(pts, zn=(pts.zn - used.min()) * factor + base_mm), factor


def log_heights(pts, base_mm, z_exag, max_height_mm=None, log=print):
    """Report the finished size, and heights that would print badly."""
    top = pts.zn.max()
    log(f"  Z range   : {base_mm:.1f} – {top:.1f} mm  (×{z_exag} exaggeration)")
    log(f"  Size      : {pts.xn.max():.1f} × {pts.yn.max():.1f} × {top:.1f} mm, base included")
    if base_mm < top < base_mm + _LOW_RELIEF_MM:
        log(f"  ⚠  The seabed rises only {top - base_mm:.1f} mm from deepest to shallowest — "
            f"set Relief to make it stand out")
    if max_height_mm is not None and top > max_height_mm:
        log(f"  ⚠  The model is {top:.0f} mm tall, but the printer can only reach "
            f"{max_height_mm:g} mm — lower Relief, Z-Height Exaggeration or Model Size")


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


def _typical_edge(xy, edges):
    """
    Typical distance between neighbouring points, given every triangle edge.
    Narrow, winding surveys have more edges across the land than along the
    water, so the answer is held to what the nearest neighbours allow.
    """
    return min(float(np.median(edges)), _MAX_EDGE_RATIO * estimate_spacing(xy))


def line_spacing(x, y, sample=2000):
    """
    Distance between track lines, or None if the points are not on lines.

    On a line, the points around any point are in a straight row. In a grid or
    swath they spread in all directions, however narrow the survey is. Use the
    original points: thinning can turn a narrow channel into a single row.
    """
    xy   = np.column_stack([x - x.min(), y - y.min()])
    near = estimate_spacing(xy)
    if len(xy) < 10 or near == 0:
        return None
    centres = xy[::max(1, len(xy) // sample)]
    d, i    = KDTree(xy).query(centres, k=9)
    close   = (d <= 2.5 * near)[:, :, None]
    offset  = (xy[i] - centres[:, None]) * close
    spread  = np.linalg.eigvalsh(offset.transpose(0, 2, 1) @ offset)
    enough  = close[:, :, 0].sum(axis=1) >= 3   # the point itself and two others
    in_row  = spread[:, 0] < 0.05 * spread[:, 1]
    if not enough.any() or in_row[enough].mean() < 0.5:
        return None
    try:
        edges = _edge_lengths(xy, Delaunay(xy).simplices)
    except QhullError:   # a single straight line
        return None
    across = edges[edges > 3 * near]
    return float(np.median(across)) if len(across) else None


def survey_spacing(original, thinned):
    """Spacing the edge filter needs for one survey, in survey units."""
    lines = line_spacing(original.x, original.y)
    if lines is not None:
        return lines
    xy = np.column_stack([thinned.x - thinned.x.min(), thinned.y - thinned.y.min()])
    if len(xy) < 3:
        return 0.0
    try:
        return _typical_edge(xy, _edge_lengths(xy, Delaunay(xy).simplices))
    except QhullError:   # all points on one line
        return estimate_spacing(xy)


def coverage(surveys, spacings, edge_factor=EDGE_FACTOR, nom_ft=None):
    """
    A function of x and y, in survey units, that is True where at least one of the
    surveys would have seabed if it were modelled on its own.
    """
    areas = []
    for s, spacing in zip(surveys, spacings):
        origin = s.x.min(), s.y.min()
        xy = np.column_stack([s.x - origin[0], s.y - origin[1]])
        if len(xy) < 3:
            continue
        try:
            mesh = Delaunay(xy)
        except QhullError:   # all points on one line
            continue
        limit = edge_factor * max(spacing, nom_ft or 0)
        areas.append((origin, mesh, _edge_lengths(xy, mesh.simplices).max(axis=1) <= limit))

    def covered(x, y):
        found = np.zeros(len(x), dtype=bool)
        for (x0, y0), mesh, good in areas:
            i = mesh.find_simplex(np.column_stack([x - x0, y - y0]))
            found |= (i >= 0) & good[i]
        return found
    return covered


def triangulate(pts, nom_ft=None, spacing=None, edge_factor=EDGE_FACTOR, covered=None, log=print):
    """
    Delaunay mesh with over-long triangles removed. Returns (N,3) vertex indices.

    spacing : point spacing in survey units. Needed for merges and track lines,
              where the triangles cannot tell a coarse survey from a gap.
              Estimated from the triangles otherwise. With one value per point,
              a triangle is judged by the coarsest of its three corners.
    covered : for merges, tells where a survey has seabed on its own; x and y in
              mm. Triangles centred there are kept whatever their size, or the
              ragged edge of a detailed survey leaves holes in a coarser one.
    """
    xy = np.column_stack([pts.xn, pts.yn])
    log(f"Triangulating {len(xy):,} points ...")
    try:
        s = Delaunay(xy).simplices
    except QhullError:
        raise InputError("The survey points are all on one straight line, "
                         "so there is no area to model.")
    edges  = _edge_lengths(xy, s)
    nom_mm = _typical_edge(xy, edges) if spacing is None else spacing * pts.scale
    if nom_ft is not None:
        nom_mm = np.maximum(nom_mm, nom_ft * pts.scale)
    if np.ndim(nom_mm):
        nom_mm = nom_mm[s].max(axis=1)

    keep = edges.max(axis=1) <= edge_factor * nom_mm
    if covered is not None and not keep.all():
        keep[~keep] = covered(*xy[s[~keep]].mean(axis=1).T)
    good = s[keep]
    log(f"  {len(s):,} → {len(good):,} triangles after filter")
    if not len(good):
        raise InputError("The edge filter removed every triangle. "
                         "Increase Edge Filter or Nominal Grid Spacing.")
    return good
