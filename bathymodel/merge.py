# BathyModel — © Katfish Heavy Industries
# Licensed under the GNU GPL version 3; see LICENSE.
"""Combine several survey files into one point cloud."""

import os
from dataclasses import replace

import numpy as np
from scipy.interpolate import LinearNDInterpolator
from scipy.spatial import KDTree

from .config import CELL_MM, MAX_DIM_MM, InputError
from .interpret import convert_unit, interpret
from .readers import load_survey
from .surface import estimate_spacing, highest_per_cell, survey_spacing
from .survey import project_lonlat

_COVER_FACTOR   = 1.5   # a survey covers ground within this × its point spacing
_COARSER_FACTOR = 3.0   # beyond this ratio, one survey cannot overrule another between soundings


def _gap(a, b):
    """X and Y distance between two bounding boxes; 0 where they overlap."""
    return (max(0.0, max(a[0], b[0]) - min(a[1], b[1])),
            max(0.0, max(a[2], b[2]) - min(a[3], b[3])))


def _overlap(a, b):
    """X and Y extent shared by two bounding boxes."""
    return (max(0.0, min(a[1], b[1]) - max(a[0], b[0])),
            max(0.0, min(a[3], b[3]) - max(a[2], b[2])))


def check_coordinate_compatibility(surveys, tolerance=5000, log=lambda _: None):
    """
    Verify that every survey overlaps or abuts another within *tolerance*
    coordinate units, so that together they form one group.
    Returns (compatible: bool, message: str).
    Also warns when overlap is large enough to suggest same-area surveys.
    """
    bounds  = [s.bounds for s in surveys]
    grouped, waiting = [0], list(range(1, len(bounds)))
    while waiting:
        near = [i for i in waiting
                if any(max(_gap(bounds[i], bounds[j])) <= tolerance for j in grouped)]
        if not near:
            i = waiting[0]
            x_gap, y_gap = min((_gap(bounds[i], bounds[j]) for j in grouped), key=max)
            return False, (
                f"File {i+1} coordinates appear incompatible — "
                f"X gap: {x_gap:.0f}, Y gap: {y_gap:.0f}. "
                f"Files may be in different coordinate systems or areas."
            )
        grouped += near
        waiting = [i for i in waiting if i not in near]

    for i, a in enumerate(bounds):
        for j, b in enumerate(bounds[:i]):
            smaller = min((q[1] - q[0]) * (q[3] - q[2]) for q in (a, b))
            share   = np.prod(_overlap(a, b)) / smaller if smaller > 0 else 0
            if share > 0.20:
                log(f"  ⚠  Large overlap detected between files {j+1} and {i+1} "
                    f"({share:.0%} of smaller survey)")
                log("     Shoal bias applied in overlap zone — if surveys are from")
                log("     different time periods, consider processing separately")
    return True, "compatible"


def _reproject(survey, crs, unit):
    """Move a survey into another coordinate system, whose unit is given."""
    try:
        from rasterio.warp import transform
    except ImportError:
        raise InputError("Merging files in different coordinate systems needs rasterio.\n"
                         "Install it with:  pip install rasterio")
    x, y = transform(survey.crs or 'EPSG:4326', crs, survey.x, survey.y)
    x, y = np.array(x), np.array(y)
    if not (np.isfinite(x).all() and np.isfinite(y).all()):
        raise InputError("These files are too far apart to share a coordinate system.")
    z = convert_unit(survey, unit).z
    return replace(survey, x=x, y=y, z=z, coord_unit=unit, lonlat=False, crs=crs)


def _to_common_coordinates(surveys, names, log):
    """Put every survey on one origin and unit, or explain why that is impossible."""
    if all(s.lonlat for s in surveys):
        b = np.array([s.bounds for s in surveys])
        origin = ((b[:, 0].min() + b[:, 1].max()) / 2, (b[:, 2].min() + b[:, 3].max()) / 2)
        return [project_lonlat(s, origin) for s in surveys]

    # Prefer a projected system that a file names; others can be moved into it
    named = next((s for s in surveys if s.crs and not s.lonlat), None)
    if named is None and any(s.lonlat for s in surveys):
        def listing(flag):
            return ', '.join(n for n, s in zip(names, surveys) if s.lonlat is flag)
        raise InputError(
            "These files cannot be lined up, so they were not merged.\n"
            f"  Latitude/longitude: {listing(True)}\n"
            f"  Projected, but the file does not say which system: {listing(False)}\n"
            "Convert them to one coordinate system first, or process them separately.")

    out  = []
    unit = named.coord_unit if named else surveys[0].coord_unit
    for i, s in enumerate(surveys):
        if s.lonlat or (s.crs and s.crs != named.crs):
            log(f"  [{i+1}] converted to the shared coordinate system")
            s = _reproject(s, named.crs, unit)
        elif s.coord_unit != unit:
            log(f"  [{i+1}] converted from {s.coord_unit} to {unit}")
            s = convert_unit(s, unit)
        if named and not s.crs:
            log(f"  [{i+1}] does not name its coordinate system — "
                f"assumed to match the other files")
        out.append(s)
    return out


def _thin_to_own_scale(s):
    """
    Thin one survey using its OWN footprint scale so a small pier survey
    retains its detail even when merged with a much larger dense survey.
    Using the combined scale would map 15ft pier spacing to sub-1mm and
    discard 80% of pier points.
    """
    own_span  = max(s.x.max() - s.x.min(), s.y.max() - s.y.min())
    own_scale = MAX_DIM_MM / own_span if own_span > 0 else 1.0
    return s.take(highest_per_cell((s.x - s.x.min()) * own_scale,
                                   (s.y - s.y.min()) * own_scale, s.z, CELL_MM))


def _shoalest_where_overlapping(surveys):
    """
    Drop each point that lies below another survey's surface, so the shallowest
    survey wins wherever they overlap and each keeps its own resolution.
    Where two surveys agree exactly, the earlier file's points are kept.

    A much coarser survey is only trusted at its own soundings: the surface
    between them is a guess, and must not replace a detailed survey's data.
    """
    shared = np.array([s.bounds for s in surveys]).mean(axis=0)
    xy = [np.column_stack([s.x - shared[0], s.y - shared[2]]) for s in surveys]
    keep = [np.ones(len(s), dtype=bool) for s in surveys]
    spacing = [estimate_spacing(p) if len(p) > 1 else 0.0 for p in xy]
    for j, other in enumerate(surveys):
        if len(other) < 4:
            continue
        surface = tree = None
        for i, s in enumerate(surveys):
            if i == j or max(_gap(s.bounds, other.bounds)) > 0:
                continue
            if spacing[j] > _COARSER_FACTOR * spacing[i]:
                continue
            if surface is None:
                surface = LinearNDInterpolator(xy[j], other.z)
                tree    = KDTree(xy[j])
                reach   = _COVER_FACTOR * spacing[j]
            theirs  = surface(xy[i])   # NaN outside the other survey
            covered = np.isfinite(theirs) & (tree.query(xy[i])[0] <= reach)
            tie     = 1e-6 if j < i else -1e-6
            keep[i] &= ~(covered & (s.z < theirs + tie))
    return [s.take(k) for s, k in zip(surveys, keep)]


def merge_surveys(file_list, settings, log=print, confirm=lambda message: True):
    """
    Load, align, thin and combine several files into one Survey.

    confirm : called with a message when the files look incompatible.
              Return False to cancel, in which case merge_surveys returns None.
    Raises InputError when the files' coordinate systems cannot be combined.
    """
    log(f"Merging {len(file_list)} files:")
    names   = [os.path.basename(f) for f in file_list]
    surveys = []
    for i, fpath in enumerate(file_list):
        s = load_survey(fpath, log=log, min_resolution_m=settings.min_resolution_m,
                        z_values=settings.z_values, merging=True)
        s = interpret(s, settings.units, settings.z_values, merging=True, log=log)
        surveys.append(s)
        log(f"  [{i+1}] {names[i]}  ({len(s):,} pts)")
    surveys = _to_common_coordinates(surveys, names, log)

    # Files that name their system cannot be mismatched, only far apart
    named   = all(s.crs for s in surveys)
    ok, msg = check_coordinate_compatibility(surveys, 50_000 if named else 5000, log=log)
    if ok:
        log("  Coordinate check: compatible")
    elif not confirm(msg):
        return None

    thinned = []
    for i, s in enumerate(surveys):
        t = _thin_to_own_scale(s)
        thinned.append(t)
        if len(t) < len(s):
            log(f"  [{i+1}] thinned: {len(s):,} → {len(t):,} pts")
    kept    = _shoalest_where_overlapping(thinned)
    dropped = sum(map(len, thinned)) - sum(map(len, kept))
    if dropped:
        log(f"  Overlap: {dropped:,} deeper points dropped where surveys overlap")

    merged = replace(surveys[0],
                     x=np.concatenate([s.x for s in kept]),
                     y=np.concatenate([s.y for s in kept]),
                     z=np.concatenate([s.z for s in kept]),
                     spacing=max(map(survey_spacing, surveys, thinned)))
    log(f"  Combined: {len(merged):,} points")
    log(f"  Coarsest survey spacing: {merged.spacing:.1f} {merged.coord_unit}\n")
    return merged
