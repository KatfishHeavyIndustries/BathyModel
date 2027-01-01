# BathyModel — © Katfish Heavy Industries
# Licensed under the GNU GPL version 3 or later, with an additional permission
# under section 7 for Microsoft's runtime libraries; see NOTICE.txt and LICENSE.
"""Combine several survey files into one point cloud."""

import os
from dataclasses import replace

import numpy as np
from scipy.interpolate import LinearNDInterpolator
from scipy.spatial import KDTree

from .config import CELL_MM, MAX_DIM_MM, InputError
from .datum import datum_from_filename
from .interpret import convert_unit, interpret
from .readers import load_survey
from .surface import coverage, estimate_spacing, highest_per_cell, survey_spacing
from .survey import project_lonlat

_COVER_FACTOR   = 1.5   # a survey covers ground within this × its point spacing
_MIN_PAIRS      = 20    # fewer shared points than this say nothing about a height difference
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
                "Coordinate compatibility check failed:\n"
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


def _height_difference(a, b, sample=5000):
    """
    Median height of survey a above survey b where they overlap, or None if they
    share too few points. Points of the sparser survey are compared with the
    nearest of the denser one, and only when closer than the denser one's own
    spacing: on a slope, wider pairs measure the slope instead.
    """
    box   = [f(p, q) for f, p, q in zip((max, min, max, min), a.bounds, b.bounds)]
    parts = [s.take((s.x >= box[0]) & (s.x <= box[1]) & (s.y >= box[2]) & (s.y <= box[3]))
             for s in (a, b)]
    if min(map(len, parts)) < _MIN_PAIRS:
        return None
    xy      = [np.column_stack([s.x - box[0], s.y - box[2]]) for s in parts]
    spacing = [estimate_spacing(p) for p in xy]
    dense   = int(spacing[1] < spacing[0])
    sparse  = 1 - dense
    picked  = np.arange(len(xy[sparse]))
    if len(picked) > sample:
        picked = np.random.default_rng(0).choice(picked, sample, replace=False)
    distance, nearest = KDTree(xy[dense]).query(xy[sparse][picked])
    close = distance < spacing[dense]
    if close.sum() < _MIN_PAIRS:
        return None
    above = float(np.median(parts[dense].z[nearest[close]] - parts[sparse].z[picked[close]]))
    return above if dense == 0 else -above


def _datum_question(surveys, names, log):
    """
    A message for the user if the files name different vertical datums, or None.
    Heights are never converted; that needs a model of the local tides.
    """
    datums = []
    for i, (s, name) in enumerate(zip(surveys, names)):
        datum = s.datum
        if datum is None:
            datum = datum_from_filename(name)
            log(f"  [{i+1}] vertical datum {datum} taken from the file name" if datum else
                f"  [{i+1}] vertical datum not stated, assumed to match")
        datums.append(datum)
    different = list(dict.fromkeys(d for d in datums if d))
    if len(different) < 2:
        return None

    lines = ["These files use different vertical datums:"]
    for datum in different:
        lines.append(f"  {datum}: " + ', '.join(n for n, d in zip(names, datums) if d == datum))
    for i, a in enumerate(surveys):
        for j, b in enumerate(surveys[:i]):
            if not (datums[i] and datums[j]) or datums[i] == datums[j]:
                continue
            above = _height_difference(b, a)
            if above is not None:
                high, low = (names[j], names[i]) if above >= 0 else (names[i], names[j])
                lines.append(f"Where they overlap, {high} is {abs(above):.2f} "
                             f"{a.coord_unit} higher than {low}.")
    lines += ["The model may have a false step between them, and the higher survey hides "
              "the lower one.",
              "Heights are not converted. NOAA's free VDatum tool can put them on one datum first."]
    return '\n'.join(lines)


def _thin_to_own_scale(s, model_mm=MAX_DIM_MM):
    """
    Thin one survey using its OWN footprint scale so a small pier survey
    retains its detail even when merged with a much larger dense survey.
    Using the combined scale would map 15ft pier spacing to sub-1mm and
    discard 80% of pier points.
    """
    own_span  = max(s.x.max() - s.x.min(), s.y.max() - s.y.min())
    own_scale = model_mm / own_span if own_span > 0 else 1.0
    return s.take(highest_per_cell((s.x - s.x.min()) * own_scale,
                                   (s.y - s.y.min()) * own_scale, s.z, CELL_MM))


def _spacings(surveys):
    """Typical distance between neighbouring points in each survey."""
    return [estimate_spacing(np.column_stack([s.x - s.x.min(), s.y - s.y.min()]))
            if len(s) > 1 else 0.0 for s in surveys]


def _shoalest_where_overlapping(surveys, compare=None):
    """
    Drop each point that lies below another survey's surface, so the shallowest
    survey wins wherever they overlap and each keeps its own resolution.
    Where two surveys agree exactly, the earlier file's points are kept.

    A much coarser survey is only trusted at its own soundings: the surface
    between them is a guess, and must not replace a detailed survey's data.
    compare : the spacings that decide which survey is much coarser, when they are
              not those of the surveys given.
    """
    shared = np.array([s.bounds for s in surveys]).mean(axis=0)
    xy = [np.column_stack([s.x - shared[0], s.y - shared[2]]) for s in surveys]
    keep = [np.ones(len(s), dtype=bool) for s in surveys]
    spacing = _spacings(surveys)
    compare = compare or spacing
    for j, other in enumerate(surveys):
        if len(other) < 4:
            continue
        surface = tree = None
        for i, s in enumerate(surveys):
            if i == j or max(_gap(s.bounds, other.bounds)) > 0:
                continue
            if compare[j] > _COARSER_FACTOR * compare[i]:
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

    confirm : called with a message when the files look incompatible, or name
              different vertical datums. Return False to cancel, in which case
              merge_surveys returns None.
    Raises InputError when the files' coordinate systems cannot be combined.
    """
    log(f"Merging {len(file_list)} files:")
    names   = [os.path.basename(f) for f in file_list]
    surveys = []
    for i, fpath in enumerate(file_list):
        s = load_survey(fpath, log=log, min_resolution_m=settings.min_resolution_m,
                        z_values=settings.z_values, merging=True, units=settings.units)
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

    question = _datum_question(surveys, names, log)
    if question:
        log("  ⚠  " + question.replace('\n', '\n     '))
        if not confirm(question):
            return None

    thinned = []
    for i, s in enumerate(surveys):
        t = _thin_to_own_scale(s, settings.model_mm)
        thinned.append(t)
        if len(t) < len(s):
            log(f"  [{i+1}] thinned: {len(s):,} → {len(t):,} pts")
    # Thinning depends on the model's size; which survey wins must not
    standard = None
    if settings.model_mm != MAX_DIM_MM:
        standard = _spacings([_thin_to_own_scale(s) for s in surveys])
    kept    = _shoalest_where_overlapping(thinned, standard)
    dropped = sum(map(len, thinned)) - sum(map(len, kept))
    if dropped:
        log(f"  Overlap: {dropped:,} deeper points dropped where surveys overlap")

    # Judging every gap by the coarsest survey would fill the gaps in a detailed one
    spacing = list(map(survey_spacing, surveys, thinned))
    merged  = replace(surveys[0],
                      x=np.concatenate([s.x for s in kept]),
                      y=np.concatenate([s.y for s in kept]),
                      z=np.concatenate([s.z for s in kept]),
                      spacing=np.repeat(spacing, list(map(len, kept))),
                      covered=coverage(thinned, spacing, settings.edge_factor, settings.nom_ft),
                      datum=None)
    log(f"  Combined: {len(merged):,} points")
    log(f"  Point spacing of each file: {', '.join(f'{v:.1f}' for v in spacing)} {merged.coord_unit}\n")
    return merged
