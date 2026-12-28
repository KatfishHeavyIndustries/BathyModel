# BathyModel — © Katfish Heavy Industries
# Licensed under the GNU GPL version 3; see LICENSE.
"""Combine several survey files into one point cloud."""

import os

import numpy as np

from .config import CELL_MM, MAX_DIM_MM
from .readers import load_survey
from .survey import Survey


def _overlap(bounds):
    x_overlap = max(0, min(b[1] for b in bounds) - max(b[0] for b in bounds))
    y_overlap = max(0, min(b[3] for b in bounds) - max(b[2] for b in bounds))
    return x_overlap, y_overlap


def check_coordinate_compatibility(surveys, tolerance=5000, log=lambda _: None):
    """
    Verify that the surveys' bounding boxes overlap or abut within *tolerance*
    coordinate units.  Returns (compatible: bool, message: str).
    Also warns when overlap is large enough to suggest same-area surveys.
    """
    bounds = [s.bounds for s in surveys]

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

    # ── Overlap warning ───────────────────────────────────────────────────────
    x_overlap, y_overlap = _overlap(bounds)
    overlap_area  = x_overlap * y_overlap
    smaller_area  = min((b[1] - b[0]) * (b[3] - b[2]) for b in bounds)
    overlap_fraction = overlap_area / smaller_area if smaller_area > 0 else 0

    if overlap_fraction > 0.20:
        log(f"  ⚠  Large overlap detected ({overlap_fraction:.0%} of smaller survey)")
        log(f"     Shoal bias applied in overlap zone — if surveys are from")
        log(f"     different time periods, consider processing separately")

    return True, "compatible"


def _thin_to_own_scale(s):
    """
    Thin one survey using its OWN footprint scale so a small pier survey
    retains its detail even when merged with a much larger dense survey.
    Using the combined scale would map 15ft pier spacing to sub-1mm and
    discard 80% of pier points.
    """
    x, y, z = s.x, s.y, s.z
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
    return Survey(x[keep], y[keep], z[keep], s.coord_unit)


def merge_surveys(file_list, log=print, confirm=lambda message: True):
    """
    Load, thin and concatenate several files into one Survey.

    confirm : called with a message when the files look incompatible.
              Return False to cancel, in which case merge_surveys returns None.
    """
    log(f"Merging {len(file_list)} files:")
    surveys = []
    for i, fpath in enumerate(file_list):
        s = load_survey(fpath, log=log)
        surveys.append(s)
        log(f"  [{i+1}] {os.path.basename(fpath)}  ({len(s):,} pts)")
    coord_unit = surveys[0].coord_unit

    thinned = []
    for i, s in enumerate(surveys):
        t = _thin_to_own_scale(s)
        thinned.append(t)
        if len(t) < len(s):
            log(f"  [{i+1}] thinned: {len(s):,} → {len(t):,} pts")

    ok, msg = check_coordinate_compatibility(surveys, log=log)
    if ok:
        x_ov, y_ov = _overlap([s.bounds for s in surveys])
        log(f"  Coordinate check: compatible "
            f"(X overlap: {x_ov:.0f} {coord_unit}, "
            f"Y overlap: {y_ov:.0f} {coord_unit})")
    elif not confirm(msg):
        return None

    merged = Survey(np.concatenate([t.x for t in thinned]),
                    np.concatenate([t.y for t in thinned]),
                    np.concatenate([t.z for t in thinned]),
                    coord_unit)
    log(f"  Combined: {len(merged):,} points\n")
    return merged
