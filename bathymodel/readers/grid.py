# BathyModel — © Katfish Heavy Industries
# Licensed under the GNU GPL version 3 or later, with an additional permission
# under section 7 for Microsoft's runtime libraries; see NOTICE.txt and LICENSE.
"""Turning a grid of cells into a Survey, for every gridded format but BAG."""

import math
import re
from dataclasses import dataclass
from typing import Callable, Optional, Tuple

import numpy as np

from ..config import InputError
from ..interpret import US_SURVEY_FOOT_M
from ..survey import METRES_PER_DEGREE, Survey

_CUDEM_NODATA = -999999
_MAX_HEIGHT   = 40_000       # beyond any real depth or height, in feet or metres
_STRIP_CELLS  = 16_000_000   # cells handled at a time
_MAX_CELLS    = 16_000_000   # bigger grids are reduced; still ~20 cells per mm of model



@dataclass(frozen=True)
class GridOptions:
    """Settings that affect how a grid is read."""
    min_resolution_m: Optional[float] = None
    z_values: str = 'auto'
    merging: bool = False      # then z_values only fills in for files that do not say


@dataclass
class Raster:
    """What a gridded file says about itself, however it was opened."""
    rows: int
    cols: int
    transform: Tuple[float, ...]   # a, b, c, d, e, f: x = a·col + b·row + c, y = d·col + e·row + f
    nodata: Optional[float]
    crs: Optional[str]
    lonlat: bool
    xy_unit: Optional[str]
    z_unit: Optional[str]
    z_is: Optional[str]            # "elevation", "depth", or None if the file does not say
    read_rows: Callable            # (first, last) -> 2-D array
    centres: Optional[Tuple[np.ndarray, np.ndarray]] = None   # x per column and y per row,
                                                              # for unevenly spaced grids
    datum: Optional[str] = None    # vertical datum


def read_unit(name):
    """'ft', 'm' or None from the many ways files spell them."""
    name = (name or '').strip().lower()
    if re.match(r'(us[ _-]?(survey)?|international)?[ _-]*(foot|feet|ft)', name):
        return 'ft'
    if name == 'm' or re.match(r'met(re|er)s?\b', name):
        return 'm'
    return None


def looks_lonlat(x, y):
    return abs(x) <= 180 and abs(y) <= 90


def _cell_size_m(r):
    """Width and height of a cell in metres."""
    a, b, _, d, e, f = r.transform
    dx, dy = math.hypot(a, d), math.hypot(b, e)
    if r.lonlat:
        lat = f + d * r.cols / 2 + e * r.rows / 2
        return dx * METRES_PER_DEGREE * math.cos(math.radians(lat)), dy * METRES_PER_DEGREE
    k = US_SURVEY_FOOT_M if r.xy_unit == 'ft' else 1.0
    return dx * k, dy * k


def _points(r, stride_x, stride_y, if_unknown=None):
    """
    Returns (col, row, z, z_is) for every valid cell. With a stride, each block
    of cells is reduced to its shallowest value at the block's centre.
    Values that could be either are returned as if_unknown; None means as depths,
    but undecided.
    """
    starts_x = np.arange(0, r.cols, stride_x)
    centre_x = (starts_x + np.minimum(starts_x + stride_x, r.cols)) / 2
    strip    = max(1, _STRIP_CELLS // (r.cols * stride_y)) * stride_y
    out = []
    for first in range(0, r.rows, strip):
        last = min(first + strip, r.rows)
        data = r.read_rows(first, last)
        bad  = ~np.isfinite(data) | (data == _CUDEM_NODATA) | (np.abs(data) > _MAX_HEIGHT)
        if r.nodata is not None:
            bad |= data == r.nodata
        data[bad] = np.nan
        starts_y = np.arange(0, last - first, stride_y)
        centre_y = first + (starts_y + np.minimum(starts_y + stride_y, last - first)) / 2
        high = low = data
        if stride_x > 1 or stride_y > 1:
            high = np.fmax.reduceat(np.fmax.reduceat(data, starts_y, axis=0), starts_x, axis=1)
            low  = np.fmin.reduceat(np.fmin.reduceat(data, starts_y, axis=0), starts_x, axis=1)
        j, i = np.nonzero(np.isfinite(high))
        out.append((centre_x[i], centre_y[j], high[j, i], low[j, i]))
    col, row, high, low = (np.concatenate(a) for a in zip(*out))
    if r.z_is == 'elevation' or (r.z_is is None and (not len(low) or low.min() < 0)):
        return col, row, high, 'elevation'
    if r.z_is is None and if_unknown == 'elevation':
        return col, row, high, 'elevation'
    return col, row, low, r.z_is or if_unknown   # as depths, the smallest value is the shallowest


def grid_to_survey(r, kind, log, options):
    """
    Read every valid cell of a Raster. kind is the format's name, for messages.

    The Z Values setting is needed here, not only later in interpret(), because
    it decides which value in a block of cells is the shallowest.
    """
    min_resolution_m = options.min_resolution_m
    wanted = None if options.z_values == 'auto' else options.z_values
    if wanted and not options.merging:
        r.z_is = wanted
    log(f"⚑  {kind} detected — {r.rows}×{r.cols} grid")
    stride_x = stride_y = 1
    if min_resolution_m:
        # The tolerance stops 6.0000001 / 2 becoming 4
        stride_x, stride_y = (max(1, math.ceil(min_resolution_m / size - 1e-6))
                              for size in _cell_size_m(r))
        if stride_x > 1 or stride_y > 1:
            log(f"   Max Resolution {min_resolution_m:g} m: shallowest value kept from each "
                f"{stride_y}×{stride_x} cells")
    # Without this a 1 m mosaic of a whole bay runs out of memory
    fit = math.ceil(math.sqrt(r.rows * r.cols / (_MAX_CELLS * stride_x * stride_y)) - 1e-6)
    if fit > 1:
        stride_x, stride_y = stride_x * fit, stride_y * fit
        log(f"   Large grid: shallowest value kept from each {stride_y}×{stride_x} cells")
    col, row, z, z_is = _points(r, stride_x, stride_y, wanted)
    if not len(z):
        raise InputError(f"{kind} contains no valid data cells.")

    a, b, c, d, e, f = r.transform
    x, y = a * col + b * row + c, d * col + e * row + f
    if r.centres:
        x, y = (np.interp(at - 0.5, np.arange(len(v)), v) for at, v in zip((col, row), r.centres))
    if r.xy_unit and r.z_unit and r.xy_unit != r.z_unit:
        log(f"   Heights converted from {r.z_unit} to {r.xy_unit}")
        z = z * (US_SURVEY_FOOT_M if r.xy_unit == 'm' else 1 / US_SURVEY_FOOT_M)
    elif r.xy_unit == 'ft' and not r.z_unit:
        log("  ⚠  The file does not state its height unit — assuming feet, like its coordinates")
    log(f"✓  {len(z):,} valid cells loaded")
    if z_is is None:
        log("  ⚠  Every value is positive and the file does not say what they are — "
            "treated as depths. If they are heights, set Z Values to Elevations.")
    return Survey(x, y, z, r.xy_unit, z_is=z_is, lonlat=r.lonlat, crs=r.crs, datum=r.datum)
