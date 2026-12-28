# BathyModel — © Katfish Heavy Industries
# Licensed under the GNU GPL version 3; see LICENSE.
"""GeoTIFF bathymetry, via rasterio or a Pillow fallback."""

import math
import os
import re
import warnings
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

_NO_POSITION = ("This image does not say where it is on the ground.\n"
                "If it came with a .tfw file, put that in the same folder, "
                "with the same name as the image.")


@dataclass
class _Raster:
    """What a GeoTIFF says about itself, however it was opened."""
    rows: int
    cols: int
    transform: Tuple[float, ...]   # a, b, c, d, e, f: x = a·col + b·row + c, y = d·col + e·row + f
    nodata: Optional[float]
    crs: Optional[str]
    lonlat: bool
    xy_unit: Optional[str]
    z_unit: Optional[str]
    heights: bool                  # the file says its values are positive up
    read_rows: Callable            # (first, last) -> 2-D array


def _unit(name):
    """'ft', 'm' or None from the many ways files spell them."""
    name = (name or '').strip().lower()
    if re.match(r'(us[ _-]?(survey)?|international)?[ _-]*(foot|feet|ft)', name):
        return 'ft'
    if name == 'm' or re.match(r'met(re|er)s?\b', name):
        return 'm'
    return None


def _says_heights(description, wkt):
    """True if the band name or vertical datum says values are positive up."""
    return (bool(re.search(r'elevation|height|topo', description or '', re.I))
            or bool(re.search(r'VERT(_CS|CRS)\[', wkt)
                    and re.search(r'\bup\b', wkt[wkt.index('VERT'):], re.I)))


def _looks_lonlat(x, y):
    return abs(x) <= 180 and abs(y) <= 90


def _describe_rasterio(src):
    crs  = src.crs
    wkt  = crs.to_wkt() if crs else ''
    vert = re.search(r'VERT(?:_CS|CRS)\[.*?UNIT\["([^"]+)"', wkt, re.S)
    scale, offset = src.scales[0], src.offsets[0]

    def read_rows(first, last):
        data = src.read(1, window=((first, last), (0, src.width))).astype(float)
        if (scale, offset) != (1.0, 0.0):
            data = np.where(data == src.nodata, np.nan, data * scale + offset)
        return data

    t = src.transform
    if t.is_identity:   # rasterio also looks for a .tfw, so there is none
        raise InputError(_NO_POSITION)
    lonlat = crs.is_geographic if crs else _looks_lonlat(t.c, t.f)
    return _Raster(
        src.height, src.width, tuple(t)[:6], src.nodata,
        crs.to_string() if crs else None, lonlat,
        'm' if lonlat else _unit(crs.linear_units) if crs else None,
        _unit(src.units[0]) or _unit(vert.group(1) if vert else None),
        _says_heights(src.descriptions[0], wkt), read_rows)


def _world_file(filepath):
    """The transform in the .tfw beside an image, or None."""
    stem = os.path.splitext(filepath)[0]
    for ext in ('.tfw', '.TFW', '.tifw', '.wld'):
        if os.path.exists(stem + ext):
            with open(stem + ext) as f:
                a, d, b, e, x, y = (float(v) for v in f.read().split()[:6])
            # The file gives the centre of the first cell; we need its corner
            return a, b, x - (a + b) / 2, d, e, y - (d + e) / 2
    return None


def _describe_pillow(img, filepath):
    tag = getattr(img, 'tag_v2', {}) or {}

    # ModelPixelScaleTag = 33550 → (ScaleX, ScaleY, ScaleZ)
    # ModelTiepointTag   = 33922 → (I, J, K, X, Y, Z) per tiepoint
    pixel_scale, tiepoints = tag.get(33550), tag.get(33922)
    world = None
    if pixel_scale is None or tiepoints is None:
        world = _world_file(filepath)
        if world is None:
            raise InputError(_NO_POSITION)
    data = np.array(img)
    if data.ndim == 3:
        data = data[:, :, 0]   # first band

    # GeoKeyDirectoryTag: groups of (key, location, count, value); 0 = value is inline
    flat = tag.get(34735) or ()
    keys = {flat[i]: flat[i + 3] for i in range(4, len(flat) - 3, 4) if flat[i + 1] == 0}
    epsg = keys.get(3072) or keys.get(2048)
    crs  = f"EPSG:{epsg}" if epsg and epsg < 32767 else None

    if world:
        transform = world
    else:
        dx, dy = float(pixel_scale[0]), float(pixel_scale[1])
        i, j, x, y = (float(tiepoints[k]) for k in (0, 1, 3, 4))
        half = 0.5 if keys.get(1025) == 2 else 0.0   # tie point is a cell centre, not a corner
        transform = (dx, 0., x - (i + half) * dx, 0., -dy, y + (j + half) * dy)
    lonlat = keys[1024] == 2 if keys.get(1024) in (1, 2) else _looks_lonlat(transform[2], transform[5])

    nodata = tag.get(42113)   # stored as text
    if isinstance(nodata, tuple):
        nodata = nodata[0]
    try:
        nodata = float(str(nodata).strip('\0 '))
    except ValueError:
        nodata = None
    unit = {9001: 'm', 9002: 'ft', 9003: 'ft'}
    return _Raster(data.shape[0], data.shape[1], transform, nodata, crs,
                   lonlat, 'm' if lonlat else unit.get(keys.get(3076)), unit.get(keys.get(4099)),
                   False, lambda first, last: data[first:last].astype(float))


def _cell_size_m(r):
    """Width and height of a cell in metres."""
    a, b, _, d, e, f = r.transform
    dx, dy = math.hypot(a, d), math.hypot(b, e)
    if r.lonlat:
        lat = f + d * r.cols / 2 + e * r.rows / 2
        return dx * METRES_PER_DEGREE * math.cos(math.radians(lat)), dy * METRES_PER_DEGREE
    k = US_SURVEY_FOOT_M if r.xy_unit == 'ft' else 1.0
    return dx * k, dy * k


def _points(r, stride_x, stride_y):
    """
    Returns (col, row, z, z_is) for every valid cell. With a stride, each block
    of cells is reduced to its shallowest value at the block's centre.
    z_is is None if the grid could hold positive depths instead of heights.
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
    if r.heights or not len(low) or low.min() < 0:
        return col, row, high, 'elevation'
    return col, row, low, None   # as depths, the smallest value is the shallowest


def _to_survey(r, log, min_resolution_m):
    log(f"⚑  GeoTIFF detected — {r.rows}×{r.cols} grid")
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
    col, row, z, z_is = _points(r, stride_x, stride_y)
    if not len(z):
        raise InputError("GeoTIFF contains no valid data cells.")

    a, b, c, d, e, f = r.transform
    x, y = a * col + b * row + c, d * col + e * row + f
    if r.xy_unit and r.z_unit and r.xy_unit != r.z_unit:
        log(f"   Heights converted from {r.z_unit} to {r.xy_unit}")
        z = z * (US_SURVEY_FOOT_M if r.xy_unit == 'm' else 1 / US_SURVEY_FOOT_M)
    elif r.xy_unit == 'ft' and not r.z_unit:
        log("  ⚠  The file does not state its height unit — assuming feet, like its coordinates")
    log(f"✓  {len(z):,} valid cells loaded")
    if z_is is None:
        log("  ⚠  Every value is positive and the file does not say what they are — "
            "treated as depths. If they are heights, set Z Values to Elevations.")
    return Survey(x, y, z, r.xy_unit, z_is=z_is, lonlat=r.lonlat, crs=r.crs)


def read_geotiff(filepath, log=lambda _: None, min_resolution_m=None):
    """
    Read a GeoTIFF bathymetry file and return a Survey.
    Uses rasterio when available for full CRS support; falls back to a
    Pillow-based reader for simple north-up GeoTIFFs.
    """
    try:
        import rasterio
    except ImportError as e:
        from PIL import Image
        log(f"  rasterio is not available ({e}) — using the simpler built-in reader")
        with Image.open(filepath) as img:
            return _to_survey(_describe_pillow(img, filepath), log, min_resolution_m)
    with warnings.catch_warnings():
        warnings.simplefilter('ignore', rasterio.errors.NotGeoreferencedWarning)   # we say so ourselves
        src = rasterio.open(filepath)
    with src:
        return _to_survey(_describe_rasterio(src), log, min_resolution_m)
