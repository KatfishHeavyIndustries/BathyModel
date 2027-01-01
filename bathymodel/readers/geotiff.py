# BathyModel — © Katfish Heavy Industries
# Licensed under the GNU GPL version 3 or later, with an additional permission
# under section 7 for Microsoft's runtime libraries; see NOTICE.txt and LICENSE.
"""GeoTIFF bathymetry, via rasterio or a Pillow fallback."""

import os
import re
import warnings

import numpy as np

from ..config import InputError
from ..datum import datum_from_wkt
from .grid import GridOptions, Raster, grid_to_survey, looks_lonlat, read_unit

_NO_POSITION = ("This image does not say where it is on the ground.\n"
                "If it came with a .tfw file, put that in the same folder, "
                "with the same name as the image.")


def _says_heights(description, wkt):
    """True if the band name or vertical datum says values are positive up."""
    return (bool(re.search(r'elevation|height|topo', description or '', re.I))
            or bool(re.search(r'VERT(_CS|CRS)\[', wkt)
                    and re.search(r'\bup\b', wkt[wkt.index('VERT'):], re.I)))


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
    lonlat = crs.is_geographic if crs else looks_lonlat(t.c, t.f)
    return Raster(
        src.height, src.width, tuple(t)[:6], src.nodata,
        crs.to_string() if crs else None, lonlat,
        'm' if lonlat else read_unit(crs.linear_units) if crs else None,
        read_unit(src.units[0]) or read_unit(vert.group(1) if vert else None),
        'elevation' if _says_heights(src.descriptions[0], wkt) else None, read_rows,
        datum=datum_from_wkt(wkt))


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
    lonlat = keys[1024] == 2 if keys.get(1024) in (1, 2) else looks_lonlat(transform[2], transform[5])

    nodata = tag.get(42113)   # stored as text
    if isinstance(nodata, tuple):
        nodata = nodata[0]
    try:
        nodata = float(str(nodata).strip('\0 '))
    except ValueError:
        nodata = None
    unit = {9001: 'm', 9002: 'ft', 9003: 'ft'}
    return Raster(data.shape[0], data.shape[1], transform, nodata, crs,
                   lonlat, 'm' if lonlat else unit.get(keys.get(3076)), unit.get(keys.get(4099)),
                   None, lambda first, last: data[first:last].astype(float))


def read_geotiff(filepath, log=lambda _: None, options=GridOptions()):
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
            return grid_to_survey(_describe_pillow(img, filepath), 'GeoTIFF', log, options)
    with warnings.catch_warnings():
        warnings.simplefilter('ignore', rasterio.errors.NotGeoreferencedWarning)   # we say so ourselves
        src = rasterio.open(filepath)
    with src:
        return grid_to_survey(_describe_rasterio(src), 'GeoTIFF', log, options)
