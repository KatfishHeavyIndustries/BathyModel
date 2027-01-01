# BathyModel — © Katfish Heavy Industries
# Licensed under the GNU GPL version 3 or later, with an additional permission
# under section 7 for Microsoft's runtime libraries; see NOTICE.txt and LICENSE.
"""BAG (Bathymetric Attributed Grid) files, standard and variable resolution."""

import re
import xml.etree.ElementTree as ET
from dataclasses import dataclass
from typing import Optional

import numpy as np

from ..config import InputError
from ..datum import datum_from_wkt, find_datum
from ..surface import highest_per_cell
from ..survey import METRES_PER_DEGREE, Survey

_NODATA = 1_000_000.0
_CHUNK_POINTS = 4_000_000   # refinement points handled at a time

_VR_FIELDS = {'index', 'dimensions_x', 'dimensions_y', 'resolution_x', 'resolution_y',
              'sw_corner_x', 'sw_corner_y'}


@dataclass
class _Grid:
    """Where the elevation grid sits. x0, y0 is the centre of its south-west cell."""
    x0: float
    y0: float
    dx: float
    dy: float
    crs: Optional[str]
    lonlat: bool


def _open(filepath):
    try:
        import h5py
    except ImportError:
        raise ImportError(
            "h5py is required to open BAG files.\n"
            "Install it with:  pip install h5py"
        )
    return h5py.File(filepath, 'r')


def _metadata_xml(raw):
    """Metadata as text, whichever way HDF5 stored it."""
    if hasattr(raw, 'decode'):
        text = raw.decode('utf-8', errors='replace')
    else:
        flat = raw.ravel()
        if flat.dtype.kind in ('S', 'O'):
            text = b''.join(v if isinstance(v, bytes) else v.encode('utf-8')
                            for v in flat).decode('utf-8', errors='replace')
        else:
            text = bytes(flat.tolist()).decode('utf-8', errors='replace')
    # Drop the declaration and namespaces so tags can be found by plain name
    text = re.sub(r'<[?]xml[^?]*[?]>', '', text).strip('\0 \r\n\t')
    text = re.sub(r'\s+xmlns(?::\w+)?="[^"]*"', '', text)
    text = re.sub(r'(</?)\w+:', r'\1', text)
    return re.sub(r'(\s)\w+:(\w+=")', r'\1\2', text)


def _text(root, path):
    el = root.find(path)
    return ''.join(el.itertext()).strip() if el is not None else ''


def _coordinate_system(root):
    """The horizontal coordinate system named in the metadata, or None."""
    for el in root.iterfind('.//referenceSystemInfo'):
        name = _text(el, './/code')
        if re.match(r'(PROJ|GEOG|GEOD|COMPD|COMPOUND|BOUND)', name):
            return name
        # BAG 1.4 and older: projection, datum and zone in separate elements
        zone = _text(el, './/zone')
        if name.upper() == 'UTM' and re.fullmatch(r'-?\d+', zone) and 1 <= abs(int(zone)) <= 60:
            zone, datum = int(zone), _text(el, './/datum//code').upper().replace(' ', '')
            if datum in ('NAD83', 'NAD1983') and 1 <= zone <= 23:
                return f'EPSG:{26900 + zone}'
            if datum in ('WGS84', 'WGS1984'):
                return f'EPSG:{(32600 if zone > 0 else 32700) + abs(zone)}'
    return None


def _vertical_datum(root):
    """The vertical datum named in the metadata, or None."""
    for el in root.iterfind('.//referenceSystemInfo'):
        if el.find('.//zone') is not None:
            continue   # BAG 1.4 and older: this is the horizontal system
        for code in el.iterfind('.//code'):
            name  = ''.join(code.itertext())
            datum = datum_from_wkt(name) if '[' in name else find_datum(name)
            if datum:
                return datum
    return None


def _georeference(root, shape):
    rows, cols = shape
    crs = _coordinate_system(root)

    # Corner point and cell size: exact. Only the south-west corner is used
    # because files disagree about what the north-east one means.
    corner = re.findall(r'[-+\d.eE]+', _text(root, './/cornerPoints'))
    sizes  = {}
    for el in root.iterfind('.//axisDimensionProperties'):
        size = re.search(r'[-+\d.eE]+', _text(el, './/resolution'))
        if size:
            sizes[_text(el, './/dimensionName').lower()] = float(size.group())
    if len(corner) >= 2 and sizes:
        dx = sizes.get('column') or next(iter(sizes.values()))
        dy = sizes.get('row') or dx
        x0, y0 = float(corner[0]), float(corner[1])
        in_degrees = abs(x0) <= 180 and abs(y0) <= 90
        lonlat = crs.startswith('GEO') if crs else in_degrees
        return _Grid(x0, y0, dx, dy, crs, lonlat), True

    # Otherwise the bounding box, which is lat/lon and usually rounded
    box = {}
    for side in ('westBoundLongitude', 'eastBoundLongitude',
                 'southBoundLatitude', 'northBoundLatitude'):
        try:
            box[side[0]] = float(_text(root, f'.//{side}'))
        except ValueError:
            raise InputError("Could not find the survey's position in the BAG metadata "
                             "(no corner point and no bounding box).")
    return _Grid(box['w'], box['s'],
                 (box['e'] - box['w']) / max(cols - 1, 1),
                 (box['n'] - box['s']) / max(rows - 1, 1), None, True), False


def _grid_points(grid, elev, use=None):
    """Valid cells of the elevation grid as x, y, z arrays."""
    valid = (elev != _NODATA) & np.isfinite(elev)
    if use is not None:
        valid &= use
    r, c = np.nonzero(valid)
    return grid.x0 + c * grid.dx, grid.y0 + r * grid.dy, elev[r, c].astype(float)


def _refinement_points(grid, meta, depth, cap):
    """
    Yield x, y, z arrays for every refinement grid.

    Each grid cell with a refinement holds a small grid of its own, whose
    south-west node is offset from the south-west corner of the cell.
    cap : (x, y) size within which only the shallowest point is kept, or None.
    """
    rows, cols = np.nonzero((meta['dimensions_x'] > 0) & (meta['dimensions_y'] > 0))
    cells = meta[rows, cols]
    west  = grid.x0 + (cols - .5) * grid.dx + cells['sw_corner_x'].astype(float)
    south = grid.y0 + (rows - .5) * grid.dy + cells['sw_corner_y'].astype(float)
    shapes = np.column_stack([cells['dimensions_x'], cells['dimensions_y']]).astype(np.int64)

    # Refinements of the same shape are expanded together
    for nx, ny in np.unique(shapes, axis=0):
        same  = np.flatnonzero((shapes[:, 0] == nx) & (shapes[:, 1] == ny))
        count = nx * ny
        step  = max(1, _CHUNK_POINTS // count)
        j, i  = (a.ravel() for a in np.divmod(np.arange(count), nx))   # row, column
        for k in range(0, len(same), step):
            part  = same[k:k + step]
            index = cells['index'][part].astype(np.int64)[:, None] + np.arange(count)
            if index.max() >= len(depth):
                raise InputError("VR BAG is damaged: refinement data is shorter than "
                                 "its index says.")
            z = depth[index].astype(float).ravel()
            x = (west[part][:, None] + i * cells['resolution_x'][part][:, None].astype(float)).ravel()
            y = (south[part][:, None] + j * cells['resolution_y'][part][:, None].astype(float)).ravel()
            valid = (z != _NODATA) & np.isfinite(z)
            x, y, z = x[valid], y[valid], z[valid]
            if cap and len(x):
                keep = highest_per_cell(x / cap[0], y / cap[1], z, 1.0)
                x, y, z = x[keep], y[keep], z[keep]
            yield x, y, z


def read_bag(filepath, log=lambda _: None, min_resolution_m=None):
    with _open(filepath) as f:
        root = f['/BAG_root']
        elev = root['elevation'][:]
        raw  = root['metadata'][()]
        vr   = 'varres_metadata' in root and 'varres_refinements' in root
        meta = depth = None
        if vr:
            meta, fields = root['varres_metadata'][:], root['varres_refinements'].dtype.names
            missing = _VR_FIELDS - set(meta.dtype.names or ())
            if missing or 'depth' not in (fields or ()):
                log(f"  ⚠  Refinement layers not readable (missing: "
                    f"{', '.join(sorted(missing)) or 'depth'}) — using the coarse grid only")
                vr = False
            else:
                depth = root['varres_refinements']['depth'].ravel()

    try:
        xml = ET.fromstring(_metadata_xml(raw))
    except ET.ParseError as e:
        raise InputError(f"The BAG metadata is not valid XML ({e}).")
    grid, exact = _georeference(xml, elev.shape)

    log("⚑  BAG format detected — " + ("Variable Resolution (VR)" if vr else "Standard"))
    metres = METRES_PER_DEGREE if grid.lonlat else 1.0
    log(f"✓  Grid: {elev.shape[0]} × {elev.shape[1]} cells of {grid.dy * metres:.1f} m")
    if not exact:
        log("  ⚠  No exact position in the file — using its rounded lat/lon bounding box, "
            "so size and position are approximate")

    cap = None
    if min_resolution_m:
        cy  = min_resolution_m / metres
        cap = (cy / np.cos(np.radians(grid.y0)) if grid.lonlat else cy, cy)

    if vr:
        refined = (meta['dimensions_x'] > 0) & (meta['dimensions_y'] > 0)
        if refined.any():
            res = meta['resolution_x'][refined].astype(float) * metres
            log(f"   {int(refined.sum()):,} refined cells, resolution "
                f"{res.min():.2g} – {res.max():.2g} m")
        parts = list(_refinement_points(grid, meta, depth, cap))
        parts.append(_grid_points(grid, elev, ~refined))
        x, y, z = (np.concatenate(a) for a in zip(*parts))
    else:
        x, y, z = _grid_points(grid, elev)
    if not len(x):
        raise InputError("BAG contains no valid soundings.")

    if cap:
        total = len(x)
        keep  = highest_per_cell(x / cap[0], y / cap[1], z, 1.0)
        if len(keep) < total or vr:
            x, y, z = x[keep], y[keep], z[keep]
            log(f"   Max Resolution {min_resolution_m:g} m: shallowest point kept in each cell")
    log(f"   {len(x):,} soundings loaded")
    if z.min() >= 0:
        # BAG values are elevations by definition, so this is genuine
        log("  ⚠  Every value is above the vertical datum — this survey is all land")
    return Survey(x, y, z, "m", z_is="elevation", lonlat=grid.lonlat, crs=grid.crs,
                  datum=_vertical_datum(xml))
