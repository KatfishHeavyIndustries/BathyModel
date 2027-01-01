# BathyModel — © Katfish Heavy Industries
# Licensed under the GNU GPL version 3 or later, with an additional permission
# under section 7 for Microsoft's runtime libraries; see NOTICE.txt and LICENSE.
"""
NetCDF grids (.nc), such as EMODnet, GEBCO and NOAA elevation models.
Version 4 files are HDF5 inside and are read with h5py; older ones with scipy.
"""

import re
from contextlib import contextmanager
from dataclasses import dataclass
from typing import Any, Dict, Optional, Tuple

import numpy as np

from ..config import InputError
from ..datum import datum_from_wkt, find_datum
from .grid import GridOptions, Raster, grid_to_survey, looks_lonlat, read_unit

# What a missing cell holds when the file does not name a value (NetCDF defaults)
_DEFAULT_FILL = {'i2': -32767, 'i4': -2147483647}
_CACHE_BYTES  = 256 * 1024 ** 2
_DEPTH        = r'depth'
_HEIGHT       = r'elev|height|altitude|topo|bathy|\bdem\b'
# Names that hold a grid's main values, best first
_MAIN_NAMES   = ('elevation', 'depth', 'bathymetry', 'topo', 'z', 'band1')
_NOT_THE_GRID = r'min|max|st_?dev|std|count|flag|index|uncert|error|weight|source|\btid\b'


@dataclass
class _Variable:
    """A NetCDF variable, whichever library opened the file."""
    name: str
    data: Any                              # array-like, read by slicing
    attrs: Dict[str, Any]
    dims: Tuple[Optional[str], ...]        # name of the coordinate for each axis

    @property
    def shape(self):
        return self.data.shape

    def text(self, key):
        value = self.attrs.get(key, '')
        if isinstance(value, np.ndarray):
            value = value.flat[0] if value.size else ''
        return value.decode(errors='replace') if isinstance(value, bytes) else str(value)

    def number(self, key):
        try:
            return float(np.ravel(self.attrs[key])[0])
        except (KeyError, IndexError, TypeError, ValueError):
            return None


def _from_hdf5(f):
    import h5py
    found = {}

    def visit(name, item):
        if not isinstance(item, h5py.Dataset):
            return
        dims = tuple(d[0].name.lstrip('/') if len(d) else None for d in item.dims)
        if item.ndim == 1 and item.attrs.get('CLASS') == b'DIMENSION_SCALE':
            if item.attrs.get('NAME', b'').startswith(b'This is a netCDF dimension but not'):
                return   # a length only; it has no coordinates
            dims = (name,)
        found[name] = _Variable(name, item, dict(item.attrs), dims)
    f.visititems(visit)
    return found


@contextmanager
def _open(filepath):
    """Yields {name: _Variable}."""
    with open(filepath, 'rb') as f:
        magic = f.read(8)
    if magic == b'\x89HDF\r\n\x1a\n':
        import h5py
        # Grids can be packed in blocks of thousands of rows; keep unpacked ones at hand
        with h5py.File(filepath, 'r', rdcc_nbytes=_CACHE_BYTES) as f:
            yield _from_hdf5(f)
    elif magic[:4] in (b'CDF\x01', b'CDF\x02'):
        from scipy.io import netcdf_file
        with netcdf_file(filepath, 'r', mmap=False) as f:
            yield {name: _Variable(name, v.data, v._attributes, tuple(v.dimensions))
                   for name, v in f.variables.items()}
    elif magic[:4] == b'CDF\x05':
        raise InputError("This NetCDF file uses the CDF-5 format, which is not supported.\n"
                         "Convert it to NetCDF-4 first.")
    else:
        raise InputError("This is not a NetCDF grid. Some CNC programs also use the .nc ending.")


def _axis(v):
    """'x', 'y' or None for a coordinate variable."""
    says = ' '.join(v.text(k) for k in ('standard_name', 'units', 'axis', 'long_name')).lower()
    name = v.name.split('/')[-1].lower()
    if (re.search(r'longitude|degrees?_?e(ast)?\b|projection_x|\bx\b', says)
            or re.fullmatch(r'lon(gitude)?|x|easting', name)):
        return 'x'
    if (re.search(r'latitude|degrees?_?n(orth)?\b|projection_y|\by\b', says)
            or re.fullmatch(r'lat(itude)?|y|northing', name)):
        return 'y'
    return None


def _find_axes(v, variables):
    """The coordinate variables for the last two axes of a grid, or None."""
    axes = []
    for dim, size in zip(v.dims[-2:], v.shape[-2:]):
        c = variables.get(dim)
        if c is None or c.shape != (size,) or size < 2 or not _axis(c):
            return None
        axes.append(c)
    return axes if _axis(axes[0]) != _axis(axes[1]) else None


def _z_is(v):
    """
    Whether values are 'elevation' or 'depth', and whether that is firm. A name
    alone is not: files often hold negative values in a variable called depth.
    """
    positive = v.text('positive').lower()
    if positive in ('up', 'down'):
        return ('elevation' if positive == 'up' else 'depth'), True
    for says, firm in ((v.text('standard_name'), True), (v.name, False), (v.text('long_name'), False)):
        if re.search(_DEPTH, says, re.I):
            return 'depth', firm
        if re.search(_HEIGHT.replace('|bathy', ''), says, re.I):
            return 'elevation', firm
    return None, False


def _choose_grid(variables, log):
    """The variable holding depths or heights, and its coordinate variables."""
    grids = []
    for v in variables.values():
        if (len(v.shape) < 2 or any(n != 1 for n in v.shape[:-2])
                or np.dtype(v.data.dtype).kind not in 'fiu'):
            continue
        axes = _find_axes(v, variables)
        if not axes:
            continue
        name = v.name.split('/')[-1].lower()
        says = f"{name} {v.text('standard_name')} {v.text('long_name')}"
        if name in _MAIN_NAMES:
            rank = _MAIN_NAMES.index(name)
        elif re.search(_NOT_THE_GRID, name):
            continue
        elif re.search(f'{_DEPTH}|{_HEIGHT}', says, re.I):
            rank = len(_MAIN_NAMES)
        else:
            continue
        grids.append((rank, len(grids), v, axes))
    if not grids:
        names = ', '.join(sorted(variables)) or 'none'
        raise InputError("No depth or elevation grid with X and Y (or longitude and latitude) "
                         f"coordinates was found in this NetCDF file.\nIt contains: {names}")
    grids.sort(key=lambda g: g[:2])
    if len(grids) > 1:
        log(f"   Using '{grids[0][2].name}'; also in the file: "
            + ', '.join(g[2].name for g in grids[1:]))
    return grids[0][2:]


def _mapping(v, variables):
    """The variable that describes the grid's coordinate system, or None."""
    return variables.get(v.text('grid_mapping').split(':')[0].strip())


def _datum(v, variables):
    """The vertical datum named by the grid or its coordinate system, or None."""
    for key in ('vertical_datum', 'long_name', 'sdn_parameter_name'):
        datum = find_datum(v.text(key))
        if datum:
            return datum
    mapping = _mapping(v, variables)
    return mapping and (datum_from_wkt(mapping.text('crs_wkt'))
                        or datum_from_wkt(mapping.text('spatial_ref')))


def _coordinate_system(v, variables):
    """The projected or geographic system named by the grid's mapping, or None."""
    mapping = _mapping(v, variables)
    if mapping is None:
        return None
    for key in ('epsg_code', 'spatial_epsg', 'epsg'):
        code = re.search(r'\d{4,6}', mapping.text(key))
        if code:
            return f'EPSG:{code.group()}'
    return mapping.text('crs_wkt') or mapping.text('spatial_ref') or None


def _describe(v, axes, variables, log, options):
    swapped = _axis(axes[0]) == 'x'   # stored as [x, y] instead of [y, x]
    cx, cy  = axes if swapped else axes[::-1]
    x, y    = (np.asarray(c.data[:], dtype=float) for c in (cx, cy))
    if not all(np.isfinite(a).all() and (np.all(np.diff(a) > 0) or np.all(np.diff(a) < 0))
               for a in (x, y)):
        raise InputError("The coordinates in this NetCDF file are incomplete or out of order.")

    units  = cx.text('units').lower()
    lonlat = units.startswith('degree') or (not units and looks_lonlat(np.abs(x).max(), np.abs(y).max()))
    if lonlat and x.min() >= 180:
        x = x - 360   # 0 to 360 east; other files use -180 to 180
    if re.match(r'(km|kilomet)', units):
        x, y, units = x * 1000, y * 1000, 'm'

    z_unit = v.text('units')
    if z_unit and not read_unit(z_unit):
        log(f"  ⚠  Heights are in '{z_unit}', which is not recognised — using them as they are")

    raw   = np.dtype(v.data.dtype)
    fills = [n for n in (v.number('_FillValue'), v.number('missing_value')) if n is not None]
    if not fills and raw.str[1:] in _DEFAULT_FILL:
        fills = [_DEFAULT_FILL[raw.str[1:]]]
    scale, offset = v.number('scale_factor'), v.number('add_offset')
    scale, offset = 1.0 if scale is None else scale, offset or 0.0
    lead = (0,) * (len(v.shape) - 2)

    def read_rows(first, last):
        part = slice(first, last)
        data = np.asarray(v.data[lead + ((slice(None), part) if swapped else (part, slice(None)))])
        data = (data.T if swapped else data).astype(float)
        for fill in fills:
            data[data == fill] = np.nan
        return data * scale + offset

    # Check what the file says against its values, on rows spread across the grid
    sample = np.concatenate([read_rows(j, j + 1).ravel()
                             for j in np.unique(np.linspace(0, len(y) - 1, 40).astype(int))])
    sample = sample[np.isfinite(sample)]
    z_is, firm = _z_is(v)
    if z_is and not firm and len(sample):
        if z_is == 'depth' and np.median(sample) < 0:
            z_is = 'elevation'
        elif z_is == 'elevation' and sample.min() >= 0:
            z_is = None   # perhaps depths after all; the log will say how it was taken
    if z_is and options.z_values == 'auto' and 0.05 < (np.mean(sample < 0) if len(sample) else 0) < 0.95:
        other = {'depth': 'Elevations', 'elevation': 'Depths'}[z_is]
        log(f"  ⚠  The file says its values are {z_is}s, and they run from {sample.min():.1f} to "
            f"{sample.max():.1f}. If channels stand up as ridges, the file is mislabelled: "
            f"set Z Values to {other}.")

    dx, dy = (x[-1] - x[0]) / (len(x) - 1), (y[-1] - y[0]) / (len(y) - 1)
    return Raster(len(y), len(x), (dx, 0., x[0] - dx / 2, 0., dy, y[0] - dy / 2), None,
                  _coordinate_system(v, variables), lonlat,
                  'm' if lonlat else read_unit(units), read_unit(z_unit), z_is, read_rows, (x, y),
                  _datum(v, variables))


def read_netcdf(filepath, log=lambda _: None, options=GridOptions()):
    """Read a NetCDF bathymetry or elevation grid and return a Survey."""
    with _open(filepath) as variables:
        v, axes = _choose_grid(variables, log)
        return grid_to_survey(_describe(v, axes, variables, log, options), 'NetCDF', log, options)
