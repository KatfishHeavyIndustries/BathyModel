# BathyModel — © Katfish Heavy Industries
# Licensed under the GNU GPL version 3 or later, with an additional permission
# under section 7 for Microsoft's runtime libraries; see NOTICE.txt and LICENSE.
"""Delimited X, Y, Z text files, in projected coordinates or degrees."""

import re
import warnings

import numpy as np

from ..config import InputError
from ..interpret import find_lonlat
from ..survey import Survey

NOT_XYZ = "This file is not a survey: it needs at least three rows of X, Y and Z numbers."

_LAT    = r'lat(itude)?([^a-z].*)?'
_LON    = r'(lon|long|longitude|lng)([^a-z].*)?'
_HEIGHT = r'(z|.*(depth|elev|height|sounding|bathy).*)'
_SPREAD = r'unc|err|std|dev'   # how sure a height is, not the height


def open_text(filepath):
    """Open a text file, whichever way a Windows program marked its encoding."""
    with open(filepath, 'rb') as f:
        utf16 = f.read(2) in (b'\xff\xfe', b'\xfe\xff')
    return open(filepath, encoding='utf-16' if utf16 else 'utf-8-sig', errors='replace')


def load_columns(filepath, delimiter, skip_header, columns, log):
    """Three columns of numbers as an (N,3) array, leaving out rows that are not complete."""
    with open_text(filepath) as f, warnings.catch_warnings():
        warnings.simplefilter('ignore')   # rows cut short; numpy leaves them out
        pts = np.genfromtxt(f, delimiter=delimiter, skip_header=skip_header,
                            usecols=columns, dtype=float, invalid_raise=False, ndmin=2)
    # Drop rows where any value is NaN (blank fields, bad rows)
    valid = np.isfinite(pts).all(axis=1)
    n_bad = (~valid).sum()
    if n_bad:
        log(f"  Skipped {n_bad:,} invalid/blank rows")
        pts = pts[valid]
    if len(pts) < 3:
        raise InputError(NOT_XYZ)
    return pts


def _named_columns(header, delimiter, n_cols):
    """
    Where a header puts latitude, longitude and height: (columns to read, order of
    the first two). The first three columns and None if it does not name them.
    """
    names = [n.strip(' "\'#').lower() for n in header.split(delimiter)]
    if len(names) == n_cols:
        lat, lon = ([i for i, n in enumerate(names) if re.fullmatch(p, n)] for p in (_LAT, _LON))
        if lat and lon:
            pair    = sorted((lat[0], lon[0]))
            others  = [i for i in range(n_cols) if i not in pair]
            heights = [i for i in others
                       if re.fullmatch(_HEIGHT, names[i]) and not re.search(_SPREAD, names[i])]
            after   = [i for i in others if i > pair[1]]
            return (*pair, (heights or after or others)[0]), 'latlon' if lat[0] < lon[0] else 'lonlat'
    return (0, 1, 2), None


def read_xyz(filepath, log=lambda _: None, units='auto', merging=False):
    with open_text(filepath) as f:
        first_line = f.readline().strip()
        second_line = f.readline().strip()
    delim = '\t' if '\t' in first_line else (',' if ',' in first_line else None)
    # Skip header row if first line contains non-numeric tokens (Feature 1)
    skiprows, data_line = 0, first_line
    try:
        [float(v) for v in first_line.replace(',', ' ').split()]
    except ValueError:
        skiprows, data_line = 1, second_line
        log("  Skipped header row")
    n_cols = len(data_line.replace(',', ' ').split())
    if n_cols < 3:
        raise InputError(NOT_XYZ)
    columns, named = (0, 1, 2), None
    if skiprows:
        columns, named = _named_columns(first_line, delim, n_cols)
    if named:
        log(f"  Columns named in the header: using {', '.join(str(c + 1) for c in columns)}")
    elif n_cols > 3:
        log(f"  {n_cols}-column file — using first 3 (X, Y, Z), ignoring extra columns")
    pts = load_columns(filepath, delim, skiprows, columns, log)
    a, b, z = pts.T
    degrees = find_lonlat(a, b, units, named, merging, log)
    if degrees is None:
        return Survey(a, b, z)
    log("  Depths or heights are taken as metres")
    return Survey(*degrees, z, "m", lonlat=True)
