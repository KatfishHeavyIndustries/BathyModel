# BathyModel — © Katfish Heavy Industries
# Licensed under the GNU GPL version 3; see LICENSE.
"""Delimited X, Y, Z text files."""

import numpy as np

from ..survey import Survey


def detect_xy_coord_unit(x, y):
    """
    Heuristic coordinate unit detection for plain XYZ files that carry no CRS metadata.

    UTM projected coordinates always have easting in [~100k, ~900k] and northing
    in the millions. US state-plane FEET surveys always have easting well above
    1,000,000 ft. This lets us distinguish the two most common cases reliably.

    Returns 'm' or 'ft'.
    """
    x_med = float(np.median(np.abs(x)))
    y_med = float(np.median(np.abs(y)))
    # UTM signature: easting 80k-1.1M, northing > 1.5M
    if 80_000 <= x_med <= 1_100_000 and y_med > 1_500_000:
        return 'm'
    return 'ft'


def read_xyz(filepath, log=lambda _: None):
    with open(filepath) as f:
        first_line = f.readline().strip()
    delim = '\t' if '\t' in first_line else (',' if ',' in first_line else None)
    # Skip header row if first line contains non-numeric tokens (Feature 1)
    skiprows = 0
    try:
        [float(v) for v in first_line.replace(',', ' ').split()]
    except ValueError:
        skiprows = 1
        log("  Skipped header row")
    # Check column count from first data line; always load only X, Y, Z
    data_line = first_line if skiprows == 0 else None
    if data_line is None:
        with open(filepath) as f:
            f.readline()
            data_line = f.readline().strip()
    n_cols = len(data_line.replace(',', ' ').split()) if data_line else 3
    if n_cols > 3:
        log(f"  {n_cols}-column file — using first 3 (X, Y, Z), ignoring extra columns")
    pts = np.genfromtxt(filepath, delimiter=delim, skip_header=skiprows,
                        usecols=(0, 1, 2), dtype=float,
                        invalid_raise=False)
    # Drop rows where any value is NaN (blank fields, bad rows)
    valid = np.isfinite(pts).all(axis=1)
    n_bad = (~valid).sum()
    if n_bad:
        log(f"  Skipped {n_bad:,} invalid/blank rows")
        pts = pts[valid]
    x, y, z    = pts[:, 0], pts[:, 1], pts[:, 2]
    coord_unit = detect_xy_coord_unit(x, y)
    if coord_unit == 'm':
        log("  Detected metric coordinates (UTM/projected metres)")
    else:
        log("  Detected survey-feet coordinates")
    return Survey(x, y, z, coord_unit)
