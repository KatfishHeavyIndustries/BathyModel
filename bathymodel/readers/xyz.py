# BathyModel — © Katfish Heavy Industries
# Licensed under the GNU GPL version 3; see LICENSE.
"""Delimited X, Y, Z text files."""

import numpy as np

from ..config import InputError
from ..survey import Survey

_NOT_XYZ = "This file is not a survey: it needs at least three rows of X, Y and Z numbers."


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
    n_cols = len(data_line.replace(',', ' ').split()) if data_line else 0
    if n_cols < 3:
        raise InputError(_NOT_XYZ)
    if n_cols > 3:
        log(f"  {n_cols}-column file — using first 3 (X, Y, Z), ignoring extra columns")
    pts = np.genfromtxt(filepath, delimiter=delim, skip_header=skiprows,
                        usecols=(0, 1, 2), dtype=float,
                        invalid_raise=False, ndmin=2)
    # Drop rows where any value is NaN (blank fields, bad rows)
    valid = np.isfinite(pts).all(axis=1)
    n_bad = (~valid).sum()
    if n_bad:
        log(f"  Skipped {n_bad:,} invalid/blank rows")
        pts = pts[valid]
    if len(pts) < 3:
        raise InputError(_NOT_XYZ)
    return Survey(pts[:, 0], pts[:, 1], pts[:, 2])
