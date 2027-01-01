# BathyModel — © Katfish Heavy Industries
# Licensed under the GNU GPL version 3 or later, with an additional permission
# under section 7 for Microsoft's runtime libraries; see NOTICE.txt and LICENSE.
"""NOAA GeoImage soundings: plain TXT, or TXT embedded in a PDF."""

import io

import numpy as np

from ..config import InputError
from ..interpret import guess_z_direction
from ..survey import Survey
from .xyz import NOT_XYZ, load_columns, open_text

_NO_SOUNDINGS = ("This PDF has no soundings attached, so there is nothing to model.\n"
                 "NOAA's GeoImage PDF has them (H12345_GeoImage.pdf); "
                 "the Descriptive Report (H12345_DR.pdf) does not.")


def extract_noaa_from_pdf(pdf_path):
    """
    Extract the NOAA sounding data file from a GeoImage PDF attachment.
    Looks for an embedded file whose name contains 'depth' (case-insensitive)
    and ends with '.txt'.  Falls back to the first .txt attachment found.
    Returns the extracted content as a bytes object, or raises InputError
    if no suitable attachment is found.
    """
    try:
        from pypdf import PdfReader
    except ImportError:
        raise ImportError(
            "pypdf is required to open NOAA GeoImage PDFs.\n"
            "Install it with:  pip install pypdf"
        )
    reader = PdfReader(pdf_path)
    attachments = reader.attachments          # dict: name -> [bytes, ...]
    if not attachments:
        raise InputError(_NO_SOUNDINGS)

    # Prefer a .txt file with 'depth' in the name
    candidate = None
    for name, contents in attachments.items():
        if name.lower().endswith('.txt'):
            if 'depth' in name.lower():
                candidate = (name, contents[0])
                break
            if candidate is None:
                candidate = (name, contents[0])   # fallback: first .txt

    if candidate is None:
        raise InputError(_NO_SOUNDINGS)
    return candidate   # (filename, bytes)


def detect_noaa_format(filepath):
    """
    Returns True if the file appears to be a NOAA GeoImage TXT sounding file:
      - comma-delimited
      - 3 columns
      - column 0 in plausible CONUS latitude range  (24–50 °N)
      - column 1 in plausible CONUS longitude range (65–125 °W, stored negative)
    """
    try:
        with open_text(filepath) as f:
            first = f.readline().strip()
        parts = first.split(',')
        if len(parts) != 3:
            return False
        col0, col1 = float(parts[0]), float(parts[1])
        return 24.0 <= col0 <= 50.0 and -125.0 <= col1 <= -65.0
    except Exception:
        return False


def _datum(lat, lon):
    """NOAA soundings are from MLLW, except on the Great Lakes, which have their own datums."""
    great_lakes = 41 <= np.median(lat) <= 49.5 and -93 <= np.median(lon) <= -76
    return None if great_lakes else 'MLLW'


def _to_survey(pts, log):
    lat, lon, depth = pts[:, 0], pts[:, 1], pts[:, 2]
    log("✓  Converted: columns remapped (lon, lat, depth), to be projected to metres")
    # Other programs write heights in this layout; leave those for interpret() to settle
    if guess_z_direction(depth) != ('depth', True):
        return Survey(lon, lat, depth, "m", lonlat=True)
    return Survey(lon, lat, depth, "m", z_is="depth", lonlat=True, datum=_datum(lat, lon))


def read_pdf(filepath, log=lambda _: None):
    log("⚑  PDF detected — extracting embedded sounding file ...")
    att_name, att_bytes = extract_noaa_from_pdf(filepath)
    log(f"✓  Extracted: {att_name}")
    text = att_bytes.decode('utf-8', errors='replace')
    try:
        pts = np.loadtxt(io.StringIO(text), delimiter=',', ndmin=2)
    except ValueError:   # some other text file, such as a read-me
        raise InputError(_NO_SOUNDINGS)
    if len(pts) < 3 or pts.shape[1] < 3:
        raise InputError(NOT_XYZ)
    return _to_survey(pts, log)


def read_txt(filepath, log=lambda _: None):
    log("⚑  NOAA GeoImage format detected (lat, lon, depth — comma-delimited)")
    return _to_survey(load_columns(filepath, ',', 0, (0, 1, 2), log), log)
