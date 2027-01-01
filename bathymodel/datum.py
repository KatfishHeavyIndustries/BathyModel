# BathyModel — © Katfish Heavy Industries
# Licensed under the GNU GPL version 3 or later, with an additional permission
# under section 7 for Microsoft's runtime libraries; see NOTICE.txt and LICENSE.
"""Recognise the vertical datum (the zero of the heights) that a file names."""

import os
import re

# Matched as whole words, after "_" and line breaks are turned into spaces
_NAMES = {
    'MLLW':      r'mllw|mean lower low water',
    'MHHW':      r'mhhw|mean higher high water',
    'MLW':       r'mlw|mean low water',
    'MHW':       r'mhw|mean high water',
    'MSL':       r'msl|mean sea level',
    'LAT':       r'(?-i:LAT)|lowest astronomical tide',   # "lat" is usually latitude
    'NAVD88':    r'navd[ -]?(19)?88|north american vertical datum( of)? 1988',
    'NGVD29':    r'ngvd[ -]?(19)?29|national geodetic vertical datum( of)? 1929',
    'IGLD85':    r'igld[ -]?(19)?85|international great lakes datum( of)? 1985',
    'EGM2008':   r'egm[ -]?(20)?08',
    'EGM96':     r'egm[ -]?(19)?96',
    'Ellipsoid': r'ellipsoid(al)?',
}


def find_datum(text):
    """The first vertical datum named in some text, or None."""
    text  = re.sub(r'[_\s]+', ' ', text or '')
    found = [(m.start(), name) for name, pattern in _NAMES.items()
             for m in [re.search(rf'\b(?:{pattern})\b', text, re.I)] if m]
    return min(found)[1] if found else None


def datum_from_wkt(wkt):
    """
    The datum named by the vertical part of a coordinate system, or None. The
    horizontal part is ignored: it always describes an ellipsoid.
    """
    for start in re.finditer(r'\bVERT(_CS|CRS|_DATUM)\s*\[', wkt or ''):
        depth, end = 1, start.end()
        while depth and end < len(wkt):
            depth += {'[': 1, ']': -1}.get(wkt[end], 0)
            end   += 1
        datum = find_datum(wkt[start.end():end])
        if datum:
            return datum
    return None


def datum_from_filename(path):
    """The datum named in a file name, or None. There, LAT means latitude."""
    return find_datum(re.sub(r'(?<![A-Za-z0-9])LAT(?![A-Za-z0-9])', '', os.path.basename(path)))
