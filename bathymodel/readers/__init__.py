# BathyModel — © Katfish Heavy Industries
# Licensed under the GNU GPL version 3 or later, with an additional permission
# under section 7 for Microsoft's runtime libraries; see NOTICE.txt and LICENSE.
"""Survey file readers. load_survey() picks one from the file type."""

import os

from ..config import InputError
from .bag import read_bag
from .geotiff import read_geotiff
from .grid import GridOptions
from .netcdf import read_netcdf
from .noaa import detect_noaa_format, read_pdf, read_txt
from .xyz import read_xyz


def load_survey(filepath, log=lambda _: None, min_resolution_m=None, z_values='auto', merging=False,
                units='auto'):
    """
    Load any supported survey file and return a Survey, as the file states it.
    z_values matters only when a grid is reduced, and units only for text files; see
    interpret(). When merging, both only fill in for files that do not say.
    """
    if not os.path.isfile(filepath):
        raise InputError(f"File not found: {filepath}")
    options = GridOptions(min_resolution_m, z_values, merging)
    name = filepath.lower()
    if name.endswith(('.tif', '.tiff')):
        return read_geotiff(filepath, log=log, options=options)
    if name.endswith('.bag'):
        return read_bag(filepath, log=log, min_resolution_m=min_resolution_m)
    if name.endswith(('.nc', '.nc4')):
        return read_netcdf(filepath, log=log, options=options)
    if name.endswith(('.tfw', '.tifw', '.wld')):
        raise InputError("This file only says where an image is on the ground; it has no depths.\n"
                         "Choose the .tif it belongs to, and keep both in the same folder.")
    if name.endswith('.pdf'):
        return read_pdf(filepath, log=log)
    if detect_noaa_format(filepath):
        return read_txt(filepath, log=log)
    return read_xyz(filepath, log=log, units=units, merging=merging)
