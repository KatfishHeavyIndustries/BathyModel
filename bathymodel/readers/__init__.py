# BathyModel — © Katfish Heavy Industries
# Licensed under the GNU GPL version 3; see LICENSE.
"""Survey file readers. load_survey() picks one from the file type."""

from .bag import read_bag
from .geotiff import read_geotiff
from .noaa import detect_noaa_format, read_pdf, read_txt
from .xyz import read_xyz


def load_survey(filepath, log=lambda _: None, min_resolution_m=None):
    """Load any supported survey file and return a Survey, as the file states it."""
    name = filepath.lower()
    if name.endswith(('.tif', '.tiff')):
        return read_geotiff(filepath, log=log, min_resolution_m=min_resolution_m)
    if name.endswith('.bag'):
        return read_bag(filepath, log=log, min_resolution_m=min_resolution_m)
    if name.endswith('.pdf'):
        return read_pdf(filepath, log=log)
    if detect_noaa_format(filepath):
        return read_txt(filepath, log=log)
    return read_xyz(filepath, log=log)
