# BathyModel — © Katfish Heavy Industries
# Licensed under the GNU GPL version 3; see LICENSE.
"""The point cloud that readers produce and the pipeline consumes."""

from dataclasses import dataclass

import numpy as np


@dataclass
class Survey:
    x: np.ndarray
    y: np.ndarray
    z: np.ndarray
    coord_unit: str   # "ft" or "m"

    def __len__(self):
        return len(self.x)

    @property
    def bounds(self):
        """(x_min, x_max, y_min, y_max)"""
        return self.x.min(), self.x.max(), self.y.min(), self.y.max()


def project_lonlat_to_meters(lon, lat):
    """
    Equirectangular projection to metres, centred on the survey.
    Accurate enough for facility-scale surveys (<50 km extent).
    Returns (x_m, y_m) as numpy arrays.
    """
    R    = 6_371_000.0                      # Earth radius in metres
    lat0 = np.radians(np.mean(lat))
    x    = np.radians(lon - np.mean(lon)) * R * np.cos(lat0)
    y    = np.radians(lat - np.mean(lat)) * R
    return x, y
