# BathyModel — © Katfish Heavy Industries
# Licensed under the GNU GPL version 3 or later, with an additional permission
# under section 7 for Microsoft's runtime libraries; see NOTICE.txt and LICENSE.
"""The point cloud that readers produce and the pipeline consumes."""

from dataclasses import dataclass, replace
from typing import Callable, Optional

import numpy as np

EARTH_RADIUS_M    = 6_371_000.0
METRES_PER_DEGREE = EARTH_RADIUS_M * np.pi / 180


@dataclass
class Survey:
    """
    A point cloud plus what its file says about the numbers. Readers leave a
    field as None when the file does not say; interpret() then settles it.
    """
    x: np.ndarray
    y: np.ndarray
    z: np.ndarray
    coord_unit: Optional[str] = None   # "ft" or "m"
    z_is: Optional[str] = None         # "depth" (positive down) or "elevation" (positive up)
    lonlat: bool = False               # x, y are longitude and latitude in degrees
    crs: Optional[str] = None          # coordinate system, when the file names one
    spacing: Optional[np.ndarray] = None   # in a merge, the point spacing of each point's own survey
    covered: Optional[Callable] = None     # in a merge, (x, y) -> where a survey has seabed on its own
    datum: Optional[str] = None        # vertical datum, when the file names one; see datum.py

    def __len__(self):
        return len(self.x)

    @property
    def bounds(self):
        """(x_min, x_max, y_min, y_max)"""
        return self.x.min(), self.x.max(), self.y.min(), self.y.max()

    def take(self, indices):
        return replace(self, x=self.x[indices], y=self.y[indices], z=self.z[indices])


def project_lonlat(survey, origin=None):
    """
    Project a lon/lat survey to metres around origin (lon, lat); other surveys
    are returned as they are. Surveys being merged must share an origin.
    Equirectangular: accurate enough for facility-scale surveys (<50 km extent).
    """
    if not survey.lonlat:
        return survey
    lon0, lat0 = origin or (np.mean(survey.x), np.mean(survey.y))
    x = np.radians(survey.x - lon0) * EARTH_RADIUS_M * np.cos(np.radians(lat0))
    y = np.radians(survey.y - lat0) * EARTH_RADIUS_M
    return replace(survey, x=x, y=y, coord_unit="m", lonlat=False)
