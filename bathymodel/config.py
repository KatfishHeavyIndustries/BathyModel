# BathyModel — © Katfish Heavy Industries
# Licensed under the GNU GPL version 3 or later, with an additional permission
# under section 7 for Microsoft's runtime libraries; see NOTICE.txt and LICENSE.
"""Model settings and their defaults."""

from dataclasses import dataclass
from typing import Optional


# ── parameters ────────────────────────────────────────────────────────────────
BASE_MM     = 5.0    # flat base thickness under deepest survey point (mm)
MAX_DIM_MM  = 200.0  # longest side of the model, unless Model Size is set (mm)
SIZE_RANGE  = 50.0, 1000.0   # smallest and largest Model Size (mm)
Z_EXAG      = 3.0    # vertical exaggeration
EDGE_FACTOR = 3.0    # edge-length filter multiplier × nominal spacing
RECESS_MM   = 1.5    # label recess depth into the base (mm)
CELL_MM     = 1.0    # label pixel and thinning cell size (mm)
FONT_PT     = 14     # label font size (pt) — DejaVu Sans Bold
# ─────────────────────────────────────────────────────────────────────────────


# Largest tile, width by depth, and height each printer can make (mm). Tiles leave 5 mm
# clear at the edges of the bed. The P1 and X1 cannot print the front left 18 × 28 mm
# of their 256 mm beds, so their tiles stop short of it.
PRINTERS = {
    'Prusa CORE One':        (240.0, 210.0, 270.0),
    'Prusa CORE One L':      (290.0, 290.0, 330.0),
    'Prusa MK4S':            (240.0, 200.0, 220.0),
    'Bambu Lab P1S or X1C':  (233.0, 246.0, 256.0),
    'Bambu Lab A1':          (246.0, 246.0, 256.0),
    'Bambu Lab A1 mini':     (170.0, 170.0, 180.0),
    'Creality Ender-3 V3':   (210.0, 210.0, 250.0),
}


# latlon and lonlat are degrees, in the order of the file's columns
UNITS = ('auto', 'ft', 'm', 'latlon', 'lonlat')


class InputError(ValueError):
    """A problem with the files or settings that the user can fix. Shown as is."""


class Cancelled(BaseException):
    """
    Raised by a log function to stop a job. Like KeyboardInterrupt, it is not an
    Exception, so code that recovers from errors does not swallow it.
    """


@dataclass(frozen=True)
class Settings:
    """Everything the user can adjust about a model, independent of its input files."""
    nom_ft:               Optional[float] = None   # nominal grid spacing, survey units
    base_mm:              float = BASE_MM
    z_exag:               float = Z_EXAG
    relief_mm:            Optional[float] = None   # deepest to shallowest; None = use z_exag
    recess_mm:            float = RECESS_MM
    font_pt:              int   = FONT_PT
    scale_bar:            bool  = True
    min_resolution_m:     Optional[float] = None   # GUI "Max Resolution"
    tile_mm:              Optional[float] = None   # tile width; None = no tiling
    tile_depth_mm:        Optional[float] = None   # None = same as the width
    max_height_mm:        Optional[float] = None   # tallest the printer can make
    tile_pins:            bool  = False
    tile_pin_diameter_mm: float = 3.0
    edge_factor:          float = EDGE_FACTOR
    units:                str   = 'auto'    # text file coordinates; one of UNITS
    z_values:             str   = 'auto'    # auto, depth or elevation
    cell_mm:              float = CELL_MM
    model_mm:             float = MAX_DIM_MM   # longest side of the finished model

    def validate(self):
        """Raise InputError for settings that cannot make a printable model."""
        low, high = SIZE_RANGE
        if not low <= self.model_mm <= high:
            raise InputError(f"Model size must be between {low:.0f} and {high:,.0f} mm.")
        if not self.z_exag > 0:
            raise InputError("Z-Height Exaggeration must be greater than 0. If the model is "
                             "upside down, change Z Values instead.")
        if self.relief_mm is not None and not self.relief_mm > 0:
            raise InputError("Relief must be greater than 0 mm, or blank to use "
                             "Z-Height Exaggeration.")
        if self.base_mm <= 0:
            raise InputError("Base thickness must be greater than 0 mm.")
        if not 0 <= self.recess_mm < self.base_mm:
            raise InputError(
                f"Text recess depth ({self.recess_mm} mm) must be less than the "
                f"base thickness ({self.base_mm} mm), or it would cut through the model.")
        if self.edge_factor <= 0:
            raise InputError("Edge filter must be greater than 0.")
        if self.units not in UNITS:
            raise InputError(f"Units must be one of: {', '.join(UNITS)}.")
        if self.z_values not in ('auto', 'depth', 'elevation'):
            raise InputError("Z values must be auto, depth or elevation.")
        if not self.font_pt >= 1:
            raise InputError("Font size must be at least 1 pt.")
        if self.tile_mm is not None:
            if not (self.tile_mm >= 20 and
                    (self.tile_depth_mm is None or self.tile_depth_mm >= 20)):
                raise InputError("Tile width and depth must be at least 20 mm.")
            if self.tile_pins and not 0 < self.tile_pin_diameter_mm <= 10:
                raise InputError("Pin diameter must be between 0 and 10 mm.")
