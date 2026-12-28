#!/usr/bin/env python3
"""
BathyModel v1.2
Facility-scale bathymetric survey to 3D-printable STL converter.

Copyright (C) 2026 Katfish Heavy Industries

This program is free software: you can redistribute it and/or modify
it under the terms of the GNU General Public License as published by
the Free Software Foundation, either version 3 of the License, or
(at your option) any later version.

This program is distributed in the hope that it will be useful,
but WITHOUT ANY WARRANTY; without even the implied warranty of
MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
GNU General Public License for more details.

You should have received a copy of the GNU General Public License
along with this program. If not, see <https://www.gnu.org/licenses/>.

Design: Katfish

Optimised for facility-level surveys (individual piers, berths, slips).
Not intended for portfolio or city-scale datasets.

Usage (CLI):
    python BathyModel.py input.xyz "Label Text" output.stl [nominal_spacing]
        [--units auto|ft|m] [--z-values auto|depth|elevation]

Usage (GUI):
    python BathyModel.py

The code lives in the bathymodel/ package; this file only starts it.

Dependencies:
    pip install numpy scipy pillow pypdf h5py rasterio
"""

import sys

if __name__ == "__main__":
    if len(sys.argv) > 1:
        from bathymodel.cli import cli_main
        cli_main()
    else:
        from bathymodel.gui import launch_gui
        launch_gui()
