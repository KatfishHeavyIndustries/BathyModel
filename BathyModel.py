#!/usr/bin/env python3
"""
BathyModel v1.4.1
Bathymetric survey to 3D-printable STL converter.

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

Additional permission under GNU GPL version 3 section 7 covers combining it
with Microsoft's runtime libraries; see NOTICE.txt.

Design: Katfish

Usage (window):
    python BathyModel.py

Usage (command line; --help lists every option):
    python BathyModel.py survey.xyz "Label" output.stl [spacing]

The code lives in the bathymodel/ package; this file only starts it.

Dependencies:
    pip install -r requirements.txt
"""

import sys

if __name__ == "__main__":
    if len(sys.argv) > 1:
        from bathymodel.cli import cli_main
        cli_main()
    else:
        from bathymodel.gui import launch_gui
        launch_gui()
