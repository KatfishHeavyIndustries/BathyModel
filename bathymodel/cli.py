# BathyModel — © Katfish Heavy Industries
# Licensed under the GNU GPL version 3; see LICENSE.
"""Command-line interface."""

import os
import sys

from .config import Settings
from .paths import get_data_dir
from .pipeline import run


def cli_main():
    xyz_file = sys.argv[1]
    label    = sys.argv[2]
    nom_ft   = float(sys.argv[4]) if len(sys.argv) > 4 else None

    if len(sys.argv) > 3:
        out_file = sys.argv[3]
    else:
        stl_dir    = get_data_dir('STL Files')
        os.makedirs(stl_dir, exist_ok=True)
        stem     = os.path.splitext(os.path.basename(xyz_file))[0]
        out_file = os.path.join(stl_dir, stem + '.stl')
        print(f"  Output: {os.path.normpath(out_file)}")

    run(xyz_file, label, out_file, Settings(nom_ft=nom_ft))
