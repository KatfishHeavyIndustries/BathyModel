# BathyModel — © Katfish Heavy Industries
# Licensed under the GNU GPL version 3 or later, with an additional permission
# under section 7 for Microsoft's runtime libraries; see NOTICE.txt and LICENSE.
"""Command-line interface."""

import argparse
import os
import sys

from .config import MAX_DIM_MM, UNITS, InputError, Settings
from .paths import get_data_dir
from .pipeline import run


def cli_main(argv=None):
    p = argparse.ArgumentParser(prog='BathyModel.py',
                                description='Convert a survey file to a 3D-printable STL.')
    p.add_argument('input', help='survey file')
    p.add_argument('label', help='text for the underside, or ""')
    p.add_argument('output', nargs='?', help='STL file (default: STL Files folder)')
    p.add_argument('spacing', nargs='?', type=float,
                   help='nominal grid spacing, in survey units')
    p.add_argument('--units', choices=UNITS, default='auto',
                   help='coordinates of a text file: feet, metres, or degrees in this column order')
    p.add_argument('--z-values', choices=['auto', 'depth', 'elevation'], default='auto',
                   help='whether z is positive down or positive up')
    p.add_argument('--size', type=float, default=MAX_DIM_MM, metavar='MM',
                   help='longest side of the model in mm (default: %(default)g)')
    p.add_argument('--relief', type=float, metavar='MM',
                   help='height from the deepest to the shallowest point in mm '
                        '(default: 3 times exaggeration)')
    args = p.parse_args(argv)

    # Log symbols such as ✓ must not stop a run when Windows output is redirected
    if hasattr(sys.stdout, 'reconfigure'):
        sys.stdout.reconfigure(errors='replace')

    out_file = args.output
    if not out_file:
        stl_dir = get_data_dir('STL Files')
        os.makedirs(stl_dir, exist_ok=True)
        stem     = os.path.splitext(os.path.basename(args.input))[0]
        out_file = os.path.join(stl_dir, stem + '.stl')
        print(f"  Output: {os.path.normpath(out_file)}")

    try:
        run(args.input, args.label, out_file,
            Settings(nom_ft=args.spacing, units=args.units, z_values=args.z_values,
                     model_mm=args.size, relief_mm=args.relief))
    except InputError as e:
        sys.exit(f"ERROR: {e}")
