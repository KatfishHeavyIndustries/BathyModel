# BathyModel — © Katfish Heavy Industries
# Licensed under the GNU GPL version 3 or later, with an additional permission
# under section 7 for Microsoft's runtime libraries; see NOTICE.txt and LICENSE.
"""Where the app keeps its survey, STL and data files."""

import os
import sys


def get_base_dir():
    """Return the directory containing the exe or launcher script."""
    if getattr(sys, 'frozen', False):
        return os.path.dirname(sys.executable)
    return os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def get_data_dir(subfolder):
    """
    Return the path for XYZ Files / STL Files folders.
    When running as exe: same folder as the exe.
    When running as script: one level up from Scripts (alongside Scripts).
    """
    base = get_base_dir()
    if not getattr(sys, 'frozen', False):
        base = os.path.join(base, '..')
    return os.path.normpath(os.path.join(base, subfolder))
