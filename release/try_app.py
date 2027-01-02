# BathyModel — © Katfish Heavy Industries
# Licensed under the GNU GPL version 3 or later, with an additional permission
# under section 7 for Microsoft's runtime libraries; see NOTICE.txt and LICENSE.
"""
Try a built app the way a user has it: unzip the download to a folder with a space in
its name, make models from made-up surveys, and compare them and what the app says with
the same models made from source. Check that the app holds every library module that the
source loads, merging included. Then open the window (Windows only) and save a picture.

    python release/try_app.py dist/BathyModel-1.4.1-windows.zip
"""

import glob
import importlib.metadata as metadata
import json
import os
import re
import subprocess
import sys
import tempfile
import time
import zipfile

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path[:0] = [ROOT, os.path.join(ROOT, 'tests')]

import package   # noqa: E402
import surveys   # noqa: E402
from bathymodel import __version__   # noqa: E402


def lonlat_tif(path):
    """A GeoTIFF in degrees, which needs rasterio and the PROJ database."""
    import rasterio
    from rasterio.transform import from_origin
    z = surveys._grid().astype('float32')
    with rasterio.open(path, 'w', driver='GTiff', height=z.shape[0], width=z.shape[1], count=1,
                       dtype='float32', crs='EPSG:4269',
                       transform=from_origin(-122.4, 37.8, 2e-5, 2e-5)) as f:
        f.write(z, 1)


def three_band_tif(path):
    """Height, uncertainty and source in one GeoTIFF, as NOAA and USGS publish them. Only
    rasterio can read it. It overlaps lonlat_tif(), in another coordinate system."""
    import numpy as np
    import rasterio
    from rasterio.transform import from_origin
    z = surveys._grid()
    with rasterio.open(path, 'w', driver='GTiff', height=z.shape[0], width=z.shape[1], count=3,
                       dtype='float32', crs='EPSG:26910', interleave='pixel', compress='deflate',
                       transform=from_origin(552820, 4183700, 2, 2)) as f:
        f.write(np.stack([z, z * 0 + 1, z * 0 + 2]))
        f.descriptions = ('Elevation', 'Uncertainty', 'Contributor')


def classic_nc(path):
    """A NetCDF grid in the older format, which scipy reads."""
    import numpy as np
    from scipy.io import netcdf_file
    z = surveys._grid()
    with netcdf_file(path, 'w') as f:
        for name, values, units in (('lat', 37.8 + np.arange(z.shape[0]) * 2e-5, 'degrees_north'),
                                    ('lon', -122.4 + np.arange(z.shape[1]) * 2e-5, 'degrees_east')):
            f.createDimension(name, len(values))
            v = f.createVariable(name, 'd', (name,))
            v[:], v.units = values, units
        v = f.createVariable('elevation', 'f', ('lat', 'lon'))
        v[:], v.units = z, 'm'


# Run from source: model each file, merge the last two, and list the modules this loaded
LIST_MODULES = """
import json, os, sys
root, out, *files = sys.argv[1:]
sys.path.insert(0, root)
from bathymodel import gui, pipeline, preview
quiet = dict(log=lambda _: None)
for f in files:
    pipeline.run(f, 'Pier 9', out, **quiet)
assert pipeline.run_merged(files[-2:], 'Pier 9', out, **quiet)
# Modules without a spec are made by another module, not loaded
print(json.dumps(sorted(n for n, m in sys.modules.items() if getattr(m, '__spec__', None))))
"""
# rasterio loads certifi if it is there, only for downloads, which BathyModel never makes
NOT_NEEDED = {'certifi'}


def check_modules(exe, files, out):
    """Stop if the source loads a library module that is not in the app."""
    p = subprocess.run([sys.executable, '-c', LIST_MODULES, ROOT, out, *files],
                       stdout=subprocess.PIPE, text=True, check=True)
    contents, modules = package.exe_contents(exe)
    inside = set(modules) | {f.split('.')[0].replace('/', '.') for f in contents
                             if f.endswith(('.pyd', '.so'))}
    ours = {top for top, dists in metadata.packages_distributions().items()
            if {package.dist_name(d) for d in dists} & set(package.pinned())} - NOT_NEEDED
    needed = {m for m in json.loads(p.stdout) if m.split('.')[0] in ours}
    missing = sorted(needed - inside)
    if missing:
        raise SystemExit('ERROR: the source loads these, but they are not in the app:\n  '
                         + '\n  '.join(missing))
    print(f'All {len(needed)} library modules that the source loads are in the app')


def make(command, src, out, env):
    """Returns the model, what was said (symbols differ between consoles) and the seconds taken."""
    if os.path.exists(out):
        os.remove(out)
    start = time.monotonic()
    p = subprocess.run([*command, src, 'Pier 9', out], env=env, timeout=600,
                       capture_output=True, text=True, encoding='utf-8', errors='replace')
    if p.returncode or not os.path.exists(out):
        raise SystemExit(f'ERROR: {os.path.basename(src)} failed ({p.returncode})\n{p.stdout}\n{p.stderr}')
    with open(out, 'rb') as f:
        return f.read(), re.sub(r'[^\x20-\x7e\n]+|\?+', '?', p.stdout), time.monotonic() - start


def open_window(exe, env, picture):
    import ctypes
    from PIL import ImageGrab
    title = f'BathyModel v{__version__}'
    app = subprocess.Popen([exe], env=env)
    try:
        for _ in range(120):
            hwnd = ctypes.windll.user32.FindWindowW(None, title)
            if hwnd:
                break
            if app.poll() is not None:
                raise SystemExit(f'ERROR: the app closed by itself ({app.returncode})')
            time.sleep(0.5)
        else:
            raise SystemExit('ERROR: no window after 60 seconds')
        ctypes.windll.user32.SetForegroundWindow(hwnd)
        time.sleep(3)
        ImageGrab.grab().save(picture)
        if app.poll() is not None:
            raise SystemExit('ERROR: the app closed soon after opening')
        print(f'Window "{title}" opened')
    finally:
        # The one-file app runs as two processes; end both
        subprocess.run(['taskkill', '/F', '/T', '/PID', str(app.pid)], capture_output=True)


def main(download):
    # Leave out anything of this Python that the app could borrow
    env = {k: v for k, v in os.environ.items() if not k.upper().startswith(('PYTHON', 'GDAL', 'PROJ', 'TCL', 'TK'))}
    if sys.platform == 'win32':
        env['PATH'] = os.path.join(os.environ['SystemRoot'], 'System32')
    with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as tmp:
        with zipfile.ZipFile(download) as z:
            z.extractall(tmp)
        exe = glob.glob(os.path.join(tmp, 'BathyModel *', 'BathyModel*'))[0]
        os.chmod(exe, 0o755)
        files = []
        out = os.path.join(tmp, 'model.stl')
        for maker, name in ((surveys.feet_xyz, 'survey.xyz'), (surveys.bag, 'survey.bag'),
                            (classic_nc, 'survey.nc'), (surveys.noaa_pdf, 'noaa.pdf'),
                            (surveys.geotiff, 'metres.tif'), (lonlat_tif, 'degrees.tif'),
                            (three_band_tif, 'bands.tif')):
            src = os.path.join(tmp, name)
            maker(src)
            files.append(src)
        check_modules(exe, files, out)
        for src in files:
            name = os.path.basename(src)
            app, said, seconds = make([exe], src, out, env)
            source, expected, _ = make([sys.executable, os.path.join(ROOT, 'BathyModel.py')], src,
                                       out, {**os.environ, 'PYTHONIOENCODING': 'utf-8'})
            if app != source:
                raise SystemExit(f'ERROR: {name}: the app and the source made different models')
            # The same model can hide a library that failed to load and was worked around
            if said != expected:
                raise SystemExit(f'ERROR: {name}: the app and the source said different things\n'
                                 f'--- app\n{said}\n--- source\n{expected}')
            print(f'{name}: {len(app):,} bytes in {seconds:.0f} s, same as from source')
        if sys.platform == 'win32':
            open_window(exe, env, os.path.join(ROOT, 'dist', 'window.png'))


if __name__ == '__main__':
    main(sys.argv[1])
