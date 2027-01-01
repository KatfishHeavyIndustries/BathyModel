# BathyModel — © Katfish Heavy Industries
# Licensed under the GNU GPL version 3 or later, with an additional permission
# under section 7 for Microsoft's runtime libraries; see NOTICE.txt and LICENSE.
"""
Try a built app the way a user has it: unzip the download to a folder with a space in
its name, make models from made-up surveys, compare them with the same models made
from source, then open the window (Windows only) and save a picture of it.

    python release/try_app.py dist/BathyModel-1.4-windows.zip
"""

import glob
import os
import subprocess
import sys
import tempfile
import time
import zipfile

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path[:0] = [ROOT, os.path.join(ROOT, 'tests')]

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


def make(command, src, out, env):
    start = time.monotonic()
    p = subprocess.run([*command, src, 'Pier 9', out], env=env, timeout=600,
                       capture_output=True, text=True, encoding='utf-8', errors='replace')
    if p.returncode or not os.path.exists(out):
        raise SystemExit(f'ERROR: {os.path.basename(src)} failed ({p.returncode})\n{p.stdout}\n{p.stderr}')
    with open(out, 'rb') as f:
        return f.read(), time.monotonic() - start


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
        for maker, name in ((surveys.feet_xyz, 'survey.xyz'), (surveys.bag, 'survey.bag'),
                            (surveys.geotiff, 'metres.tif'), (lonlat_tif, 'degrees.tif'),
                            (surveys.noaa_pdf, 'noaa.pdf')):
            src = os.path.join(tmp, name)
            maker(src)
            app, seconds = make([exe], src, os.path.join(tmp, 'app.stl'), env)
            source, _ = make([sys.executable, os.path.join(ROOT, 'BathyModel.py')], src,
                             os.path.join(tmp, 'source.stl'), {**os.environ, 'PYTHONIOENCODING': 'utf-8'})
            if app != source:
                raise SystemExit(f'ERROR: {name}: the app and the source made different models')
            print(f'{name}: {len(app):,} bytes in {seconds:.0f} s, same as from source')
        if sys.platform == 'win32':
            open_window(exe, env, os.path.join(ROOT, 'dist', 'window.png'))


if __name__ == '__main__':
    main(sys.argv[1])
