# Build with:  pyinstaller BathyModel.spec
import os
from PyInstaller.utils.hooks import collect_all, collect_submodules

# rasterio loads parts of itself in ways PyInstaller cannot see
datas, binaries, hiddenimports = [], [], []
try:
    import rasterio
except ImportError:
    print("NOTE: rasterio is not installed; the build will use the simpler GeoTIFF reader")
else:
    datas, binaries, hiddenimports = collect_all('rasterio')
    # rasterio cannot start without attrs, which also loads parts of itself unseen
    hiddenimports += collect_submodules('attr') + collect_submodules('attrs')
datas += [('bathymodel/fonts', 'bathymodel/fonts')]

a = Analysis(['BathyModel.py'], datas=datas, binaries=binaries, hiddenimports=hiddenimports)
exe = EXE(PYZ(a.pure), a.scripts, a.binaries, a.datas,
          name='BathyModel', console=False,
          icon='BathyModel.ico' if os.path.exists('BathyModel.ico') else None)
