# BathyModel — © Katfish Heavy Industries
# Licensed under the GNU GPL version 3 or later, with an additional permission
# under section 7 for Microsoft's runtime libraries; see NOTICE.txt and LICENSE.
"""
Turn dist/BathyModel.exe into the download: check what is inside it, collect the
licences and zip everything. Run after `pyinstaller BathyModel.spec`, in the same
Python environment:

    python release/package.py

It stops if the app holds anything that is not accounted for below.
"""

import importlib.metadata as metadata
import os
import platform
import re
import subprocess
import sys
import zipfile

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)

from bathymodel import __version__   # noqa: E402

SOURCE = 'https://github.com/KatfishHeavyIndustries/BathyModel'
LICENSES = os.path.join(ROOT, 'release', 'licenses')

# Libraries inside the rasterio and h5py packages, which do not carry their licences.
# File name prefix: name, licence used, text in release/licenses, source code.
NATIVE = {
    'freexl':      ('FreeXL 2.0.0', 'GPL 2 or later (also offered under MPL 1.1)', 'freexl',
                    'https://www.gaia-gis.it/fossil/freexl'),
    'gdal':        ('GDAL 3.12.2', 'MIT and others', None, 'https://github.com/OSGeo/gdal/tree/v3.12.2'),
    'geos':        ('GEOS 3.14.1', 'LGPL 2.1', 'geos',
                    'https://download.osgeo.org/geos/geos-3.14.1.tar.bz2'),
    'geotiff':     ('libgeotiff', 'MIT', 'libgeotiff', 'https://github.com/OSGeo/libgeotiff'),
    'gif':         ('GIFLIB', 'MIT', 'giflib', 'https://giflib.sourceforge.net'),
    'hdf5':        ('HDF5', 'BSD 3-Clause', 'hdf5', 'https://github.com/HDFGroup/hdf5'),
    'iconv':       ('GNU libiconv 1.18', 'LGPL 2.1', 'libiconv',
                    'https://ftp.gnu.org/gnu/libiconv/libiconv-1.18.tar.gz'),
    'jpeg62':      ('libjpeg-turbo 3.1.3', 'IJG and BSD 3-Clause', 'libjpeg-turbo',
                    'https://github.com/libjpeg-turbo/libjpeg-turbo/tree/3.1.3'),
    'json-c':      ('json-c', 'MIT', 'json-c', 'https://github.com/json-c/json-c'),
    'lerc':        ('LERC', 'Apache 2.0', 'lerc', 'https://github.com/Esri/lerc'),
    'libcrypto':   ('OpenSSL', 'Apache 2.0', 'openssl', 'https://github.com/openssl/openssl'),
    'libcurl':     ('curl 8.18.0', 'curl', 'curl', 'https://curl.se/download/curl-8.18.0.tar.gz'),
    'libexpat':    ('Expat 2.8.5', 'MIT', 'expat', 'https://github.com/libexpat/libexpat'),
    'liblzma':     ('liblzma (XZ Utils) 5.8.2', '0BSD', 'xz', 'https://github.com/tukaani-project/xz/tree/v5.8.2'),
    'libpng':      ('libpng 1.6.54', 'libpng', 'libpng', 'https://github.com/pnggroup/libpng/tree/v1.6.54'),
    'libpq':       ('PostgreSQL client 16.9', 'PostgreSQL', 'postgresql', 'https://www.postgresql.org/ftp/source/v16.9/'),
    'libsharpyuv': ('libwebp', 'BSD 3-Clause', 'libwebp', 'https://github.com/webmproject/libwebp'),
    'libssl':      ('OpenSSL', 'Apache 2.0', 'openssl', 'https://github.com/openssl/openssl'),
    'libwebp':     ('libwebp', 'BSD 3-Clause', 'libwebp', 'https://github.com/webmproject/libwebp'),
    'libxml2':     ('libxml2 2.15.1', 'MIT', 'libxml2', 'https://gitlab.gnome.org/GNOME/libxml2/-/tree/v2.15.1'),
    'minizip':     ('minizip', 'zlib', 'minizip', 'https://github.com/madler/zlib'),
    'netcdf':      ('netCDF-C 4.9.3', 'BSD 3-Clause', 'netcdf-c', 'https://github.com/Unidata/netcdf-c/tree/v4.9.3'),
    'openjp2':     ('OpenJPEG 2.5.4', 'BSD 2-Clause', 'openjpeg', 'https://github.com/uclouvain/openjpeg/tree/v2.5.4'),
    'pcre2':       ('PCRE2 10.47', 'BSD 3-Clause', 'pcre2', 'https://github.com/PCRE2Project/pcre2/tree/pcre2-10.47'),
    'proj':        ('PROJ 9.7.1', 'MIT', 'proj', 'https://github.com/OSGeo/PROJ/tree/9.7.1'),
    'qhull':       ('Qhull', 'Qhull', 'qhull', 'https://github.com/qhull/qhull'),
    'spatialite':  ('SpatiaLite 5.1.0', 'GPL 2 or later (also offered under MPL 1.1)', 'libspatialite',
                    'https://www.gaia-gis.it/fossil/libspatialite'),
    'sqlite3':     ('SQLite', 'public domain', 'sqlite', 'https://www.sqlite.org'),
    'szip':        ('libaec', 'BSD 2-Clause', 'libaec', 'https://github.com/MathisRosenhauer/libaec'),
    'tiff':        ('LibTIFF 4.7.1', 'libtiff', 'libtiff', 'https://gitlab.com/libtiff/libtiff/-/tree/v4.7.1'),
    'tinyxml2':    ('TinyXML-2', 'zlib', 'tinyxml2', 'https://github.com/leethomason/tinyxml2'),
    'zlib':        ('zlib', 'zlib', 'zlib', 'https://github.com/madler/zlib'),
    'z':           ('zlib', 'zlib', 'zlib', 'https://github.com/madler/zlib'),
    'zstd':        ('Zstandard 1.5.7', 'BSD 3-Clause', 'zstd', 'https://github.com/facebook/zstd/tree/v1.5.7'),
}
# Covered by the licence of the package that holds them, or by NOTICE.txt
OPENBLAS  = re.compile(r'(lib)?scipy_openblas')
MICROSOFT = re.compile(r'(msvcp140|vcruntime140|concrt140|ucrtbase|api-ms-win-)', re.I)
# Python for Windows: python_licenses() covers these
PYTHON = re.compile(r'(python3\d*|libcrypto-3|libssl-3|libffi-8|sqlite3|tcl86t|tk86t|zlib1)\.dll$', re.I)
PYTHON_DATA = ('_tcl_data/', '_tk_data/', 'tcl8/', 'base_library.zip')


def dist_name(name):
    return re.sub(r'[-_.]+', '-', name).lower()


def pinned():
    """{package: version} from requirements.txt, for this system."""
    with open(os.path.join(ROOT, 'requirements.txt'), encoding='utf-8') as f:
        found = re.findall(r'^([\w.-]+)==([\w.]+)(.*)$', f.read(), re.M)
    return {dist_name(n): v for n, v, marker in found
            if 'win32' not in marker or sys.platform == 'win32'}


def exe_contents(path):
    """(files, Python modules) inside a PyInstaller exe."""
    from PyInstaller.archive.readers import CArchiveReader
    exe = CArchiveReader(path)
    files = [n.replace('\\', '/') for n, entry in exe.toc.items() if entry[-1] in 'bxZ']
    modules = []
    for name, entry in exe.toc.items():
        if entry[-1] == 'z':
            modules += exe.open_embedded_archive(name).toc
    return sorted(files), sorted(modules)


def account_for(files, modules, packages):
    """
    Sort an exe's contents by where they came from.
    Returns (packages used, native libraries used, what could not be placed).
    """
    owner = {top: {dist_name(d) for d in dists}
             for top, dists in metadata.packages_distributions().items()}
    used, native, unknown = set(), set(), []

    def from_package(top):
        found = owner.get(top.split('.')[0], set()) & packages
        used.update(found)
        return bool(found)

    for name in modules:
        top = name.split('.')[0]
        if not (top == 'bathymodel' or top in sys.stdlib_module_names
                or top.startswith(('_pyi_rth', 'pyi_rth', 'pyimod', '_pyinstaller_hooks'))
                or from_package(top)):
            unknown.append(f'module {name}')

    for name in files:
        folder, _, base = name.rpartition('/')
        top = name.split('/')[0]
        if base.lower().endswith('.dll'):
            stem = base.lower().split('.')[0]
            match = [k for k in NATIVE if re.match(re.escape(k) + r'([-_0-9].*)?$', stem)]
            if MICROSOFT.match(base) or OPENBLAS.match(base) or (not folder and PYTHON.match(base)):
                pass
            elif match:
                native.add(max(match, key=len))
            else:
                unknown.append(f'library {name}')
            continue
        if (name.startswith(PYTHON_DATA) or top == 'bathymodel'
                or re.fullmatch(r'(python3\d+/)?(lib-dynload/)?_?\w+\.pyd', name)
                and base.split('.')[0] in sys.stdlib_module_names
                or '.dist-info/' in name and dist_name(re.split(r'-\d', top)[0]) in packages
                or from_package(top)):
            continue
        unknown.append(f'file {name}')
    return used, native, unknown


def package_licenses(name):
    """[(file name, text)] of the licence files an installed package carries."""
    texts = []
    for path in metadata.files(name) or []:
        if (re.search(r'licen[cs]e|copying|notice|copyright|authors', path.name, re.I)
                and path.suffix.lower() in ('', '.txt', '.md', '.rst', '.apache', '.bsd')
                or '/licenses/' in path.as_posix() and path.suffix != '.py'):
            full = path.locate()
            if os.path.isfile(full):
                with open(full, encoding='utf-8', errors='replace') as f:
                    texts.append((path.as_posix(), f.read().strip()))
    return texts


def python_licenses():
    """Python's own licence, then those of what it brings along, which its file leaves out."""
    for folder in (sys.base_prefix, os.path.dirname(os.__file__)):
        path = os.path.join(folder, 'LICENSE.txt')
        if os.path.exists(path):
            break
    else:
        raise SystemExit("ERROR: Python's LICENSE.txt was not found")
    texts = []
    for path in (path, *(os.path.join(LICENSES, n) for n in ('python-parts.txt', 'tcl-tk.txt'))):
        with open(path, encoding='utf-8', errors='replace') as f:
            texts.append(f.read().strip())
    missing = [name for name in ('Microsoft Distributable Code', 'OpenSSL', 'libffi', 'Tcl', 'bzip2', 'expat')
               if name.lower() not in '\n'.join(texts).lower()]
    if missing and sys.platform == 'win32':
        raise SystemExit("ERROR: Python's licences say nothing about " + ', '.join(missing))
    return texts


def third_party(packages, native, commit):
    """The text of THIRD-PARTY-LICENSES.txt."""
    summary, full, line = [], [], '=' * 78

    def add(title, lic, source, texts):
        summary.append(f'{title}\n    Licence: {lic}\n    Source:  {source}')
        full.append(f'{line}\n{title}\n{line}\n\n' + '\n\n'.join(texts))

    add(f'Python {platform.python_version()}, with Tcl/Tk, OpenSSL, libffi, SQLite and others',
        'PSF License 2, and those listed in its text',
        f'https://www.python.org/downloads/release/python-{platform.python_version().replace(".", "")}/',
        python_licenses())
    for name in sorted(packages):
        meta = metadata.metadata(name)
        texts = package_licenses(name)
        if not texts:
            raise SystemExit(f'ERROR: {name} carries no licence file')
        extra = os.path.join(LICENSES, f'{name}-parts.txt')   # libraries built into it
        if os.path.exists(extra):
            with open(extra, encoding='utf-8') as f:
                texts.append((os.path.basename(extra), f.read().strip()))
        lic = meta.get('License-Expression') or next(
            (c.split(' :: ')[-1] for c in meta.get_all('Classifier', []) if c.startswith('License')),
            'see its text below')
        add(f'{meta["Name"]} {meta["Version"]}', lic, f'https://pypi.org/project/{name}/{meta["Version"]}/',
            [f'--- {n}\n\n{t}' for n, t in texts])
    meta = metadata.metadata('pyinstaller')
    add(f'PyInstaller {meta["Version"]} (the part that starts the app)',
        'GPL 2 or later, with an exception for the apps it builds',
        f'https://pypi.org/project/pyinstaller/{meta["Version"]}/',
        [t for _, t in package_licenses('pyinstaller')])
    done = set()
    for key in sorted(native, key=lambda k: NATIVE[k][0].lower()):
        title, lic, text, source = NATIVE[key]
        if title in done:
            continue
        done.add(title)
        if text:
            with open(os.path.join(LICENSES, text + '.txt'), encoding='utf-8') as f:
                add(title, lic, source, [f.read().strip()])
        else:
            add(title, lic, source, ['See rasterio/gdal_data/LICENSE.TXT, under rasterio above.'])
    with open(os.path.join(ROOT, 'bathymodel', 'fonts', 'LICENSE-DejaVu.txt'), encoding='utf-8') as f:
        add('DejaVu Sans Bold', 'Bitstream Vera and Arev licences', 'https://dejavu-fonts.github.io',
            [f.read().strip()])

    return f'''THIRD-PARTY LICENCES

BathyModel {__version__} is licensed under the GNU GPL; see LICENSE.txt and NOTICE.txt.
BathyModel.exe also contains the software listed here, each part under its own
licence. This list was made from the contents of the app itself.

Source code of BathyModel, as built:
    {SOURCE}/tree/{commit}
The libraries packed with rasterio were built with vcpkg, whose build scripts and
changes for the PROJ 9.7.1 in this app are at:
    https://github.com/microsoft/vcpkg/tree/efcf327291c6be6908a96814445f995a7f3ba8e2

GEOS and GNU libiconv are covered by the GNU LGPL. You may change them, and may
take BathyModel apart to check that your changes work. To use a changed copy,
rebuild the app from source as the README describes.

Microsoft's Visual C++ runtime files are included under the additional permission in
NOTICE.txt. Microsoft's own terms for them are in the Python licence below.

Coordinate system data (proj.db) comes from the EPSG Geodetic Parameter Dataset,
owned by the International Association of Oil & Gas Producers, and is subject to
its terms of use: https://epsg.org/terms-of-use.html

{line}
SUMMARY
{line}

''' + '\n\n'.join(summary) + '\n\n' + '\n\n\n'.join(full) + '\n'


def main():
    exe = os.path.join(ROOT, 'dist', 'BathyModel.exe' if sys.platform == 'win32' else 'BathyModel')
    versions = pinned()
    wrong = [f'{n} {metadata.version(n)}, not {v}' for n, v in versions.items() if metadata.version(n) != v]
    if wrong:
        raise SystemExit('ERROR: not the versions in requirements.txt: ' + '; '.join(wrong))

    files, modules = exe_contents(exe)
    with open(os.path.join(ROOT, 'dist', 'contents.txt'), 'w', encoding='utf-8') as f:
        f.write('\n'.join(files + modules) + '\n')
    used, native, unknown = account_for(files, modules, set(versions))
    print(f'{len(files)} files and {len(modules)} modules in the app')
    print('Packages:', ', '.join(sorted(used)))
    print('Libraries:', ', '.join(sorted({NATIVE[k][0] for k in native})))
    print('Microsoft:', ', '.join(sorted({f.rsplit('/')[-1] for f in files if MICROSOFT.match(f.rsplit('/')[-1])})))
    if unknown:
        raise SystemExit('ERROR: not accounted for:\n  ' + '\n  '.join(unknown))

    commit = subprocess.run(['git', 'rev-parse', 'HEAD'], cwd=ROOT, check=True,
                            capture_output=True, text=True).stdout.strip()
    folder = f'BathyModel {__version__}'
    target = os.path.join(ROOT, 'dist', f'BathyModel-{__version__}-windows.zip')
    with zipfile.ZipFile(target, 'w', zipfile.ZIP_DEFLATED) as z:
        z.write(exe, f'{folder}/{os.path.basename(exe)}')
        for name, source in (('LICENSE.txt', 'LICENSE'), ('NOTICE.txt', 'NOTICE.txt'), ('README.md', 'README.md')):
            z.write(os.path.join(ROOT, source), f'{folder}/{name}')
        z.writestr(f'{folder}/THIRD-PARTY-LICENSES.txt',
                   third_party(used, native, commit).replace('\n', '\r\n'))
    print(f'Wrote {target} ({os.path.getsize(target) / 1e6:.0f} MB)')


if __name__ == '__main__':
    main()
