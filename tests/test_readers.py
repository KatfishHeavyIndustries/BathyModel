"""BAG and GeoTIFF readers, checked against known grids and against GDAL."""

import sys

import numpy as np
import pytest

import surveys
from bathymodel.readers import load_survey

UTM = 'PROJCS["NAD83 / UTM zone 10N",GEOGCS["NAD83",DATUM["North_American_Datum_1983",' \
      'SPHEROID["GRS 1980",6378137,298.257222101]],PRIMEM["Greenwich",0],' \
      'UNIT["degree",0.0174532925199433]],PROJECTION["Transverse_Mercator"],' \
      'PARAMETER["latitude_of_origin",0],PARAMETER["central_meridian",-123],' \
      'PARAMETER["scale_factor",0.9996],PARAMETER["false_easting",500000],' \
      'PARAMETER["false_northing",0],UNIT["metre",1]]'
X0, Y0, CELL = 550_002.0, 4_180_002.0, 4.0


@pytest.fixture(params=['rasterio', 'pillow'])
def backend(request, monkeypatch):
    """Runs a GeoTIFF test with rasterio, then again without it."""
    if request.param == 'pillow':
        monkeypatch.setitem(sys.modules, 'rasterio', None)
    else:
        pytest.importorskip('rasterio')
    return request.param


# ── BAG ───────────────────────────────────────────────────────────────────────

def write_bag(path, elev, refine=None):
    """A UTM BAG laid out like NOAA's. refine: (metadata, depths) for a VR file."""
    import h5py
    rows, cols = elev.shape

    def dimension(name, size):
        return (f'<gmd:axisDimensionProperties><gmd:MD_Dimension><gmd:dimensionName>'
                f'<gmd:MD_DimensionNameTypeCode codeList="c" codeListValue="{name}">{name}'
                f'</gmd:MD_DimensionNameTypeCode></gmd:dimensionName>'
                f'<gmd:dimensionSize><gco:Integer>{size}</gco:Integer></gmd:dimensionSize>'
                f'<gmd:resolution><gco:Measure uom="m">{CELL}</gco:Measure></gmd:resolution>'
                f'</gmd:MD_Dimension></gmd:axisDimensionProperties>')
    xml = ('<?xml version="1.0" encoding="UTF-8"?>'
           '<gmi:MI_Metadata xmlns:gmi="i" xmlns:gmd="d" xmlns:gco="c" xmlns:gml="g">'
           '<gmd:spatialRepresentationInfo><gmd:MD_Georectified>'
           + dimension('row', rows) + dimension('column', cols) +
           f'<gmd:cornerPoints><gml:Point gml:id="id1"><gml:coordinates decimal="." cs="," ts=" ">'
           f'{X0},{Y0} {X0 + (cols - 1) * CELL},{Y0 + (rows - 1) * CELL}</gml:coordinates>'
           '</gml:Point></gmd:cornerPoints></gmd:MD_Georectified></gmd:spatialRepresentationInfo>'
           '<gmd:referenceSystemInfo><gmd:MD_ReferenceSystem><gmd:referenceSystemIdentifier>'
           f'<gmd:RS_Identifier><gmd:code><gco:CharacterString>{UTM}</gco:CharacterString></gmd:code>'
           '<gmd:codeSpace><gco:CharacterString>WKT</gco:CharacterString></gmd:codeSpace>'
           '</gmd:RS_Identifier></gmd:referenceSystemIdentifier></gmd:MD_ReferenceSystem>'
           '</gmd:referenceSystemInfo></gmi:MI_Metadata>')
    with h5py.File(path, 'w') as f:
        g = f.create_group('BAG_root')
        g.attrs['Bag Version'] = np.bytes_('1.6.2')
        g['metadata'] = np.frombuffer(xml.encode(), 'S1')
        g['elevation'] = elev.astype('f4')
        g['uncertainty'] = np.zeros_like(elev, dtype='f4')
        if refine:
            meta = g.create_dataset('varres_metadata', data=refine[0])
            for axis in 'xy':
                for name, kind in (('resolution', np.float32), ('dimensions', np.uint32)):
                    v = refine[0][f'{name}_{axis}'][refine[0]['dimensions_x'] > 0]
                    meta.attrs[f'min_{name}_{axis}'] = kind(v.min())
                    meta.attrs[f'max_{name}_{axis}'] = kind(v.max())
            g['varres_refinements'] = refine[1]
    return str(path)


def vr_parts(rows=6, cols=7, index='index'):
    """A third of the cells unrefined, the rest split 4×4 at 1 m or 2×2 at 2 m."""
    rng = np.random.default_rng(0)
    meta = np.zeros((rows, cols), dtype=[
        (index, 'u4'), ('dimensions_x', 'u4'), ('dimensions_y', 'u4'),
        ('resolution_x', 'f4'), ('resolution_y', 'f4'),
        ('sw_corner_x', 'f4'), ('sw_corner_y', 'f4')])
    meta[index] = 0xffffffff
    total = 0
    for r in range(rows):
        for c in range(cols):
            if (r + c) % 3 == 0:
                continue
            n, res = ((4, 1.), (2, 2.))[(r * c) % 2]
            meta[r, c] = (total, n, n, res, res, res / 2, res / 2)
            total += n * n
    data = np.zeros((1, total), dtype=[('depth', 'f4'), ('depth_uncrt', 'f4')])
    data['depth'] = -10 - rng.random(total) * 5
    data['depth'][0, ::17] = 1e6
    elev = np.where(meta['dimensions_x'] == 0, -50., -12.)
    return elev, meta, data


def test_standard_bag_position_is_exact(tmp_path):
    elev = -np.arange(20.).reshape(4, 5) - 1
    elev[0, 0] = 1e6
    s = load_survey(write_bag(tmp_path / 'a.bag', elev))
    assert len(s) == 19 and not s.lonlat and s.crs == UTM
    assert s.x.max() == X0 + 4 * CELL and s.y.max() == Y0 + 3 * CELL
    at = (s.x == X0 + 2 * CELL) & (s.y == Y0 + CELL)   # row 1 is north of row 0
    assert s.z[at].tolist() == [elev[1, 2]]


def test_bag_that_is_all_above_datum_stays_the_right_way_up(tmp_path):
    from bathymodel.interpret import interpret
    log = []
    s = load_survey(write_bag(tmp_path / 'a.bag', np.arange(1., 21).reshape(4, 5)), log=log.append)
    assert interpret(s, log=log.append).z.max() == 20
    assert any('all land' in line for line in log)


def test_bag_without_a_corner_point_says_it_is_approximate(tmp_path):
    src, log = str(tmp_path / 'a.bag'), []
    surveys.bag(src)
    assert load_survey(src, log=log.append).lonlat
    assert any('approximate' in line for line in log)


def test_vr_bag_matches_gdal(tmp_path):
    rasterio = pytest.importorskip('rasterio')
    elev, meta, data = vr_parts()
    elev[meta['dimensions_x'] == 0] = 1e6   # compare the refinements alone
    src = write_bag(tmp_path / 'vr.bag', elev, (meta, data))
    s = load_survey(src)
    try:
        ds = rasterio.open(src, MODE='RESAMPLED_GRID', RESX='1', RESY='1')
    except rasterio.errors.RasterioIOError:
        pytest.skip('this GDAL cannot read BAG')
    with ds:
        grid, inv = ds.read(1), ~ds.transform
    col, row = inv.a * s.x + inv.c, inv.e * s.y + inv.f
    one_metre = np.abs(col % 1 - .5) < 1e-3
    assert one_metre.sum() > 100
    assert np.array_equal(grid[row[one_metre].astype(int), col[one_metre].astype(int)],
                          s.z[one_metre].astype('f4'))
    assert (grid != 1e6).sum() == len(s) == (data['depth'] != 1e6).sum()


def test_vr_bag_keeps_coarse_cells_that_have_no_refinement(tmp_path):
    elev, meta, data = vr_parts()
    s = load_survey(write_bag(tmp_path / 'vr.bag', elev, (meta, data)))
    coarse = s.z == -50
    assert coarse.sum() == (meta['dimensions_x'] == 0).sum()
    assert np.all((s.x[coarse] - X0) % CELL == 0)


def test_max_resolution_on_vr_bag_thins_without_leaving_holes(tmp_path):
    elev, meta, data = vr_parts(12, 12)
    src = write_bag(tmp_path / 'vr.bag', elev, (meta, data))
    full, capped = load_survey(src), load_survey(src, min_resolution_m=4)

    def cells(s):
        return set(zip((s.x // 4).astype(int), (s.y // 4).astype(int)))
    assert len(capped) == len(cells(capped)) < len(full) / 3
    assert cells(capped) == cells(full)
    assert capped.z.max() == full.z.max()


def test_vr_bag_with_unknown_layout_uses_coarse_grid_and_says_so(tmp_path):
    elev, meta, data = vr_parts(index='something_else')
    log = []
    s = load_survey(write_bag(tmp_path / 'vr.bag', elev, (meta, data)), log=log.append)
    assert len(s) == elev.size
    assert any('coarse grid only' in line and 'index' in line for line in log)


# ── GeoTIFF ───────────────────────────────────────────────────────────────────

PROJECTED, GEOGRAPHIC = 1, 2


def write_tif(path, data, cell, origin, model=PROJECTED, epsg=26910, unit=9001,
              nodata=None, point=False):
    """Written with Pillow so the tests do not depend on rasterio."""
    from PIL import Image, TiffImagePlugin
    keys = [(1024, model), (1025, 2 if point else 1), (3072 if model == PROJECTED else 2048, epsg)]
    if model == PROJECTED:
        keys.append((3076, unit))
    flat = [1, 1, 0, len(keys)] + [v for k, value in keys for v in (k, 0, 1, value)]
    tags = TiffImagePlugin.ImageFileDirectory_v2()
    for tag, kind, value in ((33550, 12, (cell, cell, 0.)), (33922, 12, (0., 0., 0., *origin, 0.)),
                             (34735, 3, tuple(flat))):
        tags.tagtype[tag] = kind
        tags[tag] = value
    if nodata is not None:
        tags.tagtype[42113] = 2
        tags[42113] = nodata
    Image.fromarray(data.astype('f4')).save(path, tiffinfo=tags)
    return str(path)


def seabed(rows=30, cols=25):
    return -(20 + np.random.default_rng(0).random((rows, cols)) * 5)


def test_geotiff_position_and_negative_nodata(tmp_path, backend):
    z = seabed()
    z[:8, :6] = -9999
    s = load_survey(write_tif(tmp_path / 'a.tif', z, 2., (5e5, 4.1e6), nodata='-9999'))
    assert len(s) == 30 * 25 - 8 * 6
    assert (s.x.max(), s.y.min()) == (5e5 + 49, 4.1e6 - 59)   # cell centres
    assert s.crs == 'EPSG:26910' and s.coord_unit == 'm' and s.z_is == 'elevation'


def test_geotiff_tied_to_cell_centres(tmp_path, backend):
    s = load_survey(write_tif(tmp_path / 'a.tif', seabed(), 2., (5e5, 4.1e6), point=True))
    assert s.x.min() == 5e5 and s.y.max() == 4.1e6


def test_geotiff_in_feet(tmp_path, backend):
    log = []
    s = load_survey(write_tif(tmp_path / 'a.tif', seabed(), 10., (6e6, 2.1e6), epsg=2227, unit=9003),
                    log=log.append)
    assert s.coord_unit == 'ft'
    assert any('assuming feet' in line for line in log)


def test_max_resolution_on_lonlat_geotiff(tmp_path, backend):
    z = seabed(120, 100)
    z[50, 40] = -3.   # a single shoal cell
    src = write_tif(tmp_path / 'a.tif', z, 3e-5, (-122.4, 37.8), model=GEOGRAPHIC, epsg=4269)
    s = load_survey(src, min_resolution_m=10)
    assert s.lonlat
    lat_step = np.diff(np.unique(s.y))[:-1] * 111_195
    lon_step = np.diff(np.unique(s.x))[:-1] * 111_195 * np.cos(np.radians(37.8))
    assert (lat_step >= 9.99).all() and (lon_step >= 9.99).all() and lat_step.max() < 14
    assert s.z.max() == -3


def test_max_resolution_never_skips_a_partial_block(tmp_path, backend):
    z = seabed(31, 26)
    z[30, 25] = -1.
    s = load_survey(write_tif(tmp_path / 'a.tif', z, 2., (5e5, 4.1e6)), min_resolution_m=10)
    assert len(s) == 7 * 6 and s.z.max() == -1


def test_all_positive_geotiff_is_flagged_and_thinned_as_depths(tmp_path, backend):
    log, z = [], -seabed()
    z[3, 3] = 2.
    s = load_survey(write_tif(tmp_path / 'a.tif', z, 2., (5e5, 4.1e6)), log=log.append,
                    min_resolution_m=10)
    assert s.z_is is None and s.z.min() == 2
    assert any('treated as depths' in line for line in log)


def test_geotiff_that_names_its_values_and_units(tmp_path):
    rasterio = pytest.importorskip('rasterio')
    src = str(tmp_path / 'a.tif')
    with rasterio.open(src, 'w', driver='GTiff', height=30, width=25, count=1, dtype='float32',
                       crs='EPSG:26910', nodata=np.nan,
                       transform=rasterio.transform.from_origin(5e5, 4.1e6, 2, 2)) as d:
        d.write((-seabed() / .3048).astype('f4'), 1)
        d.set_band_description(1, 'Elevation')
        d.set_band_unit(1, 'ft')
    s = load_survey(src)
    assert s.z_is == 'elevation'                    # all positive, but the file says so
    assert 20 < s.z.min() and s.z.max() < 25.01     # feet turned into metres


def test_large_geotiff_read_in_strips_is_complete(tmp_path, backend, monkeypatch):
    from bathymodel.readers import geotiff
    src = write_tif(tmp_path / 'a.tif', seabed(), 2., (5e5, 4.1e6))
    whole = load_survey(src), load_survey(src, min_resolution_m=6)
    monkeypatch.setattr(geotiff, '_STRIP_CELLS', 100)
    for before, after in zip(whole, (load_survey(src), load_survey(src, min_resolution_m=6))):
        assert np.array_equal(before.z, after.z) and np.array_equal(before.y, after.y)


@pytest.mark.parametrize('attachment', [None, 'H1_read_me.txt'])
def test_pdf_without_soundings_is_explained(tmp_path, attachment):
    """NOAA's Descriptive Report looks like the GeoImage PDF but holds no data."""
    from pypdf import PdfWriter
    from bathymodel.config import InputError
    w = PdfWriter()
    w.add_blank_page(100, 100)
    if attachment:
        w.add_attachment(attachment, b'Depth Units: Meters')
    w.write(str(tmp_path / 'a.pdf'))
    with pytest.raises(InputError, match='GeoImage'):
        load_survey(str(tmp_path / 'a.pdf'))


# ── World files, large grids and files that are not surveys ───────────────────

def test_plain_tif_uses_its_world_file(tmp_path, backend):
    from PIL import Image
    Image.fromarray(seabed().astype('f4')).save(tmp_path / 'a.tif')
    (tmp_path / 'a.tfw').write_text('2.0\n0.0\n0.0\n-2.0\n542587.0\n4205289.0\n')
    s = load_survey(str(tmp_path / 'a.tif'))
    assert (s.x.min(), s.y.max()) == (542587, 4205289)   # centre of the first cell
    assert (s.x.max(), s.y.min()) == (542587 + 48, 4205289 - 58)


def test_tif_without_a_position_is_refused(tmp_path, backend):
    from PIL import Image
    from bathymodel.config import InputError
    Image.fromarray(seabed().astype('f4')).save(tmp_path / 'a.tif')
    with pytest.raises(InputError, match='tfw'):
        load_survey(str(tmp_path / 'a.tif'))


@pytest.mark.parametrize('name, text, message', [
    ('a.tfw', '1\n0\n0\n-1\n542587\n4205289\n', 'Choose the .tif'),
    ('a.xyz', '1\n2\n3\n', 'not a survey'), ('a.xyz', 'hello\nworld\n', 'not a survey'),
    ('a.xyz', '', 'not a survey'), ('a.xyz', '1 2 3\n', 'not a survey')])
def test_files_that_are_not_surveys_are_explained(tmp_path, name, text, message):
    from bathymodel.config import InputError
    (tmp_path / name).write_text(text)
    with pytest.raises(InputError, match=message):
        load_survey(str(tmp_path / name))


def test_large_geotiff_is_reduced_and_keeps_shoals(tmp_path, backend, monkeypatch):
    from bathymodel.readers import geotiff
    z, log = seabed(300, 250), []
    z[123, 77] = -2.
    src = write_tif(tmp_path / 'a.tif', z, 2., (5e5, 4.1e6))
    monkeypatch.setattr(geotiff, '_MAX_CELLS', 5000)
    s = load_survey(src, log=log.append)
    assert len(s) <= 5200 and s.z.max() == -2
    assert any('Large grid' in line for line in log)


@pytest.mark.parametrize('datum, zone, want', [
    ('NAD83', '10', 'EPSG:26910'), ('WGS84', '10', 'EPSG:32610'), ('WGS84', '-33', 'EPSG:32733'),
    ('NAD27', '10', None), ('NAD83', '', None)])
def test_old_bag_coordinate_system(datum, zone, want):
    """As in the real CA1B22 file (BAG 1.4), where only the zone, datum and "UTM" are given."""
    from xml.etree import ElementTree
    from bathymodel.readers.bag import _coordinate_system
    root = ElementTree.fromstring(
        '<m><referenceSystemInfo><projection><code>UTM</code></projection>'
        f'<datum><code>{datum}</code></datum><zone>{zone}</zone></referenceSystemInfo>'
        '<referenceSystemInfo><datum><code>NAVD88</code></datum></referenceSystemInfo></m>')
    assert _coordinate_system(root) == want
