"""Vertical datums: recognised in files and names, and questioned when merging."""

from xml.etree import ElementTree

import numpy as np
import pytest

import surveys
from bathymodel.config import Settings
from bathymodel.datum import datum_from_filename, datum_from_wkt, find_datum
from bathymodel.merge import merge_surveys
from bathymodel.pipeline import run_merged
from bathymodel.readers import load_survey
from bathymodel.readers.bag import _vertical_datum
from test_readers import UTM, X, Y, seabed, write_nc

ELLIPSOID_WKT = ('PROJCRS["WGS 84 / UTM zone 10N",BASEGEOGCRS["WGS 84",DATUM["World Geodetic System '
                 '1984",ELLIPSOID["WGS 84",6378137,298.257223563]]],CONVERSION["UTM zone 10N"]]')
MLLW_WKT = 'VERT_CS["MLLW height",VERT_DATUM["Mean Lower Low Water",2005],UNIT["metre",1]]'


# ── Names ─────────────────────────────────────────────────────────────────────

@pytest.mark.parametrize('text, want', [
    ('MLLW', 'MLLW'), ('Mean Lower Low Water', 'MLLW'), ('mean_higher_high_water', 'MHHW'),
    ('MLW', 'MLW'), ('mean low water', 'MLW'), ('Mean High Water', 'MHW'), ('mean sea level', 'MSL'),
    ('LAT', 'LAT'), ('above Lowest Astronomical Tide datum', 'LAT'), ('lat', None), ('Lat lon', None),
    ('NAVD88 height (ftUS)', 'NAVD88'), ('NAVD 88', 'NAVD88'),
    ('North_American_Vertical_Datum_1988', 'NAVD88'), ('NAD83', None),
    ('North American Datum 1983', None), ('National Geodetic Vertical Datum of 1929', 'NGVD29'),
    ('IGLD 1985', 'IGLD85'), ('International Great Lakes Datum 1985', 'IGLD85'),
    ('EGM2008 height', 'EGM2008'), ('EGM96', 'EGM96'), ('Ellipsoid', 'Ellipsoid'),
    ('Elevation relative to sea level', None), ('XMLLWX', None), ('', None), (None, None)])
def test_datum_names(text, want):
    assert find_datum(text) == want


@pytest.mark.parametrize('name, want', [
    ('Apr19_bathy_MLLW.xyz', 'MLLW'), ('CentralSFBay_DEM_Mosaic_NAVD88_1M.tif', 'NAVD88'),
    ('H13541_MB_1m_Ellipsoid_1of1.bag', 'Ellipsoid'), ('survey_LAT_LON.xyz', None), ('LAT.xyz', None),
    ('Pier35_15x15.xyz', None), ('folder_MLLW/pier.xyz', None)])
def test_datum_in_file_name(name, want):
    assert datum_from_filename(name) == want


def test_only_the_vertical_part_of_a_coordinate_system_counts():
    assert datum_from_wkt(ELLIPSOID_WKT) is None and datum_from_wkt(None) is None
    assert datum_from_wkt(f'COMPD_CS["both",{UTM},{MLLW_WKT}]') == 'MLLW'
    # What follows the vertical part is not part of it
    assert datum_from_wkt(f'COMPD_CS["both",VERT_CS["unknown"],{UTM},REMARK["MLLW"]]') is None
    assert datum_from_wkt('COMPOUNDCRS["x",' + ELLIPSOID_WKT +
                          ',VERTCRS["EGM2008 height",VDATUM["EGM2008 geoid"]]]') == 'EGM2008'


# ── Files ─────────────────────────────────────────────────────────────────────

def system(inside):
    return f'<referenceSystemInfo>{inside}</referenceSystemInfo>'


@pytest.mark.parametrize('systems, want', [
    ([f'<code>{UTM}</code>', f'<code>{MLLW_WKT}</code>'], 'MLLW'),
    # Version 1.4. The first element is the horizontal system, whatever its datum is called
    (['<projection><code>UTM</code></projection><datum><code>NAD83</code></datum><zone>10</zone>',
      '<datum><code>NAVD88</code></datum>'], 'NAVD88'),
    (['<ellipsoid><code>Ellipsoid</code></ellipsoid><datum><code>MSL</code></datum><zone>10</zone>'], None),
    ([f'<code>{ELLIPSOID_WKT}</code>'], None),
    ([f'<code>{UTM}</code>', '<code>VERT_CS["//", VERT_DATUM["//", 2000]]</code>'], None)])
def test_bag_vertical_datum(systems, want):
    root = ElementTree.fromstring('<m>' + ''.join(map(system, systems)) + '</m>')
    assert _vertical_datum(root) == want


@pytest.mark.parametrize('crs, want', [('EPSG:26910+5703', 'NAVD88'), ('EPSG:32610', None)])
def test_geotiff_vertical_datum(tmp_path, crs, want):
    rasterio = pytest.importorskip('rasterio')
    path = str(tmp_path / 'a.tif')
    with rasterio.open(path, 'w', driver='GTiff', width=25, height=30, count=1, dtype='float32',
                       crs=crs, transform=rasterio.Affine(2, 0, 5e5, 0, -2, 4.1e6)) as f:
        f.write(seabed().astype('f4'), 1)
    assert load_survey(path).datum == want


@pytest.mark.parametrize('version', [1, 4])
@pytest.mark.parametrize('attrs, mapping, want', [
    ({'vertical_datum': 'MLLW', 'long_name': 'height above mean sea level'}, None, 'MLLW'),
    ({'long_name': 'Height above mean sea level'}, None, 'MSL'),
    ({'sdn_parameter_name': 'Sea-floor height (above Lowest Astronomical Tide datum)'}, None, 'LAT'),
    ({}, {'crs_wkt': f'COMPD_CS["both",{UTM},{MLLW_WKT}]'}, 'MLLW'),
    ({}, {'spatial_ref': ELLIPSOID_WKT}, None), ({}, None, None)])
def test_netcdf_vertical_datum(tmp_path, version, attrs, mapping, want):
    src = write_nc(tmp_path / 'a.nc', version, seabed(), X, Y, attrs=attrs, mapping=mapping)
    assert load_survey(src).datum == want


@pytest.mark.parametrize('lat, lon, want', [
    (37.8, -122.4, 'MLLW'), (40.6, -74.0, 'MLLW'), (43.0, -70.5, 'MLLW'), (47.5, -122.4, 'MLLW'),
    (42.4, -87.5, None), (41.6, -82.9, None), (43.6, -77.0, None), (47.0, -91.0, None)])
def test_noaa_soundings_are_mllw_except_on_the_great_lakes(tmp_path, lat, lon, want):
    at = np.arange(5) * 1e-3
    np.savetxt(tmp_path / 'a.txt', np.column_stack([lat + at, lon + at, 5 + at]), delimiter=',')
    assert load_survey(str(tmp_path / 'a.txt')).datum == want


def test_noaa_pdf_is_mllw(tmp_path):
    surveys.noaa_pdf(str(tmp_path / 'a.pdf'))
    assert load_survey(str(tmp_path / 'a.pdf')).datum == 'MLLW'


# ── Merging ───────────────────────────────────────────────────────────────────

def slope(path, step, x0=0., offset=0., x1=200.):
    """Seabed falling 1 in 2 to the east, in metres (UTM). offset raises it."""
    x, y = (g.ravel() for g in np.meshgrid(np.arange(x0, x1, step), np.arange(0, 200, step)))
    np.savetxt(path, np.column_stack([x + 5.5e5, y + 4.18e6, -20 - x / 2 + offset]), fmt='%.4f')
    return str(path)


def merge(files, answer=True):
    asked, log = [], []
    result = merge_surveys(files, Settings(), log=log.append,
                           confirm=lambda m: asked.append(m) or answer)
    return result, asked, '\n'.join(log)


@pytest.mark.parametrize('order', [1, -1])
def test_different_datums_ask_once_with_the_difference(tmp_path, order):
    files = [slope(tmp_path / 'a_MLLW.xyz', 2), slope(tmp_path / 'b_NAVD88.xyz', 10, offset=.75)]
    result, asked, log = merge(files[::order])
    assert result is not None and len(asked) == 1
    for part in ('MLLW: a_MLLW.xyz', 'NAVD88: b_NAVD88.xyz', 'VDatum', 'false step',
                 'b_NAVD88.xyz is 0.75 m higher than a_MLLW.xyz'):
        assert part in asked[0]
    assert 'different vertical datums' in log
    assert log.count('taken from the file name') == 2
    assert log.index('Coordinate check') < log.index('different vertical') < log.index('Combined')


def test_answering_no_cancels_the_merge(tmp_path):
    files = [slope(tmp_path / 'a_MLLW.xyz', 5), slope(tmp_path / 'b_MSL.xyz', 5)]
    out = tmp_path / 'out.stl'
    assert merge(files, answer=False)[0] is None
    assert run_merged(files, '', str(out), log=lambda _: None, confirm=lambda m: False) is None
    assert not out.exists()


def test_points_too_far_apart_are_not_compared(tmp_path):
    """
    Half the sparse points near the dense survey are 4 m from its edge. That is
    closer than their own spacing (6 m) but not the dense one's (2 m), and
    matching them would measure the slope, not the datums.
    """
    files = [slope(tmp_path / 'a_MLLW.xyz', 2, x0=10, x1=15), slope(tmp_path / 'b_MSL.xyz', 6, offset=.5)]
    with open(files[0], 'a') as f:
        f.write('550199 4180001 -119.5\n')   # one stray sounding stretches the shared area
    assert 'b_MSL.xyz is 0.50 m higher than a_MLLW.xyz' in merge(files)[1][0]


@pytest.mark.parametrize('x0', [190, 400])   # touching along an edge only, and apart
def test_no_figure_without_enough_overlap(tmp_path, x0):
    files = [slope(tmp_path / 'a_MLLW.xyz', 10), slope(tmp_path / 'b_MSL.xyz', 10, x0=x0, x1=x0 + 200)]
    if x0 == 190:   # 20 shared points; leave 19
        rows = open(files[1]).read().splitlines()
        open(files[1], 'w').write('\n'.join(rows[1:]))
    _, asked, _ = merge(files)
    assert len(asked) == 1 and 'higher than' not in asked[0]


@pytest.mark.parametrize('names, unstated', [
    (('a_MLLW.xyz', 'b_MLLW.xyz'), 0), (('a_MLLW.xyz', 'b.xyz'), 1), (('a.xyz', 'b.xyz'), 2)])
def test_matching_or_unstated_datums_do_not_ask(tmp_path, names, unstated):
    result, asked, log = merge([slope(tmp_path / n, 10, offset=i) for i, n in enumerate(names)])
    assert result is not None and not asked
    assert log.count('not stated, assumed to match') == unstated


def test_datum_in_the_file_outranks_its_name(tmp_path):
    grid = {'attrs': {'vertical_datum': 'MLLW'}}
    files = [write_nc(tmp_path / 'a_NAVD88.nc', 4, seabed(), X, Y, **grid),
             write_nc(tmp_path / 'b.nc', 4, seabed(), X + 20, Y, **grid)]
    assert not merge(files)[1]
