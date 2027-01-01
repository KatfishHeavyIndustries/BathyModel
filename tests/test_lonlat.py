"""Text files in latitude and longitude, and text files that only look like it."""

import numpy as np
import pytest

from bathymodel.config import InputError, Settings
from bathymodel.interpret import interpret
from bathymodel.merge import merge_surveys
from bathymodel.pipeline import run
from bathymodel.readers import load_survey
from test_baseline import read_stl
from test_readers import seabed, write_bag, write_tif


def quiet(_):
    pass


def points(lat0=37.8, lon0=-122.4):
    """Latitude, longitude and depth of a survey that is not symmetrical."""
    i, j = (g.ravel() for g in np.meshgrid(np.arange(25), np.arange(30)))
    return lat0 + j * 1e-4, lon0 + i * 1e-4, 10 + .1 * i + np.sin(j / 5)


def write(path, *columns, d=' ', header='', fmt='%.7f', encoding=None):
    np.savetxt(path, np.column_stack(columns), fmt=fmt, delimiter=d, header=header,
               comments='', encoding=encoding)
    return str(path)


def load(path, log=quiet, **settings):
    return interpret(load_survey(path, log=log, **settings), log=log)


def same_place(s, lat, lon, depth):
    assert s.lonlat and s.coord_unit == 'm'
    assert np.allclose(s.y, lat) and np.allclose(s.x, lon) and np.allclose(s.z, -depth)


LAT, LON, DEPTH = points()
LAYOUTS = {
    'lat, lon':             ((LAT, LON, DEPTH), ',', ''),
    'lat lon':              ((LAT, LON, DEPTH), ' ', ''),
    'lat lon tabs':         ((LAT, LON, DEPTH), '\t', ''),
    'lon, lat':             ((LON, LAT, DEPTH), ',', ''),
    'lon lat':              ((LON, LAT, DEPTH), ' ', ''),
    'lon from 0 to 360':    ((LON + 360, LAT, DEPTH), ' ', ''),
    'west as positive':     ((LAT, -LON, DEPTH), ' ', ''),
    'four columns':         ((LAT, LON, DEPTH, DEPTH * 0 + 1), ',', ''),
    'header':               ((LAT, LON, DEPTH), ',', 'Lat,Long,Depth (m)'),
    'header that is vague': ((LON, LAT, DEPTH), ',', 'X,Y,Z'),
    'header, other order':  ((np.arange(len(LAT)), DEPTH * 0 + 1, DEPTH, LON, LAT), ',',
                             'id,depth_uncertainty,depth,lon_dd,lat_dd'),
}


@pytest.mark.parametrize('layout', LAYOUTS)
def test_every_layout_gives_the_same_model(tmp_path, layout):
    columns, d, header = LAYOUTS[layout]
    src = write(tmp_path / 'a.txt', *columns, d=d, header=header)
    same_place(load(src), LAT, LON, DEPTH)
    plain = write(tmp_path / 'b.txt', LAT, LON, DEPTH, d=',')
    out = [str(tmp_path / n) for n in ('a.stl', 'b.stl')]
    for path, o in zip((src, plain), out):
        run(path, '', o, log=quiet)
    assert read_stl(out[0]).max((0, 1)) == pytest.approx(read_stl(out[1]).max((0, 1)), abs=1e-3)


@pytest.mark.parametrize('place, lat0, lon0', [
    ('New York', 40.7, -74.0), ('Miami', 25.7, -80.2), ('New Orleans', 29.9, -90.1),
    ('Puerto Rico', 18.4, -66.1), ('Honolulu', 21.3, -157.9), ('Auckland', -36.8, 174.7)])
@pytest.mark.parametrize('lat_first', [True, False])
def test_places_that_can_only_be_read_one_way(tmp_path, place, lat0, lon0, lat_first):
    lat, lon, depth = points(lat0, lon0)
    log = []
    pair = (lat, lon) if lat_first else (lon, lat)
    same_place(load(write(tmp_path / 'a.xyz', *pair, depth), log=log.append), lat, lon, depth)
    assert not any('⚠' in line for line in log)


def test_either_column_could_be_latitude(tmp_path):
    lat, lon, depth = points(52.1, 4.2)   # Dutch coast
    log = []
    same_place(load(write(tmp_path / 'a.xyz', lon, lat, depth), log=log.append), lat, lon, depth)
    assert any('set Units to Latitude, Longitude' in line for line in log)
    src = write(tmp_path / 'b.xyz', lat, lon, depth)
    same_place(load(src, units='latlon'), lat, lon, depth)


def test_setting_is_used_as_written(tmp_path):
    """East Asia shares its numbers with the United States written without a minus sign."""
    lat, lon, depth = points(37.8, 121.4)
    src, log = write(tmp_path / 'a.xyz', lat, lon, depth), []
    assert load(src, log=log.append).x.max() < 0
    assert any('taken as west' in line for line in log)
    same_place(load(src, units='latlon'), lat, lon, depth)
    with pytest.raises(InputError, match='other order'):
        load(src, units='lonlat')
    assert not load(src, units='ft').lonlat


def test_survey_across_the_180_line(tmp_path):
    lat, lon, depth = points(-17., 179.999)
    wrapped = np.where(lon > 180, lon - 360, lon)
    same_place(load(write(tmp_path / 'a.xyz', wrapped, lat, depth)), lat, lon, depth)


@pytest.mark.parametrize('step, fmt', [(1., '%.2f'), (.5, '%.1f'), (.05, '%.3f'), (1.5, '%.6f')])
def test_small_local_grids_are_not_degrees(tmp_path, step, fmt):
    x, y = (g.ravel() * step for g in np.meshgrid(np.arange(40), np.arange(30)))
    jitter = np.random.default_rng(0).normal(0, step / 50, len(x))
    src = write(tmp_path / 'a.xyz', x + jitter, y + jitter, 2 + x / 90, fmt=fmt)
    assert not load(src).lonlat


@pytest.mark.parametrize('d', [',', ' '])
def test_heights_are_not_turned_upside_down(tmp_path, d):
    s = load(write(tmp_path / 'a.txt', LAT, LON, -DEPTH, d=d))
    assert np.allclose(s.z, -DEPTH)
    assert s.datum is None   # only NOAA soundings are known to be from MLLW


def test_noaa_soundings_with_a_few_drying_heights_are_still_depths(tmp_path):
    depth = DEPTH.copy()
    depth[:5] = -.3
    s = load_survey(write(tmp_path / 'a.txt', LAT, LON, depth, d=','))
    assert s.z_is == 'depth' and s.datum == 'MLLW'


def test_impossibly_tall_model_is_refused(tmp_path):
    src = write(tmp_path / 'a.xyz', LAT, LON, DEPTH)
    with pytest.raises(InputError, match='Units'):
        run(src, '', str(tmp_path / 'o.stl'), Settings(units='m'), log=quiet)


def test_degrees_setting_in_a_merge_leaves_projected_files_alone(tmp_path):
    a = write(tmp_path / 'a.xyz', LAT, LON, DEPTH)
    b = write(tmp_path / 'b.xyz', 5.5e5 + (LON + 122.4) * 9e4, 4.18e6 + (LAT - 37.8) * 1e5, DEPTH)
    with pytest.raises(InputError, match='cannot be lined up'):
        merge_surveys([a, b], Settings(units='latlon'), log=quiet)
    c = write(tmp_path / 'c.txt', LAT, LON + .0025, DEPTH, d=',')
    assert merge_surveys([a, c], Settings(), log=quiet).bounds[1] > 200


@pytest.mark.parametrize('encoding', ['utf-8-sig', 'utf-16'])
def test_byte_order_mark_does_not_cost_a_sounding(tmp_path, encoding):
    for name, columns, d in (('a.xyz', (LON * 1e4, LAT * 1e4, DEPTH), ' '),
                             ('a.txt', (LAT, LON, DEPTH), ',')):
        assert len(load_survey(write(tmp_path / name, *columns, d=d, encoding=encoding))) == len(LAT)


def test_unusable_text_files_are_explained(tmp_path):
    out = str(tmp_path / 'o.stl')
    (tmp_path / 'one.txt').write_text('37.8,-122.4,10\n')
    line = write(tmp_path / 'line.xyz', 6e6 + np.arange(20.) * 15, np.full(20, 2e6), np.arange(20.))
    spot = write(tmp_path / 'spot.xyz', np.full(20, 6e6), np.full(20, 2e6), np.arange(20.))
    for src, message in ((str(tmp_path / 'one.txt'), 'not a survey'), (line, 'straight line'),
                         (spot, 'same position'), (str(tmp_path / 'none.xyz'), 'not found')):
        with pytest.raises(InputError, match=message):
            run(src, '', out, log=quiet)


def test_damaged_row_in_a_noaa_file_is_skipped(tmp_path):
    src = write(tmp_path / 'a.txt', LAT, LON, DEPTH, d=',')
    with open(src, 'a') as f:
        f.write('37.8,-122.4\n')
    assert len(load_survey(src)) == len(LAT)


def test_log_names_the_coordinates_of_gridded_files(tmp_path):
    bag = write_bag(tmp_path / 'a.bag', -np.arange(20.).reshape(4, 5) - 1)
    tif = write_tif(tmp_path / 'a.tif', seabed(), 1e-4, (-122.4, 37.8), model=2, epsg=4326)
    for src, want in ((bag, 'projected, metres (NAD83 / UTM zone 10N)'), (tif, 'latitude and longitude')):
        log = []
        load(src, log=log.append)
        assert any(want in line for line in log), log


def test_geographic_geotiff_and_bag_match_gdal(tmp_path, monkeypatch):
    rasterio = pytest.importorskip('rasterio')
    import test_readers
    tif = write_tif(tmp_path / 'a.tif', seabed(), 1e-4, (-122.4, 37.8), model=2, epsg=4326)
    monkeypatch.setattr(test_readers, 'UTM', rasterio.crs.CRS.from_epsg(4326).to_wkt().replace('"', '&quot;'))
    for name, value in (('X0', -122.4), ('Y0', 37.8), ('CELL', 1e-4)):
        monkeypatch.setattr(test_readers, name, value)
    files = [tif, write_bag(tmp_path / 'a.bag', seabed())]
    for src in files:
        s = load_survey(src)
        assert s.lonlat
        try:
            ds = rasterio.open(src)
        except rasterio.errors.RasterioIOError:
            continue   # this GDAL cannot read BAG
        with ds:
            inv = ~ds.transform
            col, row = inv.a * s.x + inv.c - .5, inv.e * s.y + inv.f - .5   # 0 = first cell's centre
            i, j = np.rint(col).astype(int), np.rint(row).astype(int)
            assert np.allclose(col, i, atol=1e-3) and np.allclose(row, j, atol=1e-3)
            assert np.allclose(s.z, ds.read(1)[j, i])
