"""Units, depth direction and merging, checked against a known seafloor."""

import numpy as np
import pytest

import surveys
from bathymodel.cli import cli_main
from bathymodel.config import InputError, Settings
from bathymodel.interpret import US_SURVEY_FOOT_M, convert_unit, guess_unit, interpret
from bathymodel.merge import check_coordinate_compatibility, merge_surveys
from bathymodel.pipeline import run
from bathymodel.survey import EARTH_RADIUS_M, Survey
from test_baseline import read_stl


def quiet(_):
    pass


def depth_at(x, y):
    """True depth in metres at a position in metres."""
    return 20 + 5 * np.sin(x / 60) + 3 * np.cos(y / 45)


def patch(x0, x1, step, y1=300.):
    x, y = (g.ravel() for g in np.meshgrid(np.arange(x0, x1, step), np.arange(0, y1, step)))
    return x, y


def write(path, *columns, delimiter=' ', fmt='%.4f'):
    np.savetxt(path, np.column_stack(columns), fmt=fmt, delimiter=delimiter)
    return str(path)


def write_lonlat(path, x, y, depth):
    lat = 37.8 + np.degrees(y / EARTH_RADIUS_M)
    lon = -122.4 + np.degrees(x / (EARTH_RADIUS_M * np.cos(np.radians(37.8))))
    return write(path, lat, lon, depth, delimiter=',', fmt='%.9f')


def merge(files, log=quiet, **settings):
    return merge_surveys(files, Settings(**settings), log=log)


# ── Units ─────────────────────────────────────────────────────────────────────

# Real positions in State Plane (feet and metres) and UTM
PLACES = [
    ('San Francisco', 6_009_934, 2_123_032, 'ft'), ('San Francisco', 1_831_832, 647_101, 'm'),
    ('San Francisco UTM', 551_900, 4_184_900, 'm'),
    ('New York', 978_704, 194_306, 'ft'), ('New York', 298_310, 59_225, 'm'),
    ('Seattle', 1_266_255, 222_549, 'ft'), ('Seattle', 385_955, 67_833, 'm'),
    ('Seattle UTM', 548_900, 5_272_000, 'm'),
    ('Miami', 929_315, 522_957, 'ft'), ('Miami', 283_256, 159_398, 'm'),
    ('Miami UTM', 583_200, 2_850_500, 'm'),
    ('Boston', 783_195, 2_956_563, 'ft'), ('Boston', 238_718, 901_162, 'm'),
    ('Galveston', 3_309_848, 13_684_399, 'ft'), ('Galveston', 1_008_844, 4_171_013, 'm'),
    ('Norfolk', 12_116_968, 3_512_642, 'ft'), ('Norfolk', 3_693_259, 1_070_655, 'm'),
    ('Portland', 7_638_587, 694_288, 'ft'), ('Portland', 2_328_240, 211_620, 'm'),
]


@pytest.mark.parametrize('place,x,y,unit', PLACES)
def test_unit_guess_is_never_confidently_wrong(place, x, y, unit):
    guess, confident = guess_unit(np.array([x]), np.array([y]))
    assert guess == unit or not confident


@pytest.mark.parametrize('place', ['San Francisco UTM', 'Seattle UTM', 'Galveston'])
def test_clear_cases_do_not_warn(place):
    _, x, y, unit = next(p for p in PLACES if p[0] == place)
    assert guess_unit(np.array([x]), np.array([y])) == (unit, True)


def test_units_setting_overrides_the_guess_only_where_the_file_is_silent():
    plain = Survey(np.array([1e6]), np.array([2e5]), np.array([5.]))
    assert interpret(plain, log=quiet).coord_unit == 'ft'
    assert interpret(plain, units='m', log=quiet).coord_unit == 'm'
    stated = Survey(np.array([1e6]), np.array([2e5]), np.array([5.]), coord_unit='m')
    assert interpret(stated, units='ft', log=quiet).coord_unit == 'm'


def test_feet_and_metres_convert_back():
    s = Survey(np.array([6e6]), np.array([2.1e6]), np.array([-30.]), 'ft')
    m = convert_unit(s, 'm')
    assert m.x[0] == pytest.approx(6e6 * 1200 / 3937)
    assert convert_unit(m, 'ft').x[0] == pytest.approx(6e6, abs=1e-6)


# ── Depth direction ───────────────────────────────────────────────────────────

def elevations(z, warned=None, merging=False, **kw):
    log = []
    s = interpret(Survey(np.zeros(len(z)), np.zeros(len(z)), np.array(z, float),
                         'm', kw.pop('z_is', None)), merging=merging, log=log.append, **kw)
    if warned is not None:
        assert any('⚠' in line for line in log) == warned
    return s.z.tolist()


def test_z_direction():
    assert elevations([10, 20], warned=False) == [-10, -20]
    assert elevations([-10, -20], warned=False) == [-10, -20]
    # mostly land, but the depths are larger
    assert elevations([5] * 6 + [-20] * 4, warned=True) == [5] * 6 + [-20] * 4
    # depths with one drying height
    assert elevations([12.] * 40 + [-.5], warned=False)[-1] == .5
    assert elevations([5, 5, -4], z_values='elevation', warned=False) == [5, 5, -4]


def test_elevation_grids():
    assert elevations([30, 30, -4], z_is='elevation', warned=False) == [30, 30, -4]
    assert elevations([10, 20], z_is='elevation', warned=False) == [10, 20]
    assert elevations([10, 20], z_is='elevation', z_values='depth') == [-10, -20]
    # a merge-wide setting must not turn over a file that states its direction
    assert elevations([-10, -20], z_is='elevation', z_values='depth', merging=True) == [-10, -20]


def test_mostly_land_survey_prints_the_right_way_up(tmp_path):
    x, y = patch(0, 300, 10)
    src = write(tmp_path / 'a.xyz', x + 5.5e5, y + 4.18e6, np.where(x < 200, 5, -20))
    out = tmp_path / 'o.stl'
    run(src, '', str(out), Settings(scale_bar=False), log=quiet)
    v = read_stl(out).reshape(-1, 3)
    land, water = v[v[:, 0] < 100][:, 2].max(), v[v[:, 0] > 160][:, 2].max()
    assert land > water + 5


# ── Merging ───────────────────────────────────────────────────────────────────

def assert_matches_truth(merged, x0, y0, tol, scale=1.0):
    """Compare each merged point with the true seafloor at that position."""
    x, y = (merged.x - merged.x.min()) * scale + x0, (merged.y - merged.y.min()) * scale + y0
    assert np.abs(-merged.z * scale - depth_at(x, y)).max() < tol


def test_lonlat_files_land_side_by_side(tmp_path):
    a, b = patch(0, 300, 10), patch(300, 600, 10)
    files = [write_lonlat(tmp_path / 'a.txt', *a, depth_at(*a)),
             write_lonlat(tmp_path / 'b.txt', *b, depth_at(*b))]
    m = merge(files)
    assert np.ptp(m.x) == pytest.approx(590, abs=.5)
    assert np.ptp(m.y) == pytest.approx(290, abs=.5)
    assert len(m) == len(a[0]) + len(b[0])
    assert_matches_truth(m, 0, 0, tol=.05)


@pytest.mark.parametrize('first', ['ft', 'm'])
def test_feet_and_metre_files_line_up(tmp_path, first):
    """Two halves of one survey in the same State Plane zone, one per unit."""
    ox, oy = 3_693_000., 1_070_000.   # Virginia South, metres
    a, b = patch(0, 300, 10), patch(300, 600, 10)
    k = 1 / US_SURVEY_FOOT_M
    ft = write(tmp_path / 'ft.xyz', (a[0] + ox) * k, (a[1] + oy) * k, depth_at(*a) * k)
    metre = tmp_path / 'm.xyz'
    write(metre, b[0] + ox, b[1] + oy, depth_at(*b))
    from bathymodel import merge as module
    # The metre file is not recognisable, so state it the way a reader would
    real = module.load_survey

    def load(path, **kw):
        s = real(path, **kw)
        if path == str(metre):
            s.coord_unit = 'm'
        return s
    files = [ft, str(metre)] if first == 'ft' else [str(metre), ft]
    with pytest.MonkeyPatch.context() as mp:
        mp.setattr(module, 'load_survey', load)
        m = merge(files)
    assert m.coord_unit == first
    scale = 1.0 if first == 'm' else US_SURVEY_FOOT_M
    assert np.ptp(m.x) * scale == pytest.approx(590, abs=.01)
    assert_matches_truth(m, 0, 0, tol=.01, scale=scale)


@pytest.mark.parametrize('sign', [1, -1])
def test_merge_thinning_keeps_the_shallowest_point(tmp_path, sign):
    rng = np.random.default_rng(0)
    x, y, d = rng.random(90_000) * 200, rng.random(90_000) * 200, 10 + rng.random(90_000) * 10
    x[:2], y[:2] = [0, 200], [0, 200]
    dense = write(tmp_path / 'a.xyz', x + 6e6, y + 2e6, d * sign)
    other = patch(400, 600, 20, 200)
    far = write(tmp_path / 'b.xyz', other[0] + 6e6, other[1] + 2e6, np.full(len(other[0]), 15. * sign))
    m = merge([dense, far])
    kept = m.z[m.x < 6e6 + 300]
    assert len(kept) < 45_000
    assert -kept.mean() < 13.5   # about 2 points per cell on average; deepest would be > 16


@pytest.mark.parametrize('order', [(0, 1), (1, 0)])
def test_shallowest_survey_wins_where_they_overlap(tmp_path, order):
    a, b = patch(0, 400, 10), patch(200, 600, 7)
    files = [write(tmp_path / 'a.xyz', a[0] + 6e6, a[1] + 2e6, np.full(len(a[0]), 20.)),
             write(tmp_path / 'b.xyz', b[0] + 6e6, b[1] + 2e6, 20 + (b[0] - 300) / 50)]
    m = merge([files[i] for i in order])
    inner = m.y < 2e6 + 285   # b runs slightly past the end of a
    x, depth = m.x[inner] - 6e6, -m.z[inner]
    # b is shallower than a until x = 300, then deeper until a ends at 390
    assert depth[(x > 215) & (x < 285)].max() < 20
    assert np.allclose(depth[(x > 315) & (x < 380)], 20)
    assert (depth[x > 410] > 20).all() and len(depth[x > 410])


def test_same_file_twice_changes_nothing(tmp_path):
    src = str(tmp_path / 'a.xyz')
    surveys.feet_xyz(src)
    once, twice = merge([src]), merge([src, src])
    assert np.array_equal(once.x, twice.x) and np.array_equal(once.z, twice.z)


def test_survey_filling_a_gap_in_another_is_kept(tmp_path):
    a = patch(0, 300, 10)
    hole = (abs(a[0] - 150) < 60) & (abs(a[1] - 150) < 60)
    b = a[0][hole], a[1][hole]
    a = a[0][~hole], a[1][~hole]
    files = [write(tmp_path / 'a.xyz', a[0] + 6e6, a[1] + 2e6, np.full(len(a[0]), 10.)),
             write(tmp_path / 'b.xyz', b[0] + 6e6, b[1] + 2e6, np.full(len(b[0]), 30.))]
    m = merge(files)
    inner = (abs(m.x - 6e6 - 150) < 40) & (abs(m.y - 2e6 - 150) < 40)
    assert inner.sum() > 20 and np.allclose(m.z[inner], -30)


def test_lonlat_with_projected_is_refused(tmp_path):
    a = patch(0, 300, 10)
    files = [write_lonlat(tmp_path / 'noaa.txt', *a, depth_at(*a)),
             write(tmp_path / 'port.xyz', a[0] + 6e6, a[1] + 2e6, depth_at(*a))]
    with pytest.raises(InputError, match='noaa.txt'):
        merge(files)


def utm_and_lonlat():
    """The same four corners in UTM zone 10N and in lat/lon."""
    from rasterio.warp import transform
    x, y = np.array([550_000., 551_000, 550_000, 551_000]), np.array([4.18e6, 4.18e6, 4.181e6, 4.181e6])
    lon, lat = (np.array(v) for v in transform('EPSG:26910', 'EPSG:4326', x, y))
    z = np.array([-10., -20, -30, -40])
    return (Survey(x, y, z, 'm', crs='EPSG:26910'), Survey(lon, lat, z, 'm', lonlat=True))


@pytest.mark.parametrize('flip', [False, True])
def test_lonlat_is_moved_into_a_named_projected_system(flip):
    pytest.importorskip('rasterio')
    from bathymodel.merge import _to_common_coordinates
    pair = utm_and_lonlat()[::-1 if flip else 1]
    a, b = _to_common_coordinates(list(pair), ['a', 'b'], quiet)
    assert np.allclose(a.x, b.x, atol=.01) and np.allclose(a.y, b.y, atol=.01)
    assert np.allclose(a.z, b.z) and a.coord_unit == b.coord_unit == 'm'


def test_named_systems_and_heights_are_converted_together():
    """UTM metres into State Plane feet (California 3)."""
    warp = pytest.importorskip('rasterio.warp')
    from bathymodel.merge import _to_common_coordinates
    utm, _ = utm_and_lonlat()
    x, y = (np.array(v) for v in warp.transform('EPSG:26910', 'EPSG:2227', utm.x, utm.y))
    port = Survey(x, y, utm.z / US_SURVEY_FOOT_M, 'ft', crs='EPSG:2227')
    a, b = _to_common_coordinates([port, utm], ['port', 'utm'], quiet)
    assert np.allclose(a.x, b.x, atol=.05) and np.allclose(a.y, b.y, atol=.05)
    assert np.allclose(a.z, b.z, atol=1e-6) and b.coord_unit == 'ft'


def test_converting_systems_without_rasterio_is_explained(monkeypatch):
    from bathymodel.merge import _to_common_coordinates
    x = np.arange(4.)
    pair = [Survey(x, x, x, 'm', crs=c) for c in ('EPSG:26910', 'EPSG:26911')]
    monkeypatch.setitem(__import__('sys').modules, 'rasterio.warp', None)
    with pytest.raises(InputError, match='rasterio'):
        _to_common_coordinates(pair, ['a.tif', 'b.tif'], quiet)


def test_chain_of_neighbours_is_compatible_in_any_order():
    def box(x0):
        return Survey(np.array([x0, x0 + 1000.]), np.array([0., 1000.]), np.zeros(2), 'ft')
    a, b, c = box(0), box(6000), box(12000)
    for trio in ([a, b, c], [a, c, b], [c, a, b]):
        assert check_coordinate_compatibility(trio)[0]
    assert not check_coordinate_compatibility([a, c])[0]


def test_command_line_options(tmp_path, capsys):
    src, out = str(tmp_path / 'a.xyz'), str(tmp_path / 'o.stl')
    surveys.feet_xyz(src)
    cli_main([src, '', out, '15', '--units', 'm', '--z-values', 'elevation'])
    text = capsys.readouterr().out
    assert 'metres (as set)' in text and 'Elevation -' not in text


def test_merging_fine_and_coarse_grids_keeps_the_gaps_open(tmp_path, monkeypatch):
    """
    A 3 ft harbour survey with ten slips in it, beside a 15 ft pier survey. As
    with the real Pier 45 and harbour, the slips must not be filled with seabed.
    """
    from bathymodel import pipeline

    def survey(name, step, x0, x1, slips=()):
        x, y = (v.ravel() for v in np.meshgrid(np.arange(x0, x1 + 1, step), np.arange(0, 601, step)))
        keep = np.ones(len(x), bool)
        for left in slips:
            keep &= ~((x > left) & (x < left + 80) & (y > 100))
        z = 20 + 5 * np.sin(x / 90) + y / 100
        path = str(tmp_path / name)
        np.savetxt(path, np.column_stack([x + 6e6, y + 2.12e6, z])[keep], fmt='%.3f')
        return path
    files = [survey('pier.xyz', 15., 1815, 2115), survey('harbour.xyz', 3., 0, 1800, range(60, 1700, 170))]
    seen, original = {}, pipeline.triangulate

    def spy(pts, *args, **kwargs):
        seen['pts'], seen['good'] = pts, original(pts, *args, **kwargs)
        return seen['good']
    monkeypatch.setattr(pipeline, 'triangulate', spy)
    pipeline.run_merged(files, '', str(tmp_path / 'o.stl'), Settings(), log=quiet)

    p, g = seen['pts'], seen['good']
    x, y = p.xn[g] / p.scale, p.yn[g] / p.scale
    area = np.abs((x[:, 1] - x[:, 0]) * (y[:, 2] - y[:, 0])
                  - (x[:, 2] - x[:, 0]) * (y[:, 1] - y[:, 0])).sum() / 2
    assert area == pytest.approx(2115 * 600 - 10 * 80 * 500, rel=.05)


@pytest.mark.parametrize('crs, asked', [('EPSG:26910', False), (None, True)])
def test_distance_is_only_questioned_when_the_system_is_unknown(monkeypatch, crs, asked):
    """Surveys of one bay can be several km apart, as the real 2016 BAG files are."""
    from bathymodel import merge
    x, y = (v.ravel() * 5. for v in np.meshgrid(np.arange(20), np.arange(20)))
    pair = {'a': Survey(x, y, -x, 'm', 'elevation', crs=crs),
            'b': Survey(x + 8000, y, -x, 'm', 'elevation', crs=crs)}
    monkeypatch.setattr(merge, 'load_survey', lambda path, **kwargs: pair[path])
    questions = []
    merge.merge_surveys(['a', 'b'], Settings(), log=quiet, confirm=lambda m: questions.append(m) or True)
    assert bool(questions) is asked


@pytest.mark.parametrize('order', [(0, 1), (1, 0)])
def test_sparse_soundings_do_not_hide_a_detailed_survey(order):
    """
    As with the real CA1B22 BAG and H13541 chart soundings. The sparse survey is
    shallower everywhere except at one sounding; its own points count, the
    straight lines between them do not.
    """
    from bathymodel.merge import _shoalest_where_overlapping
    fx, fy = (v.ravel() * 10. for v in np.meshgrid(np.arange(41), np.arange(41)))
    cx, cy = (v.ravel() * 200. for v in np.meshgrid(np.arange(3), np.arange(3)))
    cz = np.full(9, -19.)
    cz[4] = -25.
    pair = [Survey(fx, fy, np.full(len(fx), -20.), 'm'), Survey(cx, cy, cz, 'm')]
    kept = _shoalest_where_overlapping([pair[k] for k in order])
    fine, coarse = (kept[order.index(k)] for k in (0, 1))
    assert len(fine) == len(fx)
    assert len(coarse) == 8 and coarse.z.max() == -19


# ── Gaps in merges of detailed and coarse surveys ─────────────────────────────

def merged_surface(tmp_path, monkeypatch, files, **settings):
    """Seabed centres (x, y) and their areas in metres, from the corner of the merge, and the log."""
    from bathymodel import pipeline
    seen, log, original = {}, [], pipeline.triangulate

    def spy(pts, *args, **kwargs):
        seen['pts'], seen['good'] = pts, original(pts, *args, **kwargs)
        return seen['good']
    monkeypatch.setattr(pipeline, 'triangulate', spy)
    pipeline.run_merged(files, '', str(tmp_path / 'o.stl'), Settings(**settings), log=log.append)
    assert any('watertight' in line for line in log) and not any('open edges' in line for line in log)
    p, g = seen['pts'], seen['good']
    x, y = p.xn[g] / p.scale, p.yn[g] / p.scale
    area = np.abs((x[:, 1] - x[:, 0]) * (y[:, 2] - y[:, 0]) - (x[:, 2] - x[:, 0]) * (y[:, 1] - y[:, 0])) / 2
    return x.mean(1), y.mean(1), area, log


def utm(path, x, y):
    return write(path, x + 5.5e5, y + 4.18e6, depth_at(x, y))


@pytest.mark.parametrize('order', [(0, 1), (1, 0)])
def test_coarse_survey_does_not_fill_a_gap_in_a_detailed_one(tmp_path, monkeypatch, order):
    """A 300 m gap in a 20 m survey, with a 230 m survey alongside that joins on."""
    x, y = patch(0, 1801, 20, y1=1201)
    gap  = (x > 700) & (x < 1000) & (y > 300)
    cx, cy = patch(1900, 3800, 230, y1=1201)
    files = [utm(tmp_path / 'fine.xyz', x[~gap], y[~gap]), utm(tmp_path / 'coarse.xyz', cx, cy)]
    px, py, area, log = merged_surface(tmp_path, monkeypatch, [files[k] for k in order])
    assert area[(px > 710) & (px < 990) & (py > 320)].sum() == 0
    assert area[(px > 1805) & (px < 1895)].sum() > 50_000       # the two still join
    assert not any('separate pieces' in line for line in log)


def test_ragged_edge_of_a_detailed_survey_leaves_no_holes_in_a_coarse_one(tmp_path, monkeypatch):
    """As CA1B22 does over H13541: the coarse survey covers the notches in the detailed one."""
    cx, cy = patch(0, 2301, 230, y1=2301)
    x, y   = patch(600, 1701, 20, y1=1701)
    notch  = (y < 600) | ((x % 220 < 130) & (y > 1300))
    files  = [utm(tmp_path / 'fine.xyz', x[~notch], y[~notch]), utm(tmp_path / 'coarse.xyz', cx, cy)]
    _, _, area, _ = merged_surface(tmp_path, monkeypatch, files)
    assert area.sum() == pytest.approx(2300 ** 2, rel=1e-6)


def test_nominal_spacing_still_widens_the_gaps_that_are_bridged(tmp_path, monkeypatch):
    x, y   = patch(0, 1001, 20, y1=601)
    gap    = (x > 400) & (x < 520)
    cx, cy = patch(1050, 2000, 50, y1=601)
    files  = [utm(tmp_path / 'fine.xyz', x[~gap], y[~gap]), utm(tmp_path / 'coarse.xyz', cx, cy)]
    for nominal, filled in ((None, False), (60., True)):
        px, _, area, _ = merged_surface(tmp_path, monkeypatch, files, nom_ft=nominal)
        assert bool(area[(px > 420) & (px < 500)].sum() > 0) is filled


def test_coverage_ignores_surveys_with_no_area():
    from bathymodel.surface import coverage
    line = Survey(np.arange(5.), np.zeros(5), np.zeros(5), 'm')
    pair = Survey(np.arange(2.), np.zeros(2), np.zeros(2), 'm')
    assert not coverage([line, pair], [1., 0.])(np.array([1.]), np.array([0.])).any()


# ── Model size ───────────────────────────────────────────────────────────────

@pytest.mark.parametrize('size', [50., 200., 1000.])
def test_model_is_as_long_as_asked(tmp_path, size):
    x, y = patch(0, 401, 10, y1=301)
    log, out = [], tmp_path / 'o.stl'
    result = run(utm(tmp_path / 'a.xyz', x, y), '', str(out), Settings(model_mm=size), log=log.append)
    v = read_stl(out).reshape(-1, 3)
    assert np.ptp(v, axis=0)[:2] == pytest.approx([size, size * 0.75], abs=1e-3)
    assert any(f'Size      : {size:.1f} × {size * 0.75:.1f} × {np.ptp(v[:, 2]):.1f} mm' in line for line in log)
    assert any('tiling is off' in line for line in log) is (size > 200)
    assert len(result.paths) == 1


def test_tiling_silences_the_size_warning(tmp_path):
    x, y = patch(0, 401, 10)
    log = []
    result = run(utm(tmp_path / 'a.xyz', x, y), '', str(tmp_path / 'o.stl'),
                 Settings(model_mm=400., tile_mm=210.), log=log.append)
    assert len(result.paths) == 4 and not any('tiling is off' in line for line in log)


@pytest.mark.parametrize('wrong, message', [
    ({'model_mm': 49.}, 'between 50 and 1,000'), ({'model_mm': 1001.}, 'between 50 and 1,000'),
    ({'model_mm': float('nan')}, 'between 50 and 1,000'),
    ({'z_exag': 0.}, 'greater than 0'), ({'z_exag': -3.}, 'greater than 0')])
def test_impossible_size_or_exaggeration_is_refused(tmp_path, wrong, message):
    x, y = patch(0, 101, 10)
    with pytest.raises(InputError, match=message):
        run(utm(tmp_path / 'a.xyz', x, y), '', str(tmp_path / 'o.stl'), Settings(**wrong), log=quiet)


@pytest.mark.parametrize('size', [50., 200., 1000.])
def test_model_size_does_not_change_which_survey_wins(tmp_path, size):
    """At 200 mm these two are alike. At 1,000 mm the second would look four times coarser."""
    x, y   = patch(0, 2001, 5, y1=1001)
    cx, cy = patch(1000, 3001, 20, y1=1001)
    files  = [utm(tmp_path / 'deep.xyz', x, y),
              write(tmp_path / 'shoal.xyz', cx + 5.5e5, cy + 4.18e6, depth_at(cx, cy) - 9)]
    log = []
    both = merge(files, model_mm=size, log=log.append)
    assert any('deeper points dropped' in line for line in log)
    inside = (both.x > 5.511e5) & (both.x < 5.519e5)
    true   = -depth_at(both.x - 5.5e5, both.y - 4.18e6)
    assert np.median((both.z - true)[inside]) == pytest.approx(9, abs=1.5)


# ── Relief ───────────────────────────────────────────────────────────────────

def heights(path):
    """Height of the base under the deepest point, and of the surface above it."""
    z = read_stl(path)[:, :, 2]
    top = z[z > 1e-6]
    return top.min(), top.max() - top.min()


@pytest.mark.parametrize('step', [10, 0.5])       # 0.5 m is thinned, which drops deep points
@pytest.mark.parametrize('relief', [3., 12.])
def test_finished_relief_is_what_was_asked_for(tmp_path, step, relief):
    x, y = patch(0, 301, step)
    log, out = [], str(tmp_path / 'o.stl')
    run(utm(tmp_path / 'a.xyz', x, y), '', out, Settings(relief_mm=relief, scale_bar=False), log=log.append)
    assert heights(out) == pytest.approx((5., relief), abs=0.01)
    assert any(f'5.0 – {5 + relief:.1f} mm' in line for line in log)
    assert any('after thinning' in line for line in log) is (step == 0.5)


def test_exaggeration_in_the_log_gives_the_same_relief(tmp_path):
    x, y = patch(0, 301, 10)
    src, out, log = utm(tmp_path / 'a.xyz', x, y), str(tmp_path / 'o.stl'), []
    run(src, '', out, Settings(relief_mm=12., scale_bar=False), log=log.append)
    used = float(next(line for line in log if 'Z range' in line).split('×')[1].split()[0])
    run(src, '', out, Settings(z_exag=used, scale_bar=False), log=quiet)
    assert heights(out)[1] == pytest.approx(12., rel=0.01)


def test_relief_applies_to_a_merge(tmp_path):
    from bathymodel.pipeline import run_merged
    files = [utm(tmp_path / f'{i}.xyz', *patch(x0, x0 + 301, 10)) for i, x0 in enumerate((0, 200))]
    out = str(tmp_path / 'o.stl')
    run_merged(files, '', out, Settings(relief_mm=8., scale_bar=False), log=quiet)
    assert heights(out) == pytest.approx((5., 8.), abs=0.01)


def test_flat_survey_builds_with_a_relief_set(tmp_path):
    x, y = patch(0, 301, 10)
    log, out = [], str(tmp_path / 'o.stl')
    run(write(tmp_path / 'a.xyz', x + 5.5e5, y + 4.18e6, np.full(len(x), 12.)), '', out,
        Settings(relief_mm=8.), log=log.append)
    assert read_stl(out)[:, :, 2].max() == pytest.approx(5.)
    assert any('completely flat' in line for line in log) and any('watertight' in line for line in log)


@pytest.mark.parametrize('depth, relief, warned', [(0.3, None, True), (0.3, 8., False), (8., None, False)])
def test_low_relief_suggests_setting_it(tmp_path, depth, relief, warned):
    x, y = patch(0, 301, 10)
    log = []
    run(write(tmp_path / 'a.xyz', x + 5.5e5, y + 4.18e6, 20 + depth * np.sin(x / 60)), '',
        str(tmp_path / 'o.stl'), Settings(relief_mm=relief), log=log.append)
    assert any('set Relief' in line for line in log) is warned


@pytest.mark.parametrize('relief', [0., -2., float('nan')])
def test_impossible_relief_is_refused(relief):
    with pytest.raises(InputError, match='Relief must be greater than 0'):
        Settings(relief_mm=relief).validate()


def test_relief_on_the_command_line(tmp_path):
    x, y = patch(0, 301, 10)
    out = str(tmp_path / 'o.stl')
    cli_main([utm(tmp_path / 'a.xyz', x, y), '', out, '--relief', '7'])
    assert read_stl(out)[:, :, 2].max() == pytest.approx(12., abs=0.01)
