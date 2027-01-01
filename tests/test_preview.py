"""The preview must show the model that will be built, and never an out-of-date one."""

import dataclasses
import os

import numpy as np
import pytest

import surveys
from bathymodel.config import Settings
from bathymodel.pipeline import build_model, make_surface, run, surface_key
from bathymodel.preview import draw, facts, height_map, tiles_needed
from test_baseline import read_stl

# A different value for every setting
CHANGED = dict(nom_ft=40., base_mm=6., z_exag=4., relief_mm=9., recess_mm=1., font_pt=10, scale_bar=False,
               min_resolution_m=30., tile_mm=90., tile_depth_mm=80., max_height_mm=50., tile_pins=True,
               tile_pin_diameter_mm=2., edge_factor=2., units='m', z_values='elevation', cell_mm=2.,
               model_mm=150.)


def quiet(_):
    pass


@pytest.fixture
def source(tmp_path):
    path = str(tmp_path / 'a.xyz')
    surveys.feet_xyz(path)
    return path


def stl_height(tris, x, y):
    """Top of the finished STL straight above a point, or NaN beside the model."""
    a, b, c = (tris[:, k] for k in range(3))
    area = (b[:, 0] - a[:, 0]) * (c[:, 1] - a[:, 1]) - (b[:, 1] - a[:, 1]) * (c[:, 0] - a[:, 0])
    flat = np.abs(area) < 1e-9     # the side walls
    a, b, c, area = (k[~flat] for k in (a, b, c, area))
    u = ((b[:, 0] - x) * (c[:, 1] - y) - (b[:, 1] - y) * (c[:, 0] - x)) / area
    v = ((c[:, 0] - x) * (a[:, 1] - y) - (c[:, 1] - y) * (a[:, 0] - x)) / area
    hit = (u >= 0) & (v >= 0) & (u + v <= 1)
    return (u * a[:, 2] + v * b[:, 2] + (1 - u - v) * c[:, 2])[hit].max() if hit.any() else np.nan


@pytest.mark.parametrize('make, name', [(surveys.feet_xyz, 'a.xyz'), (surveys.dense_xyz, 'a.xyz'), (surveys.bag, 'a.bag')])
@pytest.mark.parametrize('settings', [Settings(), Settings(relief_mm=12., model_mm=120.)])
def test_outline_and_heights_match_the_stl(tmp_path, make, name, settings):
    src, out = str(tmp_path / name), str(tmp_path / 'o.stl')
    make(src)
    surface = make_surface([src], settings, quiet)
    heights, _, scale = height_map(surface, 300)
    build_model(surface, 'A', out, settings, quiet)
    tris, rng = read_stl(out), np.random.default_rng(1)
    picked = [(rng.integers(heights.shape[0]), rng.integers(heights.shape[1])) for _ in range(300)]
    real   = np.array([stl_height(tris, (c + .5) / scale, (heights.shape[0] - r - .5) / scale)
                       for r, c in picked])
    shown  = np.array([heights[r, c] for r, c in picked])
    # A pixel exactly on the edge may fall either way
    assert (np.isnan(real) != np.isnan(shown)).sum() <= 2
    both = ~np.isnan(real) & ~np.isnan(shown)
    assert both.sum() > 100
    assert shown[both] == pytest.approx(real[both], abs=1e-3)


@pytest.mark.parametrize('settings', [
    Settings(tile_mm=90.), Settings(tile_mm=60., tile_depth_mm=45.), Settings(tile_mm=70., tile_pins=True),
    Settings(tile_mm=400.), Settings()])
def test_number_of_tiles_matches_the_files(tmp_path, source, settings):
    surface = make_surface([source], settings, quiet)
    result  = build_model(surface, '', str(tmp_path / 'o.stl'), settings, quiet)
    tiles   = tiles_needed(surface, settings)[2]
    assert len(tiles) == len(result.paths)
    if len(tiles) > 1:
        assert {f'o_tile_{r}_{c}.stl' for r, c in tiles} == {os.path.basename(p) for p in result.paths}


def test_empty_corners_are_not_counted_as_tiles(tmp_path):
    """A diagonal strip misses two corners of the grid."""
    along, across = (g.ravel() for g in np.meshgrid(np.arange(0, 900, 10.), np.arange(-40, 41, 10.)))
    src = str(tmp_path / 'a.xyz')
    np.savetxt(src, np.column_stack([6e6 + along - across, 2.1e6 + along + across, -20 - along / 50]), fmt='%.3f')
    settings = Settings(tile_mm=70.)
    surface  = make_surface([src], settings, quiet)
    result   = build_model(surface, '', str(tmp_path / 'o.stl'), settings, quiet)
    assert len(tiles_needed(surface, settings)[2]) == len(result.paths) == 7


def test_figures_match_the_log(source):
    log = []
    settings = Settings(relief_mm=12., tile_mm=90.)
    shown = dict(facts(make_surface([source], settings, log.append), settings))
    size  = next(line for line in log if 'Size  ' in line)
    assert shown['Model size'][:-3] in size and shown['Total height'].split()[0] in size
    assert shown['Relief'].startswith('12.0 mm')
    assert f"({shown['Exaggeration']} exaggeration)" in next(line for line in log if 'Z range' in line)


def test_deep_is_blue_and_shallow_is_yellow(source):
    surface = make_surface([source], Settings(), quiet)
    heights, _, _ = height_map(surface, 320)
    image = np.asarray(draw(surface, Settings(), 320)).astype(int)
    left  = (image.shape[1] - heights.shape[1]) // 2
    for find, blue in ((np.nanargmin, True), (np.nanargmax, False)):
        r, c = np.unravel_index(find(heights), heights.shape)
        red_, _, blue_ = image[12 + r, left + c]
        assert bool(blue_ > red_) is blue


def test_flat_survey_can_be_drawn(tmp_path):
    x, y = (g.ravel() for g in np.meshgrid(np.arange(0, 200, 10.), np.arange(0, 100, 10.)))
    src = str(tmp_path / 'a.xyz')
    np.savetxt(src, np.column_stack([6e6 + x, 2.1e6 + y, np.full(len(x), -12.)]), fmt='%.2f')
    assert draw(make_surface([src], Settings(), quiet), Settings(), 300).size[0] >= 300


# ── Reusing a surface ─────────────────────────────────────────────────────────

def same(a, b):
    return (len(a.pts.xn) == len(b.pts.xn) and np.array_equal(a.good, b.good)
            and np.array_equal(a.pts.zn, b.pts.zn) and np.array_equal(a.pts.xn, b.pts.xn))


def test_every_setting_is_covered_here():
    assert set(CHANGED) == {f.name for f in dataclasses.fields(Settings)}


@pytest.mark.parametrize('name', CHANGED)
def test_surface_is_reused_only_when_it_would_be_the_same(source, name):
    before, after = Settings(), dataclasses.replace(Settings(), **{name: CHANGED[name]})
    if surface_key([source], before) == surface_key([source], after):
        assert same(*(make_surface([source], s, quiet) for s in (before, after)))
    else:
        assert name not in ('font_pt', 'recess_mm', 'scale_bar', 'tile_mm')   # worth reusing for


def test_changed_files_are_loaded_again(tmp_path, source):
    first = surface_key([source], Settings())
    assert surface_key([source], Settings()) == first
    os.utime(source, ns=(1, 1))
    second = surface_key([source], Settings())
    assert second != first
    (tmp_path / 'a.tfw').write_text('1')     # a position file that goes with it
    assert surface_key([source], Settings()) != second
    (tmp_path / 'another.xyz').write_text('1')
    assert surface_key([source], Settings()) == surface_key([source], Settings())
    assert surface_key([source, source], Settings()) != surface_key([source], Settings())


def test_building_from_a_kept_surface_gives_the_same_file(tmp_path, source):
    settings = Settings(font_pt=12)
    surface  = make_surface([source], Settings(), quiet)
    draw(surface, settings, 300)
    build_model(surface, 'A', str(tmp_path / 'kept.stl'), settings, quiet)
    run(source, 'A', str(tmp_path / 'fresh.stl'), settings, quiet)
    assert (tmp_path / 'kept.stl').read_bytes() == (tmp_path / 'fresh.stl').read_bytes()
