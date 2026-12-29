"""Thinning, the edge filter and the watertight solid."""

import numpy as np
import pytest

from bathymodel.config import Settings
from bathymodel.export import open_edge_count
from bathymodel.markings import interior_cells
from bathymodel.solid import build_solid, recess_cells, solid_triangles, surface_outline
from bathymodel.surface import (ModelPoints, estimate_spacing, highest_per_cell, line_spacing,
                                thin_points, triangulate)


def quiet(_):
    pass


def surface(kind, seed=0):
    """Model-space points covering the outlines that used to break the walls."""
    rng = np.random.default_rng(seed)
    x, y = (g.ravel().astype(float) for g in np.meshgrid(np.arange(0, 100, 2.5),
                                                         np.arange(0, 100, 2.5)))
    keep = np.ones(len(x), dtype=bool)
    if kind == 'concave':
        keep = ~((x > 35) & (x < 65) & (y > 30))
    elif kind == 'hole':
        keep = ~((abs(x - 50) < 15) & (abs(y - 50) < 15))
    elif kind == 'islands':
        keep = ~((x > 40) & (x < 60))
    elif kind == 'sparse':
        keep = rng.random(len(x)) > 0.5
    x, y = x[keep], y[keep]
    return ModelPoints(x, y, 8 + np.sin(x / 9) + rng.random(len(x)), 1.0)


KINDS = ['grid', 'concave', 'hole', 'islands', 'sparse']


def footprint_and_volume(pts, good):
    a, b, c = (np.column_stack([pts.xn, pts.yn])[good[:, k]] for k in range(3))
    area = abs((b[:, 0] - a[:, 0]) * (c[:, 1] - a[:, 1])
               - (b[:, 1] - a[:, 1]) * (c[:, 0] - a[:, 0])) / 2
    return area.sum(), (area * pts.zn[good].mean(axis=1)).sum()


@pytest.mark.parametrize('edge_factor', [1.5, 2.0, 3.0])
@pytest.mark.parametrize('kind', KINDS)
def test_solid_is_watertight_and_exact(kind, edge_factor):
    pts = surface(kind)
    good = triangulate(pts, edge_factor=edge_factor, log=quiet)
    solid = build_solid(pts, good)
    assert open_edge_count(solid_triangles(solid)) == 0
    _, volume = footprint_and_volume(pts, good)
    assert solid.volume() == pytest.approx(volume, rel=1e-6)   # positive = faces outward


def test_surfaces_touching_at_one_point():
    pts = ModelPoints(np.array([0., 10, 10, 20, 20]), np.array([0., 0, 10, 10, 20]),
                      np.full(5, 7.), 1.0)
    solid = build_solid(pts, np.array([[0, 1, 2], [2, 3, 4]]))
    assert len(solid.decompose()) == 2
    assert solid.volume() == pytest.approx(2 * 50 * 7)
    assert open_edge_count(solid_triangles(solid)) == 0


def test_recess_removes_exactly_the_marked_cells():
    pts = surface('grid')
    solid = build_solid(pts, triangulate(pts, log=quiet))
    cells = {(c, r) for c in range(20, 40) for r in range(20, 24)} | {(40, 24)}   # diagonal touch
    cut = recess_cells(solid, cells, 1.0, 1.5)
    assert solid.volume() - cut.volume() == pytest.approx(len(cells) * 1.5, rel=0.01)
    assert open_edge_count(solid_triangles(cut)) == 0


def test_recess_never_breaks_through_a_wall():
    pts = surface('concave')
    good = triangulate(pts, log=quiet)
    solid = build_solid(pts, good)
    cols_by_row, _ = interior_cells(pts, surface_outline(good), 1.0)
    everything = {(c, r) for r, cols in cols_by_row.items() for c in cols}
    cut = recess_cells(solid, everything, 1.0, 1.5)
    assert cut.slice(0.75).area() == pytest.approx(
        solid.slice(0.0).area() - solid.slice(0.0).offset(-1.0).area(), rel=0.1)
    assert open_edge_count(solid_triangles(cut)) == 0


def test_open_edge_count_sees_holes_and_flipped_faces():
    pts = surface('grid')
    tris = solid_triangles(build_solid(pts, triangulate(pts, log=quiet)))
    assert open_edge_count(tris[1:]) == 3
    flipped = tris.copy()
    flipped[0] = flipped[0][::-1]
    assert open_edge_count(flipped) == 3


@pytest.mark.parametrize('cell', [1.0, 0.25, 0.1])
def test_thinning_keeps_the_true_highest_point(cell):
    rng = np.random.default_rng(0)
    x, y, h = rng.random(50_000) * 200, rng.random(50_000) * 200, rng.random(50_000) * 10
    keep = highest_per_cell(x, y, h, cell)
    best = {}
    for key, v in zip(zip((x // cell).astype(int), (y // cell).astype(int)), h):
        best[key] = max(v, best.get(key, -1))
    got = dict(zip(zip((x[keep] // cell).astype(int), (y[keep] // cell).astype(int)), h[keep]))
    assert len(got) == len(keep)
    assert got == best


def test_spacing_does_not_depend_on_file_order():
    rng = np.random.default_rng(0)
    patch = rng.random((5000, 2)) * 5
    grid = np.column_stack([g.ravel() for g in np.meshgrid(np.arange(200.), np.arange(200.))]) + 10
    a = estimate_spacing(np.vstack([patch, grid]))
    b = estimate_spacing(np.vstack([grid, patch]))
    assert a == pytest.approx(b) == pytest.approx(1.0)


def test_thinning_leaves_coarse_surveys_alone():
    pts = surface('grid')
    assert len(thin_points(pts, 1.0, log=quiet).xn) == len(pts.xn)


def test_lower_edge_factor_tightens_the_outline():
    pts = surface('sparse')
    loose, tight = (len(triangulate(pts, edge_factor=f, log=quiet)) for f in (3.0, 1.5))
    assert 0 < tight < loose


def test_edge_filter_that_removes_everything_is_explained():
    with pytest.raises(ValueError, match='Edge Filter'):
        triangulate(surface('grid'), edge_factor=0.1, log=quiet)


@pytest.mark.parametrize('bad', [dict(base_mm=0), dict(recess_mm=5.0), dict(recess_mm=-1),
                                 dict(edge_factor=0)])
def test_unprintable_settings_are_rejected(bad):
    with pytest.raises(ValueError):
        Settings(**bad).validate()


def test_sliver_with_unreliable_direction_does_not_break_the_surface():
    """
    Coordinates from the real Pier 45 and harbour merge. Three points lie on one
    line, so rounding gives the first triangle a negative area.
    """
    x = np.array([197.69008662175168, 195.38017324350335, 196.5351299326275, 198.])
    y = np.array([48.469682386910485, 50.7795957651588, 49.62463907603465, 52.])
    solid = build_solid(ModelPoints(x, y, np.full(4, 5.), 1.), np.array([[0, 1, 2], [1, 0, 3]]))
    assert solid.status().name == 'NoError'
    assert open_edge_count(solid_triangles(solid)) == 0


# ── Track lines and narrow channels ───────────────────────────────────────────

def surveyed_area(x, y, edge_factor=3.0):
    """Area the pipeline covers for these points, in survey units."""
    import bathymodel.pipeline as pipeline
    from bathymodel.survey import Survey
    seen, original = {}, pipeline.triangulate

    def spy(pts, *args, **kwargs):
        seen['pts'], seen['good'] = pts, original(pts, *args, **kwargs)
        raise StopIteration
    pipeline.triangulate = spy
    try:
        pipeline._convert(Survey(x, y, -5 - np.sin(x / 50), 'm'), '', 'unused.stl',
                          Settings(edge_factor=edge_factor), quiet)
    except StopIteration:
        pass
    finally:
        pipeline.triangulate = original
    p, g = seen['pts'], seen['good']
    a, b, c = (np.column_stack([p.xn, p.yn])[g[:, k]] / p.scale for k in range(3))
    return np.abs((b - a)[:, 0] * (c - a)[:, 1] - (b - a)[:, 1] * (c - a)[:, 0]).sum() / 2


def test_land_between_narrow_winding_channels_stays_open():
    """
    Like the real slough survey: a 2 m grid along two winding channels 60 m wide.
    Most triangles span the land, which must not pass for track-line spacing.
    """
    gx, gy = (v.ravel().astype(float) for v in np.meshgrid(np.arange(0, 6000, 2), np.arange(-600, 1900, 2)))
    bend = 400 * np.sin(gx / 500)
    wet  = (abs(gy - bend) < 30) | (abs(gy - bend - 1200) < 30)
    x, y = gx[wet], gy[wet]
    assert surveyed_area(x, y) < 1.5 * len(x) * 2 * 2


def test_track_lines_are_joined_into_a_surface():
    x, y = (v.ravel().astype(float) for v in np.meshgrid(np.arange(20) * 180, np.arange(60) * 15))
    turn = np.radians(25)
    x, y = x * np.cos(turn) - y * np.sin(turn), x * np.sin(turn) + y * np.cos(turn)
    assert line_spacing(x, y) == pytest.approx(180, rel=.05)
    assert surveyed_area(x, y) == pytest.approx(19 * 180 * 59 * 15, rel=.02)


@pytest.mark.parametrize('kind', ['grid', 'random', 'narrow'])
def test_grids_and_scatter_are_not_taken_for_track_lines(kind):
    rng = np.random.default_rng(0)
    x, y = {'grid':   lambda: [v.ravel() * 1. for v in np.meshgrid(np.arange(60), np.arange(60))],
            'random': lambda: rng.random((2, 3000)) * 100,
            'narrow': lambda: [v.ravel() * 1. for v in np.meshgrid(np.arange(900), np.arange(5))]}[kind]()
    assert line_spacing(x, y) is None
