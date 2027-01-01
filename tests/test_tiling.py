"""Tiles must be watertight, fit the bed, and go back together."""

import pytest

import surveys
from bathymodel.config import PRINTERS, InputError, Settings
from bathymodel.export import open_edge_count
from bathymodel.solid import manifold3d, solid_triangles
from bathymodel.tiling import PIN_CLEARANCE_MM, split_into_tiles, tile_counts


def quiet(_):
    pass


def block(x=200., y=150., z=8.):
    return manifold3d().Manifold.cube((x, y, z))


def size(solid):
    b = solid.bounding_box()
    return b[3] - b[0], b[4] - b[1]


@pytest.mark.parametrize('width, depth, tile, pin, want', [
    (200, 200, 200, 3, (1, 1)), (200, 100, 190, 3, (2, 1)), (200, 200, 100, 0, (2, 2)),
    (200, 200, 100, 3, (3, 3)), (200, 200, 50, 0, (4, 4))])
def test_tile_counts(width, depth, tile, pin, want):
    assert tile_counts(width, depth, tile, tile, pin) == want


def test_plain_tiles_add_up_to_the_model():
    tiles = split_into_tiles(block(), 60, log=quiet)
    assert len(tiles) == 12
    assert sum(t.volume() for t in tiles.values()) == pytest.approx(block().volume())


@pytest.mark.parametrize('pin', [2., 3., 4.])
def test_every_joint_has_pins_that_fit_their_sockets(pin):
    tiles = split_into_tiles(block(), 60, pin_mm=pin, log=quiet)
    r = pin / 2
    ball, hole = (manifold3d().Manifold.sphere(k, 32).volume() / 2
                  for k in (r, r + PIN_CLEARANCE_MM))
    cell = 200 / 4 * 150 / 3 * 8
    for (row, col), t in tiles.items():
        pins    = 2 * ((col < 4) + (row < 3))
        sockets = 2 * ((col > 1) + (row > 1))
        assert t.volume() == pytest.approx(cell + pins * ball - sockets * hole, abs=.01)
        assert max(size(t)) <= 60
        assert open_edge_count(solid_triangles(t)) == 0
    # Assembled, no two tiles occupy the same space
    done = list(tiles.values())
    for i, a in enumerate(done):
        for b in done[i + 1:]:
            assert (a ^ b).volume() < 1e-3


def test_thin_model_gets_plain_joints_and_a_warning():
    log = []
    tiles = split_into_tiles(block(z=2.5), 110, pin_mm=3., log=log.append)
    assert sum(t.volume() for t in tiles.values()) == pytest.approx(200 * 150 * 2.5)
    assert any('without alignment pins' in line for line in log)


def test_no_tile_file_for_empty_corners():
    m3 = manifold3d()
    bar = m3.Manifold.cube((200., 40., 8.)) + m3.Manifold.cube((40., 200., 8.))
    tiles = split_into_tiles(bar, 70, pin_mm=3., log=quiet)
    assert (3, 3) not in tiles and len(tiles) == 5


@pytest.mark.parametrize('settings', [dict(tile_mm=5.), dict(tile_mm=float('nan')),
                                      dict(tile_mm=100., tile_depth_mm=5.),
                                      dict(tile_mm=100., tile_pins=True, tile_pin_diameter_mm=0.),
                                      dict(tile_mm=100., tile_pins=True, tile_pin_diameter_mm=50.), dict(font_pt=0)])
def test_unusable_tile_settings_are_refused(settings):
    with pytest.raises(InputError):
        Settings(**settings).validate()


def test_tiled_survey_end_to_end(tmp_path):
    from bathymodel.pipeline import run
    src, log = str(tmp_path / 'a.xyz'), []
    surveys.feet_xyz(src)
    result = run(src, 'PIER 35', str(tmp_path / 'o.stl'), Settings(nom_ft=15, tile_mm=90.),
                 log=log.append)
    assert len(result.paths) > 1
    assert sum('watertight' in line for line in log) == len(result.paths)


def test_default_pin_fits_the_default_base():
    log = []
    split_into_tiles(block(z=Settings().base_mm), 110,
                     pin_mm=Settings().tile_pin_diameter_mm, log=log.append)
    assert not any('without' in line for line in log)


def test_tiles_that_do_not_touch_are_not_reported():
    """Two bars 40 mm apart: the gap between them is not a joint."""
    log = []
    bar = block(200., 40., 8.)
    split_into_tiles(bar + bar.translate((0, 80, 0)), 60, pin_mm=3., log=log.append)
    assert not any('without' in line for line in log)


# ── Printers and tile shape ───────────────────────────────────────────────────

@pytest.mark.parametrize('printer', PRINTERS)
@pytest.mark.parametrize('model', [(1000., 660.), (660., 1000.), (480., 210.), (400., 400.)])
@pytest.mark.parametrize('pin', [0., 3.])
def test_every_tile_fits_the_bed(printer, model, pin):
    across, deep, _ = PRINTERS[printer]
    tiles = split_into_tiles(block(*model), across, deep, pin_mm=pin, log=quiet)
    fits = [all(x <= w + 1e-6 and y <= d + 1e-6 for x, y in map(size, tiles.values()))
            for w, d in ((across, deep), (deep, across))]
    assert any(fits)


@pytest.mark.parametrize('model, count, turned', [
    ((480., 210.), 2, False), ((210., 480.), 2, True), ((210., 240.), 1, True), ((240., 210.), 1, False),
    ((400., 400.), 4, False)])
def test_tiles_are_turned_only_when_that_takes_fewer(model, count, turned):
    log = []
    tiles = split_into_tiles(block(*model), 240, 210, log=log.append)
    assert len(tiles) == count
    assert any('quarter turn' in line for line in log) is turned


def test_sliver_of_a_tile_is_reported():
    """A corner that just crosses a cut leaves a 4 mm tile."""
    log = []
    split_into_tiles(block(100., 50.) + block(54., 100.), 60, log=log.append)
    assert [line for line in log if 'is only' in line][0].startswith('  ⚠  Tile 2_2 is only 4.0 × 50.0 mm')
    assert sum('is only' in line for line in log) == 1


def test_plain_joints_by_default(tmp_path):
    """Flat edges: every tile stays inside its own cell of the grid."""
    assert Settings().tile_pins is False
    tiles = split_into_tiles(block(), 60, log=quiet)
    assert {tuple(round(k, 6) for k in size(t)) for t in tiles.values()} == {(50., 50.)}


@pytest.mark.parametrize('limit, warned', [(5., True), (500., False), (None, False)])
def test_model_too_tall_for_the_printer(tmp_path, limit, warned):
    from bathymodel.pipeline import run
    src, log = str(tmp_path / 'a.xyz'), []
    surveys.feet_xyz(src)
    run(src, '', str(tmp_path / 'o.stl'), Settings(tile_mm=110., tile_depth_mm=90., max_height_mm=limit),
        log=log.append)
    assert any('can only reach' in line for line in log) is warned
