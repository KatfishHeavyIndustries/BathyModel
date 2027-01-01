# BathyModel — © Katfish Heavy Industries
# Licensed under the GNU GPL version 3 or later, with an additional permission
# under section 7 for Microsoft's runtime libraries; see NOTICE.txt and LICENSE.
"""Split a solid into bed-sized tiles with alignment pins and sockets."""

import math

import numpy as np

from .solid import manifold3d

PIN_CLEARANCE_MM = 0.2   # socket radius beyond the pin's, so printed parts fit
_PIN_WALL_MM     = 0.6   # kept around a socket; lets a 3 mm pin fit the 5 mm base
_SEGMENTS        = 32
_SMALL_TILE_MM   = 10.0  # a tile narrower than this is hard to print and easy to lose


def tile_counts(width, depth, tile_width, tile_depth, pin_mm):
    """Columns and rows needed so each tile, with its pin, fits within the tile size."""
    return tuple(1 if size <= tile else math.ceil(size / (tile - pin_mm / 2) - 1e-9)
                 for size, tile in ((width, tile_width), (depth, tile_depth)))


def _pin_positions(solid, axis, value, span, pin_r):
    """
    Up to two pin centres on the joint at axis = value, between the two ends in
    span. Each has solid material all round it on both sides of the joint.
    Returns None if the tiles do not touch there at all.
    """
    m3 = manifold3d()
    # Turn the solid so the cut plane is horizontal: (along, height, axis)
    turn = ([[0, 1, 0, 0], [0, 0, 1, 0], [1, 0, 0, 0]] if axis == 0 else
            [[-1, 0, 0, 0], [0, 0, 1, 0], [0, 1, 0, 0]])
    sign   = 1 if axis == 0 else -1
    socket = pin_r + PIN_CLEARANCE_MM
    face   = solid.transform(turn).slice(value)
    ends   = sorted(sign * s for s in span)
    if (face ^ m3.CrossSection.square((ends[1] - ends[0], 1000.0))
            .translate((ends[0], -1.0))).area() < 1e-6:
        return None
    # Staying clear of the ends keeps pins on crossing joints apart
    low, high = span[0] + 2 * pin_r + 1, span[1] - 2 * pin_r - 1
    room  = face.offset(-(socket + _PIN_WALL_MM), m3.JoinType.Round)
    guard = m3.Manifold.sphere(socket + _PIN_WALL_MM / 2, _SEGMENTS)
    if low >= high or room.is_empty():
        return []

    # Centre a pin in the thickness of the face at each point along it
    spots = []
    for u in np.linspace(low, high, max(3, int(high - low) + 1)):
        strip = room ^ m3.CrossSection.square((0.02, 1000.0)).translate((sign * u - 0.01, -1.0))
        for part in strip.decompose():
            _, bottom, _, top = part.bounds()
            v = (bottom + top) / 2
            spots.append((u, (value, u, v) if axis == 0 else (u, value, v)))

    def nearest(share):
        """The closest spot to this share of the way along that stays inside the model."""
        target = low + share * (high - low)
        for spot in sorted(spots, key=lambda s: abs(s[0] - target)):
            # A steep seabed can undercut a pin that fits on the face itself
            if (guard.translate(spot[1]) - solid).volume() < 1e-3:
                return spot
        return None

    first, last = nearest(0.15), nearest(0.85)
    if first is None:
        return []
    if last[0] - first[0] < 6 * pin_r:
        return [nearest(0.5)[1]]
    return [first[1], last[1]]


def _slabs(solid, axis, edges):
    """Cut a solid along an axis at every inner edge."""
    normal = (1.0, 0.0, 0.0) if axis == 0 else (0.0, 1.0, 0.0)
    slabs = []
    for value in edges[1:-1]:
        solid, slab = solid.split_by_plane(normal, value)
        slabs.append(slab)
    return slabs + [solid]


def tile_grid(width, depth, tile_width, tile_depth=None, pin_mm=0.0):
    """
    Columns and rows for a model, and whether turning the tiles a quarter takes
    fewer of them. No tile_depth means square.
    """
    tile_depth = tile_depth or tile_width
    straight   = tile_counts(width, depth, tile_width, tile_depth, pin_mm)
    turned     = tile_counts(width, depth, tile_depth, tile_width, pin_mm)
    sideways   = turned[0] * turned[1] < straight[0] * straight[1]
    return (*(turned if sideways else straight), sideways)


def split_into_tiles(solid, tile_width, tile_depth=None, pin_mm=0.0, log=print):
    """
    Divide a solid into equal tiles no larger than tile_width by tile_depth, pins
    included, or turned a quarter if that takes fewer. No tile_depth means square.
    pin_mm is the pin diameter, or 0 for plain joints.
    Returns {(row, column): solid}, numbered from 1, leaving out empty tiles.
    """
    box = solid.bounding_box()
    width, depth = box[3], box[4]
    n_cols, n_rows, sideways = tile_grid(width, depth, tile_width, tile_depth, pin_mm)
    if n_cols == n_rows == 1:
        if sideways:
            log("  Turn the model a quarter turn to fit the bed")
        return {(1, 1): solid}
    log(f"  Tiling: {n_rows} × {n_cols} tiles of {width / n_cols:.0f} × {depth / n_rows:.0f} mm")
    if sideways:
        log("  Turn each tile a quarter turn to fit the bed")
    xs = np.linspace(0, width, n_cols + 1)
    ys = np.linspace(0, depth, n_rows + 1)
    tiles = {(r, c): tile
             for c, column in enumerate(_slabs(solid, 0, xs), 1)
             for r, tile in enumerate(_slabs(column, 1, ys), 1) if not tile.is_empty()}
    for (r, c), tile in tiles.items():
        b = tile.bounding_box()
        if min(b[3] - b[0], b[4] - b[1]) < _SMALL_TILE_MM:
            log(f"  ⚠  Tile {r}_{c} is only {b[3] - b[0]:.1f} × {b[4] - b[1]:.1f} mm — if that is "
                f"too small to print, change Model Size or the tile size a little")
    if pin_mm <= 0:
        return tiles

    m3     = manifold3d()
    pin    = m3.Manifold.sphere(pin_mm / 2, _SEGMENTS)
    socket = m3.Manifold.sphere(pin_mm / 2 + PIN_CLEARANCE_MM, _SEGMENTS)
    plain  = 0
    for r, c in list(tiles):
        for axis, other, value, span in ((0, (r, c + 1), xs[c], ys[r - 1:r + 1]),
                                         (1, (r + 1, c), ys[r], xs[c - 1:c + 1])):
            if other not in tiles:
                continue
            spots = _pin_positions(solid, axis, value, span, pin_mm / 2)
            if spots is None:
                continue
            plain += not spots
            for at in spots:
                tiles[r, c]  = tiles[r, c] + pin.translate(at)
                tiles[other] = tiles[other] - socket.translate(at)
    if plain:
        log(f"  ⚠  {plain} joint{'s' if plain > 1 else ''} left without alignment pins — "
            f"too thin or too short for them")
    return tiles
