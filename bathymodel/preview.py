# BathyModel — © Katfish Heavy Industries
# Licensed under the GNU GPL version 3 or later, with an additional permission
# under section 7 for Microsoft's runtime libraries; see NOTICE.txt and LICENSE.
"""A shaded picture of a model and its key figures, before it is built. No window code here."""

import numpy as np
from PIL import Image, ImageDraw

from .markings import load_font
from .tiling import tile_grid

_COLOURS    = np.array([(16, 42, 118), (28, 108, 176), (58, 168, 160), (160, 204, 96),
                        (252, 222, 74)], dtype=float)   # deep to shallow
_BACKGROUND = (236, 238, 240)
_INK        = (40, 44, 52)
_LIGHT      = np.array([-0.5, 0.5, 0.75]) / np.linalg.norm([-0.5, 0.5, 0.75])   # from the north-west
_LEGEND_PX  = 44
_CHUNK      = 4_000_000   # pixels tested at once, to limit memory


def height_map(surface, longest=640):
    """
    Look straight down on the model. Returns heights in mm, with NaN where there
    is no model, the brightness of the surface there, and pixels per mm. The
    first row is the north edge.
    """
    p, good = surface.pts, surface.good
    xyz   = np.column_stack([p.xn, p.yn, p.zn])
    scale = longest / max(p.xn[good].max(), p.yn[good].max())
    w, h  = (max(1, int(np.ceil(v[good].max() * scale - 1e-6))) for v in (p.xn, p.yn))
    a, b, c = (xyz[good[:, k]] for k in range(3))
    normal  = np.cross(b - a, c - a)
    normal *= np.sign(normal[:, 2:])
    length  = np.linalg.norm(normal, axis=1)
    light   = np.divide(normal @ _LIGHT, length * _LIGHT[2], out=np.ones(len(good)), where=length > 0)

    # Pixel centres are at whole numbers in these coordinates
    a, b, c = (np.column_stack([v[:, :2] * scale - 0.5, v[:, 2]]) for v in (a, b, c))
    low  = np.maximum(np.ceil(np.minimum(np.minimum(a, b), c)[:, :2] - 1e-6), 0).astype(np.int64)
    high = np.minimum(np.floor(np.maximum(np.maximum(a, b), c)[:, :2] + 1e-6),
                      (w - 1, h - 1)).astype(np.int64)
    span = np.maximum(high - low + 1, 0)
    area = (b[:, 0] - a[:, 0]) * (c[:, 1] - a[:, 1]) - (b[:, 1] - a[:, 1]) * (c[:, 0] - a[:, 0])
    todo = np.flatnonzero((span.prod(axis=1) > 0) & (np.abs(area) > 1e-9))
    count   = span[todo].prod(axis=1)
    heights = np.full((h, w), np.nan)
    shade   = np.ones((h, w))
    for part in np.split(todo, np.flatnonzero(np.diff(np.cumsum(count) // _CHUNK)) + 1):
        n    = span[part].prod(axis=1)
        t    = np.repeat(part, n)
        step = np.arange(len(t)) - np.repeat(np.cumsum(n) - n, n)
        x    = low[t, 0] + step % span[t, 0]
        y    = low[t, 1] + step // span[t, 0]
        # Share of each corner at this pixel; all are positive inside the triangle
        u = ((b[t, 0] - x) * (c[t, 1] - y) - (b[t, 1] - y) * (c[t, 0] - x)) / area[t]
        v = ((c[t, 0] - x) * (a[t, 1] - y) - (c[t, 1] - y) * (a[t, 0] - x)) / area[t]
        s = 1 - u - v
        inside = (u >= -1e-9) & (v >= -1e-9) & (s >= -1e-9)
        t, x, y, u, v, s = (k[inside] for k in (t, x, y, u, v, s))
        heights[y, x] = u * a[t, 2] + v * b[t, 2] + s * c[t, 2]
        shade[y, x]   = light[t]
    return heights[::-1], shade[::-1], scale


def tiles_needed(surface, settings):
    """
    Columns, rows, and the (row, column) of every tile holding part of the model,
    numbered as the files are. Empty corners get no tile.
    """
    if settings.tile_mm is None:
        return 1, 1, {(1, 1)}
    xy    = np.column_stack([surface.pts.xn, surface.pts.yn])[surface.good]
    size  = xy.max(axis=(0, 1))
    cols, rows, _ = tile_grid(*size, settings.tile_mm, settings.tile_depth_mm,
                              settings.tile_pin_diameter_mm if settings.tile_pins else 0.0)
    step  = size / (cols, rows)
    low, high = xy.min(axis=1), xy.max(axis=1)
    edge   = np.roll(xy, -1, axis=1) - xy
    across = np.stack([-edge[..., 1], edge[..., 0]], axis=-1)   # points into or out of each side
    middle = xy.mean(axis=1, keepdims=True)
    across *= np.sign(((middle - xy) * across).sum(axis=-1, keepdims=True))
    found = set()
    for r in range(rows):
        for c in range(cols):
            near, far = step * (c, r), step * (c + 1, r + 1)
            box = np.all((low < far - 1e-6) & (high > near + 1e-6), axis=1)
            # A side with the whole tile beyond it keeps the triangle out
            best = np.where(across[box] > 0, far, near) - xy[box]
            if ((best * across[box]).sum(axis=-1) > 1e-9).all(axis=1).any():
                found.add((r + 1, c + 1))
    return cols, rows, found


def draw(surface, settings, longest=640):
    """A top view: blue is deep, yellow is shallow. Shows where tiles are cut."""
    # Drawn at twice the size and reduced, so edges come out smooth
    heights, shade, _ = height_map(surface, longest * 2)
    known = ~np.isnan(heights)
    low, high = heights[known].min(), heights[known].max()
    place = np.zeros(heights.shape)
    if high > low:
        place[known] = (heights[known] - low) / (high - low)
    pixels = _shade_of(place) * np.clip(0.35 + 0.65 * shade, 0.3, 1.15)[..., None]
    pixels[~known] = _BACKGROUND
    view = Image.fromarray(np.clip(pixels, 0, 255).astype(np.uint8))
    w, h = (max(1, round(v / 2)) for v in view.size)
    view = view.resize((w, h), Image.Resampling.LANCZOS)

    margin = 12
    image  = Image.new('RGB', (max(w, 320) + 2 * margin, h + 3 * margin + _LEGEND_PX), _BACKGROUND)
    left   = (image.width - w) // 2
    image.paste(view, (left, margin))
    pen = ImageDraw.Draw(image)
    cols, rows, tiles = tiles_needed(surface, settings)
    if len(tiles) > 1:
        for k in range(1, cols):
            x = left + round(w * k / cols)
            pen.line((x, margin, x, margin + h), fill=_INK)
        for k in range(1, rows):
            y = margin + h - round(h * k / rows)
            pen.line((left, y, left + w, y), fill=_INK)
        for r, c in tiles:
            at = left + w * (c - 0.5) / cols, margin + h - h * (r - 0.5) / rows
            pen.text(at, f"{r}_{c}", font=load_font(13), fill='white', anchor='mm',
                     stroke_width=2, stroke_fill=_INK)

    top, bar = h + 2 * margin, image.width - 2 * margin
    ramp = _shade_of(np.linspace(0, 1, bar))[None].repeat(14, axis=0)
    image.paste(Image.fromarray(ramp.astype(np.uint8)), (margin, top))
    deep, shallow = (round(v, 1) + 0.0 for v in surface.elevations)   # never -0.0
    for x, text, anchor in ((margin, f"Deepest {deep:,.1f} {surface.unit}", 'la'),
                            (margin + bar, f"Shallowest {shallow:,.1f} {surface.unit}", 'ra')):
        pen.text((x, top + 20), text, font=load_font(12), fill=_INK, anchor=anchor)
    return image


def _shade_of(place):
    """Colours for positions from 0, deepest, to 1, shallowest."""
    stops = np.linspace(0, 1, len(_COLOURS))
    return np.stack([np.interp(place, stops, _COLOURS[:, k]) for k in range(3)], axis=-1)


def facts(surface, settings):
    """What to check before building, as (name, value) pairs."""
    used = surface.pts.zn[surface.good]
    x, y = (v[surface.good].max() for v in (surface.pts.xn, surface.pts.yn))
    lines = [("Model size",   f"{x:.1f} × {y:.1f} mm"),
             ("Total height", f"{surface.height:.1f} mm, base included"),
             ("Relief",       f"{np.ptp(used):.1f} mm, deepest to shallowest"),
             ("Exaggeration", f"×{surface.z_exag:g}")]
    if settings.tile_mm is None:
        return lines + [("Tiles", "Off, one file")]
    cols, rows, tiles = tiles_needed(surface, settings)
    if len(tiles) == 1:
        return lines + [("Tiles", "1, the model fits in one tile")]
    return lines + [("Tiles", f"{len(tiles)}, each up to {x / cols:.0f} × {y / rows:.0f} mm")]
