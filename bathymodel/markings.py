# BathyModel — © Katfish Heavy Industries
# Licensed under the GNU GPL version 3 or later, with an additional permission
# under section 7 for Microsoft's runtime libraries; see NOTICE.txt and LICENSE.
"""Label text and scale bar, laid out as grid cells on the base."""

import os
from collections import defaultdict

import numpy as np
from PIL import Image, ImageDraw, ImageFont

_FONT = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'fonts', 'DejaVuSans-Bold.ttf')


def load_font(size):
    """DejaVu Sans Bold ships with the app, so labels look the same everywhere."""
    try:
        return ImageFont.truetype(_FONT, size)
    except OSError:
        return ImageFont.load_default(size)


def render_text_bitmap(text, font_pt, cell_mm):
    font = load_font(font_pt)
    probe = Image.new("L", (4000, 400))
    bbox  = ImageDraw.Draw(probe).textbbox((0, 0), text, font=font)
    tw, th = bbox[2] - bbox[0], bbox[3] - bbox[1]
    img = Image.new("L", (tw + 4, th + 4), 0)
    ImageDraw.Draw(img).text((2, 2), text, font=font, fill=255)
    pix = (np.array(img) >= 128).astype(bool)
    return pix, pix.shape[1], pix.shape[0]


def widest_run(sorted_cols):
    if not sorted_cols:
        return (0, 0)
    best_start, best_len = sorted_cols[0], 1
    cur_start,  cur_len  = sorted_cols[0], 1
    for i in range(1, len(sorted_cols)):
        if sorted_cols[i] == sorted_cols[i - 1] + 1:
            cur_len += 1
        else:
            if cur_len > best_len:
                best_start, best_len = cur_start, cur_len
            cur_start, cur_len = sorted_cols[i], 1
    if cur_len > best_len:
        best_start, best_len = cur_start, cur_len
    return (best_start, best_len)


def place_label(pix, w_cells, h_cells, interior_cols_by_row, n_rows):
    row_run = {row: widest_run(cols) for row, cols in interior_cols_by_row.items()}
    best_score, best_top_row, best_anchor = -1, 0, (0, 0)
    for top_row in range(n_rows - h_cells + 1):
        band = range(top_row, top_row + h_cells)
        if not all(r in row_run for r in band):
            continue
        min_len = min(row_run[r][1] for r in band)
        if min_len > best_score:
            best_score   = min_len
            best_top_row = top_row
            narrowest    = min(band, key=lambda r: row_run[r][1])
            best_anchor  = row_run[narrowest]
    if best_score < 0:
        if not row_run:
            return set()
        best_top_row = max(row_run, key=lambda r: row_run[r][1])
        best_anchor  = row_run[best_top_row]
    run_start, run_width = best_anchor
    col_offset = run_start + max(0, (run_width - w_cells) // 2)
    row_offset = best_top_row
    cells = set()
    for r, c in zip(*np.where(pix)):
        cells.add((col_offset + int(c), row_offset + int(r)))
    return cells


def round_scale_distance(real_per_mm, max_mm, unit):
    """
    Return (bar_mm, label_str) for the largest round-number real-world distance
    that fits within max_mm of model width.
    e.g. real_per_mm=47.2 ft/mm, max_mm=50 → bar_mm=21.2, label='1000 ft'
    """
    candidates = [1, 2, 5, 10, 20, 50, 100, 200, 500, 1000, 2000, 5000]
    for c in reversed(candidates):
        bar_mm = c / real_per_mm
        if bar_mm <= max_mm:
            return bar_mm, f"{c} {unit}"
    return None, None


def build_scale_bar_cells(bar_mm, cell_mm, interior_cols_by_row, n_rows,
                            text_cells, bar_label, font_pt):
    """
    Build the (col, row) cell set for a scale bar placed directly below the
    label text, centred on the same column position.

    Returns a set of (col, row) cells, all guaranteed to be within interior_cols_by_row.
    """
    if not interior_cols_by_row:
        return set()

    interior_set = {(c, r) for r, cols in interior_cols_by_row.items() for c in cols}
    bar_cells_wide = max(1, int(round(bar_mm / cell_mm)))
    tick_h = 3   # cells tall for end ticks
    gap    = 2   # cells gap between label bottom and bar top

    # ── Anchor position ───────────────────────────────────────────────────────
    if text_cells:
        label_rows = sorted({r for c, r in text_cells})
        label_cols = sorted({c for c, r in text_cells})
        label_col_mid = (label_cols[0] + label_cols[-1]) // 2
        best_row  = label_rows[-1] + gap          # below label
        best_start = label_col_mid - bar_cells_wide // 2
    else:
        # No label — centre on the widest row
        best_row   = max(interior_cols_by_row,
                         key=lambda r: len(interior_cols_by_row[r]))
        row_cols   = interior_cols_by_row[best_row]
        mid        = row_cols[len(row_cols) // 2]
        best_start = mid - bar_cells_wide // 2

    # Verify tick_h consecutive rows exist at best_row
    if not all(r in interior_cols_by_row for r in range(best_row, best_row + tick_h)):
        return set()

    row_cols   = interior_cols_by_row.get(best_row, [])
    if not row_cols:
        return set()

    # Clamp to row bounds
    best_start = max(row_cols[0], min(best_start, row_cols[-1] - bar_cells_wide))
    bar_end    = best_start + bar_cells_wide

    cells = set()

    # Middle bar row
    bar_row = best_row + tick_h // 2
    for c in range(best_start, bar_end):
        cells.add((c, bar_row))

    # End ticks
    for r in range(best_row, best_row + tick_h):
        cells.add((best_start, r))
        cells.add((bar_end - 1, r))

    # Distance label centred below the bar
    try:
        pix, w_px, h_px = render_text_bitmap(bar_label, max(8, font_pt - 2), cell_mm)
        lc = best_start + bar_cells_wide // 2 - w_px // 2
        lr = best_row + tick_h + 1
        for rr, cc in zip(*np.where(pix)):
            cells.add((lc + int(cc), lr + int(rr)))
    except Exception:
        pass

    # Clip to footprint
    cells = cells & interior_set
    return cells


def _inside_outline(px, py, segments):
    inside = np.zeros(len(px), dtype=bool)
    for xi, yi, xj, yj in segments:
        cross_y  = (yi > py) != (yj > py)
        x_inters = (xj - xi) * (py - yi) / (yj - yi + 1e-15) + xi
        inside  ^= cross_y & (px < x_inters)
    return inside


def interior_cells(pts, outline, cell_mm):
    """
    Grid cells whose centre lies inside the outline.
    outline : (M,2) point indices of the open edges, in any order.
    Returns (cols_by_row, n_rows).
    """
    xn, yn = pts.xn, pts.yn
    i, j   = outline.T
    n_cols = int(np.ceil(xn.max() / cell_mm)) + 1
    n_rows = int(np.ceil(yn.max() / cell_mm)) + 1
    col, row = (g.ravel() for g in np.meshgrid(np.arange(n_cols), np.arange(n_rows)))
    inside = _inside_outline((col + .5) * cell_mm, (row + .5) * cell_mm,
                             np.column_stack([xn[i], yn[i], xn[j], yn[j]]))
    cols_by_row = defaultdict(list)
    for c, r in zip(col[inside].tolist(), row[inside].tolist()):
        cols_by_row[r].append(c)
    return cols_by_row, n_rows


def layout_markings(label, pts, outline, coord_unit, settings, log=print):
    """Cells to recess for the label and scale bar, all inside the outline."""
    if not label.strip():
        log("  No label")
        if not settings.scale_bar:
            return set()
    cell, font = settings.cell_mm, settings.font_pt
    cols_by_row, n_rows = interior_cells(pts, outline, cell)

    text_cells = set()
    if label.strip():
        pix, w_cells, h_cells = render_text_bitmap(label, font, cell)
        log(f"  Label '{label}' — {w_cells}×{h_cells} cells at {font}pt")
        wanted     = place_label(pix, w_cells, h_cells, cols_by_row, n_rows)
        text_cells = wanted & {(c, r) for r, cols in cols_by_row.items() for c in cols}
        log(f"  Placed {len(text_cells)}/{len(wanted)} pixels inside footprint")
        if len(text_cells) < 0.9 * len(wanted):
            log("  ⚠  Part of the label does not fit on the base and will be missing — "
                "try a shorter label or a smaller font, or leave it blank")

    scale_cells = set()
    if settings.scale_bar:
        bar_mm, bar_label = round_scale_distance(1.0 / pts.scale, pts.xn.max() * 0.25,
                                                 coord_unit)
        if bar_mm is not None:
            scale_cells = build_scale_bar_cells(bar_mm, cell, cols_by_row, n_rows,
                                                text_cells, bar_label, font)
        if scale_cells:
            log(f"  Scale bar: {bar_label}  ({bar_mm:.1f} mm)")
        else:
            log("  Scale bar: could not fit — skipped")
    return text_cells | scale_cells
