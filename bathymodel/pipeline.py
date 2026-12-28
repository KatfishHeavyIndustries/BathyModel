# BathyModel — © Katfish Heavy Industries
# Licensed under the GNU GPL version 3; see LICENSE.
"""Core conversion pipeline: survey in, STL out. No interface code here."""

import os
from dataclasses import dataclass
from typing import List

import numpy as np

from .config import Settings
from .export import write_stl
from .markings import (build_scale_bar_cells, place_label, render_text_bitmap,
                       round_scale_distance)
from .merge import merge_surveys
from .readers import load_survey
from .solid import (build_bottom_face, build_poly_segments, build_top, build_walls,
                    find_boundary_edges, interior_cells, order_boundary)
from .surface import scale_to_model, thin_points, triangulate
from .tiling import tile_model


@dataclass
class Result:
    triangles: int
    paths: List[str]   # files written


def run(input_file, label, out_file, settings=Settings(), log=print):
    """Convert one survey file. log= accepts any callable taking a string."""
    log(f"Loading {input_file} ...")
    survey = load_survey(input_file, log=log,
                         min_resolution_m=settings.min_resolution_m)
    return _convert(survey, label, out_file, settings, log)


def run_merged(file_list, label, out_file, settings=Settings(), log=print,
               confirm=lambda message: True):
    """
    Convert several survey files into one model.
    Returns None if confirm() declines incompatible files (see merge_surveys).
    """
    survey = merge_surveys(file_list, log=log, confirm=confirm)
    if survey is None:
        return None
    log(f"Loading <{len(file_list)}-file merge> ...")
    return _convert(survey, label, out_file, settings, log, is_merge=True)


def _markings(label, pts, interior_arr, interior_cols_by_row, n_rows,
              coord_unit, settings, log):
    """Cells to recess for the label and scale bar. Returns (text_cells, scale_cells)."""
    _cell, _font, xn = settings.cell_mm, settings.font_pt, pts.xn
    _real_per_mm = 1.0 / pts.scale
    text_cells: set = set()
    if label.strip():
        pix, w_cells, h_cells = render_text_bitmap(label, _font, _cell)
        log(f"  Label '{label}' — {w_cells}×{h_cells} cells at {_font}pt")
        text_cells = place_label(pix, w_cells, h_cells, interior_cols_by_row, n_rows)
        placed = sum(1 for c in text_cells
                     if (c[0], c[1]) in {(int(r[0]), int(r[1])) for r in interior_arr})
        log(f"  Placed {placed}/{int(np.count_nonzero(pix))} pixels inside footprint")
    else:
        log("  No label — flat bottom face")

    # ── Scale bar ─────────────────────────────────────────────────────────────
    scale_cells: set = set()
    if settings.scale_bar:
        _max_bar_mm = xn.max() * 0.25
        bar_mm, bar_label_str = round_scale_distance(_real_per_mm, _max_bar_mm, coord_unit)
        if bar_mm is not None:
            scale_cells = build_scale_bar_cells(
                bar_mm, _cell, interior_cols_by_row, n_rows,
                text_cells, bar_label_str, _font)
            log(f"  Scale bar: {bar_label_str}  ({bar_mm:.1f} mm)")
        else:
            log("  Scale bar: could not fit — skipped")
    return text_cells, scale_cells


def _convert(survey, label, out_file, settings, log, is_merge=False):
    log(f"  {len(survey):,} points   "
        f"Z ∈ [{survey.z.min():.2f}, {survey.z.max():.2f}] {survey.coord_unit}")

    # ── Surface ───────────────────────────────────────────────────────────────
    pts = scale_to_model(survey, settings.base_mm, settings.z_exag, log=log)
    if is_merge:
        log("  Pre-thinned merge — skipping auto-thinning")
    else:
        pts = thin_points(pts, settings.cell_mm, log=log)
    xn, yn = pts.xn, pts.yn
    good = triangulate(pts, settings.nom_ft, survey.coord_unit, is_merge, log=log)

    # ── Solid ─────────────────────────────────────────────────────────────────
    log("  Finding boundary ...")
    b_loops = order_boundary(find_boundary_edges(good))
    log(f"  Boundary loops: {len(b_loops)}")
    verts     = np.column_stack([xn, yn, pts.zn]).astype(np.float32)
    top_tris  = build_top(verts, good)
    wall_tris = build_walls(verts, b_loops, xn, yn)

    log("Building bottom face ...")
    interior_arr, cols_by_row, n_rows = interior_cells(
        xn, yn, build_poly_segments(b_loops, xn, yn), settings.cell_mm)
    text_cells, scale_cells = _markings(label, pts, interior_arr, cols_by_row, n_rows,
                                        survey.coord_unit, settings, log)
    bottom_tris = build_bottom_face(interior_arr, text_cells, settings.cell_mm,
                                    settings.recess_mm, scale_cells=scale_cells)
    log(f"  {len(interior_arr):,} bottom cells")

    # ── Write ─────────────────────────────────────────────────────────────────
    log(f"Writing {out_file} ...")
    all_tris = np.vstack([top_tris, wall_tris, bottom_tris]).astype(np.float32)

    if settings.tile_mm is not None:
        log("Tiling model ...")
        out_paths = tile_model(
            all_tris, out_file,
            xn_max=float(xn.max()), yn_max=float(yn.max()),
            tile_mm=settings.tile_mm, pin_diameter_mm=settings.tile_pin_diameter_mm,
            add_pins=settings.tile_pins, log=log)
        n_tiles = len(out_paths)
        log(f"\n✓  {n_tiles} tile{'s' if n_tiles != 1 else ''} written  "
            f"({len(all_tris):,} total triangles)")
        return Result(len(all_tris), out_paths)

    write_stl(all_tris, out_file)
    log(f"\n✓  {os.path.basename(out_file)}  ({len(all_tris):,} triangles)")
    return Result(len(all_tris), [out_file])
