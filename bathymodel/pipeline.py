# BathyModel — © Katfish Heavy Industries
# Licensed under the GNU GPL version 3; see LICENSE.
"""Core conversion pipeline: survey in, STL out. No interface code here."""

import os
from dataclasses import dataclass
from typing import List

from .config import Settings
from .export import mesh_check, write_stl
from .markings import layout_markings
from .interpret import interpret
from .merge import merge_surveys
from .readers import load_survey
from .solid import build_solid, recess_cells, solid_triangles, surface_outline
from .surface import scale_to_model, thin_points, triangulate
from .survey import project_lonlat
from .tiling import tile_model


@dataclass
class Result:
    triangles: int
    paths: List[str]   # files written


def run(input_file, label, out_file, settings=Settings(), log=print):
    """Convert one survey file. log= accepts any callable taking a string."""
    settings.validate()
    log(f"Loading {input_file} ...")
    survey = load_survey(input_file, log=log,
                         min_resolution_m=settings.min_resolution_m)
    survey = project_lonlat(interpret(survey, settings.units, settings.z_values, log=log))
    return _convert(survey, label, out_file, settings, log)


def run_merged(file_list, label, out_file, settings=Settings(), log=print,
               confirm=lambda message: True):
    """
    Convert several survey files into one model.
    Returns None if confirm() declines incompatible files (see merge_surveys).
    """
    settings.validate()
    survey = merge_surveys(file_list, settings, log=log, confirm=confirm)
    if survey is None:
        return None
    log(f"Loading <{len(file_list)}-file merge> ...")
    return _convert(survey, label, out_file, settings, log, is_merge=True)


def _convert(survey, label, out_file, settings, log, is_merge=False):
    log(f"  {len(survey):,} points   "
        f"Elevation {survey.z.min():.2f} to {survey.z.max():.2f} {survey.coord_unit}")

    # ── Surface ───────────────────────────────────────────────────────────────
    pts = scale_to_model(survey, settings.base_mm, settings.z_exag, log=log)
    if is_merge:
        log("  Pre-thinned merge — skipping auto-thinning")
    else:
        pts = thin_points(pts, settings.cell_mm, log=log)
    good = triangulate(pts, settings.nom_ft, survey.coord_unit, is_merge,
                       settings.edge_factor, log=log)

    # ── Solid ─────────────────────────────────────────────────────────────────
    log("Building solid ...")
    solid  = build_solid(pts, good)
    pieces = len(solid.decompose())
    if pieces > 1:
        log(f"  ⚠  Model has {pieces} separate pieces — if that is unexpected, "
            f"increase Edge Filter")
    cells = layout_markings(label, pts, surface_outline(good), survey.coord_unit,
                            settings, log=log)
    all_tris = solid_triangles(
        recess_cells(solid, cells, settings.cell_mm, settings.recess_mm))

    # ── Write ─────────────────────────────────────────────────────────────────
    log(f"Writing {out_file} ...")
    if settings.tile_mm is not None:
        log("Tiling model ...")
        out_paths = tile_model(
            all_tris, out_file,
            xn_max=float(pts.xn.max()), yn_max=float(pts.yn.max()),
            tile_mm=settings.tile_mm, pin_diameter_mm=settings.tile_pin_diameter_mm,
            add_pins=settings.tile_pins, log=log)
        n_tiles = len(out_paths)
        log(f"\n✓  {n_tiles} tile{'s' if n_tiles != 1 else ''} written  "
            f"({len(all_tris):,} total triangles)")
        return Result(len(all_tris), out_paths)

    log("  " + mesh_check(all_tris))
    write_stl(all_tris, out_file)
    log(f"\n✓  {os.path.basename(out_file)}  ({len(all_tris):,} triangles)")
    return Result(len(all_tris), [out_file])
