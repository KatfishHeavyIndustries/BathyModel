# BathyModel — © Katfish Heavy Industries
# Licensed under the GNU GPL version 3; see LICENSE.
"""Core conversion pipeline: survey in, STL out. No interface code here."""

import os
from dataclasses import dataclass
from typing import List

from .config import MAX_DIM_MM, Cancelled, InputError, Settings
from .export import mesh_check, write_stl
from .markings import layout_markings
from .interpret import interpret
from .merge import merge_surveys
from .readers import load_survey
from .solid import build_solid, recess_cells, solid_triangles, surface_outline
from .surface import (line_spacing, log_heights, scale_to_model, set_relief, thin_points,
                      triangulate)
from .survey import project_lonlat
from .tiling import split_into_tiles


_PARTIAL = '.part'   # added to the name of a file until the whole job is ready


@dataclass
class Result:
    triangles: int
    paths: List[str]   # files written


def run(input_file, label, out_file, settings=Settings(), log=print):
    """
    Convert one survey file. log= accepts any callable taking a string, and can
    raise Cancelled to stop the job. No file is changed until all are complete.
    """
    settings.validate()
    log(f"Loading {input_file} ...")
    survey = load_survey(input_file, log=log,
                         min_resolution_m=settings.min_resolution_m, z_values=settings.z_values,
                         units=settings.units)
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


def _file_step(path, step):
    """Write or rename a file, explaining a failure the user can fix."""
    try:
        step()
    except OSError as e:
        raise InputError(f"Could not save {path}: {e.strerror or e}.\n"
                         "If the file is open in another program, close it and try again.")


def _convert(survey, label, out_file, settings, log, is_merge=False):
    log(f"  {len(survey):,} points   "
        f"Elevation {survey.z.min():.2f} to {survey.z.max():.2f} {survey.coord_unit}")

    # ── Surface ───────────────────────────────────────────────────────────────
    pts = scale_to_model(survey, settings.base_mm, settings.z_exag, settings.model_mm, log=log)
    if settings.tile_mm is None and settings.model_mm > MAX_DIM_MM:
        log(f"  ⚠  The model is {settings.model_mm:g} mm across and tiling is off — check that it "
            f"fits your printer, or turn on Split into tiles")
    if settings.relief_mm is None:
        log_heights(pts, settings.base_mm, settings.z_exag, settings.max_height_mm, log=log)
    if is_merge:
        log("  Pre-thinned merge — skipping auto-thinning")
    else:
        pts = thin_points(pts, settings.cell_mm, log=log)
    spacing, covered = survey.spacing, None
    if is_merge:
        x0, y0 = survey.x.min(), survey.y.min()

        def covered(xn, yn):
            return survey.covered(xn / pts.scale + x0, yn / pts.scale + y0)
    else:
        spacing = line_spacing(survey.x, survey.y)
        if spacing is not None:
            log(f"  Track-line survey detected — lines about {spacing:.0f} {survey.coord_unit} apart")
    good = triangulate(pts, settings.nom_ft, spacing, settings.edge_factor,
                       covered, log=log)

    if settings.relief_mm is not None:
        pts, factor = set_relief(pts, good, settings.base_mm, settings.relief_mm)
        if factor is None:
            log("  ⚠  The seabed is completely flat, so Relief has no effect")
        log_heights(pts, settings.base_mm, float(f"{settings.z_exag * (factor or 1):.3g}"),
                    settings.max_height_mm, log=log)

    # ── Solid ─────────────────────────────────────────────────────────────────
    log("Building solid ...")
    solid  = build_solid(pts, good)
    pieces = len(solid.decompose())
    if pieces > 1:
        log(f"  ⚠  Model has {pieces} separate pieces — if that is unexpected, "
            f"increase Edge Filter")
    cells = layout_markings(label, pts, surface_outline(good), survey.coord_unit,
                            settings, log=log)
    solid = recess_cells(solid, cells, settings.cell_mm, settings.recess_mm)

    # ── Write ─────────────────────────────────────────────────────────────────
    if settings.tile_mm is None:
        tiles = {(1, 1): solid}
    else:
        log("Tiling model ...")
        tiles = split_into_tiles(solid, settings.tile_mm, settings.tile_depth_mm,
                                 settings.tile_pin_diameter_mm if settings.tile_pins else 0.0,
                                 log=log)
        if len(tiles) == 1:
            log("  Model fits within one tile")
    stem, ext = os.path.splitext(out_file)
    paths, total = [], 0
    try:
        for (row, col), tile in tiles.items():
            path = out_file if len(tiles) == 1 else f"{stem}_tile_{row}_{col}{ext}"
            tris = solid_triangles(tile)
            log(f"Writing {path} ...")
            log("  " + mesh_check(tris))
            paths.append(path)
            _file_step(path, lambda: write_stl(tris, path + _PARTIAL))
            total += len(tris)
        # Nothing is logged between these, so a job cannot stop with half a set
        for path in paths:
            _file_step(path, lambda: os.replace(path + _PARTIAL, path))
    finally:
        for path in paths:
            if os.path.exists(path + _PARTIAL):
                os.remove(path + _PARTIAL)
    what = os.path.basename(out_file) if len(tiles) == 1 else f"{len(tiles)} tiles written"
    try:
        log(f"\n✓  {what}  ({total:,} triangles)")
    except Cancelled:
        pass   # too late: the files are already in place
    return Result(total, paths)
