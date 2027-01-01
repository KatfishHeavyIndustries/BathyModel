# BathyModel — © Katfish Heavy Industries
# Licensed under the GNU GPL version 3 or later, with an additional permission
# under section 7 for Microsoft's runtime libraries; see NOTICE.txt and LICENSE.
"""Core conversion pipeline: survey in, STL out. No interface code here."""

import os
from dataclasses import asdict, dataclass
from typing import List, Tuple

import numpy as np

from .config import MAX_DIM_MM, Cancelled, InputError, Settings
from .export import mesh_check, write_stl
from .markings import layout_markings
from .interpret import interpret
from .merge import merge_surveys
from .readers import load_survey
from .solid import build_solid, recess_cells, solid_triangles, surface_outline
from .surface import (ModelPoints, line_spacing, log_heights, scale_to_model, set_relief,
                      thin_points, triangulate)
from .survey import project_lonlat
from .tiling import split_into_tiles


_PARTIAL = '.part'   # added to the name of a file until the whole job is ready

# Settings that change only how a surface is made into files. Every other one, new
# ones included, changes the surface itself.
_BUILD_ONLY = {'recess_mm', 'font_pt', 'scale_bar', 'tile_mm', 'tile_depth_mm', 'max_height_mm',
               'tile_pins', 'tile_pin_diameter_mm'}


@dataclass
class Result:
    triangles: int
    paths: List[str]   # files written


@dataclass
class Surface:
    """The seabed of a model, ready to preview or build."""
    pts: ModelPoints
    good: np.ndarray                  # triangles, as indices of pts
    unit: str                         # of the survey, "ft" or "m"
    z_exag: float                     # as used, whether typed or worked out from Relief
    elevations: Tuple[float, float]   # deepest and shallowest, in survey units

    @property
    def height(self):
        """Height of the finished model in mm, base included."""
        return float(self.pts.zn[self.good].max())


def surface_key(files, settings):
    """
    Changes whenever make_surface() could give a different answer: the settings it
    depends on, and the date and size of the files and of any that go with them,
    such as the .tfw of a .tif.
    """
    stamps = []
    for path in map(os.path.abspath, files):
        folder, name = os.path.split(path)
        stem  = os.path.splitext(name)[0] + '.'
        found = os.listdir(folder) if os.path.isdir(folder) else []
        for entry in sorted({name, *(n for n in found if n.startswith(stem))}):
            full = os.path.join(folder, entry)
            if os.path.exists(full):
                stat = os.stat(full)
                stamps.append((full, stat.st_mtime_ns, stat.st_size))
        stamps.append(path)
    used = {k: v for k, v in asdict(settings).items() if k not in _BUILD_ONLY}
    return tuple(stamps), tuple(sorted(used.items(), key=lambda item: item[0]))


def run(input_file, label, out_file, settings=Settings(), log=print):
    """
    Convert one survey file. log= accepts any callable taking a string, and can
    raise Cancelled to stop the job. No file is changed until all are complete.
    """
    return build_model(make_surface([input_file], settings, log), label, out_file, settings, log)


def run_merged(file_list, label, out_file, settings=Settings(), log=print,
               confirm=lambda message: True):
    """
    Convert several survey files into one model.
    Returns None if confirm() declines incompatible files (see merge_surveys).
    """
    surface = make_surface(file_list, settings, log, confirm, merge=True)
    return surface and build_model(surface, label, out_file, settings, log)


def make_surface(files, settings=Settings(), log=print, confirm=lambda message: True, merge=False):
    """
    Load one file, or merge several, and triangulate the seabed. Writes nothing.
    Returns None if confirm() declines incompatible files.
    """
    settings.validate()
    if merge:
        survey = merge_surveys(files, settings, log=log, confirm=confirm)
        if survey is None:
            return None
        log(f"Loading <{len(files)}-file merge> ...")
    else:
        log(f"Loading {files[0]} ...")
        survey = load_survey(files[0], log=log,
                             min_resolution_m=settings.min_resolution_m,
                             z_values=settings.z_values, units=settings.units)
        survey = project_lonlat(interpret(survey, settings.units, settings.z_values, log=log))
    return shape_surface(survey, settings, log, merge)


def shape_surface(survey, settings, log=print, merge=False):
    """Scale a loaded survey to the model's size, thin it and triangulate it."""
    log(f"  {len(survey):,} points   "
        f"Elevation {survey.z.min():.2f} to {survey.z.max():.2f} {survey.coord_unit}")

    pts = scale_to_model(survey, settings.base_mm, settings.z_exag, settings.model_mm, log=log)
    if settings.relief_mm is None:
        log_heights(pts, settings.base_mm, settings.z_exag, log=log)
    if merge:
        log("  Pre-thinned merge — skipping auto-thinning")
    else:
        pts = thin_points(pts, settings.cell_mm, log=log)
    spacing, covered = survey.spacing, None
    if merge:
        x0, y0 = survey.x.min(), survey.y.min()

        def covered(xn, yn):
            return survey.covered(xn / pts.scale + x0, yn / pts.scale + y0)
    else:
        spacing = line_spacing(survey.x, survey.y)
        if spacing is not None:
            log(f"  Track-line survey detected — lines about {spacing:.0f} {survey.coord_unit} apart")
    good = triangulate(pts, settings.nom_ft, spacing, settings.edge_factor,
                       covered, log=log)

    used  = pts.zn[good]
    ends  = np.array([used.min(), used.max()])
    found = tuple((ends - settings.base_mm) / (pts.scale * settings.z_exag) + survey.z.min())
    z_exag = settings.z_exag
    if settings.relief_mm is not None:
        pts, factor = set_relief(pts, good, settings.base_mm, settings.relief_mm)
        if factor is None:
            log("  ⚠  The seabed is completely flat, so Relief has no effect")
        z_exag = float(f"{z_exag * (factor or 1):.3g}")
        log_heights(pts, settings.base_mm, z_exag, log=log)
    return Surface(pts, good, survey.coord_unit, z_exag, found)


def fit_warnings(surface, settings, log=print):
    """Warn about a model that its printer may not have room for."""
    if settings.tile_mm is None and settings.model_mm > MAX_DIM_MM:
        log(f"  ⚠  The model is {settings.model_mm:g} mm across and tiling is off — check that it "
            f"fits your printer, or turn on Split into tiles")
    if settings.max_height_mm is not None and surface.height > settings.max_height_mm:
        log(f"  ⚠  The model is {surface.height:.0f} mm tall, but the printer can only reach "
            f"{settings.max_height_mm:g} mm — lower Relief, Z-Height Exaggeration or Model Size")


def _file_step(path, step):
    """Write or rename a file, explaining a failure the user can fix."""
    try:
        step()
    except OSError as e:
        raise InputError(f"Could not save {path}: {e.strerror or e}.\n"
                         "If the file is open in another program, close it and try again.")


def build_model(surface, label, out_file, settings=Settings(), log=print):
    """Make a surface into a solid, mark it, tile it and write it."""
    settings.validate()
    pts, good = surface.pts, surface.good
    fit_warnings(surface, settings, log)
    log("Building solid ...")
    solid  = build_solid(pts, good)
    pieces = len(solid.decompose())
    if pieces > 1:
        log(f"  ⚠  Model has {pieces} separate pieces — if that is unexpected, "
            f"increase Edge Filter")
    cells = layout_markings(label, pts, surface_outline(good), surface.unit,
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
