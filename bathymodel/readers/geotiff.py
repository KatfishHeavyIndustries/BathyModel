# BathyModel — © Katfish Heavy Industries
# Licensed under the GNU GPL version 3; see LICENSE.
"""GeoTIFF bathymetry, via rasterio or a Pillow fallback."""

import numpy as np

from ..survey import Survey, project_lonlat_to_meters


def read_geotiff_pil(filepath, log, min_resolution_m=None):
    """
    Fallback GeoTIFF reader using Pillow only (no rasterio).
    Reads geotransform from standard TIFF tags (33550 / 33922).
    Works for projected CRS files. For geographic (lat/lon) CRS the
    caller should use read_geotiff() with rasterio instead.
    """
    from PIL import Image
    img = Image.open(filepath)
    data = np.array(img).astype(float)
    if data.ndim == 3:
        data = data[:, :, 0]   # first band

    tag = getattr(img, 'tag_v2', {}) or {}

    # ModelPixelScaleTag = 33550 → (ScaleX, ScaleY, ScaleZ)
    # ModelTiepointTag   = 33922 → (I, J, K, X, Y, Z) per tiepoint
    pixel_scale = tag.get(33550)
    tiepoints   = tag.get(33922)

    if pixel_scale is None or tiepoints is None:
        raise ValueError(
            "GeoTIFF is missing geotransform tags (33550/33922). "
            "Install rasterio for full GeoTIFF support:  pip install rasterio"
        )

    dx       =  float(pixel_scale[0])   # pixel width  (east positive)
    dy       = -float(pixel_scale[1])   # pixel height (north positive → stored positive, Y decreases)
    origin_x =  float(tiepoints[3])
    origin_y =  float(tiepoints[4])

    rows_g, cols_g = data.shape
    log(f"⚑  GeoTIFF detected (PIL reader) — {rows_g}×{cols_g} grid")

    # Stride for decimation
    stride = 1
    if min_resolution_m is not None and dx > 0:
        stride = max(1, int(min_resolution_m / dx))
    if stride > 1:
        data = data[::stride, ::stride]
        rows_g, cols_g = data.shape
        log(f"   Stride {stride} applied → {rows_g}×{cols_g}")

    # Nodata: try tag 42113, fall back to -999999 (CUDEM convention)
    nodata_tag = tag.get(42113)
    nodata_val = float(nodata_tag[0]) if nodata_tag else None

    nodata_mask = np.ones(data.shape, dtype=bool)
    if nodata_val is not None:
        nodata_mask &= (data != nodata_val)
    nodata_mask &= (data != -999999) & np.isfinite(data)

    if not np.any(nodata_mask):
        raise ValueError("GeoTIFF contains no valid data cells.")

    r_idx, c_idx = np.where(nodata_mask)
    xs_raw = origin_x + (c_idx * stride) * dx
    ys_raw = origin_y - (r_idx * stride) * abs(dy)
    zs     = data[nodata_mask]

    log(f"✓  {int(np.sum(nodata_mask)):,} valid cells loaded (PIL reader)")

    # Heuristic: if coordinates look geographic, project to metres
    if abs(origin_x) <= 180 and abs(origin_y) <= 90:
        log("   Geographic CRS detected — projecting to metres")
        log("   (install rasterio for proper CRS handling: pip install rasterio)")
        xs_raw, ys_raw = project_lonlat_to_meters(xs_raw, ys_raw)

    return Survey(xs_raw, ys_raw, zs, "m")


def read_geotiff(filepath, log=lambda _: None, min_resolution_m=None):
    """
    Read a GeoTIFF bathymetry file and return a Survey.
    Uses rasterio when available for full CRS support; falls back to a
    Pillow-based reader for simple projected GeoTIFFs.
    Supports optional resolution cap via striding (Feature 6).
    """
    try:
        import rasterio
        from rasterio.transform import xy as rio_xy
    except ImportError:
        log("  rasterio not installed — using PIL fallback reader")
        log("  For full CRS support:  pip install rasterio")
        return read_geotiff_pil(filepath, log=log, min_resolution_m=min_resolution_m)

    with rasterio.open(filepath) as src:
        transform  = src.transform
        crs        = src.crs
        nodata     = src.nodata
        native_res = abs(transform.a)   # pixel width in CRS units

        # ── Decimation stride (Feature 6) ────────────────────────────────────
        stride = 1
        if min_resolution_m is not None and native_res > 0:
            stride = max(1, int(min_resolution_m / native_res))

        data = src.read(1, out_shape=(
            1,
            max(1, src.height // stride),
            max(1, src.width  // stride),
        ), resampling=rasterio.enums.Resampling.nearest).squeeze().astype(float)

        # Rebuild transform for strided read
        from rasterio.transform import from_bounds
        strided_transform = from_bounds(
            *src.bounds, data.shape[1], data.shape[0])

    rows_g, cols_g = data.shape
    log(f"⚑  GeoTIFF detected — {rows_g}×{cols_g} grid"
        + (f" (stride {stride})" if stride > 1 else ""))

    nodata_mask = (data != nodata) if nodata is not None else np.ones(data.shape, dtype=bool)
    mask = np.isfinite(data) & nodata_mask & (data != -999999)   # -999999 = CUDEM nodata
    if not np.any(mask):
        raise ValueError("GeoTIFF contains no valid data cells.")

    r_idx, c_idx = np.where(mask)
    xs_raw, ys_raw = rio_xy(strided_transform, r_idx, c_idx)
    xs_raw = np.array(xs_raw)
    ys_raw = np.array(ys_raw)
    zs     = data[mask]

    if crs and crs.is_geographic:
        x, y = project_lonlat_to_meters(xs_raw, ys_raw)
    else:
        x, y = xs_raw, ys_raw

    log(f"✓  {int(np.sum(mask)):,} valid cells loaded")
    return Survey(x, y, zs, "m")
