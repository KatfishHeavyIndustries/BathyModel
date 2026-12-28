# BathyModel — © Katfish Heavy Industries
# Licensed under the GNU GPL version 3; see LICENSE.
"""BAG (Bathymetric Attributed Grid) files, standard and variable resolution."""

import re
import xml.etree.ElementTree as ET

import numpy as np

from ..survey import Survey, project_lonlat_to_meters


def read_vr_bag(filepath, log=print, min_resolution_m=None):
    """
    Full Variable-Resolution BAG reader (Feature 7).
    Reconstructs all refinement sub-grids at native survey resolution.
    Falls back gracefully to supergrid for cells with no refinement data.

    min_resolution_m : if set, skip refinement cells whose native resolution
                       is finer than this value (Feature 6 integration).
    """
    try:
        import h5py
    except ImportError:
        raise ImportError(
            "h5py is required to open BAG files.\n"
            "Install it with:  pip install h5py"
        )

    with h5py.File(filepath, 'r') as f:
        vr_meta    = f['/BAG_root/varres_metadata'][:]
        vr_data    = f['/BAG_root/varres_refinements'][:]
        elev_super = f['/BAG_root/elevation'][:]
        meta_bytes = f['/BAG_root/metadata'][()]

    # Re-use supergrid reader just for its CRS/bbox parsing logic
    # by reading the metadata XML — duplicate the projection logic inline
    if hasattr(meta_bytes, 'decode'):
        meta_xml = meta_bytes.decode('utf-8', errors='replace')
    else:
        flat = meta_bytes.ravel()
        if flat.dtype.kind in ('S', 'O'):
            meta_xml = b''.join(
                v if isinstance(v, bytes) else v.encode('utf-8')
                for v in flat
            ).decode('utf-8', errors='replace')
        else:
            meta_xml = bytes(flat.tolist()).decode('utf-8', errors='replace')

    meta_xml = re.sub(r'<[?]xml[^?]*[?]>', '', meta_xml).strip()
    meta_xml = re.sub(r'\s+xmlns(?::\w+)?="[^"]*"', '', meta_xml)
    meta_xml = re.sub(r'<(\w+):', '<', meta_xml)
    meta_xml = re.sub(r'</(\w+):', '</', meta_xml)
    try:
        root = ET.fromstring(meta_xml)
    except ET.ParseError:
        root = None

    def find_text(tag):
        if root is not None:
            el = root.find('.//' + tag)
            if el is not None:
                dec = el.find('Decimal')
                txt = dec.text if dec is not None else el.text
                if txt:
                    return float(txt.strip())
        m = re.search(
            rf'<{tag}[^>]*>[ \t\n\r]*(?:<Decimal>)?[ \t\n\r]*([-0-9.]+)[ \t\n\r]*(?:</Decimal>)?[ \t\n\r]*</{tag}>',
            meta_xml)
        if m:
            return float(m.group(1))
        return None

    west  = find_text('westBoundLongitude')
    east  = find_text('eastBoundLongitude')
    south = find_text('southBoundLatitude')
    north = find_text('northBoundLatitude')

    rows_sg, cols_sg = elev_super.shape
    nodata = 1_000_000.0

    log(f"⚑  BAG format detected — Variable Resolution (VR)")

    # ── Validate varres_metadata field names before iterating ─────────────────
    # Field names are from the OGC BAG spec but vary across implementations.
    # If they don't match, fall back to supergrid and log what IS present.
    _REQUIRED_VR_FIELDS = {
        'dimensions_x', 'dimensions_y',
        'resolution_x', 'resolution_y',
        'sw_corner_x',  'sw_corner_y',
        'start_index',
    }
    _actual_fields = set(vr_meta.dtype.names) if vr_meta.dtype.names else set()
    _missing = _REQUIRED_VR_FIELDS - _actual_fields
    if _missing:
        log(f"  ⚠  VR field names don't match spec — missing: {sorted(_missing)}")
        log(f"     Present fields: {sorted(_actual_fields)}")
        log(f"     Falling back to supergrid reader")
        return read_bag_supergrid(filepath, log=log)

    # Also check varres_refinements has a 'depth' field
    if vr_data.dtype.names and 'depth' not in vr_data.dtype.names:
        log(f"  ⚠  varres_refinements has no 'depth' field — found: {vr_data.dtype.names}")
        log(f"     Falling back to supergrid reader")
        return read_bag_supergrid(filepath, log=log)

    # Estimate native resolution from first non-empty cell
    native_res_m = None
    for cell in vr_meta.ravel():
        nx, ny = int(cell['dimensions_x']), int(cell['dimensions_y'])
        if nx > 0 and ny > 0:
            native_res_m = float(min(cell['resolution_x'], cell['resolution_y']))
            break
    if native_res_m:
        log(f"✓  Supergrid: {rows_sg} × {cols_sg} cells   native resolution: {native_res_m:.1f} m")

    log("   Reading refinement layers ...")
    xs, ys, zs = [], [], []
    empty = 0
    skipped_fine = 0

    for r in range(rows_sg):
        for c in range(cols_sg):
            cell = vr_meta[r, c]
            nx, ny = int(cell['dimensions_x']), int(cell['dimensions_y'])
            if nx == 0 or ny == 0:
                empty += 1
                # Use supergrid value as fallback if valid
                sg_z = float(elev_super[r, c])
                if sg_z != nodata and np.isfinite(sg_z):
                    # Compute supergrid cell centre position from bbox
                    if all(v is not None for v in [west, east, south, north]):
                        sg_lon = west + (c + 0.5) * (east  - west)  / cols_sg
                        sg_lat = south + (r + 0.5) * (north - south) / rows_sg
                        xs.append(np.array([sg_lon]))
                        ys.append(np.array([sg_lat]))
                        zs.append(np.array([sg_z]))
                continue

            rx, ry = float(cell['resolution_x']), float(cell['resolution_y'])

            # Decimation cap (Feature 6): skip cells finer than min_resolution_m
            if min_resolution_m is not None and min(rx, ry) < min_resolution_m:
                skipped_fine += 1
                continue

            swx, swy = float(cell['sw_corner_x']), float(cell['sw_corner_y'])
            start    = int(cell['start_index'])
            n_pts    = nx * ny
            sub      = vr_data[start : start + n_pts]
            depths   = sub['depth'].reshape(ny, nx)
            gx       = np.arange(nx) * rx + swx
            gy       = np.arange(ny) * ry + swy
            gxx, gyy = np.meshgrid(gx, gy)
            mask     = depths != nodata
            xs.append(gxx[mask])
            ys.append(gyy[mask])
            zs.append(depths[mask])

    if not xs:
        raise ValueError("VR BAG: no valid soundings found in refinement layers.")

    total     = sum(len(a) for a in xs)
    non_empty = rows_sg * cols_sg - empty
    log(f"   Reconstructed: {total:,} points from {non_empty:,} non-empty cells"
        + (f" ({skipped_fine:,} fine cells skipped)" if skipped_fine else ""))

    xs_arr = np.concatenate(xs)
    ys_arr = np.concatenate(ys)
    zs_arr = np.concatenate(zs)

    # Project to metres if coordinates are geographic
    if west is not None and abs(west) <= 180:
        xs_arr, ys_arr = project_lonlat_to_meters(xs_arr, ys_arr)
    return Survey(xs_arr, ys_arr, zs_arr, "m")


def read_bag_supergrid(filepath, log=lambda _: None):
    """
    Read a BAG (Bathymetric Attributed Grid) file and return a Survey.
    Reads the supergrid elevation layer only — used for standard (non-VR) BAGs.
    VR BAGs are handled by read_vr_bag().

    Requires h5py:  pip install h5py
    """
    try:
        import h5py
    except ImportError:
        raise ImportError(
            "h5py is required to open BAG files.\n"
            "Install it with:  pip install h5py"
        )

    with h5py.File(filepath, 'r') as f:
        elev   = f['/BAG_root/elevation'][:]          # (rows, cols) float32
        meta_bytes = f['/BAG_root/metadata'][()]
        is_vr  = 'varres_refinements' in f['/BAG_root']

    # metadata can come back as bytes, ndarray of bytes, or ndarray of objects
    if hasattr(meta_bytes, 'decode'):
        meta_xml = meta_bytes.decode('utf-8', errors='replace')
    else:
        # numpy array — flatten and join
        flat = meta_bytes.ravel()
        if flat.dtype.kind in ('S', 'O'):
            meta_xml = b''.join(
                v if isinstance(v, bytes) else v.encode('utf-8')
                for v in flat
            ).decode('utf-8', errors='replace')
        else:
            meta_xml = bytes(flat.tolist()).decode('utf-8', errors='replace')

    # ── Parse bounding box from ISO 19115 XML ───────────────────────────────
    # BAG metadata XML often has an XML declaration with encoding attribute
    # and heavy namespace usage — strip both carefully before parsing
    # Remove XML declaration entirely (ET chokes on encoding= in strings)
    meta_xml = re.sub(r'<[?]xml[^?]*[?]>', '', meta_xml).strip()
    # Remove namespace declarations (xmlns:xx="..." and xmlns="...")
    meta_xml = re.sub(r'\s+xmlns(?::\w+)?="[^"]*"', '', meta_xml)
    # Remove namespace prefixes from tags: <gmd:foo> → <foo>, </gmd:foo> → </foo>
    meta_xml = re.sub(r'<(\w+):', '<', meta_xml)
    meta_xml = re.sub(r'</(\w+):', '</', meta_xml)

    try:
        root = ET.fromstring(meta_xml)
    except ET.ParseError as e:
        # Last resort: extract bounding box with regex directly from raw XML
        log(f"    XML parse warning: {e} — falling back to regex extraction")
        root = None

    def find_text(tag):
        if root is not None:
            el = root.find('.//' + tag)
            if el is not None:
                # value may be direct text or in a child <Decimal> element
                dec = el.find('Decimal')
                txt = dec.text if dec is not None else el.text
                if txt:
                    return float(txt.strip())
        # Regex fallback — handles both direct value and <Decimal> child
        # Direct:  <westBoundLongitude>-122.5</westBoundLongitude>
        # Wrapped: <westBoundLongitude><Decimal>-122.5</Decimal></westBoundLongitude>
        m = re.search(
            rf'<{tag}[^>]*>[ \t\n\r]*(?:<Decimal>)?[ \t\n\r]*([-0-9.]+)[ \t\n\r]*(?:</Decimal>)?[ \t\n\r]*</{tag}>',
            meta_xml)
        if m:
            return float(m.group(1))
        return None

    west  = find_text('westBoundLongitude')
    east  = find_text('eastBoundLongitude')
    south = find_text('southBoundLatitude')
    north = find_text('northBoundLatitude')

    if any(v is None for v in [west, east, south, north]):
        # Log a snippet of the cleaned XML to help diagnose tag names
        snippet = meta_xml[:2000].replace('\n', ' ').replace('\r', '')
        log(f"    XML snippet: {snippet}")
        raise ValueError(
            "Could not parse bounding box from BAG metadata XML. "
            f"Found: W={west} E={east} S={south} N={north}"
        )

    rows, cols = elev.shape
    nodata     = 1_000_000.0

    # Build X/Y grid from bounding box
    lons = np.linspace(west, east, cols)
    lats = np.linspace(south, north, rows)
    lon_grid, lat_grid = np.meshgrid(lons, lats)

    # Mask nodata
    mask = elev != nodata
    if not np.any(mask):
        raise ValueError("BAG elevation grid contains no valid soundings.")

    lon_pts = lon_grid[mask]
    lat_pts = lat_grid[mask]
    z_pts   = elev[mask].astype(float)

    # Determine if geographic (lat/lon) or already projected
    if abs(west) <= 180 and abs(south) <= 90:
        x, y = project_lonlat_to_meters(lon_pts, lat_pts)
        coord_unit = "m"
    else:
        x, y       = lon_pts, lat_pts
        coord_unit = "m"   # projected BAGs are always metric

    variant = "Variable Resolution (VR) — supergrid only" if is_vr else "Standard"
    log(f"⚑  BAG format detected — {variant}")
    if is_vr:
        log("    (VR refinement layers not used by supergrid reader)")
    res_x = (east - west) / cols
    res_y = (north - south) / rows
    # Approximate resolution in metres at survey centre
    R = 6_371_000.0
    res_m = np.radians(max(res_x, res_y)) * R
    log(f"✓  Supergrid: {rows} × {cols} cells   approx. resolution: {res_m:.0f} m")
    log(f"   Valid soundings: {int(np.sum(mask)):,}")

    return Survey(x, y, z_pts, coord_unit)


def read_bag(filepath, log=lambda _: None, min_resolution_m=None):
    # Check for VR refinement layers; use full VR reader if present
    try:
        import h5py
        with h5py.File(filepath, 'r') as f:
            is_vr = 'varres_refinements' in f['/BAG_root']
    except Exception:
        is_vr = False
    if is_vr:
        return read_vr_bag(filepath, log=log, min_resolution_m=min_resolution_m)
    return read_bag_supergrid(filepath, log=log)
