# Status

Updated with every commit, newest entry first. Testing is on Linux, mostly with
made-up survey data; BAG and GeoTIFF have also been tested with real NOAA files.
**Nothing has been tested on Windows, with a real pier `.xyz` or a real VR BAG,
in a slicer, or in print.**

## Known broken now

| Problem | Planned |
|---|---|
| Merging `.xyz` files with lat/lon files is refused unless another file names a projected system | Not planned yet |
| Vertical datums are not checked when merging. A real NOAA BAG and GeoTIFF of the same water differ by 0.5 m, so the higher one hides the other | Not planned yet |
| `.xyz` files are assumed to share the coordinate system of the files they are merged with | Not planned yet |
| Merging a fine and a coarse survey can be logged as a "track-line survey", which loosens the edge filter | Not planned yet |
| Tiles are not watertight; "sockets" are bumps; pins can float outside the model | Phase 5 |
| A non-numeric entry leaves the Generate button disabled | Phase 5 |
| Selecting several files keeps the 15 ft spacing, even for metric files | Phase 5 |
| Window is about 950 pixels tall with every section open, too tall for small laptop screens | Phase 5 |
| Open Output File works on Windows only, and not for tiled output | Phase 5 |
| Font size is ignored where the Linux fonts are missing, so probably on Windows | Phase 5 |

---

## Phase 4: BAG and GeoTIFF loading (2026-12-28)

**Changed**
- VR BAGs load at full resolution. Previously every correctly made one fell back
  to the coarse grid.
- BAG positions are exact, taken from the corner point instead of a rounded box.
- Max Resolution works on lat/lon GeoTIFFs, leaves no holes in VR BAGs, and keeps
  the shallowest value.
- GeoTIFF: feet and height units are read from the file, and the built-in reader
  handles negative "no data" values.
- Files in different coordinate systems can be merged if one names a projected
  system.
- Fixed a phase 3 mistake: BAGs with only positive values were turned upside
  down. A real San Francisco file showed they are land.
- The build command needs `--collect-all rasterio` (see README).

**Ran**
- Test suite: 110 of 110 passed on Python 3.12 and 3.13.
- 7 real NOAA files (4 BAG, 3 GeoTIFF): every value and position matches GDAL,
  the standard reader.
- VR BAG checked against GDAL on made-up files only: matches.
- A real BAG merged with NOAA's GeoTIFF of the same water: positions line up.
  Depths agree to about 1 cm after the 0.5 m datum difference.
- A real 4.9-million-point BAG: 4 seconds, about 620 MB of memory, watertight.
- The real window on a virtual display, 11 runs including real files: as expected.
- Packaged app on Linux with the new build command: 2 real and 2 made-up files
  worked.
- Against phase 2: XYZ, NOAA and tiled output byte-identical. Some BAG and
  GeoTIFF output changed, as intended.

**Not tested:** a real VR BAG, rotated GeoTIFFs, real GeoTIFFs in feet, or the
new build command on Windows.

## Phase 3: merging, units, depth direction (2026-12-28)

**Changed**
- Lat/lon files share one origin when merged, so they land side by side.
- Feet and metre files are converted to one unit when merged.
- Merging keeps the shallowest point, and the shallowest survey wins where
  files overlap. A detailed survey is hidden where a coarser one is shallower.
- Files that cannot be lined up are refused with a clear message.
- New Units and Z Values settings, in the window and on the command line. The
  log warns when it is guessing. Both reset when new files are chosen.
- Mostly-land coastal files are judged better, but Auto can still get hilly
  ones wrong. It warns; Z Values fixes it.
- Max Resolution now applies when merging.

**Ran**
- Test suite: 87 of 87 passed on Python 3.12 and 3.13. 40 are new; merges are
  checked against a seafloor with known depths.
- Unit guess on 19 real US positions: never wrong without a warning.
- Phase 2 and phase 3 side by side: 22 single-file STLs byte-identical.
- The real window on a virtual display, 10 runs, including a refused merge:
  behaved as expected. Checked the layout in a screenshot.
- Packaged app built and run on Linux with one XYZ file: worked. This was before
  the last small window change (resetting Units and Z Values).

**Output changed on purpose** for merges only; that one baseline was replaced.

**Not tested:** merging real surveys, or very large files.

## Add STATUS.md (2026-12-28)

**Changed:** this file only. No code changes.

**Ran:** the phase 2 code again, because its last window test came before the
final edits.
- Test suite on Python 3.12 and 3.13: 47 of 47 passed on both.
- The real window on a virtual display, 8 runs (single, tiled, batch, merge,
  cancelled merge) with Edge Filter at 2.2: no errors. Untiled models were
  watertight; all 4 tiles had open edges, as expected.
- Saving and reloading Edge Filter in a preset: worked.

## Phase 2: watertight solid, thinning, edge filter (`a2d0da3`, 2026-12-28)

**Changed**
- Walls and base rebuilt so they always meet. Label and scale bar are cut with
  `manifold3d`, a new required dependency.
- Thinning keeps the true shallowest point in each cell of a single file.
- Edge Filter setting in the window and presets.
- Log reports whether each file is watertight and warns about separate pieces.
- Settings that cannot print are rejected with a message.

**Ran**
- Test suite: 47 of 47 passed on Python 3.13. On 3.12, an earlier run had 1
  failure, caused by an outdated test that was then corrected.
- 92 stress runs of generated surveys (exact grids, islands, half the points
  missing, 1 million points): all watertight. These scripts are not in the repo.
- Rendered the underside: label and scale bar read the right way round.
- Packaged app built and run on Linux with one XYZ file: worked.
- Confirmed `manifold3d` has Windows downloads for Python 3.9 and 3.13. They
  were not run.

**Output changed on purpose**, so the stored baseline numbers were replaced.

**Not tested:** merged results for correct position or depth (known wrong).

## Phase 1: split into core and interfaces (`5a0f148`, 2026-12-28)

**Changed**
- `BathyModel.py` is now only the launcher; the code is in `bathymodel/`.
- Merging moved out of the window code and loads each file once, not three times.
- First tests added. No bugs fixed, on purpose.

**Ran**
- Old and new versions side by side on every input format, tiling, merging,
  command line and window: all 33 STL files byte-identical, logs and history
  file the same. These scripts are not in the repo.
- Test suite: 17 of 17 passed on Python 3.12 and 3.13.
- Packaged app built and run on Linux: XYZ, BAG and PDF worked; GeoTIFF failed.
  The original code fails the same way.
