# Status

Updated with every commit, newest entry first. All testing so far is on Linux
with made-up survey data. **Nothing has been tested on Windows, with a real
survey file, in a slicer, or in print.**

## Known broken now

| Problem | Planned |
|---|---|
| Merging lat/lon files stacks them on top of each other | Phase 3 |
| Merging feet and metre files combines them without converting | Phase 3 |
| Merging keeps the deepest point, not the shallowest, when depths are positive | Phase 3 |
| Overlaps between merged files are not thinned | Phase 3 |
| Feet/metres detection is a guess and is wrong for some State Plane surveys | Phase 3 |
| Files that are mostly land print upside down | Phase 3 |
| VR BAG: files using the field name `index` load the coarse grid only | Phase 4 |
| Standard BAG positions come from a rounded lat/lon box, so width can be off | Phase 4 |
| Max Resolution crashes on lat/lon GeoTIFFs, is ignored when merging, and leaves holes in VR BAGs | Phase 4 |
| GeoTIFF without rasterio crashes if the "no data" value is negative | Phase 4 |
| The packaged app does not include rasterio properly, so it hits the crash above | Phase 4 |
| Tiles are not watertight; "sockets" are bumps; pins can float outside the model | Phase 5 |
| A non-numeric entry leaves the Generate button disabled | Phase 5 |
| Selecting several files keeps the 15 ft spacing, even for metric files | Phase 5 |
| Open Output File works on Windows only, and not for tiled output | Phase 5 |
| Font size is ignored where the Linux fonts are missing, so probably on Windows | Phase 5 |

---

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
