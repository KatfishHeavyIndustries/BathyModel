# Status

Updated with every commit, newest entry first. Testing is mostly on Linux with real
San Francisco pier, harbour and channel surveys, real NOAA files and made-up data.
It has also been run from source on Windows 10, including with a real VR BAG.
Version 1.3 models have been checked in a slicer by the owner.
**Version 1.4 was published on 2027-01-01.** Before that, the owner tried the packaged app
on a Windows PC and printed a two-tile model of Pier 45, whose tiles line up.

## Known broken now

| Problem | Planned |
|---|---|
| The published 1.4 Windows app cannot start rasterio. GeoTIFFs with several bands, 64-bit values, LERC compression or over about 179 million cells fail, and so do merges that need converting to another coordinate system | Fixed in the source; needs a new release |
| Merging `.xyz` files with lat/lon files is refused unless another file names a projected system | Not planned yet |
| Different vertical datums are questioned when merging, but not converted; files that name none are assumed to match | Not planned yet |
| `.xyz` files are assumed to share the coordinate system of the files they are merged with | Not planned yet |
| Channels only a few mm wide on the model print too shallow, because the shallowest point in each 1 mm square is kept | Not planned yet |
| A NetCDF or GeoTIFF that labels depths as heights cannot be corrected in a merge, only on its own with Z Values | Not planned yet |
| The "Large overlap" warning compares bounding boxes, so it can overstate. Pier 45 and the harbour are reported as 55% but barely overlap | Not planned yet |
| A label is only filled in automatically when the file name contains "Pier" and a number | Not planned yet |

---

## GeoTIFF errors in the Windows app (2027-01-02)

**Fixed**
- The packaged app left out `attr.validators` and `attr.converters`, which attrs 26.2.0
  loads only when asked, so PyInstaller did not see them. rasterio needs them to start.
  Every GeoTIFF went to the simpler reader, which cannot open some files. It also ignores
  scale factors, and guesses depths where a file labels all-positive values as heights.
- `try_app.py` passed because its GeoTIFFs gave the same model either way. It now also
  compares the messages, tries a three-band GeoTIFF and a NetCDF file, and stops if the
  source loads any library module that the app does not hold, merging included.

**Ran on Linux, packaged with the same library versions**
- The app from before the fix gives the reported errors for the La Jolla Canyon
  GeoTIFF and for a made-up grid of 29,697 x 24,577 cells. The new checks stop it.
- With the fix both load and are watertight. La Jolla and 11 made-up GeoTIFFs give the
  same model as the source. The large one took 45 seconds and 1.8 GB; its preview,
  from source, 43 seconds and 1.7 GB.
- Test suite: 457 passed, 3 skipped (no window library in that setup).

**Not tested:** a merge in the packaged app itself, only that it holds what one loads.
The real Central SF Bay mosaic with this build; it ran from source on Windows before.

---

## 1.4 published (2027-01-01)

- [BathyModel V1.4](https://github.com/KatfishHeavyIndustries/BathyModel/releases/tag/V1.4)
  is built from commit `59979a9`, which its tag points to.
- The owner tested the packaged app on a Windows PC and reported that all tests passed.
- The owner printed Pier 45 at 300 mm in two tiles. They line up.
- The published zip was downloaded and checked: it is intact, holds the licences, and
  holds as many files and modules as the build that passed the contents check.

---

## 1.4 phase 5: Windows app and licences (2027-01-01)

**Added**
- GitHub builds the Windows app from a clean setup with recorded library versions, checks
  what is inside it, tries it on Windows and keeps the zip for 30 days. Nothing is published.
- The zip holds `LICENSE.txt`, `NOTICE.txt` and `THIRD-PARTY-LICENSES.txt`, which is made
  from the contents of the app and links to the exact source.
- An About button. Tests that drive the window.

**Changed**
- Version 1.4. Every file now says GPL 3 or any later version, the owner's choice.
- `NOTICE.txt` permits sharing BathyModel together with Microsoft's runtime files.
- The DejaVu licence is complete, with its Arev part. README updated for 1.4.

**Ran on GitHub's Windows machine**
- The app made the same models as the source, byte for byte, from made-up `.xyz`, BAG,
  GeoTIFF (in metres and in degrees) and NOAA PDF files. Its window opened.
- Everything inside the app was accounted for: 11 Python packages and the libraries they
  bring, Python itself and Microsoft's runtime files. The zip is 99 MB.

**Ran on Linux**
- Test suite: 460 of 460 passed on Python 3.12; 3 are new and drive the window. GitHub's
  Windows and Linux runs on 3.13 passed all 460 too.

**Not tested automatically**
- The packaged app with real surveys, and its buttons. Only the source version's buttons
  are tested.

---

## 1.4 phase 4: preview (2027-01-01)

**Added**
- A Preview button: a shaded top view with the model size, total height, relief,
  exaggeration and tiles. It writes no files.
- Generate STL reuses the survey already loaded, from a preview or an earlier run, when
  the files and the settings that shape the seabed are unchanged.

**Changed**
- `pipeline.py` makes the surface and builds the model in two steps. The warnings about
  printer size now come just before building.

**Ran on Linux**
- Test suite: 457 of 457 passed on Python 3.12 and 3.13; 36 are new. They compare the
  preview with the finished STL point by point, and change every setting in turn.
- Pier 45, the harbour, Pier 45 with the harbour, CA1B22, Ems and the Apr19 channels: the
  number of tiles matches the files written. Drawing takes 1 second at most.
- Every real file and four merges are identical to the previous version.
- The window on a virtual display: previews, reuse, a merge, Cancel and a bad setting.

**Shown by it:** the Ems channel appears yellow on Auto, because the file labels its depths as
heights. The log already warned about that; Z Values set to Depths puts it right.

**Not tested:** the window on Windows.

## 1.4 phase 4: Cancel button (2027-01-01)

**Added**
- Generate STL becomes Cancel while a job runs. The job stops at its next step. In a
  batch, the models already finished are kept.

**Changed**
- Files are written under a temporary name and put in place only when the whole model is
  finished, so a stopped or failed job leaves earlier models as they were.

**Fixed**
- Two batch files with the same name overwrote each other's STL. The second is now
  numbered.
- A model was reported as failed when only the history log could not be written.
- A full disk or an STL open in another program gives a plain message.

**Ran on Linux**
- Test suite: 421 of 421 passed on Python 3.12 and 3.13; 6 are new. They stop a single,
  a tiled and a merged job at every step, and compare the output folder each time.
- The window on a virtual display: cancelling CA1B22, a batch on its third file and a
  merge, then a normal job straight after.
- The longest wait before a stop took effect would be 7 seconds for a 3.9 million point
  file, and 11 seconds for CA1B22 at 1,000 mm.

**Not tested:** the window on Windows, or an STL really open in a Windows slicer.

## 1.4 phase 3: relief in millimetres and window wording (2027-01-01)

**Added**
- Relief (mm), in the window, in presets and as `--relief`: the height from the deepest
  to the shallowest point. Blank uses Z-Height Exaggeration as before. The log gives
  the exaggeration used.
- The log suggests setting Relief when the seabed rises less than 2 mm.

**Changed**
- The file box says Survey File(s) instead of .XYZ File(s) Location.
- The README no longer says the app is not for city-scale surveys.
- Relief is measured on the finished surface, not on the file as the design had it.
  Thinning drops the deepest points, which would have left Ems 7% short
  and the Apr19 channels 15%.

**Ran on Linux**
- Test suite: 415 of 415 passed on Python 3.12 and 3.13; 14 are new.
- With Relief blank, every real file and four merges are identical to the previous version.
- Ems and the Apr19 channels at 200 and 600 mm, the channel lines, the harbour, CA1B22, and channel lines with
  the harbour, all set to 8 mm: each comes out at 8.000 mm and watertight.
- Spacing blank and at 15: the same outline for the piers, the merge check file and the
  Apr19 channels. The 3 ft harbour file loses 0.5% of its area when left blank.
- The window on a virtual display.

**Not tested:** the window on Windows.

## 1.4 phase 2: tile sizes and printer list (2027-01-01)

**Added**
- A Printer list in the Tiling section that fills in the tile size, starting on Prusa
  CORE One. Custom allows any size. The sizes come from the makers' pages.
- Tiles have a separate width and depth, and are turned sideways when that takes fewer.
- Warnings for a tile under 10 mm across, and for a model taller than the printer.

**Changed**
- Alignment pins start off, so tiles have flat edges.
- The tile size starts at 240 × 210 mm instead of 190.
- The P1S and X1C get 233 × 246 mm tiles, not the 246 × 246 in the design, because
  they cannot print the front left corner of the bed.

**Ran on Linux**
- Test suite: 401 of 401 passed on Python 3.12 and 3.13; 67 are new.
- The harbour and Pier 45 at 600 and 1,000 mm for all seven printers, Pier 45 with the
  harbour, and CA1B22 at 600 mm: every tile is watertight and fits its bed.
- The window on a virtual display: the printer list, Custom, pins, and a 4 tile model.

**Not tested:** a printed tile, or the window on Windows.

## 1.4 phase 2: adjustable model size (2027-01-01)

**Added**
- Model Size, 50 to 1,000 mm, in the window, in presets and as `--size`. The default
  is still 200. Old presets load at 200.
- The log gives the finished length, width and height, and warns when a model over
  200 mm is not being tiled.

**Changed**
- The Tiling section shows for every single file, including `.xyz`.
- Merging keeps the detail that the chosen size can show. Which survey counts as much
  coarser is always decided at 200 mm, so the size does not change which one wins.

**Fixed**
- A Z-Height Exaggeration of 0 or less is refused. A negative one turned the seabed
  upside down.

**Ran on Linux**
- Test suite: 334 of 334 passed on Python 3.12 and 3.13; 12 are new.
- At 200 mm every real file and four merges are identical to the previous version.
- Pier 45, the harbour, Pier 45 with the harbour, and channel lines with the harbour at
  50, 200, 400, 600 and 1,000 mm: all watertight, 14 seconds at most.
- CA1B22 at 1,000 mm takes 20 seconds, and with H13541 33 seconds. Both are watertight.
- The window on a virtual display: a 400 mm model, sizes out of range, and presets.

**Known:** at 50 mm the 14 pt label "Pier 45" does not fit any of these surveys. The log says so.

**Not tested:** a print at any size, or the window on Windows.

## 1.4 phase 2: survey gaps in merges (2027-01-01)

**Fixed**
- Merging with a much coarser survey filled gaps in a detailed one with false seabed.
  Each triangle is now judged by the spacing of the files its own corners come from.
  It is also kept where one of the files would have seabed on its own.

**Changed**
- The log gives the point spacing of each file instead of only the coarsest.
- The stored merge baseline was replaced on purpose: 0.4% less volume.

**Ran on Linux**
- Test suite: 322 of 322 passed on Python 3.12 and 3.13; 5 are new.
- Channel lines with the harbour: 1.3 added 275,000 sq ft of false seabed. The area
  is now the two surveys' own areas added together.
- CA1B22 with H13541: the same surface as 1.3, with no holes. Without the second rule
  it had 22.
- Pier 45 with the harbour loses 0.3% of its area and three piers with the harbour
  0.2%. Pier 27 with Pier 35 is identical. All are watertight, with the same number of
  pieces as before.
- Every single-file model is identical to the previous version.
- `bathyll.xyz`, a real longitude, latitude file of 3.9 million points: watertight,
  10 seconds, 1.8 GB. It was over a kilometre tall in 1.3.

**Known:** a gap is still filled where a coarser file has soundings in it, or would
bridge it on its own.

**Not tested:** merges of the other real BAGs, or anything on a Windows PC.

## 1.4 phase 2: latitude and longitude check (2027-01-01)

**Added**
- Text files in degrees are recognised with commas, spaces or tabs, in either column
  order, with or without a header. Positive US longitudes are taken as west, with a
  warning. Where either column could be the latitude, the log warns and takes the
  longitude first.
- Units has two new choices, Latitude, Longitude and Longitude, Latitude, in the
  window and as `--units latlon` and `lonlat`.
- The log names the coordinates of every file.
- A model taller than it is wide before exaggeration is refused.

**Changed**
- Nominal Grid Spacing starts blank. The old 15 filled a 25 m gap in a 5 m grid.

**Fixed**
- Latitude, longitude files holding negative heights came out upside down, and were
  labelled MLLW.
- Files saved with a byte order mark lost their first sounding. UTF-16 files load.
- A missing file, points on one line or at one spot, and short or damaged NOAA text
  files give a plain message, or skip the bad row, instead of a code traceback.

**Ran on Linux**
- Test suite: 317 of 317 passed on Python 3.12 and 3.13; 41 are new. Made-up
  GeoTIFF and BAG files in degrees match GDAL.
- The pier, harbour, channel line, H13541 and Ems files, and four merges: every model
  is identical to the previous version at the same spacing. With spacing blank instead
  of 15, only the 3 ft harbour file changes, by 0.5% of its area.
- The window on a virtual display: a degrees file on Auto and with each setting.

**Not tested:** a real text file in degrees other than NOAA's, the real BAGs and large
GeoTIFFs, or the window on Windows.

## 1.4 phase 1: automatic tests on Windows and Linux (2027-01-01)

**Added**
- GitHub runs the test suite on Windows and Linux for every pull request, on
  Python 3.13 (`.github/workflows/tests.yml`).

**Changed**
- The baseline tests allow a 1% difference in triangle count, because Windows
  differs by up to 0.4%. The area, volume and size checks are as strict as before.
- The program and the stored baseline numbers are unchanged.

**Ran**
- On GitHub: 276 of 276 passed on Windows and on Linux, none skipped, baseline
  tests included.

**Not tested:** the real survey files, as the program is unchanged, or a packaged
Windows app, which is phase 5.

## Vertical datum check, and a cut-off label (2026-12-29)

**Added**
- Merging files that name different vertical datums now asks first, and gives the
  measured height difference where they overlap. Heights are never converted.
- The datum is read from BAG, GeoTIFF and NetCDF files, or else from the file name.
  NOAA soundings are taken as MLLW, except on the Great Lakes.

**Fixed**
- The "Base Padding Thickness (mm):" label was cut off on Windows.

**Ran on Linux**
- Test suite: 276 of 276 passed on Python 3.12 and 3.13, baseline tests included.
- Datums read correctly from 18 real files: 12 BAGs (10 newer, 2 of version 1.4), 3
  NOAA GeoTIFFs that name NAVD88, 2 NOAA sounding files, and an EMODnet NetCDF that
  names LAT. A GeoTIFF that names none gave none.
- CA1B22 (NAVD88) with the H13541 soundings (MLLW): asked, 0.13 m apart, or 0.06 m
  at 5 m Max Resolution. A NOAA BAG with a BlueTopo GeoTIFF: asked, 0.50 m.
- The window, with the first of those: No cancelled, Yes finished.
- Four merges that are not questioned gave exactly the same files as before.

**Ran on Windows 10** (Python 3.10, from source, using a separately written version
of the same changes)
- H13541 MLLW with its ellipsoid version: asked, 32.44 m apart.
- CA1B22 with the H13541 VR BAG: asked, 0.01 m. With the soundings: asked, 0.06 m.
  In the window, No cancelled and Yes finished.
- `H13541_MB_VR_MLLW_1of1.bag`, the first real VR BAG, 76 million soundings: 96
  seconds, 7.5 GB, watertight. 25 of its 64,525 refined cells were checked against
  GDAL and all match.
- The real Central SF Bay mosaic, 29,697 x 24,577: 52 seconds, 3.3 GB, watertight.
- 4 baseline tests (feet, dense, bag, tiles) fail there, with and without these
  changes. Only triangle counts differ, by up to 0.4%.

**Not tested:** this exact code on Windows, a packaged Windows app, or the Windows
file picker.

## NetCDF files (2026-12-28)

**Added**
- `.nc` and `.nc4` depth and elevation grids, NetCDF versions 3 and 4, in the window
  and on the command line. No new libraries are needed.
- The log warns when a NetCDF holds values both above and below zero, as its label
  may be wrong.

**Fixed**
- Z Values was applied after a large GeoTIFF was reduced, so correcting the
  direction kept the deepest value in each block instead of the shallowest.

**Ran**
- `1850_ems_e3.nc` (EMODnet, 7,285 x 5,120, 16.9 million values): every value and
  position matches GDAL. 7 seconds, 0.8 GB, watertight, outline area within 1%.
- **This file is mislabelled.** It says heights, but its channels are positive, so
  they come out as ridges on Auto. With Z Values on Depths it is the right way up.
- Also watertight in 2 tiles, at 50 m Max Resolution, in the window and in the
  packaged Linux app.
- Test suite: 204 of 204 passed on Python 3.12 and 3.13. It includes files written
  by GDAL in four NetCDF variants.
- The real GeoTIFFs were run again after the shared code moved: still match GDAL.

**Not tested:** real NetCDF files from any other source, such as GEBCO.

## Offshore San Francisco GeoTIFF, a real large file (2026-12-28)

**Changed:** nothing in the code.

**Ran** on `Bathymetry_OffshoreSanFrancisco.tif` and its `.tfw` (2 m cells, 8,845 x
8,850, 43 million depths)
- 10 seconds, 0.9 GB. Watertight. The automatic reduction (3 x 3 cells) kept the
  right shallowest value in all 3,000 blocks checked, and the shallowest depth in
  the file, -0.83 m, is exact in the model. Outline area within 0.5%.
- Model minus survey: 0.14 m median, 99% under 5.1 m. The large differences are
  expected on steep slopes, as 1 mm of model is 88 m and the shallowest value wins.
- Also watertight: 4 tiles, 50 m Max Resolution, the reader without rasterio, the
  window, the packaged Linux app (rebuilt), and a merge with CA1B22 and CA1B09.
- A copy with its position tags removed gave identical points from the `.tfw` alone,
  with both readers.
- Test suite: 162 of 162 passed on Python 3.12 and 3.13.

**Not tested:** the 1 m Central SF Bay mosaic, whose image has not been supplied.

## CA1B22 and NA1B15 BAGs, and real BAG merges (2026-12-28)

**Fixed**
- Older BAGs (version 1.4) name their coordinate system differently. It was
  missed, so merging them with lat/lon files was refused.
- A sparse survey hid a detailed one: merging CA1B22 with H13541 dropped 14,713 of
  its 17,638 thinned points. Now only real soundings can win, and 14 are dropped.
- Files that name the same coordinate system no longer trigger a "may be
  incompatible" question unless they are over 50 km apart.

**Ran**
- Test suite: 162 of 162 passed on Python 3.12 and 3.13. The new tests fail on the
  previous version.
- `CA1B22_1m.bag` (2.6 million soundings, 4 s, 0.8 GB) and `NA1B15_1m.bag` (10.1
  million, 14 s, 2.6 GB): every value and position matches GDAL. Watertight,
  outline area within 0.1%. Also worked tiled and at 5 m Max Resolution.
- Merged all three BAGs, CA1B22 with H13541, and all four: watertight. Where CA1B22
  and H13541 overlap, depths agree to 0.13 m (median, 52 soundings).
- CA1B22 with a pier `.xyz`: warned that the coordinates do not match, as it should.
- The window: 2 BAGs as a batch, then a merge and a tiled merge.
- Pier and harbour merges are unchanged. The packaged app was not rebuilt.

## CA1B09 BAG, and preparing for a large mosaic (2026-12-28)

**Fixed**
- Very large GeoTIFFs ran out of memory. They are now reduced while loading,
  keeping the shallowest value.
- Choosing a `.tfw`, or a text file that is not a survey, gives a plain message
  instead of a code traceback. An image with no position is refused; it was
  modelled as a mirror image before.
- The simpler GeoTIFF reader also uses `.tfw` files.

**Ran**
- Test suite: 153 of 153 passed on Python 3.12 and 3.13.
- `CA1B09_1m.bag` (real, standard, 457,965 soundings): every value and position
  matches GDAL. Watertight, under 1 second, outline area within 0.5%. Also worked
  tiled, at 5 m Max Resolution, in the window and in the packaged Linux app.
- `CentralSFBay_DEM_Mosaic_NAVD88_1M.tfw` was supplied without its image. A made-up
  20,000 x 16,000 image using it failed at 14 GB before; now 18 seconds, 1.4 GB.

**Not tested:** the real Central SF Bay mosaic. VR BAGs of similar size are not
reduced automatically; Max Resolution limits them.

## Slough survey: false seabed over land (2026-12-28)

Tested with `Apr19_bathy_MLLW.xyz`: 2,033,399 points on a 1 m grid along a main
channel and two narrow winding ones, 6.9 km across.

**Fixed**
- The land between the channels was filled in with false seabed. The gaps were
  mistaken for track-line spacing. This was in v1.2 too. Track lines are now
  recognised from how each point's neighbours are arranged.
- A label that does not fit now gives a warning instead of printing in part.

**Ran**
- Test suite: 142 of 142 passed on Python 3.12 and 3.13. The new channel test
  fails on the previous version.
- This file: watertight, about 7 seconds, 1.4 GB of memory. The model covers
  2.12 million m2; the survey covers 2.03 million. Worked in 4 tiles, in the
  window and in the packaged Linux app.
- The channel line survey still joins up, and pier, harbour and H13541 outlines
  are unchanged.

**Known:** at 34.5 m per mm the two narrow channels lose their depth: typically
2 m too shallow. The main channel is typically within 0.2 m.

## NOAA survey H13541 test (2026-12-28)

**Changed:** files with no usable data, such as NOAA's Descriptive Report PDF, now
give a plain message instead of a code traceback.

**Ran**
- Test suite: 137 of 137 passed on Python 3.12 and 3.13.
- `H13541_Depths.txt` and `H13541_GeoImage.pdf`: 695 soundings each, identical
  watertight models. All points are in the model. Distances are within 0.3% of
  UTM. The outline was compared by eye with NOAA's image and matches.
- Split into 6 tiles: all watertight.
- `H13541_DR.pdf`: refused with the new message.
- Merging the depths file with Pier 27 is refused, as listed below.

**Known:** at the default Edge Filter of 3.0, a false strip joins a small separate
patch to the main survey. 2.5 removes it with no holes; 2.25 and below open holes.

## Channel line survey test (2026-12-28)

**Changed:** nothing in the code.

**Ran:** `SF_05_ICR_20251125_CS.xyz`, 3,390 points 15 ft apart on 59 lines about
200 ft apart.
- Alone, in 5 tiles, merged with Pier 27, in the window and in the packaged Linux
  app: all worked. Every model mesh checked was watertight.
- 98% of points are between 0.3 ft deeper and 0.9 ft shallower than surveyed.
- Between lines the surface is interpolated, not measured.

**Known:** at the default Edge Filter of 3.0, part of the unsurveyed notch where
the two branches meet is filled in. 1.5 opens most of it without making holes.

## Fixes from real pier surveys (2026-12-28)

Tested with Pier 27, 35 and 45 (15 ft), Fishermans Wharf Harbor (3 ft) and the
merge check file.

**Fixed**
- Merging Pier 45 with the harbour crashed. Phase 2 mistake: rounding made it turn
  over a flat sliver of a triangle.
- Merges could fill pier slips and gaps with false seabed. This was in v1.2 too.
  Each file's spacing is now measured before merging.
- Labels are also found in names with underscores, such as `Pier_45`.

**Ran**
- Test suite: 135 of 135 passed on Python 3.12 and 3.13. The new crash and gap
  tests fail on the previous version.
- Each file alone: watertight. v1.2 left 1,302 to 1,775 open edges on the first
  four.
- Pier surveys: every survey point is in the model at its exact depth. Harbour:
  the shallowest point is kept, and 98% of points are between 0.3 ft deeper and
  1.2 ft shallower than surveyed, because the 1 mm grid keeps the shallowest.
- Merges of 2 and 4 files: watertight. The outline area of Pier 27 + 35 equals the
  two piers separately; Pier 45 + harbour is within 1% of the merge check file.
- 12 tiled runs, 60 tiles: all watertight, within size, none overlap.
- The window (batch, merge, tiled merge, single) and the packaged Linux app
  worked.
- The survey files are not in the repo.

## Phase 5: tiles, window, fonts (2026-12-28)

**Changed**
- Tiles are cut from the finished solid, so they are watertight. Sockets are real
  holes, 0.2 mm larger than the pins, and no pin floats or hangs outside. Tiles
  stay within the tile size, pins included.
- A bad entry is refused with the field's name, and Generate stays usable.
- Choosing several files clears the 15 ft spacing if any is a metric format.
- The window fits a 768-pixel-high screen; the log shrinks if needed.
- Open Output File works on Windows, Mac and Linux code paths, and opens the
  folder for tiles.
- A batch with failures says how many failed instead of "Done".
- The label font ships with the app, so font size works on every system.
- `BathyModel.spec` builds the app: `pyinstaller BathyModel.spec`.
- Version is now 1.3 in the window and README.

**Ran**
- Test suite: 129 of 129 passed on Python 3.12 and 3.13.
- 10 tiled runs (2 made-up surveys, 3 real NOAA BAGs, 3 and 6 mm pins): all 118
  tiles watertight, within size, and none overlap when put together.
- The real window on virtual 768 and 1080 pixel screens: bad entries, tiles, Open
  Output File and a broken file behaved. Another 11 runs were as expected.
- Packaged app from `BathyModel.spec` on Linux: 3 of 3 files worked, with labels.

**Limits:** thin or narrow joints get no pins, and the log counts them. On one
real river survey that was 12 joints with 3 mm pins.

**Not tested:** Windows or Mac at all, how pins fit once printed, or tiles in a
slicer.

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
