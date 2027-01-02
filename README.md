# BathyModel v1.4.1

**© Katfish Heavy Industries**

Bathymetric survey to 3D-printable STL converter.

Made for surveys of any extent, from a single pier to a whole bay. Choose the model
size to suit, and split large models into tiles.

---

## Contents

- [Overview](#overview)
- [What's New in v1.4.1](#whats-new-in-v141)
- [What's New in v1.4](#whats-new-in-v14)
- [What's New in v1.3](#whats-new-in-v13)
- [What's New in v1.2](#whats-new-in-v12)
- [Installation](#installation)
- [Quick Start](#quick-start)
- [Input File Formats](#input-file-formats)
- [Using the GUI](#using-the-gui)
- [Parameters](#parameters)
- [Multi-File Merge](#multi-file-merge)
- [Multi-Part Print Tiling](#multi-part-print-tiling)
- [Log Output Reference](#log-output-reference)
- [Troubleshooting](#troubleshooting)
- [File Naming Convention](#file-naming-convention)
- [Building from Source](#building-from-source)
- [License](#license)
- [Attributions](#attributions)

---

## Overview

BathyModel reads XYZ point-cloud sounding data, triangulates the seafloor
surface using a Delaunay mesh, extrudes it into a watertight solid, optionally
recesses a text label into the underside, and writes a binary STL ready for
slicing and printing.

**What it produces:**

```
┌─────────────────────────────────┐  ← seafloor surface (top)
│  shallows ↑     deeps ↓        │
│                                 │
├─────────────────────────────────┤  ← base (flat underside)
│       PIER 45  · SF BAY        │  ← recessed label
└─────────────────────────────────┘
```

Deeper areas print lower; shallower areas print higher. The 3× default
vertical exaggeration makes relief visible at print scale.

---

## What's New in v1.4.1

- **GeoTIFF fix** — the 1.4 Windows app could not open GeoTIFFs with several bands or
  over about 179 million cells, among others, or merge files in different coordinate
  systems. Now it can.

---

## What's New in v1.4

- **Model size** — choose the longest side, from 50 to 1,000 mm. Larger models show more detail.
- **Relief** — ask for a height in mm instead of an exaggeration.
- **Preview** — see the model and where its tiles are cut before anything is written.
- **Cancel** — stop a job without leaving half-written files.
- **Printers** — tile sizes for common printers, or type your own.
- **Latitude and longitude** — text files in degrees load like any other.
- **Merging** — gaps between surveys stay open instead of being filled with false seabed.
- **Licences** — the licences of everything in the app come with the download.

---

## What's New in v1.3

Version 1.3 was not released on its own; its changes are part of 1.4.


- **Watertight models** — every STL, tiles included, is checked before it is written and should slice without repair.
- **Shoals are kept** — thinning and Max Resolution always keep the shallowest point.
- **Tiles that fit together** — pins and matching sockets with clearance, placed only where there is room.
- **BAG and GeoTIFF** — VR BAGs load at full resolution, BAG positions are exact, and units are read from the file.
- **NetCDF** (`.nc`) — depth and elevation grids such as EMODnet and GEBCO.
- **Merging** — feet and metres, and different coordinate systems, are converted to match.
- **Units, Z Values and Edge Filter** — new settings for when the automatic guess is wrong.

---

## What's New in v1.2

### New input formats
- **GeoTIFF** (`.tif` / `.tiff`) — reads NOAA/USGS gridded bathymetry including CUDEM tiles. Uses rasterio when installed; falls back to a built-in PIL reader for standard projected files.
- **Variable-Resolution BAG** — full native-resolution reconstruction of VR refinement layers, replacing the coarse supergrid-only read of v1.1. A 29 m supergrid BAG may now load at 2 m native resolution.

### New output features
- **Scale bar** — a physical scale bar with end ticks and a distance label is embossed into the base alongside the text label, making the printed model self-documenting.
- **Multi-part tiling** — models larger than the print bed are automatically split into interlocking tiles with hemispherical alignment pins and sockets.

### Workflow improvements
- **Parameter presets** — save and reload named parameter sets (Z-exag, base thickness, recess depth, font size, spacing) across sessions.
- **Processing history log** — every successful run is appended to `BathyModel_history.log` next to the exe with timestamp, inputs, parameters, and triangle count.
- **Max Resolution control** — cap the point density loaded from large BAG or GeoTIFF files to limit memory and processing time.

### Input robustness
- **CSV header tolerance** — files with a text header row load cleanly without errors.
- **Variable column count** — files with 4 or 5 columns (e.g. MBES exports with uncertainty or intensity columns) load correctly; only X, Y, Z are used.
- **Metric XYZ detection** — UTM-projected XYZ files are now correctly identified as metres rather than feet, fixing scale bar labels and scale readout for MBES exports.
- **Mixed-resolution merge** — the edge filter now reliably preserves triangles from coarser secondary surveys when merging files with very different point spacings.
- **Merge overlap warning** — a warning is logged when two surveys overlap by more than 20% of the smaller survey's footprint, flagging likely same-area time-series merges.

---

## Installation

### Distributed executable (recommended)

1. Download `BathyModel-1.4.1-windows.zip` from the
   [Releases page](https://github.com/KatfishHeavyIndustries/BathyModel/releases)
2. Right-click it, choose **Extract All…**, and pick a folder you can write to, e.g.
   `F:\BathyModel\`. Do not run the app from inside the zip.
3. Run `BathyModel.exe`. It takes several seconds to open.

Windows may say it protected your PC, because the app is not signed. Choose
**More info**, then **Run anyway**, if you downloaded it from the page above.

The app keeps your surveys in `XYZ Files` and your models in `STL Files`, next to
`BathyModel.exe`. It makes both folders when they are first needed.

No Python installation required.

### Running from source

**Requirements:** Python 3.12 or later. The app is built with 3.13.

```
pip install -r requirements.txt
```

rasterio is optional — GeoTIFF files will load via the built-in PIL fallback
reader if rasterio is not installed, with full CRS support available when it is.

**Run:**

```
python BathyModel.py
```

**Command line** (one file; spacing and options are optional):

```
python BathyModel.py survey.xyz "Label" output.stl 15 --units ft --z-values depth --size 200 --relief 15
```

---

## Quick Start

1. Launch `BathyModel.exe`
2. Click **Browse…** next to *Survey File(s)* and select your survey file
   — `.xyz`, `.txt`, `.pdf`, `.bag`, `.tif`/`.tiff` and `.nc` are all accepted
3. The Label and STL output path auto-fill from the filename
4. Adjust parameters if needed (defaults work well for 15 ft grid files)
5. Click **Generate STL ▶**
6. When complete, click **Open Output File** to preview in your STL viewer

---

## Input File Formats

BathyModel accepts four file types. All format detection is automatic — just
browse to the file and BathyModel handles the rest.

### Standard XYZ  (`.xyz`)

Tab-, space-, or comma-delimited, at least three columns:

```
X           Y           Z
1234567.89  456789.01   -12.5
1234568.12  456789.45   -13.1
```

**Header rows** — files with a text header row are handled automatically.
BathyModel detects non-numeric first lines and skips them:
```
  Skipped header row
```

**Extra columns** — files with 4 or 5 columns (point ID, uncertainty, intensity,
etc.) load correctly. Only the first three columns (X, Y, Z) are used:
```
  4-column file — using first 3 (X, Y, Z), ignoring extra columns
```

**Coordinate units** — `.xyz` files do not say whether they are in feet or
metres, so BathyModel guesses from the size of the coordinates. Some State Plane
feet and metre ranges look alike, so when the guess is not certain the log says
so:

```
  Detected survey-feet coordinates
  ⚠  The file does not state its units and feet is a guess. If the scale looks wrong, set Units.
```

For a single file this only affects the scale readout and scale bar. For a merge
it affects where the files land, so set **Units** if you know them.

**Latitude and longitude** — text files in decimal degrees are recognised with
commas, spaces or tabs, in either column order, with west as negative or from 0 to
360. A header that names the columns, such as `lat` and `lon`, is used, and the
columns can then be anywhere in the file. Depths are taken as metres:
```
  Detected Longitude, Latitude in degrees
  Depths or heights are taken as metres
```
Coordinates with fewer than four decimal places are not recognised on their own.
If either column could be the latitude, as in much of Europe, the log warns and
takes the longitude first. Positive longitudes that fit the United States are taken
as west, also with a warning. To settle either, set **Units** to
**Latitude, Longitude** or **Longitude, Latitude**, in the order of the file's
columns; the numbers are then used exactly as written.

A model taller than it is wide before exaggeration is refused, as its coordinates
have been misread.

**Depth direction** — Z may be depths (positive down) or elevations (positive
up). If every value has the same sign the direction is clear. Coastal files with
both are judged on where most and the largest values lie, and the log warns if
that is a guess. If the model is upside down, set **Z Values**. BAG, GeoTIFF and
NOAA files state their direction, so they do not need it.

### NOAA GeoImage TXT  (`.txt`)

Comma-delimited, three columns, no header:

```
latitude,longitude,depth
37.864517,-122.399565,14.78
37.854329,-122.399506,20.12
```

Depths are in metres, positive downward. If the values are negative, they are
taken as heights. BathyModel automatically detects the
NOAA format from the coordinate ranges, swaps columns to the expected order,
and projects decimal degrees to metres using an equirectangular approximation
centred on the survey (accurate to within 0.1% for facility-scale areas).

The log confirms detection and conversion:

```
⚑  NOAA GeoImage format detected (lat, lon, depth — comma-delimited)
✓  Converted: columns remapped (lon, lat, depth), to be projected to metres
```

Leave Nominal Grid Spacing blank for these files, since the spacing is in metres.

### NOAA GeoImage PDF  (`.pdf`)

NOAA distributes hydrographic surveys as GeoImage PDFs with the sounding
data embedded as an attachment (`H#####_Depths.txt`). BathyModel extracts
the attachment automatically — you do not need to open the PDF or save the
file separately.

```
⚑  PDF detected — extracting embedded sounding file ...
✓  Extracted: H13541_Depths.txt
✓  Converted: columns remapped (lon, lat, depth), to be projected to metres
```

**Note:** PDF support requires the `pypdf` library, included in the distributed
exe. If running from source: `pip install pypdf`

**Note:** The sounding data embedded in a GeoImage PDF is a coarse reduced
dataset (typically 200m+ point spacing). For full-resolution data, download
the BAG file from NOAA's National Centers for Environmental Information:
https://www.ncei.noaa.gov/maps/bathymetry/

### BAG — Bathymetric Attributed Grid  (`.bag`)

NOAA's standard format for gridded multibeam survey products. BAG files
contain a regular elevation grid at the survey's native resolution and are
significantly higher quality than the sounding data embedded in GeoImage PDFs.

**Position** comes from the exact corner point and cell size in the file, in its
own coordinate system. If a file has only a rounded lat/lon bounding box, that
is used instead and the log says the result is approximate.

**Variable Resolution (VR) BAGs** — modern NOAA surveys often store finer grids
inside each cell of a coarse one. BathyModel reads all of them, and uses the
coarse value where a cell has no finer data:

```
⚑  BAG format detected — Variable Resolution (VR)
✓  Grid: 512 × 512 cells of 64.0 m
   89,241 refined cells, resolution 1 – 16 m
```

If the refinement layers cannot be read, the log says so and the coarse grid is
used.

**Max Resolution** — for very large files, set this in Parameters to limit memory
use. Only the shallowest sounding is kept in each square of that size, so shoals
are never lost.

**Heights** — BAG values are elevations by definition. A file with only positive
values is land above the vertical datum, and is treated as such.

**Where to get BAG files:**
https://www.ncei.noaa.gov/maps/bathymetry/

**Note:** BAG support requires the `h5py` library, included in the distributed
exe. If running from source: `pip install h5py`

The Nominal Grid Spacing field is cleared automatically when a `.bag` file
is selected.

### GeoTIFF  (`.tif` / `.tiff`)

NOAA and USGS distribute gridded bathymetry as GeoTIFF, including the
Continuously Updated Digital Elevation Model (CUDEM) which covers the entire
US coastal zone at 1/9 arc-second (~3 m) resolution.

```
⚑  GeoTIFF detected — 14400×7200 grid
✓  12,847,203 valid cells loaded
```

Lat/lon files are projected to metres. Feet and metres are read from the file,
and heights are converted if their unit differs from the coordinates.

Values are heights if the file says so or any of them are negative. If every
value is positive and the file does not say, they are treated as depths and the
log warns; set **Z Values** to Elevations if that is wrong.

**Max Resolution** keeps the shallowest value from each block of cells. It is in
metres for every file, including lat/lon ones.

**Large files** — grids over 16 million cells are reduced while loading, keeping
the shallowest value, because the model could not show the extra detail.

**World files** — if the image came with a `.tfw`, keep it in the same folder with
the same name, and choose the `.tif`.

**rasterio** — recommended (`pip install rasterio`). Without it, a simpler
built-in reader handles north-up GeoTIFFs, but cannot read rotated grids or
merge files in different coordinate systems.

The Nominal Grid Spacing field is cleared automatically when a `.tif` or
`.tiff` file is selected.

### NetCDF  (`.nc` / `.nc4`)

Used for regional and world grids such as EMODnet and GEBCO. Both the older
NetCDF-3 and the newer NetCDF-4 formats are read.

```
⚑  NetCDF detected — 7285×5120 grid
✓  4,230,497 valid cells loaded
```

The file must hold a grid of depths or elevations with a list of X and Y (or
longitude and latitude) values along its sides. If it holds several grids, the
main one is used and the log names the others. Large files and **Max Resolution**
work as they do for GeoTIFF.

**Check which way up it is.** Some files label depths as heights, which turns
channels into ridges. When values run both above and below zero, the log shows a
warning. If the model is upside down, set **Z Values** to Depths and run it again.

**Not supported:** curved grids, lists of separate points, and grids that change
over time.

---

## Using the GUI

### Input section

**Survey File(s)** — browse to one or more survey files. Accepts
`.xyz`, `.txt`, `.pdf`, `.bag`, `.tif`, `.tiff`, and `.nc`. Multi-select is
supported for batch or merge processing.

**Nominal Grid Spacing** — the survey's point spacing in the file's
coordinate units (feet for State Plane surveys, metres for UTM/BAG/GeoTIFF).
Starts blank, so it is estimated from the data. Cleared automatically for NOAA `.txt`, `.pdf`,
`.bag`, `.tif`, `.tiff`, and `.nc` files. Used to set the maximum triangle edge
length filter; too small causes holes at survey boundaries, too large allows
phantom triangles spanning gaps.

**Units** and **Z Values** — leave on Auto unless the log warns that it is
guessing. Units applies to text files only, and can also say that the columns are
latitude and longitude. Both go back to Auto when you
choose new files.

**Multi-file mode** — appears automatically when more than one file is
selected. See [Multi-File Merge](#multi-file-merge) below.

### Parameters section

| Parameter | Default | Description |
|---|---|---|
| Preset | — | Load or save a named parameter set. See below. |
| Model Size (mm) | 200 | Longest side of the finished model, 50 to 1,000. A larger model shows more detail. See [Model size](#model-size). |
| Z-Height Exaggeration | 3.0 | Vertical scale multiplier. Increase for very flat surveys. |
| Relief (mm) | blank | Height from the deepest to the shallowest point. Blank = use Z-Height Exaggeration. See [Relief](#relief). |
| Base Padding Thickness (mm) | 5.0 | Thickness of the flat base below the deepest point. |
| Edge Filter | 3.0 | Longest triangle edge allowed, as a multiple of point spacing. See [Edge filter](#edge-filter). |
| Max Resolution (m) | blank | Cap point density for large BAG/GeoTIFF/NetCDF files. Blank = full resolution. Recommend 4–8 for very large VR BAGs. |

**Presets** — the Preset row lets you save the current parameter values under
a name and reload them in future sessions. Save prompts for a name; Delete
confirms before removing. Preset values cover model size, Z-exag, relief, base thickness, edge
filter, recess depth, font size, and spacing — not label text, which is survey-specific.
Presets saved before version 1.4 load at 200 mm with
Relief blank.

### Label section

| Parameter | Default | Description |
|---|---|---|
| Label Text | (from filename) | Text recessed into the bottom face. Leave blank for a flat base. |
| Font Size (pt) | 14 | Rendered using DejaVu Sans Bold, which is included. |
| Text Recess Depth (mm) | 1.5 | Depth of the recessed label into the base. Must be less than the base thickness. |
| Emboss scale bar on base | ✓ on | Adds a physical scale bar with distance label to the opposite end of the base from the label text. |

### Tiling section

Appears when one file is selected, of any type, or when Merge mode is active. See [Multi-Part Print Tiling](#multi-part-print-tiling) for details.

### Output section

**.STL File(s) Output Location** — auto-fills with the survey filename in the
`STL Files\` folder. In batch mode this field is locked; files are named
automatically from each input filename. If two inputs share a
name, the second is numbered, such as `Pier (2).stl`.

### Buttons

**Preview** — shows the model from above before anything is written. Blue is deep and
yellow is shallow, so an upside-down survey is easy to spot. It lists the model size,
total height, relief, exaggeration and number of tiles, and draws where tiles are cut.
Not available when several files are made into separate models. If you then press
Generate STL without changing the files or anything that shapes the seabed, the survey
is not loaded again.

**Generate STL ▶** — starts processing. The button is disabled during the run.
Multiple files run sequentially in a background thread; the GUI stays responsive.

**Cancel** — takes the place of Generate STL while a job runs. The job stops at its next
step, which can take a few seconds on a large file. A stopped model leaves your STL
folder as it was, and any earlier file of the same name is untouched. In a batch,
Cancel stops the rest and keeps the models already finished.

**About** — the version, the licence and where to find the source code.

**Open Output File** — opens the most recently completed STL in the system's
default viewer (e.g. Windows 3D Viewer, PrusaSlicer, Bambu Studio). For a
tiled model it opens the folder holding the tiles. Enabled after a successful run.

---

## Parameters

### Model size

Model Size sets the longest side of the finished model, from 50 to 1,000 mm. The
other side and the height above the base follow in proportion, so a model twice as
long also has relief twice as tall. The log gives the finished length, width and height:

```
  Size      : 400.0 × 305.5 × 43.5 mm, base included
```

The app keeps the shallowest sounding in each 1 mm of the model, so a larger model
shows more of a dense survey. It cannot add detail a survey does not have: Pier 45, at
15 ft spacing, looks the same at every size from 200 mm up.

Label text keeps its size in points. On a small model it may not fit, and the log
says so.

If the model is larger than your printer, turn on
[Split into tiles](#multi-part-print-tiling). The log warns when a model over 200 mm
is not being tiled.

### Vertical exaggeration

The default 3× exaggeration suits most harbour and pier surveys at 200mm print
size. As a guide:

- Flat anchorage/approach surveys: try 6×–10×
- Active scour zones (e.g. under ferry ramps): 2×–3×
- Structural surveys with large relief: 1×–2×

### Relief

Instead of guessing an exaggeration, type the height you want from the deepest to the
shallowest point of the model. The base is added below it: 8 mm of relief on a 5 mm
base makes a model 13 mm tall. The log gives the exaggeration that was used.

Relief stays the same when Model Size changes, where a fixed exaggeration would make a
larger model taller. The log suggests setting it when the seabed rises less than 2 mm.

### Edge filter

Triangles with an edge longer than this multiple of the point spacing are
removed. This stops the model bridging gaps such as piers and slips.

- **3.0** (default): keeps the outline intact on most surveys
- **2.0–2.5**: tighter outline; try this if the model has flat fins or skirts
- **Below 2.0**: likely to punch holes in anything but a perfect grid
- **Above 4.0**: gaps start to be bridged

If the log warns that the model has several separate pieces, the filter may be
too low for the survey.

### Auto-thinning

If the survey point spacing is finer than the 1mm model grid,
BathyModel automatically thins the point cloud using a shoal-bias grid filter
(keeping the shallowest point per cell). This is logged when it occurs:

```
Auto-thinning: spacing 0.312mm < 1.0mm — thinning to 1.0mm grid (shoal bias)
12,450 → 3,891 points after thinning
```

### Mixed-resolution merges

When merging surveys with different point spacings (e.g. a 15 ft facility survey
with a 3 ft MBES survey), each file's own spacing is measured first. The edge
filter then judges each triangle by the spacing of the files its own corners come
from, so a coarse survey does not fill the gaps in a detailed one:

```
  Point spacing of each file: 15.0, 3.6 ft
```

A gap in one file is still filled where another file has soundings or would have
seabed on its own.

If you see unexpected holes in a merged model, increase Edge Filter.

---

## Multi-File Merge

When two or more files are selected, a **Multi-file mode** toggle appears in
the Input section with two options:

**Process as separate files** — the original batch behaviour. Each file is
processed independently and produces its own STL in `STL Files\`.

**Merge into single model** — all selected files are concatenated into a
single point cloud and processed as one job, producing one STL. The Label and
output path fields re-enable so you can set them for the merged result. The
output filename defaults to `<first_file>_merged.stl`. The Tiling section
also becomes available in merge mode.

### When to use merge

Merge is intended for complementary surveys of the same geographic area. The
files must share a coordinate system:

| Files | Result |
|---|---|
| All latitude/longitude (NOAA `.txt`, `.pdf`, lat/lon `.tif`) | Lined up on a shared origin |
| Any mix where at least one file names its projected system (most `.bag` and `.tif`) | Converted to that system. Needs rasterio |
| `.xyz` files in the same State Plane or UTM zone | Lined up directly; feet and metres are converted to the first file's unit |
| `.xyz` files with lat/lon files only | Refused, with the files listed |

An `.xyz` file never says which system it uses, so it is assumed to match the
others. Check that it does.

To combine a port authority State Plane survey with NOAA lat/lon data, convert
one of them first in GIS software.

### Where surveys overlap

The shallowest survey wins. A point is dropped if it lies below another survey's
surface at that position, and each survey keeps its own resolution.

If one survey's points are more than three times farther apart than the other's,
only its actual soundings can win, not the ground between them. A shallow
sounding is still kept, but a sparse chart survey no longer hides a detailed one.

### Overlap warning

When the overlap between two surveys exceeds 20% of the smaller survey's area,
BathyModel warns that the surveys may be from different time periods of the
same location rather than adjacent areas:

```
  ⚠  Large overlap detected between files 1 and 2 (55% of smaller survey)
     Shoal bias applied in overlap zone — if surveys are from
     different time periods, consider processing separately
```

Shoal bias means the shallowest sounding wins in any overlap zone, which is
correct for adjacent surveys but may blend time-series data in unexpected ways.

### Coordinate compatibility check

Before merging, BathyModel checks that each file overlaps another one or lies
within 5,000 units (feet or metres) of it. If any file appears to be
from a different geographic area or coordinate system, a warning dialog appears:

```
Coordinate compatibility check failed:
File 2 coordinates appear incompatible — X gap: 42,310, Y gap: 0.
Files may be in different coordinate systems or areas.
Proceed anyway?
```

You can proceed or cancel. Proceeding with incompatible coordinates will
produce a distorted or empty model.

### Vertical datum check

Surveys measured from different vertical datums, such as MLLW and NAVD88, can
show a false step where they meet, and the higher one hides the other where they
overlap. NOAA BAG and BlueTopo GeoTIFF files often differ this way.

BathyModel reads the datum from the file, or failing that from the file name
(`Apr19_bathy_MLLW.xyz`). NOAA `.txt` and `.pdf` soundings are taken as MLLW,
except on the Great Lakes. If two datums differ, it asks before merging:

```
These files use different vertical datums:
  NAVD88: CA1B22_1m.bag
  MLLW: H13541_Depths.txt
Where they overlap, H13541_Depths.txt is 0.13 m higher than CA1B22_1m.bag.
```

The difference is measured from soundings that lie close together, and is left
out if there are too few. Heights are never converted. To convert them, use
NOAA's free [VDatum](https://vdatum.noaa.gov) tool before merging.

A file that names no datum is assumed to match the others, and the log says so.

### Merge log output

```
Merging 2 files:
  [1] AEW_20240628_POSF_FishermansWharf_3x3_depth.xyz  (122,292 pts)
  [2] CDIM_20250219_POSF_Pier45_15x15_ShoalBias.xyz  (2,879 pts)
  Coordinate check: compatible
  [1] thinned: 122,292 → ... pts
  Overlap: ... deeper points dropped where surveys overlap
  Combined: ... points

Loading <2-file merge> ...
  ... points   Elevation -59.60 to -0.01 ft
  ...
```

---

## Multi-Part Print Tiling

For surveys whose model footprint exceeds the print bed size, BathyModel can
automatically split the output into interlocking tiles. The Tiling section
appears in the GUI when one file is selected, and whenever Merge mode is active.

### How it works

The model is cut into a grid of equal tiles, each within the tile width and depth. If
turning the tiles sideways takes fewer of them, the log says to turn each one a
quarter turn on the bed.

Tiles have plain, flat edges, so they sit side by side. Nothing holds them together:
use glue or a backing board for a display piece. To add connectors, tick Alignment
pins, or export the model in one piece and cut it in your slicer.

With Alignment pins on, each joint gets up to two half-ball pins on one tile and
matching sockets in the next. Sockets are 0.2 mm larger all round so printed parts
fit. A joint that is too thin or too short for a pin is left plain, and the log says
how many were. A smaller pin diameter or thicker base helps.

The log warns about any tile under 10 mm across, which can happen where a cut just
clips the edge of a survey. Changing Model Size or the tile size a little moves the
cuts. It also warns when the model is taller than the chosen printer can print.

Each tile is written as a separate STL:

```
survey_merged_tile_1_1.stl
survey_merged_tile_1_2.stl
```

### Tiling options

| Option | Default | Description |
|---|---|---|
| Split into tiles | off | Enable tiling. If the model fits within one tile, a single file is written. |
| Printer | Prusa CORE One | Fills in the tile size. Choose Custom to type your own. |
| Tile width, Tile depth (mm) | 240 × 210 | Largest tile, pins included. At least 20 each. |
| Alignment pins | off | Add half-ball pins and sockets where tiles meet. |
| Pin diameter (mm) | 3.0 | Up to 10. The joint must be at least 1.6 mm thicker than the pin. |

### Printers

Each tile size leaves 5 mm clear at the edges of the bed.

| Printer | Build volume (mm) | Tile size (mm) |
|---|---|---|
| Prusa CORE One | 250 × 220 × 270 | 240 × 210 |
| Prusa CORE One L | 300 × 300 × 330 | 290 × 290 |
| Prusa MK4S | 250 × 210 × 220 | 240 × 200 |
| Bambu Lab P1S or X1C | 256 × 256 × 256 | 233 × 246 |
| Bambu Lab A1 | 256 × 256 × 256 | 246 × 246 |
| Bambu Lab A1 mini | 180 × 180 × 180 | 170 × 170 |
| Creality Ender-3 V3 | 220 × 220 × 250 | 210 × 210 |

The P1S and X1C cannot print the front left 18 × 28 mm of their beds, so their tiles
are narrower. Place a full-size tile against the right of the bed.

---

## Log Output Reference

A typical successful run produces output like this:

```
Loading CDIM_20260204_POSF_Pier35_15x15_Depth_ShoalBias.xyz ...
  Detected survey-feet coordinates
  2,879 points   Elevation -29.30 to -0.01 ft
  Footprint : 121.0 × 200.0 mm
  Scale     : 1 mm = 47.2 ft  (1 : 566)
  Z range   : 5.0 – 8.7 mm  (×3.0 exaggeration)
  Size      : 121.0 × 200.0 × 8.7 mm, base included
Triangulating 2,879 points ...
  7,241 → 6,903 triangles after filter
Building solid ...
  Label 'Pier 35 · SF Bay' — 128×14 cells at 14pt
  Placed 1251/1251 pixels inside footprint
  Scale bar: 1000 ft  (21.2 mm)
Writing STL Files\CDIM_20260204_POSF_Pier35_15x15_Depth_ShoalBias.stl ...
  Mesh check: watertight

✓  CDIM_20260204_POSF_Pier35_15x15_Depth_ShoalBias.stl  (28,902 triangles)
```

**Scale line** — reports the real-world distance per mm of model and the
dimensionless ratio. Unit is `ft` for State Plane feet files and `m` for
metric and NOAA-projected data.

**Scale bar** — the chosen distance and bar width in mm are logged. The bar
appears on the opposite end of the base from the label text.

**Separate pieces** — shown when the edge filter leaves the model in more than
one part. This is normal for surveys with islands of data; otherwise increase
Edge Filter:

```
  ⚠  Model has 5 separate pieces — if that is unexpected, increase Edge Filter
```

**Mesh check** — every edge of the file is checked before it is written.
`watertight` means it should slice without repair. Tiled output is checked
tile by tile.

**Track-line survey detected** — shown when the points lie in separate rows, such
as cross-sections, instead of a grid. The edge filter then uses the distance
between the lines so the surface joins up:

```
  Track-line survey detected — lines about 200 ft apart
```

**Point spacing of each file** — shown for merged files, in the order they were
chosen. The edge filter is based on these.

**GeoTIFF log example:**

```
Loading Chandeleur_Islands_CUDEM_1m.tif ...
⚑  GeoTIFF detected — 14400×7200 grid
✓  12,847,203 valid cells loaded
```

---

## Troubleshooting

**Holes or missing areas in the model**

The edge-length filter is trimming too aggressively. Try setting the Nominal
Grid Spacing to the coarser survey's point spacing, or leave it blank to
auto-estimate. For mixed-resolution merges (e.g. a 15 ft survey merged with a
3 ft survey), blank spacing is usually best — BathyModel detects the bimodal
distribution automatically. If holes persist, check that the Nominal Grid
Spacing field wasn't left at a foot-based value (e.g. 15) after loading a
metric BAG or GeoTIFF, which auto-clears the field.

**Large triangular fins extending beyond the survey boundary**

The edge filter is too permissive. Reduce Nominal Grid Spacing, or lower
Edge Filter from 3.0 to about 2.0.

**Very flat model with no visible relief**

Increase Z-Height Exaggeration. Harbour surveys often need 6×–15× to show
meaningful relief at 200mm scale. Coarse BAG data will
also appear smoother than a high-resolution pier survey — this is a data
resolution limitation, not a BathyModel issue.

**Label is missing or only partially visible**

The label placement algorithm finds the widest horizontal band inside the
survey footprint. On very irregular shapes the best available band may be
narrow. Try a shorter label string or reduce Font Size.

**Scale bar is misplaced or missing**

The scale bar is placed at the opposite end of the base from the label text.
If the survey footprint is very narrow or irregular at both ends, the bar may
not fit and will be silently omitted.

**Application appears to hang at "Triangulating..."**

This is normal for large files. A survey with 100,000+ points will take
several minutes at this step. VR BAG files at native resolution can have
millions of points — use Max Resolution to reduce the load if needed. The GUI
remains responsive throughout.

**NOAA PDF: "This PDF has no soundings attached"**

Only GeoImage PDFs contain the `H#####_Depths.txt` soundings. Charts and
Descriptive Reports (`H#####_DR.pdf`) do not.

**BAG: "Could not find the survey's position"**

The file has neither a corner point nor a bounding box. Please report the survey
number so the reader can be updated.

**BAG: "Refinement layers not readable"**

The file's fine grids use an unknown layout, so only the coarse grid was used.
Please report the survey number and the fields listed as missing.

**BAG: h5py ImportError**

Run `pip install h5py` then rebuild the exe with PyInstaller.

**GeoTIFF: "rasterio is not available"**

The simpler built-in reader was used. That is fine for most files. Install
rasterio for rotated grids, for images with several bands, and for merging
different coordinate systems. The 1.4 Windows app always says this, because
part of what rasterio needs was left out of it by mistake. Version 1.4.1 fixes that.

**GeoTIFF: "missing geotransform tags"**

The TIFF file lacks standard geotransform metadata (tags 33550/33922). This
can happen with non-geographic TIFFs or exports from some tools. Install
rasterio for broader format compatibility.

**Scale bar shows wrong units (ft instead of m)**

The file does not state its units and the guess was wrong. Set **Units** to
Metres or Feet and run again.

**Model is upside down**

Set **Z Values** to Depths or Elevations and run again.

**Coordinate compatibility warning on merge**

The selected files may be from different areas or in different coordinate
systems. Verify that all files cover the same geographic region, and that
**Units** is right for any `.xyz` files.

**"These files use different vertical datums" on merge**

The surveys measure height from different zeros. If the difference shown is small
for your model, choose Yes. Otherwise convert one with NOAA's VDatum first. See
[Vertical datum check](#vertical-datum-check).

**"These files cannot be lined up"**

See [When to use merge](#when-to-use-merge).

---

## File Naming Convention

Survey files from NOAA and port authorities typically encode useful metadata:

```
CDIM_20260204_POSF_Pier35_15x15_Depth_ShoalBias.xyz
      ↑ date   ↑ project  ↑ pier  ↑ grid   ↑ depth type
```

BathyModel uses the filename stem as the default label and output name, so
keeping descriptive filenames in `XYZ Files\` will produce descriptive STL
names in `STL Files\` automatically.

---

## Building from Source

**Dependencies:**

`requirements.txt` lists what BathyModel needs, at the exact versions the released app
is built and tested with:

```
pip install -r requirements.txt
```

**Source layout:**

`BathyModel.py` is only the launcher. The code is in the `bathymodel\` folder,
which must stay next to it:

| File | Purpose |
|---|---|
| `config.py` | Model settings and defaults |
| `readers\` | One reader per file format |
| `survey.py`, `interpret.py` | Point cloud; feet or metres, depths or elevations |
| `merge.py`, `datum.py` | Multi-file merge; vertical datum names |
| `surface.py`, `solid.py`, `markings.py`, `tiling.py` | Model geometry |
| `export.py` | STL writing |
| `pipeline.py` | Runs the steps in order; no interface code |
| `preview.py` | The picture and figures in the Preview window |
| `cli.py`, `gui.py` | Command line and window |

**Tests:**

```
pip install pytest
python -m pytest
```

**Windows app:**

GitHub builds the app for every pull request and every change to `main`, tries it on
Windows, and keeps the zip with the run for 30 days. It does not publish a release.

To build it yourself on Windows, use a new, empty environment. Anything else installed
there can end up inside the app.

```
python -m venv build-env
build-env\Scripts\pip install -r requirements-build.txt
build-env\Scripts\pyinstaller BathyModel.spec
build-env\Scripts\python release\package.py
build-env\Scripts\python release\try_app.py dist\BathyModel-1.4.1-windows.zip
```

`package.py` lists what is inside `dist\BathyModel.exe`, stops if anything is not
accounted for, and makes the zip with the licences. When you change a version in
`requirements.txt`, check the library versions named in `package.py` too.
`try_app.py` makes models with the app, compares them and its messages with the same
models made from source, and checks that no library module the source loads is missing.

---

## License

BathyModel — Copyright (C) 2026 Katfish Heavy Industries

This program is free software: you can redistribute it and/or modify it under
the terms of the GNU General Public License as published by the Free Software
Foundation, either version 3 of the License, or (at your option) any later version.

This program is distributed in the hope that it will be useful, but WITHOUT
ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS
FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.

`NOTICE.txt` adds one permission: BathyModel may be shared together with Microsoft's
Visual C++ and C runtime files, which the Windows app needs.

https://www.gnu.org/licenses/gpl-3.0.en.html

---

## Attributions

BathyModel is built on the following open-source software. The Windows download has
the full licences, and the smaller libraries not named here, in
`THIRD-PARTY-LICENSES.txt`.

**Python** — Python Software Foundation
PSF License — https://www.python.org

**Tcl/Tk** — Regents of the University of California, Sun Microsystems and others
Tcl/Tk License — https://www.tcl-lang.org

**PyInstaller** — PyInstaller Development Team
GPL 2 or later, with an exception for the apps it builds — https://pyinstaller.org

**NumPy** — Harris et al., *Nature* 585, 357–362 (2020)
BSD 3-Clause License — https://numpy.org

**Manifold** — Emmett Lalish et al.
Apache License 2.0 — https://github.com/elalish/manifold

**SciPy** — Virtanen et al., *Nature Methods* 17, 261–272 (2020)
BSD 3-Clause License — https://scipy.org

**Pillow** — Jeff Widman et al.
MIT-CMU License — https://python-pillow.org

**pypdf** — Mathieu Fenniak et al.
BSD 3-Clause License — https://pypdf.readthedocs.io

**h5py** — Andrew Collette et al.
BSD 3-Clause License — https://www.h5py.org

**rasterio** — Sean Gillies et al.
BSD 3-Clause License — https://rasterio.readthedocs.io

**GDAL** and **PROJ** — OSGeo and contributors
MIT License — https://gdal.org and https://proj.org

**GEOS** — OSGeo and contributors
LGPL 2.1 — https://libgeos.org

**DejaVu Fonts** — Bitstream Vera Fonts / Arev Fonts
Bitstream Vera and Arev licences — https://dejavu-fonts.github.io
