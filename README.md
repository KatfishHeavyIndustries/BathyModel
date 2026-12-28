# BathyModel v1.2

**© Katfish Heavy Industries**

Facility-scale bathymetric survey to 3D-printable STL converter.

Optimised for individual piers, berths, slips, and harbour approaches.
Not intended for portfolio or city-scale datasets.

---

## Contents

- [Overview](#overview)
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

1. Copy `BathyModelV1.2.rar` within a folder of your choice, e.g. `F:\BathyModel\`
2. Uncompress the file, and run the .exe
3. Example Files are included from various sources in the \XYZ Files Folder.

No Python installation required.

### Running from source

**Requirements:** Python 3.9+

```
pip install numpy scipy pillow manifold3d pypdf h5py rasterio
```

rasterio is optional — GeoTIFF files will load via the built-in PIL fallback
reader if rasterio is not installed, with full CRS support available when it is.

**Run:**

```
python BathyModel.py
```

**Command line** (one file; spacing and options are optional):

```
python BathyModel.py survey.xyz "Label" output.stl 15 --units ft --z-values depth
```

---

## Quick Start

1. Launch `BathyModel.exe`
2. Click **Browse…** next to *.XYZ File(s) Location* and select your survey file
   — `.xyz`, `.txt`, `.pdf`, `.bag`, and `.tif`/`.tiff` are all accepted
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

Depths are in metres, positive downward. BathyModel automatically detects the
NOAA format from the coordinate ranges, swaps columns to the expected order,
and projects decimal degrees to metres using an equirectangular approximation
centred on the survey (accurate to within 0.1% for facility-scale areas).

The log confirms detection and conversion:

```
⚑  NOAA GeoImage format detected (lat, lon, depth — comma-delimited)
✓  Converted: columns remapped (lon, lat, depth), to be projected to metres
```

The Nominal Grid Spacing field is cleared automatically when a `.txt` file is
selected, since the spacing is in metres and auto-estimation is more reliable
than the foot-based default.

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

**Standard BAGs** are read directly from the supergrid elevation layer.

**Variable Resolution (VR) BAGs** — modern NOAA surveys use the VR variant
which stores data at multiple resolutions. BathyModel v1.2 reconstructs the
full native-resolution refinement layers, which can be 8×–32× finer than the
supergrid:

```
⚑  BAG format detected — Variable Resolution (VR)
✓  Supergrid: 512 × 512 cells   native resolution: 2.0 m
   Reading refinement layers ...
   Reconstructed: 4,218,903 points from 89,241 non-empty cells
```

If the VR field names in a particular file don't match the OGC BAG spec,
BathyModel falls back to the supergrid and logs the available field names
so the issue can be reported.

**Max Resolution** — for very large VR BAGs (10M+ points), set the Max
Resolution field in Parameters to limit memory use. Only refinement cells
at or coarser than the specified value are read; finer cells are skipped.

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

Geographic (lat/lon) CRS files are projected to metres automatically.
Standard TIFF geotransform tags are used to recover coordinates.

**rasterio** — install for full CRS support (`pip install rasterio`). Without
it, a built-in PIL fallback reader handles standard projected GeoTIFFs. Files
with unusual CRS or rotated grids require rasterio.

The Nominal Grid Spacing field is cleared automatically when a `.tif` or
`.tiff` file is selected.

---

## Using the GUI

### Input section

**.XYZ File(s) Location** — browse to one or more survey files. Accepts
`.xyz`, `.txt`, `.pdf`, `.bag`, `.tif`, and `.tiff`. Multi-select is
supported for batch or merge processing.

**Nominal Grid Spacing** — the survey's point spacing in the file's
coordinate units (feet for State Plane surveys, metres for UTM/BAG/GeoTIFF).
Leave at 15 for standard 15×15 ft Shoal Bias files. Leave blank to
auto-estimate from the data. Cleared automatically for NOAA `.txt`, `.pdf`,
`.bag`, `.tif`, and `.tiff` files. Used to set the maximum triangle edge
length filter; too small causes holes at survey boundaries, too large allows
phantom triangles spanning gaps.

**Units** and **Z Values** — leave on Auto unless the log warns that it is
guessing. Units applies to `.xyz` files only. Both go back to Auto when you
choose new files.

**Multi-file mode** — appears automatically when more than one file is
selected. See [Multi-File Merge](#multi-file-merge) below.

### Parameters section

| Parameter | Default | Description |
|---|---|---|
| Preset | — | Load or save a named parameter set. See below. |
| Z-Height Exaggeration | 3.0 | Vertical scale multiplier. Increase for very flat surveys. |
| Base Padding Thickness (mm) | 5.0 | Thickness of the flat base below the deepest point. |
| Edge Filter | 3.0 | Longest triangle edge allowed, as a multiple of point spacing. See [Edge filter](#edge-filter). |
| Max Resolution (m) | blank | Cap point density for large BAG/GeoTIFF files. Blank = full resolution. Recommend 4–8 for very large VR BAGs. |

**Presets** — the Preset row lets you save the current parameter values under
a name and reload them in future sessions. Save prompts for a name; Delete
confirms before removing. Preset values cover Z-exag, base thickness, edge
filter, recess depth, font size, and spacing — not label text, which is survey-specific.

### Label section

| Parameter | Default | Description |
|---|---|---|
| Label Text | (from filename) | Text recessed into the bottom face. Leave blank for a flat base. |
| Font Size (pt) | 14 | Rendered using DejaVu Sans Bold. |
| Text Recess Depth (mm) | 1.5 | Depth of the recessed label into the base. Must be less than the base thickness. |
| Emboss scale bar on base | ✓ on | Adds a physical scale bar with distance label to the opposite end of the base from the label text. |

### Tiling section

Appears automatically when a BAG or GeoTIFF is selected, or when Merge mode
is active. See [Multi-Part Print Tiling](#multi-part-print-tiling) for details.

### Output section

**.STL File(s) Output Location** — auto-fills with the survey filename in the
`STL Files\` folder. In batch mode this field is locked; files are named
automatically from each input filename.

### Buttons

**Generate STL ▶** — starts processing. The button is disabled during the run.
Multiple files run sequentially in a background thread; the GUI stays responsive.

**Open Output File** — opens the most recently completed STL in the system's
default viewer (e.g. Windows 3D Viewer, PrusaSlicer, Bambu Studio). Works
correctly in single, batch, and merge modes. Enabled after a successful run.

---

## Parameters

### Vertical exaggeration

The default 3× exaggeration suits most harbour and pier surveys at 200mm print
size. As a guide:

- Flat anchorage/approach surveys: try 6×–10×
- Active scour zones (e.g. under ferry ramps): 2×–3×
- Structural surveys with large relief: 1×–2×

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
with a 3 ft MBES survey), BathyModel detects the bimodal edge distribution and
raises the edge filter floor to the coarser survey's spacing, preventing the
finer survey from dominating the filter and cutting the coarser survey's
triangles. This is logged when detected:

```
  Mixed-resolution data detected — coarser spacing: 1.15mm (0.5% of edges)
```

If you see unexpected holes in a merged model, check that the Nominal Grid
Spacing field is set to the coarser survey's value, or leave it blank for
auto-detection.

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
| All latitude/longitude (NOAA `.txt`, `.pdf`, most `.bag`, lat/lon `.tif`) | Lined up on a shared origin |
| All in the same State Plane or UTM zone | Lined up directly; feet and metres are converted to the first file's unit |
| A mix of lat/lon and State Plane or UTM | Refused, with the files listed |
| GeoTIFFs in different named coordinate systems | Refused, with the systems listed |

To combine a port authority State Plane survey with NOAA lat/lon data, convert
one of them first in GIS software. BathyModel does not check vertical datums, so
surveys measured from different ones (such as MLLW and NAVD88) will show a step.

### Where surveys overlap

The shallowest survey wins. A point is dropped if it lies below another survey's
surface at that position, and each survey keeps its own resolution. This also
means a detailed survey is hidden where a coarser one is shallower.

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
Coordinate compatibility check failed —
File 2 coordinates appear incompatible — X gap: 42,310, Y gap: 0.
Files may be in different coordinate systems or areas.
Proceed anyway?
```

You can proceed or cancel. Proceeding with incompatible coordinates will
produce a distorted or empty model.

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
appears in the GUI when a BAG or GeoTIFF is selected, and whenever Merge mode
is active (the primary use case is bay-wide BAG merges).

### How it works

The model footprint is divided into a grid of tiles each fitting within the
specified tile size. Adjacent tiles share a 5mm overlap zone. At each shared
edge midpoint, a hemispherical alignment pin is added to one tile and a
matching socket to the neighbour, so assembled tiles are spatially accurate.

```
┌──────────┬──────────┐
│  Tile 1  │  Tile 2  │
│       ●──┼──○       │  ← pin / socket at each shared edge midpoint
│          │          │
└──────────┴──────────┘
```

Each tile is written as a separate STL:

```
survey_merged_tile_1_1.stl
survey_merged_tile_1_2.stl
```

### Tiling options

| Option | Default | Description |
|---|---|---|
| Split into tiles | off | Enable tiling. If the model fits within one tile, a single file is written. |
| Tile size (mm) | 190 | Maximum XY dimension per tile. Set to your printer's usable bed size. |
| Alignment pins | on | Add hemisphere pins and sockets at shared edges. |
| Pin diameter (mm) | 3.0 | Pin hemisphere diameter. Match to your printer's capability. |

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
tile by tile and currently still needs your slicer's repair.

**Track-line survey detected** — shown when the point spacing analysis finds
a bimodal edge-length distribution, indicating a multibeam track-line survey.
BathyModel uses the cross-track spacing for the edge filter in this case:

```
  Track-line survey detected — using cross-track spacing: 4.21mm
  (along-track: 0.38mm, cross-track: 4.21mm)
```

**Mixed-resolution data detected** — shown when a merged dataset contains a
secondary survey with a coarser point spacing:

```
  Mixed-resolution data detected — coarser spacing: 1.15mm (0.5% of edges)
```

**BAG log example (VR):**

```
Loading H13541_MB_VR_MLLW_1of1.bag ...
⚑  BAG format detected — Variable Resolution (VR)
✓  Supergrid: 512 × 512 cells   native resolution: 2.0 m
   Reading refinement layers ...
   Reconstructed: 4,218,903 points from 89,241 non-empty cells
  4,218,903 points   Elevation -56.42 to -1.10 m
  Footprint : 145.0 × 200.0 mm
  Scale     : 1 mm = 75.4 m  (1 : 75,400)
  Z range   : 5.0 – 13.2 mm  (×3.0 exaggeration)
```

**GeoTIFF log example:**

```
Loading Chandeleur_Islands_CUDEM_1m.tif ...
⚑  GeoTIFF detected — 14400×7200 grid
   Detected metric coordinates (UTM/projected metres)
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
meaningful relief at 200mm scale. BAG supergrid data at 29m resolution will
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

**Open Output File does nothing after a batch run**

Fixed in v1.1. The button now tracks the last successfully written file
across all modes (single, batch, and merge).

**NOAA PDF: "No .txt attachment found"**

The PDF may be a chart rather than a GeoImage survey PDF. GeoImage PDFs
contain an embedded `H#####_Depths.txt` file. Verify by opening the PDF in
Adobe Acrobat and checking the Attachments panel (View → Navigation Panes →
Attachments).

**BAG: "Could not parse bounding box from BAG metadata XML"**

The metadata XML in the BAG file uses an unusual structure. Please report the
survey number so the parser can be updated.

**BAG: VR field names don't match spec**

```
⚠  VR field names don't match spec — missing: {'dimensions_x', ...}
   Present fields: {...}
   Falling back to supergrid reader
```

The VR metadata compound dataset uses non-standard field names. BathyModel
falls back to the coarse supergrid automatically. Please report the survey
number and the "Present fields" line so native VR support can be extended to
that file's naming convention.

**BAG: h5py ImportError**

Run `pip install h5py` then rebuild the exe with PyInstaller.

**GeoTIFF: rasterio not installed**

```
  rasterio not installed — using PIL fallback reader
```

This is informational, not an error. Standard projected GeoTIFFs load via the
built-in PIL reader. Install rasterio (`pip install rasterio`) for full CRS
support including geographic (lat/lon) files and rotated grids.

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

```
pip install numpy scipy pillow manifold3d pypdf h5py rasterio
```

rasterio is optional. GeoTIFF files load via the built-in PIL fallback without
it; rasterio adds full CRS support and is recommended for production builds.

**Source layout:**

`BathyModel.py` is only the launcher. The code is in the `bathymodel\` folder,
which must stay next to it:

| File | Purpose |
|---|---|
| `config.py` | Model settings and defaults |
| `readers\` | One reader per file format |
| `survey.py`, `interpret.py` | Point cloud; feet or metres, depths or elevations |
| `merge.py` | Multi-file merge |
| `surface.py`, `solid.py`, `markings.py`, `tiling.py` | Model geometry |
| `export.py` | STL writing |
| `pipeline.py` | Runs the steps in order; no interface code |
| `cli.py`, `gui.py` | Command line and window |

**Tests:**

```
pip install pytest
python -m pytest
```

**PyInstaller (single-file Windows exe):**

Run from your `Scripts\` folder in Command Prompt:

```
pyinstaller --onefile --windowed --icon=BathyModel.ico --name=BathyModel BathyModel.py
```

The exe will be at `dist\BathyModel.exe`. Copy it to your release folder
alongside the README.

---

## License

BathyModel — Copyright (C) 2026 Katfish Heavy Industries

This program is free software: you can redistribute it and/or modify it under
the terms of the GNU General Public License as published by the Free Software
Foundation, version 3.

This program is distributed in the hope that it will be useful, but WITHOUT
ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS
FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.

https://www.gnu.org/licenses/gpl-3.0.en.html

---

## Attributions

BathyModel is built on the following open-source libraries:

**NumPy** — Harris et al., *Nature* 585, 357–362 (2020)
BSD 3-Clause License — https://numpy.org

**Manifold** — Emmett Lalish et al.
Apache License 2.0 — https://github.com/elalish/manifold

**SciPy** — Virtanen et al., *Nature Methods* 17, 261–272 (2020)
BSD 3-Clause License — https://scipy.org

**Pillow** — Jeff Widman et al.
HPND License — https://python-pillow.org

**pypdf** — Mathieu Fenniak et al.
BSD 3-Clause License — https://pypdf.readthedocs.io

**h5py** — Andrew Collette et al.
BSD 3-Clause License — https://www.h5py.org

**rasterio** — Sean Gillies et al.
BSD 3-Clause License — https://rasterio.readthedocs.io

**DejaVu Fonts** — Bitstream Vera Fonts / Arev Fonts
DejaVu Fonts License — https://dejavu-fonts.github.io
