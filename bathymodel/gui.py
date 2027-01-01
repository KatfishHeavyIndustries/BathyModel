# BathyModel — © Katfish Heavy Industries
# Licensed under the GNU GPL version 3 or later, with an additional permission
# under section 7 for Microsoft's runtime libraries; see NOTICE.txt and LICENSE.
"""Tkinter interface. Collects settings, runs the pipeline and shows its log."""

import base64
import dataclasses
import datetime
import io
import json
import math
import os
import re
import subprocess
import sys
import threading
import traceback

from . import __version__
from .config import EDGE_FACTOR, MAX_DIM_MM, PRINTERS, Cancelled, InputError, Settings
from .paths import get_base_dir, get_data_dir
from .pipeline import build_model, fit_warnings, make_surface, surface_key


# ── embedded icon (base64) ───────────────────────────────────────────────────
_ICON_B64 = "AAABAAEAEBAAAAAAIAB5AwAAFgAAAIlQTkcNChoKAAAADUlIRFIAAAAQAAAAEAgGAAAAH/P/YQAAA0BJREFUeJxdk1FMW2Ucxc/3fe0tt6XdljFHTBSLsAzHOgtOYE0fZLIsPPC23gfiWEhcyMgeTZxmybKYTHxtXGcXEvukK5psRs3MIspkJbJ0DwIPQtc61pYsA1JvKXCv/b6/DwLBnafzcH4nOQ+HYUvJZFJEIhEJABcvXDj9akNDj67rTUIImKaZyReL96LR6N0XszswAIyMjISTX32depRO0/LzZbIti0zTpJWVFXo4PU3fjn2Tunzpcng3s2M+u3bt7M0v4iqfz9PS0pIqFArVhYUFSUQyl8tV19bW1NzsHI0lk+qTq1fPbrPcMAw5ODjY9e6pUwlJCjMzMzIej7NMJiNisRi3bZsnEgmRyWTYne/uyKbmZrzT3Z0YPn++yzAMyYnI8fbx49FgWxv27N2risWiKJVKCIVCUEpBCAFd1+F0OiGEEC6XS50IhfBme3uUiBx8eGjoZCAQaAegXJom0uk06uvrIYSAZVmQUkJKCSICANi2LQCoo4FA+/DQ0Enu9zf2+v1+AkCapmFychKdnZ0AACEENE1DbW3tTsGW6DW/nxr8jb281udtdHs8DAArl8soFAro6OgAAKyursIwDIyOjsLr9UJKCcYYADCPx8N8Pm8j313rdDrBOYdpmgAAXdfR39+PYDAI27bB+f/iAABumuVspVL5b0KNjjeOHMGvExOQBGi6G319fTgWDGLTsgDOUVUEAFSpVMg0y1n+JJf9cTGXZQAYXzfRHQ7hj0dpCAa4/lkHlA21vgYHZ3BULexzEACwxVyWPf0r9wP//MaNn6dn/0yPl8C/L3vkK2+FYcKJsfllpA/34npe4LFyw5KElQPNiC175C+rxH+fm09HY7FxBsbQ8P6VLtHzXqrEdXpZk2qzsi5K5IAkYH/dfpSKeRw6uA9P/96QVV8drzGfM2s8eaJ48+Mpx5lbt8RYJDIV8PkGeKD7S1V3WLj1TXJXLaWqVeZ2ADUHXyLT6eLuA3sEe/aExMOfBnLxj6bObP9h2xw9dynccn0i1Xp7kYL3N6ntQZWCv9kUnNig1tuL1BK7n2o590F4N8N2XVJg66KHBj48Ta+39jDd18QByA0zwx7P3ptPfHr3xey/lGST0byGBlMAAAAASUVORK5CYII="
# ─────────────────────────────────────────────────────────────────────────────


_UNITS    = {'Auto': 'auto', 'Feet': 'ft', 'Metres': 'm',
             'Latitude, Longitude': 'latlon', 'Longitude, Latitude': 'lonlat'}
_GENERATE = 'Generate STL  ▶'
_CUSTOM   = 'Custom'   # the printer list's entry for typing any tile size
_Z_VALUES = {'Auto': 'auto', 'Depths': 'depth', 'Elevations': 'elevation'}


def label_from_stem(stem):
    m = re.search(r'Pier[\s_-]*\d+', stem, re.IGNORECASE)
    return re.sub(r'[\s_-]+', ' ', m.group()) if m else ''


def output_paths(inputs, folder):
    """An STL path for each input, numbered where two inputs share a name."""
    paths, taken = [], set()
    for path in inputs:
        stem = os.path.splitext(os.path.basename(path))[0]
        name, n = stem, 1
        while name.lower() in taken:
            n += 1
            name = f"{stem} ({n})"
        taken.add(name.lower())
        paths.append(os.path.normpath(os.path.join(folder, name + '.stl')))
    return paths


def _append_history(entry: dict):
    """
    Append a run record to BathyModel_history.log next to the exe/script.
    entry keys: input, output, params (dict), triangles (int).
    """
    log_path = os.path.join(get_base_dir(), 'BathyModel_history.log')
    ts   = datetime.datetime.now().strftime('%Y-%m-%d %H:%M:%S')
    pstr = '  '.join(f"{k}={v}" for k, v in entry.get('params', {}).items())
    lines = [
        ts,
        f"  Input  : {entry.get('input', '')}",
        f"  Output : {entry.get('output', '')}",
        f"  Params : {pstr}",
        f"  Result : {entry.get('triangles', 0):,} triangles",
        "---",
        "",
    ]
    with open(log_path, 'a', encoding='utf-8') as f:
        f.write('\n'.join(lines) + '\n')


def _to_open(paths):
    """What Open Output File should show: the file, or the folder of a set of tiles."""
    return paths[0] if len(paths) == 1 else os.path.dirname(os.path.abspath(paths[0]))


def _history_params(settings):
    params = dataclasses.asdict(settings)
    del params['cell_mm']   # not adjustable in the GUI
    return params


# ── Parameter Presets (Feature 4) ─────────────────────────────────────────────

def _presets_path():
    return os.path.join(get_base_dir(), 'BathyModel_presets.json')


def _load_presets() -> dict:
    path = _presets_path()
    if os.path.exists(path):
        try:
            with open(path, 'r', encoding='utf-8') as f:
                return json.load(f)
        except Exception:
            pass
    return {}


def _save_presets(presets: dict):
    with open(_presets_path(), 'w', encoding='utf-8') as f:
        json.dump(presets, f, indent=2)


_ABOUT = f"""BathyModel {__version__}
Copyright (C) 2026 Katfish Heavy Industries

BathyModel is free software under the GNU General Public License, version 3 or later. \
You may share and change it under that licence. It comes with no warranty.

Source code: https://github.com/KatfishHeavyIndustries/BathyModel

The Windows download holds the full terms in LICENSE.txt and NOTICE.txt, and the licences \
of the libraries it uses in THIRD-PARTY-LICENSES.txt."""


def launch_gui():
    import tkinter as tk
    from tkinter import ttk, filedialog, scrolledtext

    class App(tk.Tk):
        def __init__(self):
            super().__init__()
            self.title(f"BathyModel v{__version__}")
            self.resizable(True, True)
            self.columnconfigure(0, weight=1)
            self._queue       = []
            self._merge_var   = tk.IntVar(value=0)  # 0=batch, 1=merge
            self._last_output = None
            self._cancelled   = threading.Event()
            self._surface     = None, None    # the last key and surface, for the next job to reuse
            self._preview_win = None
            self._presets     = _load_presets()

            # ── Icon (embedded) ───────────────────────────────────────────────
            try:
                import tempfile
                ico_data  = base64.b64decode(_ICON_B64)
                tmp       = tempfile.NamedTemporaryFile(delete=False, suffix='.ico')
                tmp.write(ico_data)
                tmp.close()
                self.iconbitmap(tmp.name)
            except Exception:
                pass

            pad      = dict(padx=10, pady=2)
            LABEL_W  = 28
            ENTRY_W  = 8
            BROWSE_W = 10
            self.param_vars = {}

            # Consistent 4-column layout across all sections:
            # col 0: label (LABEL_W)  col 1: primary entry (expands)
            # col 2: secondary label  col 3: secondary entry or Browse button (fixed right)
            COL2_W = 22   # second column label width — keeps col 3 aligned

            def cfg(frame):
                frame.columnconfigure(1, weight=1)
                frame.columnconfigure(2, minsize=COL2_W * 7)  # approx px per char
                frame.columnconfigure(3, minsize=BROWSE_W * 8)

            # ── Input ─────────────────────────────────────────────────────────
            fr = ttk.LabelFrame(self, text="Input")
            fr.grid(row=0, column=0, sticky="ew", **pad)
            cfg(fr)

            ttk.Label(fr, text="Survey File(s):", width=LABEL_W, anchor="w").grid(
                row=0, column=0, sticky="w", **pad)
            self.xyz_var = tk.StringVar()
            ttk.Entry(fr, textvariable=self.xyz_var).grid(
                row=0, column=1, columnspan=2, sticky="ew", **pad)
            ttk.Button(fr, text="Browse…", width=BROWSE_W,
                       command=self._browse_xyz).grid(row=0, column=3, sticky="e", **pad)

            ttk.Label(fr, text="Nominal Grid Spacing:", width=LABEL_W, anchor="w").grid(
                row=1, column=0, sticky="w", **pad)
            self.spacing_var = tk.StringVar(value="")
            ttk.Entry(fr, textvariable=self.spacing_var, width=ENTRY_W, justify="center").grid(
                row=1, column=1, sticky="w", **pad)
            ttk.Label(fr, text="(survey coordinate units — blank = auto-estimate)").grid(
                row=1, column=2, columnspan=2, sticky="w", **pad)

            self._units_var = tk.StringVar(value="Auto")
            self._z_var     = tk.StringVar(value="Auto")
            for row, text, var, choices, hint in (
                    (2, "Units:", self._units_var, _UNITS,
                     "(for text files; other formats state their own)"),
                    (3, "Z Values:", self._z_var, _Z_VALUES,
                     "(Depths = positive down, Elevations = positive up)")):
                ttk.Label(fr, text=text, width=LABEL_W, anchor="w").grid(
                    row=row, column=0, sticky="w", **pad)
                ttk.Combobox(fr, textvariable=var, values=list(choices), width=19,
                             state="readonly").grid(row=row, column=1, sticky="w", **pad)
                ttk.Label(fr, text=hint).grid(
                    row=row, column=2, columnspan=2, sticky="w", **pad)

            # Merge / batch toggle — hidden until >1 file selected
            self._merge_frame = ttk.Frame(fr)
            self._merge_frame.grid(row=4, column=0, columnspan=4, sticky="w", **pad)
            self._merge_frame.grid_remove()
            ttk.Label(self._merge_frame, text="Multi-file mode:", width=LABEL_W, anchor="w").grid(
                row=0, column=0, sticky="w")
            ttk.Radiobutton(self._merge_frame, text="Process as separate files",
                            variable=self._merge_var, value=0,
                            command=self._on_mode_change).grid(row=0, column=1, padx=(0, 20))
            ttk.Radiobutton(self._merge_frame, text="Merge into single model",
                            variable=self._merge_var, value=1,
                            command=self._on_mode_change).grid(row=0, column=2)

            # ── Parameters ────────────────────────────────────────────────────
            fr3 = ttk.LabelFrame(self, text="Parameters")
            fr3.grid(row=1, column=0, sticky="ew", **pad)
            cfg(fr3)

            # Preset row (Feature 4)
            ttk.Label(fr3, text="Preset:", width=LABEL_W, anchor="w").grid(
                row=0, column=0, sticky="w", **pad)
            self._preset_var = tk.StringVar(value="")
            self._preset_cb  = ttk.Combobox(fr3, textvariable=self._preset_var,
                                             width=22, state="readonly")
            self._preset_cb.grid(row=0, column=1, sticky="w", **pad)
            self._preset_cb.bind("<<ComboboxSelected>>", self._on_preset_select)
            ttk.Button(fr3, text="Save", width=6,
                       command=self._save_preset).grid(row=0, column=2, sticky="w", **pad)
            ttk.Button(fr3, text="Delete", width=6,
                       command=self._delete_preset).grid(row=0, column=3, sticky="e", **pad)
            self._refresh_preset_list()

            ttk.Label(fr3, text="Model Size (mm):", width=LABEL_W, anchor="w").grid(
                row=1, column=0, sticky="w", **pad)
            var = tk.StringVar(value=f"{MAX_DIM_MM:g}")
            ttk.Entry(fr3, textvariable=var, width=ENTRY_W, justify="center").grid(
                row=1, column=1, sticky="w", **pad)
            ttk.Label(fr3, text="(longest side; larger = more detail)",
                      anchor="w").grid(row=1, column=2, columnspan=2, sticky="w", **pad)
            self.param_vars["model_mm"] = var

            ttk.Label(fr3, text="Z-Height Exaggeration:", width=LABEL_W, anchor="w").grid(
                row=2, column=0, sticky="w", **pad)
            var = tk.StringVar(value="3.0")
            ttk.Entry(fr3, textvariable=var, width=ENTRY_W, justify="center").grid(
                row=2, column=1, sticky="w", **pad)
            self.param_vars["z_exag"] = var

            ttk.Label(fr3, text="Base Padding Thickness (mm):", width=LABEL_W, anchor="w").grid(
                row=2, column=2, sticky="w", **pad)
            var = tk.StringVar(value="5.0")
            ttk.Entry(fr3, textvariable=var, width=ENTRY_W, justify="center").grid(
                row=2, column=3, sticky="e", **pad)
            self.param_vars["base_mm"] = var

            ttk.Label(fr3, text="Relief (mm):", width=LABEL_W, anchor="w").grid(
                row=3, column=0, sticky="w", **pad)
            var = tk.StringVar(value="")
            ttk.Entry(fr3, textvariable=var, width=ENTRY_W, justify="center").grid(
                row=3, column=1, sticky="w", **pad)
            ttk.Label(fr3, text="(deepest to shallowest; blank = use exaggeration)",
                      anchor="w").grid(row=3, column=2, columnspan=2, sticky="w", **pad)
            self.param_vars["relief_mm"] = var

            # Max Resolution field (Feature 6)
            ttk.Label(fr3, text="Max Resolution (m):", width=LABEL_W, anchor="w").grid(
                row=4, column=0, sticky="w", **pad)
            self._maxres_var = tk.StringVar(value="")
            ttk.Entry(fr3, textvariable=self._maxres_var, width=ENTRY_W,
                      justify="center").grid(row=4, column=1, sticky="w", **pad)
            ttk.Label(fr3, text="(blank = full res; recommend 4–8 for large BAGs)",
                      anchor="w").grid(row=4, column=2, columnspan=2, sticky="w", **pad)

            ttk.Label(fr3, text="Edge Filter:", width=LABEL_W, anchor="w").grid(
                row=5, column=0, sticky="w", **pad)
            var = tk.StringVar(value=str(EDGE_FACTOR))
            ttk.Entry(fr3, textvariable=var, width=ENTRY_W, justify="center").grid(
                row=5, column=1, sticky="w", **pad)
            ttk.Label(fr3, text="(2.0–3.0; lower = tighter outline, but may leave holes)",
                      anchor="w").grid(row=5, column=2, columnspan=2, sticky="w", **pad)
            self.param_vars["edge_factor"] = var

            # ── Label ─────────────────────────────────────────────────────────
            fr2 = ttk.LabelFrame(self, text="Label")
            fr2.grid(row=2, column=0, sticky="ew", **pad)
            cfg(fr2)

            ttk.Label(fr2, text="Label Text:", width=LABEL_W, anchor="w").grid(
                row=0, column=0, sticky="w", **pad)
            self.label_var = tk.StringVar()
            self.label_entry = ttk.Entry(fr2, textvariable=self.label_var)
            self.label_entry.grid(row=0, column=1, columnspan=3, sticky="ew", **pad)

            ttk.Label(fr2, text="Font Size (pt):", width=LABEL_W, anchor="w").grid(
                row=1, column=0, sticky="w", **pad)
            var = tk.StringVar(value="14")
            ttk.Entry(fr2, textvariable=var, width=ENTRY_W, justify="center").grid(
                row=1, column=1, sticky="w", **pad)
            self.param_vars["font_pt"] = var

            ttk.Label(fr2, text="Text Recess Depth (mm):", width=COL2_W, anchor="w").grid(
                row=1, column=2, sticky="w", **pad)
            var = tk.StringVar(value="1.5")
            ttk.Entry(fr2, textvariable=var, width=ENTRY_W, justify="center").grid(
                row=1, column=3, sticky="e", **pad)
            self.param_vars["recess_mm"] = var

            # Scale Bar checkbox (Feature 3)
            self._scale_bar_var = tk.BooleanVar(value=True)
            ttk.Checkbutton(fr2, text="Emboss scale bar on base",
                            variable=self._scale_bar_var).grid(
                row=2, column=0, columnspan=2, sticky="w", **pad)

            # ── Tiling (Feature 8) ────────────────────────────────────────────
            self._tiling_frame = ttk.LabelFrame(self, text="Tiling")
            self._tiling_frame.grid(row=3, column=0, sticky="ew", **pad)
            cfg(self._tiling_frame)
            self._tiling_frame.grid_remove()   # shown once one model is to be made

            self._tile_enable_var = tk.BooleanVar(value=False)
            ttk.Checkbutton(self._tiling_frame, text="Split into tiles",
                            variable=self._tile_enable_var,
                            command=self._on_tile_toggle).grid(
                row=0, column=0, columnspan=2, sticky="w", **pad)

            ttk.Label(self._tiling_frame, text="Printer:",
                      width=LABEL_W, anchor="w").grid(row=1, column=0, sticky="w", **pad)
            self._printer_var = tk.StringVar(value=next(iter(PRINTERS)))
            self._printer_cb = ttk.Combobox(self._tiling_frame, textvariable=self._printer_var,
                                            values=[*PRINTERS, _CUSTOM], width=20)
            self._printer_cb.grid(row=1, column=1, sticky="w", **pad)
            self._printer_cb.bind("<<ComboboxSelected>>", self._on_tile_toggle)
            ttk.Label(self._tiling_frame, text="(sets the tile size; choose Custom to type your own)",
                      anchor="w").grid(row=1, column=2, columnspan=2, sticky="w", **pad)

            ttk.Label(self._tiling_frame, text="Tile width (mm):",
                      width=LABEL_W, anchor="w").grid(row=2, column=0, sticky="w", **pad)
            self._tile_width_var = tk.StringVar()
            self._tile_width_entry = ttk.Entry(self._tiling_frame,
                                               textvariable=self._tile_width_var,
                                               width=ENTRY_W, justify="center")
            self._tile_width_entry.grid(row=2, column=1, sticky="w", **pad)
            ttk.Label(self._tiling_frame, text="Tile depth (mm):",
                      width=COL2_W, anchor="w").grid(row=2, column=2, sticky="w", **pad)
            self._tile_depth_var = tk.StringVar()
            self._tile_depth_entry = ttk.Entry(self._tiling_frame,
                                               textvariable=self._tile_depth_var,
                                               width=ENTRY_W, justify="center")
            self._tile_depth_entry.grid(row=2, column=3, sticky="e", **pad)

            ttk.Label(self._tiling_frame, text="Pin diameter (mm):",
                      width=COL2_W, anchor="w").grid(row=3, column=2, sticky="w", **pad)
            self._tile_pin_var = tk.StringVar(value="3.0")
            self._tile_pin_entry = ttk.Entry(self._tiling_frame,
                                             textvariable=self._tile_pin_var,
                                             width=ENTRY_W, justify="center")
            self._tile_pin_entry.grid(row=3, column=3, sticky="e", **pad)

            self._tile_pins_var = tk.BooleanVar(value=False)
            self._tile_pins_cb = ttk.Checkbutton(self._tiling_frame, text="Alignment pins",
                                                 variable=self._tile_pins_var,
                                                 command=self._on_tile_toggle)
            self._tile_pins_cb.grid(
                row=3, column=0, columnspan=2, sticky="w", **pad)
            self._on_tile_toggle()   # set initial entry states

            # ── Output ────────────────────────────────────────────────────────
            fr4 = ttk.LabelFrame(self, text="Output")
            fr4.grid(row=4, column=0, sticky="ew", **pad)
            cfg(fr4)

            ttk.Label(fr4, text=".STL File(s) Output Location:", width=LABEL_W, anchor="w").grid(
                row=0, column=0, sticky="w", **pad)
            self.stl_var = tk.StringVar()
            self.stl_entry = ttk.Entry(fr4, textvariable=self.stl_var)
            self.stl_entry.grid(row=0, column=1, columnspan=2, sticky="ew", **pad)
            self.stl_browse_btn = ttk.Button(fr4, text="Browse…", width=BROWSE_W,
                                             command=self._browse_stl)
            self.stl_browse_btn.grid(row=0, column=3, sticky="e", **pad)

            # ── Run ───────────────────────────────────────────────────────────
            btn_frame = ttk.Frame(self)
            btn_frame.grid(row=5, column=0, pady=8)

            self.run_btn = ttk.Button(btn_frame, text=_GENERATE, command=self._run,
                                      width=len(_GENERATE) + 2)
            self.run_btn.grid(row=0, column=1, padx=10)
            self.preview_btn = ttk.Button(btn_frame, text="Preview", command=self._preview)
            self.preview_btn.grid(row=0, column=0, padx=10)

            self.open_btn = ttk.Button(btn_frame, text="Open Output File",
                                       command=self._open_output, state="disabled")
            self.open_btn.grid(row=0, column=2, padx=10)
            ttk.Button(btn_frame, text="About", command=self._about).grid(row=0, column=3, padx=10)

            # ── Log ───────────────────────────────────────────────────────────
            fr5 = ttk.LabelFrame(self, text="Log")
            fr5.grid(row=6, column=0, sticky="nsew", **pad)
            fr5.columnconfigure(0, weight=1)
            fr5.rowconfigure(0, weight=1)
            self.rowconfigure(6, weight=1)
            self.log = scrolledtext.ScrolledText(fr5, height=14, state="disabled",
                                                 font=("Courier", 9))
            self.log.grid(row=0, column=0, sticky="nsew", padx=4, pady=4)
            self.minsize(580, 540)
            self._fit_to_screen()

        def _about(self):
            from tkinter import messagebox
            messagebox.showinfo("About BathyModel", _ABOUT, parent=self)

        def _open_output(self):
            path = self._last_output
            if not path or not os.path.exists(path):
                self._log(f"ERROR: {path or 'The output'} no longer exists.")
                return
            try:
                if hasattr(os, 'startfile'):
                    os.startfile(path)
                else:
                    opener = 'open' if sys.platform == 'darwin' else 'xdg-open'
                    subprocess.Popen([opener, path])
            except OSError as e:
                self._log(f"ERROR: Could not open {path}: {e}")

        def _fit_to_screen(self):
            """Shrink the log rather than let the window run off a small screen."""
            self.geometry("")
            self.update_idletasks()
            room = self.winfo_screenheight() - 90   # title bar and taskbar
            if self.winfo_reqheight() > room:
                self.geometry(f"{self.winfo_reqwidth()}x{room}")

        def _browse_xyz(self):
            xyz_dir = get_data_dir('XYZ Files')
            os.makedirs(xyz_dir, exist_ok=True)
            paths = filedialog.askopenfilenames(
                title="Select survey file(s)",
                initialdir=xyz_dir,
                filetypes=[
                    ("Survey files",      "*.xyz *.txt *.pdf *.bag *.tif *.tiff *.nc *.nc4"),
                    ("XYZ files",         "*.xyz"),
                    ("NOAA TXT files",    "*.txt"),
                    ("NOAA GeoImage PDF", "*.pdf"),
                    ("BAG files",         "*.bag"),
                    ("GeoTIFF files",     "*.tif *.tiff"),
                    ("NetCDF files",      "*.nc *.nc4"),
                    ("All files",         "*.*"),
                ]
            )
            if not paths:
                return
            self._queue = list(paths)
            # These describe one survey, so never carry them over to the next
            self._units_var.set("Auto")
            self._z_var.set("Auto")
            # These formats are metric, so a spacing in feet would be wrong
            if any(p.lower().endswith(('.txt', '.pdf', '.bag', '.tif', '.tiff',
                                       '.nc', '.nc4')) for p in paths):
                self.spacing_var.set("")
            stl_dir = get_data_dir('STL Files')
            os.makedirs(stl_dir, exist_ok=True)
            if len(paths) == 1:
                path = paths[0]
                self.xyz_var.set(path)
                stem = os.path.splitext(os.path.basename(path))[0]
                self.stl_var.set(os.path.normpath(os.path.join(stl_dir, stem + '.stl')))
                self.label_var.set(label_from_stem(stem))
                self._merge_var.set(0)
                self._merge_frame.grid_remove()
                self._set_batch_mode(False)
                self._tiling_frame.grid()
            else:
                self.xyz_var.set(f"{len(paths)} files selected")
                self._merge_frame.grid()
                self._on_mode_change()
            self._fit_to_screen()

        def _set_batch_mode(self, enabled):
            """Lock label/STL fields when running separate-file batch."""
            state = "disabled" if enabled else "normal"
            self.label_entry.configure(state=state)
            self.stl_entry.configure(state=state)
            self.stl_browse_btn.configure(state=state)
            # A batch makes several models, so there is no single one to preview
            if self.run_btn["text"] == _GENERATE:
                self.preview_btn.configure(state=state)

        def _on_mode_change(self):
            """Called when merge/batch radio changes or when multi-file is first selected."""
            stl_dir = get_data_dir('STL Files')
            if self._merge_var.get() == 1:
                # Merge mode — single output, editable label + STL path
                stems = [os.path.splitext(os.path.basename(p))[0] for p in self._queue]
                merged_stem = stems[0] + "_merged"
                self.stl_var.set(os.path.normpath(os.path.join(stl_dir, merged_stem + '.stl')))
                self.label_var.set(label_from_stem(stems[0]))
                self._set_batch_mode(False)
                self._tiling_frame.grid()
            else:
                # Batch mode — separate outputs, lock label/STL fields
                self.stl_var.set(f"Auto → STL Files\\  ({len(self._queue)} files)")
                self.label_var.set("(auto-generated from filename)")
                self._set_batch_mode(True)
                self._tiling_frame.grid_remove()
                self._tile_enable_var.set(False)   # reset so it doesn't run silently
                self._on_tile_toggle()             # grey out sub-fields
            self._fit_to_screen()

        def _on_tile_toggle(self, _event=None):
            """Fill in the printer's tile size, and enable only the fields that apply."""
            tiled   = self._tile_enable_var.get()
            printer = PRINTERS.get(self._printer_var.get())
            if printer:
                self._tile_width_var.set(f"{printer[0]:g}")
                self._tile_depth_var.set(f"{printer[1]:g}")
            self._printer_cb.configure(state="readonly" if tiled else "disabled")
            for widget, enabled in ((self._tile_width_entry, not printer),
                                    (self._tile_depth_entry, not printer),
                                    (self._tile_pins_cb, True),
                                    (self._tile_pin_entry, self._tile_pins_var.get())):
                widget.configure(state="normal" if tiled and enabled else "disabled")

        # ── Preset methods (Feature 4) ─────────────────────────────────────────

        def _refresh_preset_list(self):
            names = sorted(self._presets.keys())
            self._preset_cb["values"] = names
            if not names:
                self._preset_var.set("")

        def _on_preset_select(self, _event=None):
            name = self._preset_var.get()
            if name not in self._presets:
                return
            # Presets saved before these two existed were made without them
            p = {"model_mm": f"{MAX_DIM_MM:g}", "relief_mm": "", **self._presets[name]}
            for key in ("model_mm", "z_exag", "relief_mm", "base_mm", "recess_mm", "font_pt",
                        "edge_factor"):
                if key in p and key in self.param_vars:
                    self.param_vars[key].set(str(p[key]))
            if "spacing" in p:
                self.spacing_var.set(str(p["spacing"]))

        def _save_preset(self):
            from tkinter import simpledialog
            name = simpledialog.askstring(
                "Save Preset", "Preset name:", parent=self,
                initialvalue=self._preset_var.get() or "")
            if not name:
                return
            self._presets[name] = {
                "model_mm": self.param_vars["model_mm"].get(),
                "z_exag":   self.param_vars["z_exag"].get(),
                "relief_mm": self.param_vars["relief_mm"].get(),
                "base_mm":  self.param_vars["base_mm"].get(),
                "recess_mm":self.param_vars["recess_mm"].get(),
                "font_pt":  self.param_vars["font_pt"].get(),
                "edge_factor": self.param_vars["edge_factor"].get(),
                "spacing":  self.spacing_var.get(),
            }
            _save_presets(self._presets)
            self._refresh_preset_list()
            self._preset_var.set(name)

        def _delete_preset(self):
            from tkinter import messagebox
            name = self._preset_var.get()
            if not name or name not in self._presets:
                return
            if messagebox.askyesno("Delete Preset",
                                   f"Delete preset '{name}'?", parent=self):
                del self._presets[name]
                _save_presets(self._presets)
                self._refresh_preset_list()

        def _browse_stl(self):
            stl_dir    = get_data_dir('STL Files')
            os.makedirs(stl_dir, exist_ok=True)
            path = filedialog.asksaveasfilename(
                title="Save STL as",
                initialdir=stl_dir,
                defaultextension=".stl",
                filetypes=[("STL files", "*.stl"), ("All files", "*.*")]
            )
            if path:
                self.stl_var.set(path)

        def _log(self, text):
            self.log.configure(state="normal")
            self.log.insert("end", text + "\n")
            self.log.see("end")
            self.log.configure(state="disabled")

        def _settings(self):
            """Read every field. Raises InputError naming the first bad one."""
            def number(text, name, kind=float, blank=None):
                text = text.strip()
                if not text and blank is not None:
                    return blank[0]
                try:
                    value = kind(text)
                except ValueError:
                    value = float('nan')
                if not math.isfinite(value):
                    wanted = "a whole number" if kind is int else "a number"
                    raise InputError(f"{name} must be {wanted}, not '{text}'.")
                return value

            p = {k: v.get() for k, v in self.param_vars.items()}
            tiled = self._tile_enable_var.get()
            printer = PRINTERS.get(self._printer_var.get()) if tiled else None
            return Settings(
                nom_ft           = number(self.spacing_var.get(), "Nominal Grid Spacing", blank=[None]),
                base_mm          = number(p["base_mm"], "Base Padding Thickness"),
                model_mm         = number(p["model_mm"], "Model Size"),
                z_exag           = number(p["z_exag"], "Z-Height Exaggeration"),
                relief_mm        = number(p["relief_mm"], "Relief", blank=[None]),
                recess_mm        = number(p["recess_mm"], "Text Recess Depth"),
                font_pt          = number(p["font_pt"], "Font Size", int),
                edge_factor      = number(p["edge_factor"], "Edge Filter"),
                units            = _UNITS[self._units_var.get()],
                z_values         = _Z_VALUES[self._z_var.get()],
                scale_bar        = bool(self._scale_bar_var.get()),
                min_resolution_m = number(self._maxres_var.get(), "Max Resolution", blank=[None]),
                tile_mm          = number(self._tile_width_var.get(), "Tile width") if tiled else None,
                tile_depth_mm    = number(self._tile_depth_var.get(), "Tile depth") if tiled else None,
                max_height_mm    = printer[2] if printer else None,
                tile_pins        = bool(self._tile_pins_var.get()),
                tile_pin_diameter_mm = (number(self._tile_pin_var.get(), "Pin diameter", blank=[3.0])
                                        if tiled and self._tile_pins_var.get() else 3.0),
            )

        def _finished(self, output=None):
            """Runs in the window's thread when a job ends."""
            self.run_btn.configure(text=_GENERATE, command=self._run, state="normal")
            self._set_batch_mode(len(self._queue) > 1 and not self._is_merge())
            if output:
                self._last_output = output
            if self._last_output:
                self.open_btn.configure(state="normal")

        def _cancel(self):
            """Ask the running job to stop. It does so the next time it logs a step."""
            self._cancelled.set()
            self.run_btn.configure(text="Cancelling…", state="disabled")

        def _job_log(self, text):
            """The log for a worker thread, which also stops it once Cancel is pressed."""
            self.after(0, self._log, text)
            if self._cancelled.is_set():
                raise Cancelled()

        def _record(self, entry):
            """Add a finished model to the history, which must not make it count as failed."""
            try:
                _append_history(entry)
            except OSError as e:
                self.after(0, self._log, f"  ⚠  Could not update the history log: {e}")

        def _is_merge(self):
            return len(self._queue) > 1 and self._merge_var.get() == 1

        def _make_surface(self, files, settings, merge, keep=True):
            """
            The seabed for a job, in its worker thread. Reuses the last one if the files
            and the settings behind it are unchanged. None if a merge was declined.
            """
            key = merge, surface_key(files, settings)
            if self._surface[0] == key:
                self._job_log("Using the survey already loaded — nothing that shapes it has changed")
                return self._surface[1]
            self._surface = None, None   # free the old one before loading another
            surface = make_surface(
                files, settings, self._job_log, merge=merge,
                confirm=lambda msg: self._ask("Merge Warning", f"{msg}\n\nProceed anyway?"))
            if keep and surface is not None:
                self._surface = key, surface
            return surface

        def _start_job(self, target, *args):
            """Clear the log and run a job in a worker thread, with Cancel available."""
            self._cancelled.clear()
            self.run_btn.configure(text="Cancel", command=self._cancel)
            self.preview_btn.configure(state="disabled")
            self.open_btn.configure(state="disabled")
            self.log.configure(state="normal")
            self.log.delete("1.0", "end")
            self.log.configure(state="disabled")
            threading.Thread(target=target, args=args, daemon=True).start()

        def _preview(self):
            if not self._queue:
                self._log("ERROR: No survey file selected.")
                return
            try:
                settings = self._settings()
                settings.validate()
            except InputError as e:
                self._log(f"ERROR: {e}")
                return
            room = self.winfo_screenheight() - 360   # the rest of the preview window
            self._start_job(self._preview_worker, self._queue[:], settings, self._is_merge(),
                            max(240, min(640, room)))

        def _preview_worker(self, files, settings, merge, longest):
            from .preview import draw, facts
            try:
                surface = self._make_surface(files, settings, merge)
                if surface is None:
                    self.after(0, self._log, "Merge cancelled by user.")
                    return
                fit_warnings(surface, settings, self._job_log)
                self._job_log("Drawing preview ...")
                picture = io.BytesIO()
                draw(surface, settings, longest).save(picture, 'PNG')
                title = (f"{len(files)}-file merge" if merge else os.path.basename(files[0]))
                self.after(0, self._show_preview, title, picture.getvalue(),
                           facts(surface, settings))
                self.after(0, self._log, "\n✓ Preview ready — no files written.")
            except Cancelled:
                self.after(0, self._log, "\nCancelled. No files were changed.")
            except InputError as e:
                self.after(0, self._log, f"ERROR: {e}")
            except Exception as e:
                self.after(0, self._log, f"ERROR: {e}\n{traceback.format_exc()}")
            finally:
                self.after(0, self._finished)

        def _show_preview(self, title, png, lines):
            """Show a preview in its own window, in place of any earlier one."""
            if self._preview_win is not None:
                self._preview_win.destroy()
            win = self._preview_win = tk.Toplevel(self)
            win.title(f"Preview — {title}")
            win.resizable(False, False)
            win.picture = tk.PhotoImage(master=win, data=base64.b64encode(png))   # Tk keeps no reference
            ttk.Label(win, image=win.picture).grid(row=0, column=0, columnspan=2, padx=8, pady=8)
            for row, (name, value) in enumerate(lines, 1):
                ttk.Label(win, text=f"{name}:").grid(row=row, column=0, sticky="w", padx=(16, 8))
                ttk.Label(win, text=value).grid(row=row, column=1, sticky="w")
            ttk.Label(win, text="Blue is deep and yellow is shallow. If that looks wrong, "
                                "change Z Values.").grid(
                row=len(lines) + 1, column=0, columnspan=2, sticky="w", padx=16, pady=(8, 0))
            ttk.Button(win, text="Close", command=win.destroy).grid(
                row=len(lines) + 2, column=0, columnspan=2, pady=10)
            win.columnconfigure(1, weight=1)
            win.bind("<Escape>", lambda _event: win.destroy())

        def _run(self):
            if not self._queue:
                self._log("ERROR: No survey file selected.")
                return
            stl_path = self.stl_var.get().strip()
            if len(self._queue) == 1 and not stl_path:
                self._log("ERROR: No output STL path set.")
                return
            if len(self._queue) > 1 and self._merge_var.get() == 1 and not stl_path:
                self._log("ERROR: No output STL path set.")
                return
            try:
                settings = self._settings()
                settings.validate()
            except InputError as e:
                self._log(f"ERROR: {e}")
                return
            if self._is_merge():
                # Merge mode — single run with concatenated point cloud
                self._start_job(self._run_merge_worker, self._queue[:],
                                self.label_var.get().strip(), stl_path, settings)
            else:
                # Single file or batch mode
                if len(self._queue) == 1:
                    jobs = [(self._queue[0], self.label_var.get().strip(), stl_path)]
                else:
                    stl_dir = get_data_dir('STL Files')
                    jobs = [(path, label_from_stem(os.path.splitext(os.path.basename(path))[0]), stl)
                            for path, stl in zip(self._queue, output_paths(self._queue, stl_dir))]
                self._start_job(self._run_worker, jobs, settings)

        def _run_worker(self, jobs, settings):
            def gui_log(text):
                self.after(0, self._log, text)

            output, failed, done = None, 0, 0
            try:
                for idx, (xyz, lbl, stl) in enumerate(jobs):
                    if len(jobs) > 1:
                        gui_log(f"\n── File {idx+1}/{len(jobs)}: "
                                f"{os.path.basename(xyz)} ──")
                    try:
                        surface = self._make_surface([xyz], settings, False, keep=len(jobs) == 1)
                        result = build_model(surface, lbl, stl, settings, log=self._job_log)
                        output = _to_open(result.paths)
                        done += 1
                        self._record({
                            'input':     xyz,
                            'output':    ', '.join(result.paths),
                            'params':    {**_history_params(settings), 'label': lbl},
                            'triangles': result.triangles,
                        })
                    except InputError as e:
                        failed += 1
                        gui_log(f"ERROR on {os.path.basename(xyz)}: {e}")
                    except Exception as e:
                        failed += 1
                        gui_log(f"ERROR on {os.path.basename(xyz)}: {e}\n"
                                f"{traceback.format_exc()}")
                    if self._cancelled.is_set() and idx + 1 < len(jobs):
                        raise Cancelled()
                if failed:
                    gui_log(f"\n⚠  {failed} of {len(jobs)} failed — see the errors above.")
                else:
                    gui_log(f"\n✓ Done — {done} file{'s' if done > 1 else ''} processed.")
            except Cancelled:
                kept = (f" {done} finished model{'s' if done > 1 else ''} kept." if done else
                        " No files were changed.")
                gui_log(f"\nCancelled.{kept}")
            finally:
                self.after(0, self._finished, output)

        def _ask(self, title, message):
            """Yes/no question from a worker thread, shown by the window's own thread."""
            from tkinter import messagebox
            answer, ready = [False], threading.Event()

            def show():
                try:
                    answer[0] = messagebox.askyesno(title, message, icon="warning", parent=self)
                finally:
                    ready.set()
            self.after(0, show)
            ready.wait()
            return answer[0]

        def _run_merge_worker(self, file_list, label, out_stl, settings):
            def gui_log(text):
                self.after(0, self._log, text)

            output = None
            try:
                surface = self._make_surface(file_list, settings, True)
                if surface is None:
                    gui_log("Merge cancelled by user.")
                    return
                result = build_model(surface, label, out_stl, settings, log=self._job_log)
                output = _to_open(result.paths)
                self._record({
                    'input':  ', '.join(os.path.basename(f) for f in file_list),
                    'output': ', '.join(result.paths),
                    'params': {**_history_params(settings), 'label': label,
                               'files': len(file_list)},
                    'triangles': result.triangles,
                })
                gui_log("\n✓ Done — merge complete.")
            except Cancelled:
                gui_log("\nCancelled. No files were changed.")
            except InputError as e:
                gui_log(f"ERROR: {e}")
            except Exception as e:
                gui_log(f"ERROR: {e}\n{traceback.format_exc()}")
            finally:
                self.after(0, self._finished, output)

    app = App()
    app.mainloop()
