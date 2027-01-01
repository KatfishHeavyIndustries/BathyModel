"""The window itself: pick a file, preview it, make the tiles, cancel a job."""

import os
import sys
import time

import pytest

import surveys


@pytest.fixture(scope='module')
def window():
    """One window for every test here, because Windows can refuse to start Tk many times."""
    if sys.platform.startswith('linux') and not os.environ.get('DISPLAY'):
        pytest.skip('no display')
    tk = pytest.importorskip('tkinter')
    from bathymodel import gui
    opened = []
    with pytest.MonkeyPatch.context() as patch:
        patch.setattr(tk.Tk, 'mainloop', lambda self, n=0: opened.append(self))
        gui.launch_gui()
    yield opened[0]
    opened[0].destroy()


@pytest.fixture
def app(window, tmp_path, monkeypatch):
    from bathymodel import gui
    monkeypatch.setattr(gui, 'get_data_dir', lambda name: str(tmp_path / name))
    monkeypatch.setattr(gui, 'get_base_dir', lambda: str(tmp_path))
    return window


def choose(app, monkeypatch, *paths):
    from tkinter import filedialog
    monkeypatch.setattr(filedialog, 'askopenfilenames', lambda **_: tuple(map(str, paths)))
    app._browse_xyz()


def finish(app):
    """Let the running job end; return the log."""
    import tkinter as tk
    from bathymodel.gui import _GENERATE
    end = time.monotonic() + 120

    def look():
        if app.run_btn['text'] == _GENERATE or time.monotonic() > end:
            app.quit()
        else:
            app.after(20, look)

    app.after(20, look)
    tk.Misc.mainloop(app)   # jobs report from their own thread, which needs the real loop
    assert app.run_btn['text'] == _GENERATE, 'the job never finished'
    return app.log.get('1.0', 'end')


def test_preview_then_tiles(app, tmp_path, monkeypatch):
    src = tmp_path / 'Pier 9.xyz'
    surveys.feet_xyz(src)
    choose(app, monkeypatch, src)
    assert app.label_var.get() == 'Pier 9'
    app.param_vars['model_mm'].set('300')
    app._tile_enable_var.set(True)
    app._on_tile_toggle()

    app._preview()
    log = finish(app)
    assert 'Preview ready' in log and 'ERROR' not in log
    assert app._preview_win.winfo_exists()
    assert os.listdir(tmp_path / 'STL Files') == []

    app._run()
    log = finish(app)
    assert 'Done — 1 file processed' in log and 'ERROR' not in log
    assert len(os.listdir(tmp_path / 'STL Files')) > 1
    assert str(app.open_btn['state']) == 'normal'


def test_cancel_leaves_nothing(app, tmp_path, monkeypatch):
    src = tmp_path / 'a.xyz'
    surveys.feet_xyz(src)
    choose(app, monkeypatch, src)
    app._run()
    app._cancel()
    assert 'Cancelled' in finish(app)
    assert os.listdir(tmp_path / 'STL Files') == []


def test_about_names_version_and_licence(app, monkeypatch):
    from tkinter import messagebox
    from bathymodel import __version__
    shown = []
    monkeypatch.setattr(messagebox, 'showinfo', lambda title, text, **_: shown.append(text))
    app._about()
    assert __version__ in shown[0] and 'GNU General Public License' in shown[0]
