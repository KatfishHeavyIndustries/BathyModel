"""Behaviour of the seams between the core, the readers and the interfaces."""

import os
import subprocess
import sys

import numpy as np
import pytest

import surveys
from test_baseline import summarise
from bathymodel.config import Settings
from bathymodel.pipeline import run, run_merged
from bathymodel.readers import load_survey

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def test_core_and_cli_do_not_load_tkinter():
    code = ("import sys, bathymodel.pipeline, bathymodel.cli;"
            "sys.exit('tkinter' in sys.modules)")
    assert subprocess.run([sys.executable, '-c', code], cwd=ROOT).returncode == 0


def test_launcher_command_line(tmp_path):
    src, out = tmp_path / 'a.xyz', tmp_path / 'out.stl'
    surveys.feet_xyz(src)
    p = subprocess.run([sys.executable, os.path.join(ROOT, 'BathyModel.py'),
                        str(src), '', str(out), '15'], capture_output=True,
                       env={**os.environ, 'PYTHONIOENCODING': 'utf-8'})
    assert p.returncode == 0, p.stderr
    assert out.stat().st_size > 84
    assert 'Mesh check: watertight' in p.stdout.decode('utf-8')


def test_label_is_recessed(tmp_path):
    src = str(tmp_path / 'a.xyz')
    surveys.feet_xyz(src)
    log = []
    plain  = run(src, '',  str(tmp_path / 'p.stl'), Settings(scale_bar=False), log=log.append)
    marked = run(src, 'A', str(tmp_path / 'm.stl'), Settings(scale_bar=False), log=log.append)
    before, after = (summarise(r.paths[0])['volume'] for r in (plain, marked))
    assert 10 < before - after < 14 * 14 * 1.5


def test_xyz_reader_header_extra_column_and_bad_row(tmp_path):
    src = str(tmp_path / 'a.xyz')
    surveys.utm_csv(src)
    log = []
    s = load_survey(src, log=log.append)
    assert s.coord_unit is None and s.z_is is None   # the file does not say
    assert np.isfinite(s.z).all() and len(s) == len(surveys.cloud(30, 30, 2))
    assert '  Skipped header row' in log
    assert '  Skipped 1 invalid/blank rows' in log


@pytest.mark.parametrize('pillow_only', [False, True])
def test_geotiff_readers(tmp_path, monkeypatch, pillow_only):
    if pillow_only:
        monkeypatch.setitem(sys.modules, 'rasterio', None)
    else:
        pytest.importorskip('rasterio')
    src = str(tmp_path / 'a.tif')
    surveys.geotiff(src)
    s = load_survey(src)
    assert len(s) == 30 * 25 - 8 * 6
    assert np.ptp(s.x) == pytest.approx(48) and np.ptp(s.y) == pytest.approx(58)


@pytest.mark.parametrize('answer', [True, False])
def test_incompatible_merge_asks_first(tmp_path, answer):
    files = [str(tmp_path / 'a.xyz'), str(tmp_path / 'b.xyz')]
    surveys.feet_xyz(files[0])
    surveys.distant_xyz(files[1])
    out, asked = tmp_path / 'out.stl', []

    def confirm(message):
        asked.append(message)
        return answer

    result = run_merged(files, '', str(out), log=lambda _: None, confirm=confirm)
    assert len(asked) == 1 and 'incompatible' in asked[0]
    assert (result is not None) == answer == out.exists()
