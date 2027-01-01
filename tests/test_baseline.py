"""
Baseline of what the pipeline currently produces, known faults included.

It exists to catch accidental changes. When output changes on purpose, refresh
the stored numbers and review the diff:

    UPDATE_BASELINE=1 python -m pytest tests/test_baseline.py
"""

import json
import os

import numpy as np
import pytest

import surveys
from bathymodel.config import Settings
from bathymodel.pipeline import run, run_merged

BASELINE = os.path.join(os.path.dirname(__file__), 'baseline.json')

# name: (survey builders, file names, label, settings)
CASES = {
    'feet':     ([surveys.feet_xyz], ['a.xyz'], '', Settings(nom_ft=15.)),
    'options':  ([surveys.feet_xyz], ['a.xyz'], '',
                 Settings(z_exag=6., base_mm=3., recess_mm=1., scale_bar=False)),
    'dense':    ([surveys.dense_xyz], ['a.xyz'], '', Settings()),
    'utm_csv':  ([surveys.utm_csv], ['a.xyz'], '', Settings()),
    'noaa_txt': ([surveys.noaa_txt], ['a.txt'], '', Settings()),
    'noaa_pdf': ([surveys.noaa_pdf], ['a.pdf'], '', Settings()),
    'bag':      ([surveys.bag], ['a.bag'], '', Settings()),
    'tiles':    ([surveys.feet_xyz], ['a.xyz'], '', Settings(tile_mm=110., tile_pins=True)),
    'merge':    ([surveys.feet_xyz, surveys.neighbour_xyz], ['a.xyz', 'b.xyz'], '', Settings()),
}


def read_stl(path):
    with open(path, 'rb') as f:
        data = f.read()
    tris = np.frombuffer(data[84:], dtype=[
        ('n', '<f4', 3), ('v', '<f4', (3, 3)), ('attr', '<u2')])['v'].astype(float)
    assert len(tris) == int.from_bytes(data[80:84], 'little')
    return tris


def summarise(path):
    v = read_stl(path)
    area = np.linalg.norm(np.cross(v[:, 1] - v[:, 0], v[:, 2] - v[:, 0]), axis=1).sum() / 2
    volume = np.einsum('ij,ij->i', v[:, 0], np.cross(v[:, 1], v[:, 2])).sum() / 6
    return {'triangles': len(v), 'area': round(area, 1), 'volume': round(volume, 1),
            'min': v.min((0, 1)).round(2).tolist(), 'max': v.max((0, 1)).round(2).tolist()}


@pytest.mark.parametrize('name', CASES)
def test_output_matches_baseline(name, tmp_path):
    builders, names, label, settings = CASES[name]
    files = [str(tmp_path / n) for n in names]
    for build, path in zip(builders, files):
        build(path)
    out = str(tmp_path / 'out.stl')
    log = []
    if len(files) > 1:
        result = run_merged(files, label, out, settings, log=log.append)
    else:
        result = run(files[0], label, out, settings, log=log.append)
    got = {os.path.basename(p): summarise(p) for p in result.paths}

    stored = {}
    if os.path.exists(BASELINE):
        with open(BASELINE) as f:
            stored = json.load(f)
    if os.environ.get('UPDATE_BASELINE'):
        stored[name] = got
        with open(BASELINE, 'w', newline='\n') as f:
            json.dump(stored, f, indent=1, sort_keys=True)
            f.write('\n')
        return
    want = stored[name]
    assert got.keys() == want.keys()
    for tile, w in want.items():
        g = got[tile]
        assert g['triangles'] == pytest.approx(w['triangles'], rel=0.01)
        assert g['area'] == pytest.approx(w['area'], rel=1e-4)
        assert g['volume'] == pytest.approx(w['volume'], rel=1e-4)
        assert g['min'] == pytest.approx(w['min'], abs=0.02)
        assert g['max'] == pytest.approx(w['max'], abs=0.02)
