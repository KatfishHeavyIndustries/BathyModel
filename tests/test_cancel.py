"""Stopping a job must leave the output folder as it was."""

import pytest

import surveys
from bathymodel import pipeline
from bathymodel.config import Cancelled, InputError, Settings
from bathymodel.gui import output_paths
from bathymodel.pipeline import run, run_merged

TILED = Settings(tile_mm=110.)


def folder(path):
    return {p.name: p.read_bytes() for p in path.iterdir()}


def stop_at(step):
    """A log that stops the job at its nth message, like the window's Cancel button."""
    seen = []

    def log(text):
        seen.append(text)
        if len(seen) == step:
            raise Cancelled()
    return log


@pytest.fixture
def job(tmp_path):
    files = [str(tmp_path / 'a.xyz'), str(tmp_path / 'b.xyz')]
    surveys.feet_xyz(files[0])
    surveys.neighbour_xyz(files[1])
    out = tmp_path / 'out'
    out.mkdir()
    for name in ('o.stl', 'o_tile_1_1.stl', 'o_tile_1_2.stl'):
        (out / name).write_bytes(b'an earlier model')
    return files, out


@pytest.mark.parametrize('merged, settings', [(False, Settings()), (False, TILED), (True, TILED)])
def test_cancelling_at_any_step_changes_nothing(job, merged, settings):
    files, out = job
    target = str(out / 'o.stl')

    def convert(log):
        if merged:
            return run_merged(files, 'PIER 35', target, settings, log=log)
        return run(files[0], 'PIER 35', target, settings, log=log)

    before, steps = folder(out), []
    elsewhere = out.parent / 'count'
    elsewhere.mkdir()
    target, keep = str(elsewhere / 'o.stl'), target
    convert(steps.append)
    target = keep
    assert len(steps) > 10
    for step in range(1, len(steps)):
        with pytest.raises(Cancelled):
            convert(stop_at(step))
        assert folder(out) == before, steps[step - 1]
    # The last message comes after the files are in place, so the job is complete
    result = convert(stop_at(len(steps)))
    made = folder(out)
    assert all(made[name] == data for name, data in folder(elsewhere).items())
    assert len(result.paths) == len(folder(elsewhere))
    assert not any('.part' in name for name in made)


def test_failed_write_leaves_earlier_tiles_alone(job, monkeypatch):
    files, out = job
    before, original, count = folder(out), pipeline.write_stl, []

    def full_disk(tris, path):
        original(tris, path)
        count.append(path)
        if len(count) == 2:
            raise OSError(28, 'No space left on device')
    monkeypatch.setattr(pipeline, 'write_stl', full_disk)
    with pytest.raises(InputError, match='No space left on device'):
        run(files[0], '', str(out / 'o.stl'), TILED, log=lambda _: None)
    assert folder(out) == before


def test_file_open_elsewhere_gives_a_plain_message(job, monkeypatch):
    files, out = job

    def locked(*_):
        raise PermissionError(13, 'Access is denied')
    monkeypatch.setattr(pipeline.os, 'replace', locked)
    before = folder(out)
    with pytest.raises(InputError, match='open in another program'):
        run(files[0], '', str(out / 'o.stl'), log=lambda _: None)
    assert folder(out) == before


def test_batch_files_with_the_same_name_do_not_overwrite_each_other():
    names = ['x/Pier.xyz', 'y/pier.bag', 'x/Pier (2).xyz', 'z/Pier.tif', 'other.xyz']
    paths = [p.replace('\\', '/') for p in output_paths(names, 'out')]
    assert paths == ['out/Pier.stl', 'out/pier (2).stl', 'out/Pier (2) (2).stl', 'out/Pier (3).stl', 'out/other.stl']
