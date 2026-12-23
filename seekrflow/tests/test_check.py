"""
Tests for seekrflow/check.py
"""

import os
import json
import sys

import pytest

import seekrflow.check as check_module
import seekrflow.modules.client.start as client_start
import seekrflow.modules.client.structures as client_structures
import seekrflow.modules.structures as structures


class _FakeModel:
    def __init__(self, directory: str) -> None:
        self.directory = directory


def _write_seekrflow_json(path, work_directory: str, name: str = "sys1") -> None:
    flow = structures.Seekrflow(name=name, work_directory=work_directory)
    path.write_text(json.dumps(flow.to_dict()))


def _prepare_model_dir(work_directory: str) -> str:
    root_directory = os.path.join(
        work_directory, "root")
    os.makedirs(root_directory, exist_ok=True)
    model_filename = os.path.join(
        root_directory, "model.json")
    with open(model_filename, "w") as model_file:
        model_file.write("{}")
    return root_directory


def _single_batch(work_directory: str, name: str = "sys1"):
    flow = structures.Seekrflow(name=name, work_directory=work_directory)
    return client_start.make_batch_from_single_seekrflow(flow)


def _write_batch_json(tmp_path, systems: list[dict]) -> str:
    template_path = os.path.join(
        str(tmp_path), "template.json")
    _write_seekrflow_json(tmp_path / "template.json", "work")
    batch_directory = os.path.join(
        str(tmp_path), "batch")
    batch_path = os.path.join(
        str(tmp_path), "batch.json")
    batch = {
        "batch_directory": batch_directory,
        "template": template_path,
        "systems": systems,
    }
    with open(batch_path, "w") as batch_file:
        json.dump(batch, batch_file)
    return batch_path


@pytest.fixture
def mock_checks(monkeypatch):
    calls = {"pre": [], "post": [], "loaded": []}

    def fake_load_model(model_filename: str):
        calls["loaded"].append(model_filename)
        return _FakeModel(os.path.dirname(os.path.abspath(model_filename)))

    def fake_pre(model, silent: bool = False):
        calls["pre"].append(model.directory)

    def fake_post(model, silent: bool = False):
        calls["post"].append(model.directory)

    monkeypatch.setattr(
        check_module.seekr_structures, "load_model", fake_load_model)
    monkeypatch.setattr(
        check_module.seekr_check, "check_pre_simulation_all", fake_pre)
    monkeypatch.setattr(
        check_module.seekr_check, "check_post_simulation_all", fake_post)
    return calls


def test_simulation_outputs_exist_detects_trajectories_and_bd(tmp_path):
    model_directory = str(tmp_path)
    assert check_module.simulation_outputs_exist(model_directory) is False

    empty_traj = os.path.join(
        model_directory, "mmvt1.swarm_0.dcd")
    with open(empty_traj, "w"):
        pass
    assert check_module.simulation_outputs_exist(model_directory) is False

    with open(empty_traj, "w") as traj_file:
        traj_file.write("traj")
    assert check_module.simulation_outputs_exist(model_directory) is True

    os.remove(empty_traj)
    nested_dir = os.path.join(
        model_directory, "anchor_0", "mmvt")
    os.makedirs(nested_dir)
    xtc_path = os.path.join(
        nested_dir, "mmvt1.swarm_0.xtc")
    with open(xtc_path, "w") as traj_file:
        traj_file.write("traj")
    assert check_module.simulation_outputs_exist(model_directory) is True

    os.remove(xtc_path)
    pdb_path = os.path.join(
        nested_dir, "mmvt1.swarm_0.pdb")
    with open(pdb_path, "w") as traj_file:
        traj_file.write("traj")
    assert check_module.simulation_outputs_exist(model_directory) is True

    os.remove(pdb_path)
    bd_dir = os.path.join(
        model_directory, "anchor_sets", "set1", "b_surface")
    os.makedirs(bd_dir)
    bd_path = os.path.join(
        bd_dir, "results.xml")
    with open(bd_path, "w") as bd_file:
        bd_file.write("<results/>")
    assert check_module.simulation_outputs_exist(model_directory) is True


def test_check_runs_pre_and_skips_post_without_outputs(
        tmp_path, mock_checks, capsys):
    work_directory = os.path.join(
        str(tmp_path), "work")
    os.makedirs(work_directory)
    _prepare_model_dir(work_directory)
    batch = _single_batch(work_directory)

    assert check_module.check(batch) is True
    assert len(mock_checks["pre"]) == 1
    assert mock_checks["post"] == []
    captured = capsys.readouterr()
    assert "skipping post-simulation checks" in captured.out
    assert "sys1: passed" in captured.out


def test_check_runs_post_when_trajectories_exist(tmp_path, mock_checks):
    work_directory = os.path.join(
        str(tmp_path), "work")
    os.makedirs(work_directory)
    root_directory = _prepare_model_dir(work_directory)
    traj_path = os.path.join(
        root_directory, "mmvt1.swarm_0.dcd")
    with open(traj_path, "w") as traj_file:
        traj_file.write("traj")
    batch = _single_batch(work_directory)

    assert check_module.check(batch) is True
    assert len(mock_checks["pre"]) == 1
    assert len(mock_checks["post"]) == 1


def test_check_skips_marked_batch_systems(tmp_path, mock_checks, capsys):
    batch_path = _write_batch_json(
        tmp_path,
        [
            {"name": "keep", "skip": False},
            {"name": "ignored", "skip": True},
        ],
    )
    batch = client_structures.Batch.load_batch_file(batch_path)
    keep_work = os.path.join(
        batch.batch_directory, "work_keep")
    ignored_work = os.path.join(
        batch.batch_directory, "work_ignored")
    os.makedirs(keep_work)
    os.makedirs(ignored_work)
    _prepare_model_dir(keep_work)
    _prepare_model_dir(ignored_work)

    assert check_module.check(batch) is True
    assert len(mock_checks["pre"]) == 1
    captured = capsys.readouterr()
    assert "Skipping system ignored." in captured.out
    assert "keep: passed" in captured.out
    assert "ignored:" not in captured.out


def test_check_missing_model_fails_clearly(tmp_path, mock_checks, capsys):
    work_directory = os.path.join(
        str(tmp_path), "work")
    os.makedirs(work_directory)
    batch = _single_batch(work_directory)

    assert check_module.check(batch) is False
    assert mock_checks["pre"] == []
    captured = capsys.readouterr()
    assert "No prepared model for system 'sys1'" in captured.out
    assert "Run prepare for this system before check.py." in captured.out
    assert "sys1: failed" in captured.out


def test_check_continues_after_failure_and_main_exits_nonzero(
        tmp_path, mock_checks, monkeypatch, capsys):
    batch_path = _write_batch_json(
        tmp_path,
        [
            {"name": "bad"},
            {"name": "good"},
        ],
    )
    batch = client_structures.Batch.load_batch_file(batch_path)
    bad_work = os.path.join(
        batch.batch_directory, "work_bad")
    good_work = os.path.join(
        batch.batch_directory, "work_good")
    os.makedirs(bad_work)
    os.makedirs(good_work)
    _prepare_model_dir(bad_work)
    _prepare_model_dir(good_work)

    def fake_pre(model, silent: bool = False):
        mock_checks["pre"].append(model.directory)
        if model.directory.startswith(os.path.abspath(bad_work)):
            raise Exception("pre-simulation checks failed")

    monkeypatch.setattr(
        check_module.seekr_check, "check_pre_simulation_all", fake_pre)

    monkeypatch.setattr(
        sys, "argv", ["check.py", batch_path])
    with pytest.raises(SystemExit) as excinfo:
        check_module.main()
    assert excinfo.value.code == 1
    assert len(mock_checks["pre"]) == 2
    captured = capsys.readouterr()
    assert "bad: failed" in captured.out
    assert "good: passed" in captured.out


def test_main_loads_single_seekrflow_json(tmp_path, mock_checks, monkeypatch):
    work_directory = os.path.join(
        str(tmp_path), "work")
    os.makedirs(work_directory)
    _prepare_model_dir(work_directory)
    input_json = os.path.join(
        str(tmp_path), "seekrflow.json")
    _write_seekrflow_json(tmp_path / "seekrflow.json", work_directory)

    monkeypatch.setattr(
        sys, "argv", ["check.py", input_json])
    check_module.main()
    assert len(mock_checks["pre"]) == 1
    assert mock_checks["post"] == []
