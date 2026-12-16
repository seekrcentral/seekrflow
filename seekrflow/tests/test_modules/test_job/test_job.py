"""
Tests for seekrflow/modules/job/job.py
"""

import json

import seekrflow.modules.base as base
import seekrflow.modules.job.job as job


def test_log_invocation_metadata_appends_outside_root(tmp_path):
    work = tmp_path / "work_system"
    root = work / "root"
    root.mkdir(parents=True)
    base.log_invocation_metadata(str(work), "prepare")
    base.log_invocation_metadata(str(work), "run")
    log_path = work / "logs" / "seekrflow_versions.log"
    text = log_path.read_text()
    assert "seekrflow" in text
    assert "radical.asyncflow" in text
    assert "openmm" not in text.lower()
    assert text.count("phase prepare") == 1
    assert text.count("phase run") == 1
    assert not (root / "seekrflow_versions.log").exists()
    assert not (root / "logs" / "seekrflow_versions.log").exists()


def test_stage_log_path_uses_checkpoint_restart_and_does_not_clobber(tmp_path):
    root = tmp_path / "root"
    stage = root / "unpartitioned_scope" / "stage_7_production"
    stage.mkdir(parents=True)
    checkpoint = stage / "checkpoint_information.swarm_2.json"
    checkpoint.write_text(json.dumps({"restart_index": 1}))
    first = job.stage_log_path(root, "production", 7, [job.RunUnit("any", 2)])
    assert first.name == "production_swarm_2_restart_2_run.out"
    first.write_text("kept")
    second = job.stage_log_path(root, "production", 7, [job.RunUnit("any", 2)])
    assert second.name == "production_swarm_2_restart_3_run.out"
    assert first.read_text() == "kept"
    assert not second.exists()


def test_stage_log_path_without_swarm_uses_next_free_launch_index(tmp_path):
    root = tmp_path / "root"
    root.mkdir()
    first = job.stage_log_path(root, "equil_stage_1", 1, [job.RunUnit("any", None)])
    assert first.name == "equil_stage_1_run_1.out"
    first.write_text("kept")
    second = job.stage_log_path(root, "equil_stage_1", 1, [job.RunUnit("any", None)])
    assert second.name == "equil_stage_1_run_2.out"
    assert first.read_text() == "kept"
    assert not second.exists()

def test_device_index_for_slot_wraps_visible_gpus():
    assert job.device_index_for_slot(0, [2, 3]) == "0"
    assert job.device_index_for_slot(1, [2, 3]) == "1"
    assert job.device_index_for_slot(2, [2, 3]) == "0"
    assert job.device_index_for_slot(0, None) == "0"

def test_format_id_selection_collapses_runs():
    assert job.format_id_selection([3, 0, 2], ",") == "0,2-3"
    assert job.format_id_selection([3, 0, 2], "+") == "0+2-3"
    assert job.format_id_selection([5], ",") == "5"
    assert job.format_id_selection(["any"], ",") == "any"
    assert job.format_id_selection([None], ",") is None
def test_seekr_selections_merges_only_rectangles():
    unit = job.RunUnit
    rectangle = [unit(a, s) for a in range(4) for s in range(6, 13)]
    assert job.seekr_selections(rectangle) == [("0-3", "6-12")]
    l_shape = [unit(0, 6), unit(0, 7), unit(1, 6)]
    assert job.seekr_selections(l_shape) == [("0", "6-7"), ("1", "6")]
    assert job.seekr_selections([unit("any", 2)]) == [("any", "2")]
def test_slot_waves_pack_off_is_one_unit_per_process():
    units = [job.RunUnit("any", s) for s in range(4)]
    assert job.slot_waves(units, 2, False) == [
        [[units[0]], [units[1]]], [[units[2]], [units[3]]]]
    assert job.slot_waves(units, 2, True) == [
        [[units[0], units[2]], [units[1], units[3]]]]
def test_stage_log_path_for_packed_units_uses_max_restart(tmp_path):
    root = tmp_path / "root"
    stage = root / "unpartitioned_scope" / "stage_7_production"
    stage.mkdir(parents=True)
    (stage / "checkpoint_information.swarm_3.json").write_text(
        json.dumps({"restart_index": 4}))
    units = [job.RunUnit("any", s) for s in (0, 2, 3)]
    path = job.stage_log_path(root, "production", 7, units)
    assert path.name == "production_swarm_0+2-3_restart_5_run.out"