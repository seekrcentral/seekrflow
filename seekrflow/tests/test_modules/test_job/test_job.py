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
    first = job.stage_log_path(root, "production", 7, "any", 2)
    assert first.name == "production_swarm_2_restart_2_run.out"
    first.write_text("kept")
    second = job.stage_log_path(root, "production", 7, "any", 2)
    assert second.name == "production_swarm_2_restart_3_run.out"
    assert first.read_text() == "kept"
    assert not second.exists()


def test_stage_log_path_without_swarm_uses_next_free_launch_index(tmp_path):
    root = tmp_path / "root"
    root.mkdir()
    first = job.stage_log_path(root, "equil_stage_1", 1, "any", None)
    assert first.name == "equil_stage_1_run_1.out"
    first.write_text("kept")
    second = job.stage_log_path(root, "equil_stage_1", 1, "any", None)
    assert second.name == "equil_stage_1_run_2.out"
    assert first.read_text() == "kept"
    assert not second.exists()

def test_device_index_for_slot_wraps_visible_gpus():
    assert job.device_index_for_slot(0, [2, 3]) == "0"
    assert job.device_index_for_slot(1, [2, 3]) == "1"
    assert job.device_index_for_slot(2, [2, 3]) == "0"
    assert job.device_index_for_slot(0, None) == "0"